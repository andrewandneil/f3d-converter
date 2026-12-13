//! Replay a Fusion design's timeline into a parametric SolidCraft document.
//!
//! The emitted document has the F3D's own timeline: the same sketches (with
//! the curves Fusion's region cache holds for each), the same features in the
//! same order with Fusion's default names (Sketch1, Extrude1, Fillet1, Plane1,
//! Mirror1, Chamfer1 ...), the extrude distances as the F3D's parameter
//! expressions, and the bodies named as in the F3D. Where Fusion picks model
//! topology (a sketch on a face, an extrude from a face, the edges of a fillet
//! or chamfer, a mirror plane) the replay picks the same topology in the
//! rebuilt model:
//!
//! * sketch planes and extents come from the extrude's cached tool solid and
//!   profile ([`crate::fusion`]), placed on the coplanar model face;
//! * fillet / chamfer edges are the edges whose rounding / bevel surface
//!   exists in Fusion's final BRep (a chamfer of distance d on edge e makes
//!   one exact plane; a fillet of radius r one exact cylinder);
//! * mirror planes are the planes that map the cached mirror input onto a
//!   final body (or onto the merged body, for a mirror that joins).

pub mod util;
mod extrude;
mod chamfer;
mod fillet;
mod planes;
pub mod run;

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use indexmap::IndexMap;
use serde_json::{json, Map, Value};

use crate::facerefs::{self as fref, FaceIndex, Recipe, Tag};
use crate::features::Index;
use crate::fusion::{self as fx, Cache, Design, Feature, ToolEntry};
use crate::geom::{bbox, body_points, cross, dot, face_plane, faces_points, mul, sub, unit, Frame};
use crate::sab::{Body, Face, P3};
use crate::sc::{ScResult, Session};
use crate::sketch_emit::SketchEmitter;

pub use util::*;

/// An error as Python's `str(e)` would give it.
pub type E = String;
pub type R<T = ()> = Result<T, E>;

/// How a region face's points map to world: as they are, or through the
/// Fusion sketch frame the region set is drawn in.
#[derive(Debug, Clone, Copy)]
pub enum Xf {
    Id,
    Rf(Frame),
}

impl Xf {
    pub fn apply(&self, p: P3) -> P3 {
        match self {
            Xf::Id => p,
            Xf::Rf(f) => f.to3([p[0], p[1]]),
        }
    }
}

/// A final plane: normal, offset, frame and the face outline in it.
pub type FinalPlane = (P3, f64, Frame, Vec<Poly>);
/// A final cylinder or cone: axis point, axis, radius, extent along the
/// axis, and the radius at both ends.
pub type FinalCyl = (P3, P3, f64, f64, f64, f64, f64);

pub struct Replay {
    pub dz: Rc<Design>,
    pub d: Rc<RefCell<Session>>,
    pub rep: Map<String, Value>,
    pub cache: Cache,
    /// sketch id -> SolidCraft sketch name
    pub sketch_name: IndexMap<u64, String>,
    /// sketch id -> frame (SolidCraft sketch coords)
    pub sketch_frame: IndexMap<u64, Frame>,
    /// sketch id -> (n, d) world plane
    pub sketch_plane: IndexMap<u64, (P3, f64)>,
    /// sketch id -> (region set, profile) from the cache
    pub region_src: IndexMap<u64, (Rc<Body>, Rc<Body>)>,
    /// sketch id -> [(region face, its map to world)]
    pub sketch_regions: IndexMap<u64, Vec<(Rc<Face>, Xf)>>,
    /// feature eid -> plane name
    pub work_planes: IndexMap<u64, String>,
    /// mirror eid -> (n, d)
    pub mirror_plane: IndexMap<u64, (P3, f64)>,
    pub final_tori: Vec<(P3, P3, f64, f64)>,
    pub final_planes: Vec<FinalPlane>,
    pub final_cyls: Vec<FinalCyl>,
    /// (solidcraft param, Fusion name)
    pub param_renames: Vec<(String, String)>,
    /// sketch ids drawn from Fusion's entities
    pub fusion_sketches: HashSet<u64>,
    /// sketch id -> emitter (id maps)
    pub emitters: IndexMap<u64, SketchEmitter>,
    ix: Option<Rc<Index<'static>>>,
    faceidx: Option<Rc<FaceIndex>>,
    pub tool_of: IndexMap<u64, ToolEntry>,
    pub tool_bodies: IndexMap<u64, Vec<Rc<Body>>>,
    pub snap_of: IndexMap<u64, Rc<Body>>,
    pub seq_bound: bool,
    pub loose_area: Option<(f64, f64)>,
    pub only_component: Option<String>,
    pub exclude_components: Vec<String>,
    /// Fusion body name -> the name it got here (when names clash)
    pub body_alias: Option<IndexMap<String, String>>,
    pub work_dir: String,
    pub tmp_dirs: Vec<String>,
    pub others: Vec<Replay>,
    /// the extrude being built: (its name, the inputs Fusion keeps as
    /// parameters even when they change nothing)
    extrude_extra: Option<(String, Map<String, Value>)>,
    pub rounds: Option<Vec<Round>>,
    pub end_keeps: std::collections::HashMap<[u64; 3], (P3, P3, fillet::Cyl)>,
    pub claimed_params: HashSet<String>,
    pub run_state: run::RunState,
    /// an error that fails the build (a parameter rename refused)
    pub run_error: Option<E>,
}


impl Replay {
    pub fn new(design: Rc<Design>, d: Rc<RefCell<Session>>, report: Map<String, Value>) -> Replay {
        let cache = design.cache.clone().unwrap_or_default();
        let mut r = Replay {
            dz: design,
            d,
            rep: report,
            cache,
            sketch_name: IndexMap::new(),
            sketch_frame: IndexMap::new(),
            sketch_plane: IndexMap::new(),
            region_src: IndexMap::new(),
            sketch_regions: IndexMap::new(),
            work_planes: IndexMap::new(),
            mirror_plane: IndexMap::new(),
            final_tori: vec![],
            final_planes: vec![],
            final_cyls: vec![],
            param_renames: vec![],
            fusion_sketches: HashSet::new(),
            emitters: IndexMap::new(),
            ix: None,
            faceidx: None,
            tool_of: IndexMap::new(),
            tool_bodies: IndexMap::new(),
            snap_of: IndexMap::new(),
            seq_bound: false,
            loose_area: None,
            only_component: None,
            exclude_components: vec![],
            body_alias: None,
            work_dir: ".".into(),
            tmp_dirs: vec![],
            others: vec![],
            extrude_extra: None,
            rounds: None,
            end_keeps: Default::default(),
            claimed_params: HashSet::new(),
            run_state: run::RunState::default(),
            run_error: None,
        };
        let (p, c) = r.final_geometry();
        r.final_planes = p;
        r.final_cyls = c;
        r
    }

    // -- the session -------------------------------------------------------------

    /// An engine command.
    pub fn cmd(&self, id: &str, params: Value) -> ScResult {
        self.d.borrow_mut().cmd(id, params)
    }

    /// An MCP tool.
    pub fn tool(&self, name: &str, args: Value) -> ScResult {
        self.d.borrow_mut().tool(name, args)
    }

    // -- the report ----------------------------------------------------------------

    pub fn warn(&mut self, s: impl Into<String>) {
        self.push("warnings", json!(s.into()));
    }

    pub fn push(&mut self, key: &str, v: Value) {
        let e = self.rep.entry(key.to_string()).or_insert_with(|| json!([]));
        if let Some(a) = e.as_array_mut() {
            a.push(v);
        }
    }

    pub fn feature_done(&mut self, name: &str) {
        self.push("features", json!(name));
    }

    pub fn rep_list(&self, key: &str) -> Vec<String> {
        self.rep.get(key).and_then(|v| v.as_array()).map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_string)).collect()).unwrap_or_default()
    }

    // -- Fusion face / edge references ---------------------------------------------

    pub fn refs_index(&mut self) -> R<(Rc<Index<'static>>, Rc<FaceIndex>)> {
        if self.ix.is_none() {
            let src = fx::Source::open(&self.dz.path).map_err(|e| e.to_string())?;
            // the converter is one run: the bulk lives as long as it does
            let bulk: &'static [u8] = Box::leak(src.bulk().to_vec().into_boxed_slice());
            self.ix = Some(Rc::new(Index::new(bulk)));
            // the design's own cache blob: the one its records name first
            let smb: Vec<String> = src.container.names.iter().filter(|n| n.ends_with(".smb")).map(|n| n.rsplit('/').next().unwrap().to_string()).collect();
            let key = |n: &String| match crate::neutron::find(bulk, &crate::neutron::utf16(n), 0) {
                Some(k) => k,
                None => bulk.len(),
            };
            let own = smb.iter().min_by_key(|n| key(n)).cloned();
            self.faceidx = Some(Rc::new(FaceIndex::new(&src.container, own.as_deref())));
        }
        Ok((self.ix.clone().unwrap(), self.faceidx.clone().unwrap()))
    }

    /// Cached tools of extrudes past the marker (or otherwise unbound), found
    /// by the tag their faces carry.
    pub fn bind_tags(&mut self) {
        let Ok((ix, fi)) = self.refs_index() else { return };
        if fi.tools.is_empty() {
            return;
        }
        let dz = self.dz.clone();
        let byrec: IndexMap<u64, &Feature> = dz.features.iter().filter_map(|f| f.rec.filter(|r| *r != 0).map(|r| (r, f))).collect();
        let lists = crate::features::component_lists(&ix);
        if lists.is_empty() {
            return;
        }
        // max(): the first of the largest
        let mut best: Option<(usize, &Vec<u64>)> = None;
        for (_, ids) in &lists {
            let n = ids.iter().filter(|i| byrec.contains_key(*i)).count();
            if best.map(|b| n > b.0).unwrap_or(true) {
                best = Some((n, ids));
            }
        }
        let ids = best.unwrap().1;
        let order: Vec<&Feature> = ids.iter().filter_map(|i| byrec.get(i).copied()).filter(|f| f.kind == "extrude").collect();
        let mut known: IndexMap<u64, i128> = IndexMap::new();
        for f in &order {
            let t = fref::feature_tags(&ix, f.rec.unwrap());
            if t.len() == 1 {
                known.insert(f.eid.unwrap_or(0), *t.iter().next().unwrap());
            }
        }
        let order_ids: Vec<u64> = order.iter().map(|f| f.eid.unwrap_or(0)).collect();
        let tags = fref::assign_tags(&order_ids, &known, fi.tools.keys().copied());
        let mut bound = Vec::new();
        for f in &order {
            let eid = f.eid.unwrap_or(0);
            if self.tool_bodies.contains_key(&eid) || self.tool_of.contains_key(&eid) || !tags.contains_key(&eid) {
                continue;
            }
            let Some(got) = fi.tools.get(&tags[&eid]).filter(|g| !g.is_empty()) else { continue };
            let tools: Vec<Rc<Body>> = got.iter().map(|(b, _)| b.clone()).collect();
            let prof = got.iter().rev().find_map(|(_, p)| p.clone());
            self.tool_of.insert(eid, ToolEntry { tool: tools[0].clone(), profile: prof, regions: None });
            self.tool_bodies.insert(eid, tools);
            bound.push(f.name());
        }
        if !bound.is_empty() {
            self.rep.insert("tag_bound".into(), json!(bound));
        }
    }

    /// Fusion's recipes for a feature's picked geometry: those under one input
    /// (`under`), or all of the feature's except under `skip`.
    pub fn recipes(&mut self, f: &Feature, under: Option<u64>, skip: &[u64]) -> Vec<Recipe> {
        let Some(rec) = f.rec.filter(|r| *r != 0) else { return vec![] };
        let Ok((ix, _)) = self.refs_index() else { return vec![] };
        match under.filter(|u| *u != 0) {
            Some(u) => fref::input_recipes(&ix, u, 3),
            None => fref::feature_recipes(&ix, rec, skip),
        }
    }

    /// A point well inside a planar face, and its normal.
    pub fn face_point(fc: &Face) -> Option<(P3, P3)> {
        let s = fc.surface.as_ref()?;
        if s.kind != "plane" || fc.loops.is_empty() {
            return None;
        }
        let mut nn = unit(s.normal?);
        if fc.reversed {
            nn = mul(nn, -1.0);
        }
        let o = fc.loops[0][0].0.start;
        let (ax, ay) = plane_axes(nn);
        let fr = Frame::new(o, ax, ay);
        let ip = interior_point(&face_loops_2d(fc, &|p| fr.to2(p), 32))?;
        Some((fr.to3(ip), nn))
    }

    /// (point, normal) on the model face a recipe group names: a point inside
    /// Fusion's snapshot of that face, preferring one that lies on the model
    /// as it is now.
    pub fn ref_face(&mut self, group: &[Tag]) -> Option<(P3, P3)> {
        let (_, fi) = self.refs_index().ok()?;
        let cands: Vec<(P3, P3)> = fi.faces(group).iter().filter_map(|fc| Self::face_point(fc)).collect();
        if cands.is_empty() {
            return None;
        }
        for p in &cands {
            if self.on_model(p.0) {
                return Some(*p);
            }
        }
        Some(cands[0])
    }

    /// A point on the edge an edge recipe names (where its first two faces
    /// meet), and the two faces' normals.
    pub fn ref_edge(&mut self, rc: &Recipe) -> Option<RefEdge> {
        let (_, fi) = self.refs_index().ok()?;
        if rc.groups.len() < 2 {
            return None;
        }
        let (fa, fb) = (fi.faces(&rc.groups[0]), fi.faces(&rc.groups[1]));
        // an edge of one face's snapshot lying in the other's plane (either
        // face may be the planar one)
        for (pl_faces, other, swap) in [(&fa, &fb, false), (&fb, &fa, true)] {
            for a in pl_faces.iter() {
                if a.surface.as_ref().map(|s| s.kind != "plane").unwrap_or(true) {
                    continue;
                }
                let (n, dd) = face_plane(a);
                for b in other.iter() {
                    for lp in &b.loops {
                        for (e, _) in lp {
                            let pts = edge_world_pts(e, 8);
                            if pts.iter().all(|p| (dot(n, *p) - dd).abs() < 1e-4) {
                                let mid = match self.edge_pieces(&edge_world_pts(e, 128), 0.02) {
                                    Some(m) if !m.is_empty() => EdgeAt::Many(m),
                                    _ => EdgeAt::One(arc_mid(&pts)),
                                };
                                let na = Self::face_point(a).map(|x| x.1);
                                let nb = if b.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false) { Self::face_point(b).map(|x| x.1) } else { None };
                                return Some(if swap { (mid, nb, na) } else { (mid, na, nb) });
                            }
                        }
                    }
                }
            }
        }
        // the snapshots do not meet (taken in another state): the model edge
        // lying in both faces' planes
        let plane_of = |fs: &Vec<Rc<Face>>| fs.iter().find(|a| a.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false)).map(|a| face_plane(a));
        let (pa, pb) = (plane_of(&fa)?, plane_of(&fb)?);
        if (dot(pa.0, pb.0).abs() - 1.0).abs() < 1e-6 {
            return None;
        }
        let mut hits = Vec::new();
        let mut pairs: HashSet<Vec<String>> = HashSet::new();
        for body in self.bodies() {
            for e in self.edges(&body) {
                let pts: Vec<P3> = ["start", "mid", "end"].iter().filter_map(|k| e.get(*k).and_then(p3v)).collect();
                if pts.len() == 3 && [pa, pb].iter().all(|pl| pts.iter().all(|q| (dot(pl.0, *q) - pl.1).abs() < 1e-4)) {
                    hits.push(pts[1]);
                    let name = e.get("name").and_then(|v| v.as_str()).unwrap_or("");
                    let mut key: Vec<String> = split_top(&strip_index(name), '|').iter().map(|x| strip_index(x).split("#[").next().unwrap().to_string()).collect();
                    key.sort();
                    key.dedup();
                    pairs.insert(key);
                }
            }
        }
        // one edge, perhaps split into pieces by later features
        if hits.is_empty() || pairs.len() != 1 {
            return None;
        }
        Some((EdgeAt::Many(hits), Some(pa.0), Some(pb.0)))
    }

    // -- final geometry ----------------------------------------------------------

    /// Final BRep planes (with their face outline, for containment tests) and
    /// cylinders (with their extent along the axis).
    fn final_geometry(&mut self) -> (Vec<FinalPlane>, Vec<FinalCyl>) {
        let mut planes = Vec::new();
        let mut cyls = Vec::new();
        for b in &self.cache.finals {
            for f in &b.faces {
                let Some(s) = f.surface.as_ref() else { continue };
                if s.kind == "plane" {
                    let (n, dd) = face_plane(f);
                    let u = if n[0].abs() < 0.9 { unit(sub([1.0, 0.0, 0.0], mul(n, n[0]))) } else { unit(sub([0.0, 1.0, 0.0], mul(n, n[1]))) };
                    let fr = Frame::new(mul(n, dd), u, cross(n, u));
                    let polys = face_loops_2d(f, &|p| fr.to2(p), 24);
                    planes.push((n, dd, fr, polys));
                } else if s.kind == "cone" {
                    // a cylinder, or a cone (a fillet surface a later chamfer
                    // or draft has tilted): kept with its radius at both ends
                    let ax = unit(s.normal.unwrap());
                    let sp = s.point.unwrap();
                    let ts: Vec<f64> = faces_points(std::slice::from_ref(f)).iter().map(|p| dot(sub(*p, sp), ax)).collect();
                    let (t0, t1) = (pymin(&ts), pymax(&ts));
                    let k = if s.cos_half != 0.0 { s.sin_half / s.cos_half } else { 0.0 };
                    let r = s.radius().unwrap_or(0.0);
                    cyls.push((sp, ax, r, t0, t1, r + k * t0, r + k * t1));
                } else if s.kind == "torus" {
                    self.final_tori.push((s.point.unwrap(), unit(s.normal.unwrap()), s.major_r, s.minor_r));
                }
            }
        }
        (planes, cyls)
    }

    // -- model queries -------------------------------------------------------------

    /// The bodies this replay works on: its own component's, where the design
    /// holds other components with timelines of their own.
    pub fn bodies(&self) -> Vec<String> {
        let Ok(r) = self.cmd("inspect.measure", json!({})) else { return vec![] };
        let names: Vec<String> = r.get("bodies").and_then(|b| b.as_array()).map(|a| a.iter().filter_map(|b| b.get("name").and_then(|n| n.as_str()).map(str::to_string)).collect()).unwrap_or_default();
        let only = self.only_component.clone();
        let skip = self.exclude_components.clone();
        if only.is_none() && skip.is_empty() {
            return names;
        }
        let Ok(cl) = self.cmd("component.list", json!({})) else { return names };
        let mut own: HashMap<String, HashSet<String>> = HashMap::new();
        for c in cl.get("components").and_then(|c| c.as_array()).into_iter().flatten() {
            let n = c.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string();
            let bs: HashSet<String> = c.get("bodies").and_then(|b| b.as_array()).map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_string)).collect()).unwrap_or_default();
            own.insert(n, bs);
        }
        if let Some(only) = only {
            return names.into_iter().filter(|n| own.get(&only).map(|s| s.contains(n)).unwrap_or(false)).collect();
        }
        let drop: HashSet<String> = skip.iter().flat_map(|x| own.get(x).cloned().unwrap_or_default()).collect();
        names.into_iter().filter(|n| !drop.contains(n)).collect()
    }

    /// {body: name} for a fillet or chamfer whose picks could snap to a
    /// coincident edge of another component's body: the one body of this
    /// replay's that all the picks lie on.
    pub fn scope(&self, edges: &[P3]) -> Map<String, Value> {
        let mut out = Map::new();
        // bodies whose boxes hold every pick: placed parts lying against this
        // component's bodies can share an edge point with them
        let boxed: Vec<String> = match self.cmd("inspect.measure", json!({})) {
            Ok(r) => r
                .get("bodies")
                .and_then(|b| b.as_array())
                .into_iter()
                .flatten()
                .filter(|b| {
                    let (Some(lo), Some(hi)) = (b.pointer("/bbox/min").and_then(p3v), b.pointer("/bbox/max").and_then(p3v)) else { return false };
                    edges.iter().all(|q| (0..3).all(|k| q[k] >= lo[k] - TOL && q[k] <= hi[k] + TOL))
                })
                .filter_map(|b| b.get("name").and_then(|n| n.as_str()).map(str::to_string))
                .collect(),
            Err(_) => return out,
        };
        if boxed.len() < 2 && self.only_component.is_none() && self.exclude_components.is_empty() {
            return out;
        }
        let own: HashSet<String> = self.bodies().into_iter().collect();
        // the one body of this component every pick lies on: the picks snap
        // to its edges, not a placed part's touching them
        let boxed: Vec<String> = boxed.into_iter().filter(|b| own.contains(b)).collect();
        let pts: Vec<Value> = edges.iter().map(|q| json!(q)).collect();
        let mut hits = Vec::new();
        for b in boxed {
            let Ok(r) = self.cmd("inspect.classify_points", json!({"body": b, "points": pts})) else { continue };
            let Some(res) = r.get("results").and_then(|x| x.as_array()) else { continue };
            if res.iter().all(|x| x.get("class").and_then(|c| c.as_str()) == Some("on")) {
                hits.push(b);
            }
        }
        if hits.len() == 1 {
            out.insert("body".into(), json!(hits[0]));
        }
        out
    }

    /// The name a new body gets here: Fusion's, or (as SolidCraft names bodies
    /// across the whole design, and Fusion per component) the first free
    /// 'name (k)'; later references to Fusion's name follow it.
    pub fn new_body_name(&mut self, name: &str) -> String {
        if self.body_alias.is_none() || name.is_empty() {
            return name.to_string();
        }
        let taken: HashSet<String> = self
            .cmd("inspect.measure", json!({}))
            .ok()
            .and_then(|r| r.get("bodies").and_then(|b| b.as_array()).map(|a| a.iter().filter_map(|b| b.get("name").and_then(|n| n.as_str()).map(str::to_string)).collect()))
            .unwrap_or_default();
        let mut out = name.to_string();
        let mut k = 2;
        while taken.contains(&out) {
            out = format!("{name} ({k})");
            k += 1;
        }
        self.body_alias.as_mut().unwrap().insert(name.to_string(), out.clone());
        out
    }

    pub fn alias(&self, name: &str) -> String {
        self.body_alias.as_ref().and_then(|a| a.get(name)).cloned().unwrap_or_else(|| name.to_string())
    }

    pub fn faces(&self, body: &str) -> Vec<Value> {
        self.cmd("model.faces", json!({"body": body})).ok().and_then(|r| r.get("faces").and_then(|f| f.as_array()).cloned()).unwrap_or_default()
    }

    pub fn try_faces(&self, body: &str) -> R<Vec<Value>> {
        let r = self.cmd("model.faces", json!({"body": body}))?;
        r.get("faces").and_then(|f| f.as_array()).cloned().ok_or_else(|| "'faces'".to_string())
    }

    pub fn edges(&self, body: &str) -> Vec<Value> {
        self.cmd("model.edges", json!({"body": body})).ok().and_then(|r| r.get("edges").and_then(|f| f.as_array()).cloned()).unwrap_or_default()
    }

    pub fn try_edges(&self, body: &str) -> R<Vec<Value>> {
        let r = self.cmd("model.edges", json!({"body": body}))?;
        r.get("edges").and_then(|f| f.as_array()).cloned().ok_or_else(|| "'edges'".to_string())
    }

    /// A (point, body, face index) on a planar model face lying in plane
    /// n.x = dd.
    pub fn coplanar_face(&self, n: P3, dd: f64, bodies: Option<&[String]>, same_normal: bool) -> Option<(Value, String, Value)> {
        let all;
        let bs: &[String] = match bodies.filter(|b| !b.is_empty()) {
            Some(b) => b,
            None => {
                all = self.bodies();
                &all
            }
        };
        for b in bs {
            for f in self.faces(b) {
                if f.get("surface_type").and_then(|s| s.as_str()) != Some("plane") || !truthy(f.get("plane_normal")) {
                    continue;
                }
                let Some(fnrm) = f.get("plane_normal").and_then(p3v) else { continue };
                let c = dot(fnrm, n);
                if (c.abs() - 1.0).abs() > 1e-6 {
                    continue;
                }
                if same_normal && c < 0.0 {
                    continue;
                }
                let Some(pt) = f.get("point").and_then(p3v) else { continue };
                if (dot(n, pt) - dd).abs() < TOL {
                    return Some((f["point"].clone(), b.clone(), f.get("index").cloned().unwrap_or(Value::Null)));
                }
            }
        }
        None
    }

    // -- planning --------------------------------------------------------------------

    /// The features in the order they are built (indices into the design's).
    pub fn order_of(dz: &Design) -> Vec<usize> {
        let feats: Vec<usize> = (0..dz.features.len()).filter(|&i| !dz.features[i].suppressed).collect();
        let fs = &dz.features;
        let (mut out, loose): (Vec<usize>, Vec<usize>);
        if feats.iter().any(|&i| fs[i].tpos.is_some()) {
            // Fusion's own timeline order; place only what it does not list
            out = feats.iter().copied().filter(|&i| fs[i].tpos.is_some()).collect();
            out.sort_by_key(|&i| fs[i].tpos);
            loose = feats.iter().copied().filter(|&i| fs[i].tpos.is_none()).collect();
        } else {
            out = feats.iter().copied().filter(|&i| fs[i].state.is_some()).collect();
            out.sort_by_key(|&i| fs[i].state);
            loose = feats.iter().copied().filter(|&i| fs[i].state.is_none()).collect();
        }
        let mut loose = loose;
        loose.sort_by_key(|&i| fs[i].eid.unwrap_or(0));
        for fi in loose {
            let f = &fs[fi];
            let pos = if f.kind == "sketch" {
                let users: Vec<usize> = (0..out.len()).filter(|&i| fs[out[i]].kind == "extrude" && fs[out[i]].sketch == f.sketch).collect();
                users.first().copied().unwrap_or(out.len())
            } else if f.kind == "work_plane" {
                let before: Vec<usize> = (0..out.len()).filter(|&i| fs[out[i]].state.is_some() && fs[out[i]].eid.unwrap_or(0) < f.eid.unwrap_or(0)).collect();
                // max(): the first of the largest state
                let mut pos = match before.iter().copied().fold(None, |b: Option<usize>, i| match b {
                    Some(j) if fs[out[i]].state <= fs[out[j]].state => Some(j),
                    _ => Some(i),
                }) {
                    Some(i) => i + 1,
                    None => 0,
                };
                let users: Vec<usize> = (0..out.len()).filter(|&i| fs[out[i]].kind == "mirror" && !fs[out[i]].face_ref).collect();
                if let Some(u) = users.first() {
                    pos = pos.min(*u);
                }
                pos
            } else {
                continue;
            };
            out.insert(pos, fi);
        }
        out
    }

    /// Newer caches hold, newest first, each extrude's tool bodies (one per
    /// profile, or per glyph of a text, or one for regions that merge) and
    /// then its profile face and any region/reference faces. An extrude of
    /// model faces caches no profile: its tools run on into the next
    /// extrude's, whose profile covers only its own.
    fn bind_seq(&mut self) {
        let fs = &self.dz.features;
        let mut ex: Vec<&Feature> = fs.iter().filter(|f| f.kind == "extrude" && f.state.is_some() && !f.suppressed).collect();
        ex.sort_by_key(|f| std::cmp::Reverse(f.state));
        if ex.is_empty() {
            // a component pasted as a copy, never computed here: its blob is
            // the history it was copied with, newest first, as its timeline
            ex = fs.iter().filter(|f| f.kind == "extrude" && f.tpos.is_some()).collect();
            ex.sort_by_key(|f| std::cmp::Reverse(f.tpos));
        }
        // (tools, flats) runs
        let mut groups: Vec<(Vec<Rc<Body>>, Vec<Rc<Body>>)> = Vec::new();
        for (k, b) in &self.cache.seq {
            if k == "tool" {
                if groups.last().map(|g| !g.1.is_empty()).unwrap_or(true) {
                    groups.push((Vec::new(), Vec::new()));
                }
                groups.last_mut().unwrap().0.push(b.clone());
            } else if k == "flat" {
                if let Some(g) = groups.last_mut() {
                    g.1.push(b.clone());
                }
            }
        }
        let mut gi = 0;
        let mut tool_of = IndexMap::new();
        let mut tool_bodies = IndexMap::new();
        for f in ex {
            let Some(g) = groups.get_mut(gi) else { break };
            let profiled = f.spec.as_ref().map(|s| !s.profiles.is_empty()).unwrap_or(true);
            let mut tools = std::mem::take(&mut g.0);
            let mut prof = None;
            // a run's profile face that takes in all its tools is this
            // extrude's (a text's glyphs); one an extrude of model faces runs
            // into is the next extrude's, taking in only that one's tools
            let own = profiled || g.1.first().map(|fl| tools.iter().all(|t| covers(fl, t))).unwrap_or(true);
            if own {
                if profiled {
                    prof = g.1.first().cloned();
                }
                gi += 1;
            } else {
                let fl = g.1[0].clone();
                let (theirs, mine): (Vec<Rc<Body>>, Vec<Rc<Body>>) = tools.iter().cloned().partition(|t| covers(&fl, t));
                if theirs.is_empty() || mine.is_empty() {
                    // the profile tells nothing apart: one tool, as a face
                    // extrude of one face makes
                    g.0 = tools.split_off(1);
                } else {
                    g.0 = theirs;
                    tools = mine;
                }
            }
            if !tools.is_empty() {
                let eid = f.eid.unwrap_or(0);
                tool_of.insert(eid, ToolEntry { tool: tools[0].clone(), profile: prof, regions: None });
                tool_bodies.insert(eid, tools);
            }
        }
        self.tool_of = tool_of;
        self.tool_bodies = tool_bodies;
        self.snap_of = IndexMap::new();
    }

    /// Pair extrudes and mirrors (timeline order) with their cache entries.
    pub fn bind_cache(&mut self) {
        let dz = self.dz.clone();
        let fs = &dz.features;
        let n_ex = fs.iter().filter(|f| f.kind == "extrude" && f.state.is_some()).count();
        if fs.iter().any(|f| f.spec.is_some()) && self.cache.snapshots.is_empty() && self.cache.tools.len() != n_ex {
            self.bind_seq();
            self.seq_bound = true;
            return;
        }
        self.tool_bodies = IndexMap::new();
        let mut ex: Vec<&Feature> = fs.iter().filter(|f| f.kind == "extrude" && f.state.is_some()).collect();
        ex.sort_by_key(|f| std::cmp::Reverse(f.state));
        let mut mi: Vec<&Feature> = fs.iter().filter(|f| f.kind == "mirror" && f.state.is_some()).collect();
        mi.sort_by_key(|f| std::cmp::Reverse(f.state));
        self.tool_of = ex.iter().zip(self.cache.tools.iter()).map(|(f, t)| (f.eid.unwrap_or(0), t.clone())).collect();
        self.snap_of = mi.iter().zip(self.cache.snapshots.iter()).map(|(f, s)| (f.eid.unwrap_or(0), s.clone())).collect();
        if ex.len() != self.cache.tools.len() {
            let m = format!("{} extrudes but {} cached tool bodies", ex.len(), self.cache.tools.len());
            self.warn(m);
        }
        // sketch planes and region sets from each sketch's first extrude
        let mut by_state = ex.clone();
        by_state.sort_by_key(|f| f.state);
        for f in by_state {
            let Some(t) = self.tool_of.get(&f.eid.unwrap_or(0)).cloned() else { continue };
            let Some(profile) = t.profile.clone() else { continue };
            let Some(sid) = f.sketch else { continue };
            self.sketch_plane.entry(sid).or_insert_with(|| face_plane(&profile.faces[0]));
            if let Some(regions) = t.regions.clone() {
                self.region_src.entry(sid).or_insert((regions, profile));
            }
        }
        // mirror planes
        let cand: Vec<(P3, f64)> = self.cache.ref_faces.iter().map(|b| face_plane(&b.faces[0])).collect();
        let finals: Vec<BBox> = self.cache.finals.iter().map(|b| bbox(&body_points(b))).collect();
        for f in mi {
            let Some(snap) = self.snap_of.get(&f.eid.unwrap_or(0)).cloned() else { continue };
            let bb = bbox(&body_points(&snap));
            let mut all = cand.clone();
            all.extend(snap.faces.iter().filter(|x| x.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false)).map(|x| face_plane(x)));
            let mut found = false;
            for (n, dd) in all {
                let rb = reflect_bbox(&bb, n, dd);
                let tgt = if f.creates.is_some() { rb } else { union_bbox(&bb, &rb) };
                if rb == bb {
                    continue;
                }
                if finals.iter().any(|fb| bbox_eq(&tgt, fb, 1e-3)) {
                    self.mirror_plane.insert(f.eid.unwrap_or(0), (n, dd));
                    found = true;
                    break;
                }
            }
            if !found {
                self.warn(format!("{}: mirror plane not found", f.name()));
            }
        }
    }

    /// Fusion's name for a feature, taken back from a feature SolidCraft named
    /// on its own (a sketch a command made).
    pub fn free_name(&self, name: &str) {
        let Ok(got) = self.cmd("timeline.inspect", json!({"feature": name})) else { return };
        if let Ok(cl) = self.cmd("component.list", json!({})) {
            // a feature of that name in another component is its own (the
            // component lists it among its sketches or features)
            let here = cl.get("active").filter(|v| !v.is_null()).cloned();
            let lists = |c: &Value, k: &str| c.get(k).and_then(|x| x.as_array()).map(|a| a.iter().any(|x| x.as_str() == Some(name))).unwrap_or(false);
            let there = cl
                .get("components")
                .and_then(|c| c.as_array())
                .into_iter()
                .flatten()
                .find(|c| lists(c, "sketches") || lists(c, "features"))
                .and_then(|c| c.get("id").cloned())
                .or_else(|| got.get("definition").and_then(|d| d.get("component")).filter(|v| !v.is_null()).cloned());
            if let (Some(h), Some(t)) = (here, there) {
                if h != t {
                    return;
                }
            }
        }
        let mut k = 1;
        let alt = loop {
            let alt = format!("{}_auto{}", name, if k == 1 { String::new() } else { k.to_string() });
            if self.cmd("timeline.inspect", json!({"feature": alt})).is_ok() {
                k += 1;
            } else {
                break alt;
            }
        };
        let _ = self.cmd("timeline.rename", json!({"feature": name, "name": alt}));
    }

    pub fn on_model(&self, p: P3) -> bool {
        for b in self.bodies() {
            if let Ok(r) = self.cmd("inspect.classify_points", json!({"body": b, "points": [p]})) {
                if r.pointer("/results/0/class").and_then(|c| c.as_str()) == Some("on") {
                    return true;
                }
            }
        }
        false
    }
}

/// Where an edge recipe's edge is: one point, or several (its pieces).
#[derive(Debug, Clone)]
pub enum EdgeAt {
    One(P3),
    Many(Vec<P3>),
}

pub type RefEdge = (EdgeAt, Option<P3>, Option<P3>);

/// `tool` starts on the profile face `flat`: it reaches the face's plane, and
/// seen along its normal the face takes in all of it.
fn covers(flat: &Body, tool: &Body) -> bool {
    let (n, d) = face_plane(&flat.faces[0]);
    let hs: Vec<f64> = body_points(tool).iter().map(|q| dot(*q, n)).collect();
    let (h0, h1) = (hs.iter().copied().fold(f64::INFINITY, f64::min), hs.iter().copied().fold(f64::NEG_INFINITY, f64::max));
    if d < h0 - 1e-4 || d > h1 + 1e-4 {
        return false;
    }
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(n, a));
    let v = cross(n, u);
    let span = |b: &Body| {
        let p = body_points(b);
        let us: Vec<f64> = p.iter().map(|q| dot(*q, u)).collect();
        let vs: Vec<f64> = p.iter().map(|q| dot(*q, v)).collect();
        let lo = |x: &[f64]| x.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = |x: &[f64]| x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (lo(&us), hi(&us), lo(&vs), hi(&vs))
    };
    let (fu0, fu1, fv0, fv1) = span(flat);
    let (tu0, tu1, tv0, tv1) = span(tool);
    let t = 1e-4;
    tu0 >= fu0 - t && tu1 <= fu1 + t && tv0 >= fv0 - t && tv1 <= fv1 + t
}
