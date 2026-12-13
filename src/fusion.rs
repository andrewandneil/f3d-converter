//! Fusion design-history extraction: features, sketches, bodies and the ASM
//! cache. The data layer for the replay.
//!
//! * The design segment's BulkStream gives the feature records (type,
//!   default-name ordinal, entity id, ASM state number, parameters,
//!   referenced bodies and sketches) and the named bodies each creates.
//! * `Breps.BlobParts/*.smb` is Fusion's per-feature B-rep cache: in reverse
//!   timeline order, each extrude's tool solid, its profile (world
//!   coordinates, on the sketch plane) and, the first time a sketch is used,
//!   its full region set (sketch coordinates); each mirror's input body.
//!   Trailing single faces are model faces the design references.
//! * `Breps.BlobParts/*.smbh` holds the final B-rep of every body, then the
//!   ASM history stream.

use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use anyhow::Result;
use indexmap::IndexMap;
use once_cell::sync::Lazy;
use regex::Regex;

use crate::container::{self, Container};
use crate::features::{self as fx, ExtrudeSpec, Index};
use crate::geom::{dot, face_plane, norm};
use crate::neutron;
use crate::sab::{self, Body, P3};
use crate::sketchdb::{self, dat, u64at, Records, Sketch};
use crate::xref;

pub const MARKERS: &[&str] = &[
    "Extrude", "Fillet", "Chamfer", "Mirror", "WorkPlane", "Sketch", "OffsetFaces", "Revolve", "Hole", "Shell", "Combine", "Split", "Move", "Pattern",
];
pub const PARAM_TAGS: &[&str] = &[
    "AlongDistance", "Distance", "Distance 1", "Distance 2", "Radius", "Side1Offset", "Side2Offset", "ProfileOffset", "TaperAngle", "countU",
    "mirrorStitchTolerance", "TangencyWeight", "Side1Distance", "Side2Distance", "distance", "RotateAngle",
];

static GUID: Lazy<Regex> = Lazy::new(|| Regex::new(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\$?$").unwrap());
static BODY_KEY: Lazy<Regex> = Lazy::new(|| Regex::new(r"^\d_\d+$").unwrap());

pub fn is_guid(s: &str) -> bool {
    GUID.is_match(s)
}

#[derive(Debug, Clone)]
pub struct Feature {
    /// extrude | fillet | chamfer | mirror | work_plane | sketch | offset_faces | ...
    pub kind: String,
    /// the N of Fusion's default name (Extrude3)
    pub ordinal: u32,
    /// entity id (creation order)
    pub eid: Option<u64>,
    /// ASM state number (timeline order); None if not computed
    pub state: Option<i32>,
    pub offset: i64,
    pub end: i64,
    /// role tag -> expression, in stream order
    pub params: IndexMap<String, String>,
    pub guids: Vec<String>,
    pub creates: Option<String>,
    /// sketch entity id (extrudes; the sketch itself)
    pub sketch: Option<u64>,
    /// references a model face (a mirror plane)
    pub face_ref: bool,
    /// role tag -> Fusion parameter name (d32)
    pub param_names: IndexMap<String, String>,
    /// primary record (holds the type marker)
    pub rec: Option<u64>,
    pub spec: Option<ExtrudeSpec>,
    pub suppressed: bool,
    /// position in the timeline list
    pub tpos: Option<usize>,
    /// after the timeline marker
    pub rolled_back: bool,
    /// work plane: (origin mm, x dir, y dir)
    pub frame: Option<(P3, P3, P3)>,
    /// plane at angle: (sketch id, curve id) it turns about
    pub angle_axis: Option<(u64, u64)>,
    /// a plane on a model face (tangent): its class-268 input
    pub face_input: Option<u64>,
}

fn title(s: &str) -> String {
    let mut out = String::new();
    let mut up = true;
    for c in s.chars() {
        if c.is_alphabetic() {
            if up {
                out.extend(c.to_uppercase());
            } else {
                out.extend(c.to_lowercase());
            }
            up = false;
        } else {
            out.push(c);
            up = true;
        }
    }
    out
}

impl Feature {
    fn new(kind: &str, ordinal: u32, eid: Option<u64>, state: Option<i32>, offset: i64, end: i64) -> Feature {
        Feature {
            kind: kind.into(),
            ordinal,
            eid,
            state,
            offset,
            end,
            params: IndexMap::new(),
            guids: vec![],
            creates: None,
            sketch: None,
            face_ref: false,
            param_names: IndexMap::new(),
            rec: None,
            spec: None,
            suppressed: false,
            tpos: None,
            rolled_back: false,
            frame: None,
            angle_axis: None,
            face_input: None,
        }
    }

    pub fn name(&self) -> String {
        let base = match self.kind.as_str() {
            "extrude" => "Extrude".to_string(),
            "fillet" => "Fillet".into(),
            "chamfer" => "Chamfer".into(),
            "mirror" => "Mirror".into(),
            "work_plane" => "Plane".into(),
            "sketch" => "Sketch".into(),
            "offset_faces" => "OffsetFaces".into(),
            k => title(k),
        };
        format!("{}{}", base, self.ordinal)
    }
}

/// A printable ASCII UTF-16 string `[u32 n][n chars]` at i within hi.
fn str_at(b: &[u8], i: usize, hi: usize) -> Option<String> {
    let n = sketchdb::u32at(b, i)? as usize;
    if !(1..=200).contains(&n) || i + 4 + 2 * n > hi {
        return None;
    }
    let raw = &b[i + 4..i + 4 + 2 * n];
    if raw.chunks_exact(2).all(|c| c[1] == 0 && (32..127).contains(&c[0])) {
        Some(raw.chunks_exact(2).map(|c| c[0] as char).collect())
    } else {
        None
    }
}

/// The printable length-prefixed UTF-16 strings in [lo, hi): (offset, string).
pub fn utf16_strings(b: &[u8], lo: usize, hi: usize) -> Vec<(usize, String)> {
    let hi = hi.min(b.len());
    let mut out = Vec::new();
    let mut i = lo;
    while i + 6 < hi {
        if let Some(s) = str_at(b, i, hi) {
            // a short "string" can be the tail of a count (u32 1) followed by
            // the real length prefix ("$" is 36, a GUID's length): prefer the
            // longer
            if s.len() <= 2 {
                if let Some(longer) = str_at(b, i + 4, hi) {
                    if longer.len() > s.len() {
                        i += 4;
                        continue;
                    }
                }
            }
            i += 4 + 2 * s.len();
            out.push((i - 4 - 2 * s.len(), s));
            continue;
        }
        i += 1;
    }
    out
}

/// The SketchesRoot membership list: `[u32 count][count x (0x01 u64 0x0000)]`.
pub fn sketch_ids(bulk: &[u8]) -> Vec<u64> {
    let mut lo = neutron::find(bulk, b"SketchesRoot", 0);
    while let Some(l) = lo {
        let i = l + b"SketchesRoot".len();
        for k in i..i + 40 {
            let Some(n) = sketchdb::u32at(bulk, k) else { break };
            let n = n as usize;
            if n > 0 && n < 10000 && bulk.get(k + 4) == Some(&1) {
                let mut out = Vec::new();
                let mut ok = true;
                for j in 0..n {
                    let q = k + 4 + 11 * j;
                    if bulk.get(q) != Some(&1) || bulk.get(q + 9).map(|x| *x != 0).unwrap_or(true) || bulk.get(q + 10).map(|x| *x != 0).unwrap_or(true) {
                        ok = false;
                        break;
                    }
                    out.push(u64at(bulk, q + 1).unwrap());
                }
                if ok {
                    out.sort();
                    return out;
                }
            }
        }
        lo = neutron::find(bulk, b"SketchesRoot", l + 1);
    }
    vec![]
}

pub fn plain_name(s: &str) -> bool {
    !(is_guid(&s.to_ascii_lowercase()) || s.contains("_Post20") || s.starts_with("Prism") || s.starts_with("Generic"))
}

/// (features in stream order, sketch ids, body guid -> name)
pub fn parse_features(bulk: &[u8]) -> (Vec<Feature>, Vec<u64>, IndexMap<String, String>) {
    let sids = sketch_ids(bulk);
    let mut marks: Vec<(usize, &str)> = Vec::new();
    for m in MARKERS {
        let mut pat = (m.len() as u32).to_le_bytes().to_vec();
        pat.extend(neutron::utf16(m));
        let mut s = 0;
        while let Some(k) = neutron::find(bulk, &pat, s) {
            marks.push((k, m));
            s = k + pat.len();
        }
    }
    marks.sort();
    // the first sketch marker lists the sketch collection, not a sketch
    let skroot = neutron::find(bulk, b"SketchesRoot", 0).map(|x| x as i64).unwrap_or(-1);
    marks.retain(|(o, m)| !(*m == "Sketch" && (*o as i64) < skroot + 4000));
    let kind = |m: &str| -> String {
        match m {
            "Extrude" => "extrude".into(),
            "Fillet" => "fillet".into(),
            "Chamfer" => "chamfer".into(),
            "Mirror" => "mirror".into(),
            "WorkPlane" => "work_plane".into(),
            "Sketch" => "sketch".into(),
            "OffsetFaces" => "offset_faces".into(),
            m => m.to_lowercase(),
        }
    };
    let mut feats: Vec<Feature> = Vec::new();
    for (k, (off, m)) in marks.iter().enumerate() {
        let s = off + 4 + 2 * m.len();
        let (ordinal, eid, _, st) = fx::feature_header(bulk, s);
        let end = marks.get(k + 1).map(|x| x.0).unwrap_or(bulk.len());
        feats.push(Feature::new(&kind(m), ordinal, eid, st, *off as i64, end as i64));
    }
    // strings per feature span: parameters, guids, created body names, sketch refs
    let lo = feats.iter().map(|f| f.offset).min().map(|o| (o - 20000).max(0) as usize).unwrap_or(0);
    let strs = utf16_strings(bulk, lo, bulk.len());
    let mut bodies: IndexMap<String, String> = IndexMap::new();
    for (j, (o, s)) in strs.iter().enumerate() {
        if !BODY_KEY.is_match(s) {
            continue;
        }
        // body record: guid, "1_N", ..., material, name
        let guid = (j.saturating_sub(3)..j).rev().map(|t| &strs[t].1).find(|x| is_guid(x)).cloned();
        let mut broke = false;
        for t in j + 1..(j + 8).min(strs.len()) {
            let x = &strs[t].1;
            if x.starts_with("PrismMaterial") && !x.ends_with("Prism-256") {
                broke = true;
                let Some((_, name)) = strs.get(t + 1) else { break };
                if !plain_name(name) {
                    break;
                }
                if let Some(g) = &guid {
                    bodies.insert(g.trim_end_matches('$').to_string(), name.clone());
                }
                let owner = feats.iter_mut().filter(|f| f.offset < *o as i64).max_by_key(|f| f.offset);
                if let Some(owner) = owner {
                    if owner.creates.is_none() {
                        owner.creates = Some(name.clone());
                    }
                }
                break;
            }
        }
        if !broke {
            // a sketch record: "1_<sketch id>" just before its Sketch marker
            if let Some(nxt) = feats.iter_mut().find(|f| f.offset > *o as i64) {
                if nxt.kind == "sketch" && nxt.offset - (*o as i64) < 6000 {
                    nxt.sketch = s[2..].parse().ok();
                }
            }
        }
    }
    let sset: HashSet<u64> = sids.iter().copied().collect();
    for f in feats.iter_mut() {
        let span: Vec<&(usize, String)> = strs.iter().filter(|(o, _)| f.offset <= *o as i64 && (*o as i64) < f.end).collect();
        for (j, (_, s)) in span.iter().enumerate() {
            if PARAM_TAGS.contains(&s.as_str()) && j > 0 && !f.params.contains_key(s) {
                f.params.insert(s.clone(), span[j - 1].1.clone());
            }
            if is_guid(s) {
                let g = s.trim_end_matches('$').to_string();
                if !f.guids.contains(&g) {
                    f.guids.push(g);
                }
            }
            if !s.is_empty() && s.chars().all(|c| c.is_ascii_digit()) && f.kind != "sketch" {
                if let Ok(v) = s.parse::<u64>() {
                    if sset.contains(&v) && f.sketch.unwrap_or(0) == 0 {
                        f.sketch = Some(v);
                    }
                }
            }
        }
        let (lo, hi) = (f.offset.max(0) as usize, f.end.max(0) as usize);
        f.face_ref = sketchdb::bfind_in(bulk, b"face_recipe_data", lo, hi).is_some();
    }
    // the first sketch (on an origin plane) has no record of its own here
    let known: HashSet<Option<u64>> = feats.iter().filter(|f| f.kind == "sketch").map(|f| f.sketch).collect();
    for &sid in &sids {
        if !known.contains(&Some(sid)) {
            let mut f = Feature::new("sketch", 0, Some(sid), None, -1, -1);
            f.sketch = Some(sid);
            feats.push(f);
        }
    }
    let mut sk: Vec<usize> = (0..feats.len()).filter(|&i| feats[i].kind == "sketch").collect();
    sk.sort_by_key(|&i| (feats[i].sketch.is_none(), feats[i].sketch.unwrap_or(0)));
    for (n, &i) in sk.iter().enumerate() {
        let f = &mut feats[i];
        if f.ordinal == 0 {
            f.ordinal = n as u32 + 1;
        }
        if f.offset < 0 {
            f.eid = f.sketch;
        }
    }
    // an extrude without an explicit sketch uses the latest sketch made before it
    for i in 0..feats.len() {
        if feats[i].kind == "extrude" && feats[i].sketch.is_none() {
            let me = feats[i].eid.unwrap_or(0);
            let prior: Vec<usize> = sk.iter().copied().filter(|&s| feats[s].eid.unwrap_or(0) < me).collect();
            if let Some(&best) = prior.iter().rev().max_by_key(|&&s| feats[s].eid) {
                // max() in Python returns the first of equal maxima
                let top = feats[best].eid;
                let first = prior.iter().copied().find(|&s| feats[s].eid == top).unwrap();
                feats[i].sketch = feats[first].sketch;
            }
        }
    }
    (feats, sids, bodies)
}

// --- the SMB cache ----------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ToolEntry {
    pub tool: Rc<Body>,
    pub profile: Option<Rc<Body>>,
    pub regions: Option<Rc<Body>>,
}

#[derive(Debug, Clone, Default)]
pub struct Cache {
    /// reverse timeline order
    pub tools: Vec<ToolEntry>,
    /// mirror inputs, reverse timeline order
    pub snapshots: Vec<Rc<Body>>,
    /// trailing referenced faces
    pub ref_faces: Vec<Rc<Body>>,
    /// final bodies (smbh)
    pub finals: Vec<Rc<Body>>,
    /// (kind, body): tool | flat | snap
    pub seq: Vec<(String, Rc<Body>)>,
}

fn coplanar(b: &Body) -> bool {
    if b.faces.is_empty() {
        return false;
    }
    if !b.faces.iter().all(|f| f.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false)) {
        return false;
    }
    let planes: Vec<(P3, f64)> = b.faces.iter().map(|f| face_plane(f)).collect();
    let (n0, d0) = planes[0];
    planes.iter().all(|(n, d)| (dot(*n, n0).abs() - 1.0).abs() < 1e-9 && (d - d0 * dot(*n, n0)).abs() < 1e-6)
}

fn has_attrib(b: &Body, name: &str) -> bool {
    b.attribs.iter().any(|a| matches!(a.first(), Some(sab::Tok::Str(s)) if s == name))
}

/// The ASM blobs a component's own records name (BREP.<guid>.smb: its
/// history; .smbh: its final bodies): those named just after its name.
pub fn component_blobs(bulk: &[u8], comp: &str, window: usize) -> HashMap<String, String> {
    static PAT: Lazy<regex::bytes::Regex> = Lazy::new(|| {
        regex::bytes::Regex::new(r"(?-u)B\x00R\x00E\x00P\x00\.\x00((?:[0-9a-f-]\x00){36})\.\x00s\x00m\x00b\x00(h\x00)?").unwrap()
    });
    let mut out = HashMap::new();
    let Some(at) = neutron::find(bulk, &neutron::utf16(comp), 0) else { return out };
    let hay = &bulk[at..(at + window).min(bulk.len())];
    for m in PAT.captures_iter(hay) {
        let ext = if m.get(2).is_some() { ".smbh" } else { ".smb" };
        let g: String = m.get(1).unwrap().as_bytes().chunks_exact(2).map(|c| c[0] as char).collect();
        out.entry(ext.to_string()).or_insert(format!("BREP.{g}{ext}"));
    }
    out
}

pub fn load_cache(c: &Container, order: &[u8], blobs: Option<&HashMap<String, String>>) -> Option<Cache> {
    let base = |n: &String| n.rsplit('/').next().unwrap().to_string();
    let mut smb: Vec<&String> = c.names.iter().filter(|n| n.ends_with(".smb")).collect();
    let mut smbh: Vec<&String> = c.names.iter().filter(|n| n.ends_with(".smbh")).collect();
    if let Some(bl) = blobs {
        smb.retain(|n| Some(&base(n)) == bl.get(".smb"));
        smbh.retain(|n| Some(&base(n)) == bl.get(".smbh"));
    }
    if smb.is_empty() {
        return None;
    }
    if !order.is_empty() {
        // the design's own blobs: the ones its records name first
        let key = |n: &&String| neutron::find(order, &neutron::utf16(&base(n)), 0).unwrap_or(order.len());
        smb.sort_by_key(key);
        smbh.sort_by_key(key);
    }
    let m = sab::load(c.breps.get(&base(smb[0]))?).ok()?;
    let mut cache = Cache::default();
    let mut cur: Option<usize> = None;
    for b in m.bodies() {
        let b = Rc::new(b);
        let cop = coplanar(&b);
        let snap = has_attrib(&b, "Timestamp_attrib_def");
        if !b.faces.is_empty() {
            let kind = if cop {
                "flat"
            } else if snap {
                "snap"
            } else {
                "tool"
            };
            cache.seq.push((kind.into(), b.clone()));
        }
        if cop {
            match cur {
                Some(k) if cache.tools[k].profile.is_none() => cache.tools[k].profile = Some(b),
                Some(k) if cache.tools[k].regions.is_none() => {
                    cache.tools[k].regions = Some(b);
                    cur = None;
                }
                _ => {
                    cache.ref_faces.push(b);
                    cur = None;
                }
            }
            continue;
        }
        if snap {
            cache.snapshots.push(b);
            cur = None;
        } else {
            cache.tools.push(ToolEntry { tool: b, profile: None, regions: None });
            cur = Some(cache.tools.len() - 1);
        }
    }
    if let Some(h) = smbh.first() {
        if let Some(mh) = c.breps.get(&base(h)).and_then(|d| sab::load(d).ok()) {
            cache.finals = xref::final_bodies(&mh).into_iter().map(Rc::new).collect();
        }
    }
    Some(cache)
}

#[derive(Debug, Clone)]
pub struct Design {
    pub path: String,
    pub features: Vec<Feature>,
    pub sketch_ids: Vec<u64>,
    /// guid -> name
    pub bodies: IndexMap<String, String>,
    pub cache: Option<Cache>,
    /// user parameters (name, expression)
    pub params: Vec<(String, String)>,
    /// sketch id -> sketch (entities, constraints, dimensions)
    pub sketches: IndexMap<u64, Sketch>,
    /// parameter entity id -> name (d1.., user names)
    pub param_names: IndexMap<u64, String>,
    /// the component the timeline builds in (None: root)
    pub component: Option<String>,
    /// the timeline marker: the last computed item's position
    pub marker: Option<usize>,
    /// the root's other components with a timeline of their own
    pub others: Vec<Design>,
}

/// Everything the loader needs from one file, decoded once.
pub struct Source {
    pub path: String,
    pub container: Container,
}

impl Source {
    pub fn open(path: &str) -> Result<Source> {
        Ok(Source { path: path.into(), container: container::open(path)? })
    }
    pub fn bulk(&self) -> &[u8] {
        self.container.design_bulk().unwrap_or(&[])
    }
}

/// The design whose timeline builds the root's first component (or, given
/// `component_list`, the component that list belongs to), with the root's
/// other components that have a timeline of their own (`others`).
pub fn load(path: &str) -> Result<Design> {
    let src = Source::open(path)?;
    let ix = Index::new(src.bulk());
    load_from(&src, &ix, None, None)
}

pub fn load_from(src: &Source, ix: &Index, component_list: Option<u64>, marker_at: Option<usize>) -> Result<Design> {
    let bulk = src.bulk();
    let (feats, sids, bodies) = parse_features(bulk);
    let every = feats.clone();
    let (mut feats, sids, comp) = root_design(ix, feats, sids, component_list, marker_at);
    let params: Vec<(String, String)> = neutron::extract_user_parameters(bulk).into_iter().map(|(n, e)| (n, e.expression)).collect();
    let sketches = sketchdb::load_sketches_with(&ix.r, &sids);
    let pnames: IndexMap<u64, String> = match neutron::find_parameter_table(bulk) {
        Some((table, _)) => {
            let mut m = IndexMap::new();
            for p in table {
                m.insert(p.entity_id, p.name);
            }
            m
        }
        None => IndexMap::new(),
    };
    bind_feature_params(bulk, &mut feats, &sketches, &pnames);
    work_plane_frames(&ix.r, &mut feats, &sketches);
    let blobs = match (&component_list, &comp) {
        (Some(_), Some(c)) => Some(component_blobs(bulk, c, 60000)),
        _ => None,
    };
    let marker = match marker_at {
        None => feats.iter().filter(|f| f.tpos.is_some() && f.state.is_some()).map(|f| f.tpos.unwrap()).max(),
        m => m,
    };
    let cache = load_cache(&src.container, bulk, blobs.as_ref());
    let mut d = Design {
        path: src.path.clone(),
        features: feats,
        sketch_ids: sids,
        bodies,
        cache,
        params,
        sketches,
        param_names: pnames,
        component: comp,
        marker,
        others: vec![],
    };
    if component_list.is_none() {
        for lid in other_timelines(ix, &every, &d.features) {
            if let Ok(o) = load_from(src, ix, Some(lid), marker) {
                d.others.push(o);
            }
        }
    }
    Ok(d)
}

/// The material asset id ("PrismMaterial-018") of the bodies a timeline
/// makes: the one its body records (in its features' spans) name most.
pub fn design_material(bulk: &[u8], feats: &[Feature]) -> Option<String> {
    static PM: Lazy<Regex> = Lazy::new(|| Regex::new(r"^PrismMaterial-\d+$").unwrap());
    let mut seen: IndexMap<String, usize> = IndexMap::new();
    for f in feats.iter().filter(|f| f.offset >= 0 && f.end > f.offset) {
        for (_, x) in utf16_strings(bulk, f.offset as usize, f.end as usize) {
            if PM.is_match(&x) {
                *seen.entry(x).or_insert(0) += 1;
            }
        }
    }
    // Counter.most_common: the highest count, the first seen among equals
    let mut best: Option<(&String, usize)> = None;
    for (k, v) in &seen {
        if best.map(|b| *v > b.1).unwrap_or(true) {
            best = Some((k, *v));
        }
    }
    best.map(|b| b.0.clone())
}

/// {asset id ("PrismMaterial-018", "Prism-256"): [its strings]} from the
/// design's material assets (.protein ZIPs): length-prefixed strings, the id
/// twice, its category, a description or "Default", then its name.
pub fn material_names(c: &Container) -> IndexMap<String, Vec<String>> {
    use std::io::Read;
    static ID: Lazy<Regex> = Lazy::new(|| Regex::new(r"^Prism(Material)?-\d+$").unwrap());
    let mut out = IndexMap::new();
    for n in c.names.iter().filter(|n| n.ends_with(".protein")) {
        let Some(data) = c.proteins.get(n.rsplit('/').next().unwrap()) else { continue };
        let Ok(mut zz) = zip::ZipArchive::new(std::io::Cursor::new(data.as_slice())) else { continue };
        let names: Vec<String> = (0..zz.len()).filter_map(|i| zz.by_index_raw(i).ok().map(|e| e.name().to_string())).collect();
        for (i, m) in names.iter().enumerate() {
            if !m.ends_with("DefinitionIteratorProperties.bin") {
                continue;
            }
            let mut raw = Vec::new();
            if zz.by_index(i).and_then(|mut e| Ok(e.read_to_end(&mut raw)?)).is_err() {
                continue;
            }
            let mut toks: Vec<String> = Vec::new();
            let mut q = 0;
            while q + 4 <= raw.len() {
                let k = u32::from_le_bytes(raw[q..q + 4].try_into().unwrap()) as usize;
                let body = &raw[q + 4..(q + 4 + k).min(raw.len())];
                if (2..=120).contains(&k) && body.len() == k && body.iter().all(|c| (0x20..0x7f).contains(c)) {
                    toks.push(String::from_utf8_lossy(body).into_owned());
                    q += 4 + k;
                } else {
                    q += 1;
                }
            }
            for t in 0..toks.len().saturating_sub(1) {
                let a = &toks[t];
                if toks[t + 1] == *a && ID.is_match(a) && !out.contains_key(a) {
                    out.insert(a.clone(), toks[t + 2..(t + 6).min(toks.len())].to_vec());
                }
            }
        }
    }
    out
}

/// The name in `known` (SolidCraft's materials or appearances) that one of
/// an asset's strings names: whole, or up to its first comma.
pub fn material_name(cands: &[String], known: &[String]) -> Option<String> {
    let low: HashMap<String, &String> = known.iter().map(|k| (k.to_lowercase(), k)).collect();
    for c in cands {
        for x in [c.as_str(), c.split(',').next().unwrap(), c.rsplit('/').next().unwrap()] {
            if let Some(k) = low.get(&x.trim().to_lowercase()) {
                return Some((*k).clone());
            }
        }
    }
    None
}

fn refs_of(r: &Records, eid: u64) -> Vec<u64> {
    r.refs(eid)
}

/// A work plane's placed frame: its primary record refers to a record
/// (class 306) holding a 4x4, row-major, in cm: its columns are the plane's
/// x and y directions, normal and origin.
fn work_plane_frames(r: &Records, feats: &mut [Feature], sketches: &IndexMap<u64, Sketch>) {
    for f in feats.iter_mut() {
        if f.kind != "work_plane" {
            continue;
        }
        let Some(rec) = f.rec else { continue };
        let Some(body) = r.body(rec, 0) else { continue };
        if body.len() > 20 {
            for q in 11..body.len() - 9 {
                if body[q] != 1 {
                    continue;
                }
                let x = u64at(body, q + 1).unwrap();
                if r.class(x) != Some("306") {
                    continue;
                }
                let Some(tb) = r.body(x, 0) else { continue };
                if tb.len() < 66 + 128 {
                    continue;
                }
                let m: Vec<f64> = (0..16).map(|k| dat(tb, 66 + 8 * k).unwrap()).collect();
                if m[15] != 1.0 || m[12] != 0.0 || m[13] != 0.0 || m[14] != 0.0 {
                    continue;
                }
                let (xd, yd) = ([m[0], m[4], m[8]], [m[1], m[5], m[9]]);
                if (norm(xd) - 1.0).abs() > 1e-6 || (norm(yd) - 1.0).abs() > 1e-6 {
                    continue;
                }
                f.frame = Some(([m[3] * 10.0, m[7] * 10.0, m[11] * 10.0], xd, yd));
                break;
            }
        }
        f.angle_axis = plane_axis(r, rec, sketches);
        if f.angle_axis.is_none() {
            f.face_input = plane_face_input(r, rec);
        }
    }
}

/// A plane on a model face (Fusion's Tangent Plane): the plane's frame
/// record (class 306) refers to a class-268 input holding the face's recipe.
fn plane_face_input(r: &Records, rec: u64) -> Option<u64> {
    for a in refs_of(r, rec) {
        if r.class(a) != Some("306") {
            continue;
        }
        for c in refs_of(r, a) {
            if r.class(c) == Some("268") {
                return Some(c);
            }
        }
    }
    None
}

/// A plane at an angle about a sketch line: the plane's record refers to a
/// class-425 record, which refers to a class-314 record holding the sketch's
/// id and the line's primary id (u64 each).
fn plane_axis(r: &Records, rec: u64, sketches: &IndexMap<u64, Sketch>) -> Option<(u64, u64)> {
    for a in refs_of(r, rec) {
        if r.class(a) != Some("425") {
            continue;
        }
        for c in refs_of(r, a) {
            if r.class(c) != Some("314") {
                continue;
            }
            let body = r.body(c, 0)?;
            if body.len() < 19 {
                continue;
            }
            let vals: Vec<u64> = (11..body.len() - 7).map(|q| u64at(body, q).unwrap()).collect();
            for sid in vals.iter().filter(|v| sketches.contains_key(*v)) {
                let mut by_pid: HashMap<u64, u64> = HashMap::new();
                for (i, cv) in &sketches[sid].curves {
                    if let Some(p) = cv.pid.filter(|p| *p != 0) {
                        if cv.kind == "line" {
                            by_pid.insert(p, *i);
                        }
                    }
                }
                if let Some(hit) = vals.iter().find_map(|v| by_pid.get(v)) {
                    return Some((*sid, *hit));
                }
            }
        }
    }
    None
}

/// The feature lists of the root's other components that have features of
/// their own (a component pasted as a copy keeps its own history), not an
/// inserted design's. In timeline order.
fn other_timelines(ix: &Index, every: &[Feature], mine: &[Feature]) -> Vec<u64> {
    let own: HashSet<u64> = mine.iter().filter_map(|f| f.rec).collect();
    let inserted: HashSet<String> = xref::find(ix).into_iter().map(|p| p.name).collect();
    let tl = fx::timeline_lists(ix).into_iter().next();
    let mut pos: HashMap<u64, usize> = HashMap::new();
    if let Some(t) = &tl {
        for (k, i) in t.2.iter().enumerate() {
            pos.insert(*i, k);
        }
    }
    let recs: Vec<Option<u64>> = every.iter().filter(|f| f.offset >= 0).map(|f| ix.record_at(f.offset as usize)).collect();
    let mut out = Vec::new();
    for (lid, ids) in fx::component_lists(ix) {
        let ids: HashSet<u64> = ids.into_iter().collect();
        if ids.iter().any(|i| own.contains(i)) {
            continue;
        }
        let (cid, is_root) = fx::owning_component(ix, lid);
        let Some(cid) = cid else { continue };
        if is_root || fx::component_name(ix, cid).map(|n| inserted.contains(&n)).unwrap_or(false) {
            continue;
        }
        let n: Vec<u64> = recs.iter().filter_map(|r| *r).filter(|r| ids.contains(r)).collect();
        if n.len() < 2 || !n.iter().any(|r| pos.contains_key(r)) {
            continue;
        }
        out.push((n.iter().filter_map(|r| pos.get(r)).copied().min().unwrap(), lid));
    }
    out.sort();
    out.into_iter().map(|x| x.1).collect()
}

/// Each feature parameter (dN) is referenced last from inside its feature's
/// record; its role tag (AlongDistance, Radius, ...) is the string before dN.
fn bind_feature_params(bulk: &[u8], feats: &mut [Feature], sketches: &IndexMap<u64, Sketch>, pnames: &IndexMap<u64, String>) {
    let tags = neutron::extract_dimension_expressions(bulk);
    let dims: HashSet<u64> = sketches.values().flat_map(|s| s.dimensions.iter().map(|d| d.id + 1)).collect();
    for (pid, name) in pnames {
        if dims.contains(pid) || !neutron::is_dim_name(name) {
            continue;
        }
        let mut pat = vec![1u8];
        pat.extend(pid.to_le_bytes());
        let Some(last) = neutron::rfind(bulk, &pat) else { continue };
        let last = last as i64;
        let tag = tags.get(name).map(|e| e.expression.clone());
        if let (Some(owner), Some(tag)) = (feats.iter_mut().find(|f| f.offset >= 0 && f.offset <= last && last < f.end), tag) {
            owner.param_names.entry(tag).or_insert(name.clone());
        }
    }
}

/// Keep the root design's features when the bulk also holds inserted or
/// derived designs. The root component's record lists its whole timeline;
/// it is the list that holds the first feature in the stream. Extrudes get
/// their decoded inputs; a timeline feature with no ASM state was not
/// computed: it is suppressed, or past the marker.
fn root_design(
    ix: &Index,
    mut feats: Vec<Feature>,
    mut sids: Vec<u64>,
    want: Option<u64>,
    marker_at: Option<usize>,
) -> (Vec<Feature>, Vec<u64>, Option<String>) {
    for f in feats.iter_mut() {
        if f.offset >= 0 {
            f.rec = ix.record_at(f.offset as usize);
        }
    }
    let placed: Vec<usize> = (0..feats.len()).filter(|&i| feats[i].rec.is_some()).collect();
    let mut best: Option<(usize, HashSet<u64>, u64)> = None;
    if !placed.is_empty() {
        let first = *placed.iter().min_by_key(|&&i| feats[i].offset).unwrap();
        let first_rec = feats[first].rec.unwrap();
        for (lid, ids) in fx::component_lists(ix) {
            let hit_list = match want {
                Some(w) => lid == w,
                None => ids.contains(&first_rec),
            };
            if hit_list {
                let set: HashSet<u64> = ids.into_iter().collect();
                let hit = placed.iter().filter(|&&i| set.contains(&feats[i].rec.unwrap())).count();
                if best.as_ref().map(|b| hit > b.0).unwrap_or(true) {
                    best = Some((hit, set, lid));
                }
            }
        }
        if let Some((hit, keep, _)) = &best {
            if *hit < placed.len() {
                feats.retain(|f| f.rec.map(|r| keep.contains(&r)).unwrap_or(false) || f.offset < 0);
            }
        }
    }
    // a sketch feature's record references its sketch entity
    let sset: HashSet<u64> = sids.iter().copied().collect();
    for f in feats.iter_mut() {
        if f.kind == "sketch" && f.sketch.is_none() {
            if let Some(rec) = f.rec {
                f.sketch = ix.refs(rec, 0).into_iter().find(|x| sset.contains(x));
            }
        }
    }
    let placed_sk: HashSet<Option<u64>> = feats.iter().filter(|f| f.kind == "sketch" && f.offset >= 0).map(|f| f.sketch).collect();
    feats.retain(|f| !(f.offset < 0 && placed_sk.contains(&f.sketch)));
    let partial = best.as_ref().map(|b| b.0 < placed.len()).unwrap_or(false);
    if partial {
        let mut used = placed_sk.clone();
        used.extend(feats.iter().filter(|f| f.kind != "sketch").map(|f| f.sketch));
        feats.retain(|f| f.offset >= 0 || used.contains(&f.sketch));
        sids.retain(|s| used.contains(&Some(*s)));
    }
    for f in feats.iter_mut() {
        if f.kind == "extrude" {
            if let Some(rec) = f.rec {
                f.spec = fx::decode_extrude(ix, rec);
                if let Some(s) = f.spec.as_ref().and_then(|s| s.sketch) {
                    if f.sketch.is_none() {
                        f.sketch = Some(s);
                    }
                }
            }
        }
    }
    // the timeline: a list of the same items in timeline order; the computed
    // features' states rise along it
    let mut tl: Option<(usize, HashMap<u64, usize>)> = None;
    let nrec = feats.iter().filter(|f| f.rec.is_some()).count();
    for (_, _, ids) in fx::timeline_lists(ix) {
        let mut pos: HashMap<u64, usize> = HashMap::new();
        for (k, i) in ids.iter().enumerate() {
            pos.insert(*i, k);
        }
        let mut fs: Vec<&Feature> = feats.iter().filter(|f| f.rec.map(|r| pos.contains_key(&r)).unwrap_or(false)).collect();
        fs.sort_by_key(|f| pos[&f.rec.unwrap()]);
        let st: Vec<i32> = fs.iter().filter_map(|f| f.state).collect();
        let mut sorted = st.clone();
        sorted.sort();
        if fs.len() >= 2usize.max(nrec / 2) && st == sorted && tl.as_ref().map(|t| fs.len() > t.0).unwrap_or(true) {
            tl = Some((fs.len(), pos));
        }
    }
    if let Some((_, pos)) = &tl {
        for f in feats.iter_mut() {
            f.tpos = f.rec.and_then(|r| pos.get(&r).copied());
        }
    }
    let marker = match marker_at {
        None => feats.iter().filter(|f| f.tpos.is_some() && f.state.is_some()).map(|f| f.tpos.unwrap()).max(),
        m => m,
    };
    for f in feats.iter_mut() {
        let past = matches!((marker, f.tpos), (Some(m), Some(t)) if t > m);
        if f.kind != "sketch" && f.kind != "work_plane" && f.state.is_none() && f.rec.is_some() {
            if past {
                f.rolled_back = true;
            } else {
                f.suppressed = true;
            }
        } else if past {
            f.rolled_back = true;
        }
    }
    // Fusion stores no default body name: a new body is "Body<N>", N counting
    // the bodies made so far (one per selected profile region set)
    if feats.iter().any(|f| f.spec.is_some()) {
        let mut n = 0;
        let mut later: Vec<usize> = (0..feats.len()).filter(|&i| feats[i].rolled_back && feats[i].tpos.is_some()).collect();
        later.sort_by_key(|&i| feats[i].tpos);
        let mut order: Vec<usize> = (0..feats.len()).filter(|&i| feats[i].state.is_some() && !feats[i].suppressed).collect();
        order.sort_by_key(|&i| feats[i].state);
        order.extend(later);
        for i in order {
            let f = &mut feats[i];
            if f.kind == "extrude" && f.spec.as_ref().map(|s| s.operation == "new").unwrap_or(false) {
                n += 1;
                if f.creates.as_deref().map(|c| !plain_name(c)).unwrap_or(true) {
                    f.creates = Some(format!("Body{n}"));
                }
            } else if f.creates.as_deref().map(|c| !plain_name(c)).unwrap_or(false) {
                f.creates = None;
            }
        }
    }
    // the component these features belong to (None: the root)
    let mut comp = None;
    if let Some((_, _, lid)) = &best {
        let (cid, is_root) = fx::owning_component(ix, *lid);
        if let (Some(cid), false) = (cid, is_root) {
            comp = fx::component_name(ix, cid);
        }
    }
    (feats, sids, comp)
}
