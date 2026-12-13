//! Rebuild a decoded Fusion sketch in SolidCraft: its points, lines, arcs and
//! circles (construction and projected kept), then its geometric constraints
//! and its dimensions, each dimension driven by Fusion's own expression and
//! its parameter renamed to Fusion's (d1, d2, ...).

use std::collections::HashSet;
use std::f64::consts::PI;

use indexmap::IndexMap;
use once_cell::sync::Lazy;
use regex::Regex;
use serde_json::{json, Value};

use crate::geom::Frame;
use crate::pyfmt::{self, round};
use crate::sc::{ScError, Session};
use crate::sketchdb::{arc_point, Curve, Point, Sketch, Text, P2};

/// An error as Python's `str(e)` would give it.
pub type E = String;

impl From<ScError> for String {
    fn from(e: ScError) -> String {
        e.0
    }
}

/// `str(e)[:n]`
pub fn cut(s: &str, n: usize) -> String {
    s.chars().take(n).collect()
}

/// `r["created"][kind][0]`
pub fn created(r: &Value, kind: &str) -> Result<String, E> {
    let c = r.get("created").ok_or("'created'")?;
    let l = c.get(kind).ok_or(format!("'{kind}'"))?;
    let x = l.get(0).ok_or("list index out of range")?;
    Ok(x.as_str().map(str::to_string).unwrap_or_else(|| x.to_string()))
}

fn created_list(r: &Value, kind: &str) -> Vec<String> {
    r.get("created")
        .and_then(|c| c.get(kind))
        .and_then(|l| l.as_array())
        .map(|a| a.iter().map(|x| x.as_str().map(str::to_string).unwrap_or_else(|| x.to_string())).collect())
        .unwrap_or_default()
}

fn s(v: &Value) -> Option<&str> {
    v.as_str()
}

/// `info.get(k)` is truthy
fn truthy(v: Option<&Value>) -> bool {
    match v {
        None | Some(Value::Null) => false,
        Some(Value::Bool(b)) => *b,
        Some(Value::String(s)) => !s.is_empty(),
        Some(Value::Array(a)) => !a.is_empty(),
        Some(Value::Object(o)) => !o.is_empty(),
        Some(Value::Number(n)) => n.as_f64().map(|f| f != 0.0).unwrap_or(true),
    }
}

fn xy_of(v: &Value) -> Option<Vec<f64>> {
    v.as_array().map(|a| a.iter().filter_map(|x| x.as_f64()).collect())
}

fn vdist(a: &[f64], b: &[f64]) -> f64 {
    pyfmt::dist(a, b)
}

/// A drifted point: (miss, fusion id, SolidCraft ref)
type Off = (f64, u64, String);

fn sort_desc(off: &mut [Off]) {
    off.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)).then(b.2.cmp(&a.2)));
}

/// What one projected Fusion curve should look like in SolidCraft's sketch.
#[derive(Clone)]
enum Want {
    Line([f64; 2], [f64; 2]),
    Round { kind: String, ctr: [f64; 2], r: f64, ends: Vec<[f64; 2]> },
}

pub struct SketchEmitter {
    pub sk: Sketch,
    pub name: String,
    fr: Frame,
    pnames: IndexMap<u64, String>,
    /// fusion point id -> SolidCraft point ref
    pub pt: IndexMap<u64, String>,
    /// fusion curve id -> SolidCraft curve id
    pub cv: IndexMap<u64, String>,
    /// (solidcraft param, fusion name)
    pub renames: Vec<(String, String)>,
    ux: [f64; 2],
    uy: [f64; 2],
    mirrored: bool,
    pub origin2: [f64; 2],
    pub warn: Vec<String>,
    /// SolidCraft ids that are fixed or linked projections
    pub fixed: HashSet<String>,
    pub linked: usize,
    pub faces_linked: usize,
    pub drift: Option<f64>,
}

impl SketchEmitter {
    /// `frame` maps world (mm) -> SolidCraft sketch coords via `to2`.
    pub fn new(sk: &Sketch, name: &str, frame: Frame, param_names: &IndexMap<u64, String>) -> SketchEmitter {
        let o2 = frame.to2(sk.to_world((0.0, 0.0)));
        let x2 = frame.to2(sk.to_world((1.0, 0.0)));
        let y2 = frame.to2(sk.to_world((0.0, 1.0)));
        let ux = [x2[0] - o2[0], x2[1] - o2[1]];
        let uy = [y2[0] - o2[0], y2[1] - o2[1]];
        SketchEmitter {
            sk: sk.clone(),
            name: name.into(),
            fr: frame,
            pnames: param_names.clone(),
            pt: IndexMap::new(),
            cv: IndexMap::new(),
            renames: vec![],
            mirrored: ux[0] * uy[1] - ux[1] * uy[0] < 0.0,
            ux,
            uy,
            origin2: o2,
            warn: vec![],
            fixed: HashSet::new(),
            linked: 0,
            faces_linked: 0,
            drift: None,
        }
    }

    // -- coordinates -------------------------------------------------------------

    pub fn xy(&self, local: P2) -> [f64; 2] {
        let p = self.fr.to2(self.sk.to_world(local));
        [round(p[0], 9), round(p[1], 9)]
    }

    fn point(&self, pid: Option<u64>) -> Result<&Point, E> {
        pid.and_then(|p| self.sk.points.get(&p)).ok_or_else(|| match pid {
            Some(p) => p.to_string(),
            None => "None".into(),
        })
    }

    /// An existing SolidCraft point ref, or coordinates for a new point.
    fn rf(&self, pid: Option<u64>) -> Result<Value, E> {
        if let Some(r) = pid.and_then(|p| self.pt.get(&p)) {
            return Ok(json!(r));
        }
        Ok(json!(self.xy(self.point(pid)?.xy)))
    }

    fn created_point(&mut self, pid: Option<u64>, rf: String) {
        if let Some(p) = pid {
            self.pt.entry(p).or_insert(rf);
        }
    }

    fn construction(c: &Curve) -> Value {
        if c.construction {
            json!(true)
        } else {
            Value::Null
        }
    }

    // -- geometry ----------------------------------------------------------------

    pub fn draw(&mut self, d: &mut Session) -> Result<(), E> {
        // the projected origin is SolidCraft's origin when the frames share it
        let origin: Vec<u64> = self
            .sk
            .points
            .values()
            .filter(|p| p.origin && pyfmt::hypot(&self.xy(p.xy)) < 1e-7)
            .map(|p| p.id)
            .collect();
        for p in origin {
            self.pt.insert(p, "origin".into());
        }
        let mut order: Vec<Curve> = self.sk.curves.values().cloned().collect();
        order.sort_by_key(|c| c.id);
        let projected: Vec<Curve> = order.iter().filter(|c| c.projected).cloned().collect();
        self.project_faces(d, &projected)?;
        for c in &order {
            if self.cv.contains_key(&c.id) {
                continue;
            }
            let res: Result<Option<String>, E> = (|| {
                if c.projected && self.project_curve(d, c)? {
                    return Ok(None);
                }
                let cid = match c.kind.as_str() {
                    "line" => {
                        if c.start.is_none() || c.end.is_none() {
                            self.warn.push(format!("line {}: endpoints not resolved", c.id));
                            return Ok(None);
                        }
                        let r = d.cmd(
                            "sketch.line",
                            json!({"points": [self.rf(c.start)?, self.rf(c.end)?], "construction": Self::construction(c),
                                   "infer": false, "connect": false}),
                        )?;
                        let cid = created(&r, "curves")?;
                        self.created_point(c.start, format!("{cid}.start"));
                        self.created_point(c.end, format!("{cid}.end"));
                        cid
                    }
                    "spline" => self.spline(d, c)?,
                    "ellipse" => self.ellipse(d, c)?,
                    "circle" => {
                        let r = d.cmd(
                            "sketch.circle.center",
                            json!({"center": self.rf(c.center)?, "radius": round(c.radius, 9),
                                   "construction": Self::construction(c), "connect": false}),
                        )?;
                        let cid = created(&r, "curves")?;
                        self.created_point(c.center, format!("{cid}.center"));
                        cid
                    }
                    _ => {
                        // Fusion arcs run counter-clockwise about +local z
                        let ccw = (c.nz > 0.0) != self.mirrored;
                        let (a, b) = if ccw { (c.start, c.end) } else { (c.end, c.start) };
                        let r = d.cmd(
                            "sketch.arc.center_point",
                            json!({"center": self.rf(c.center)?, "start": self.rf(a)?, "end": self.rf(b)?,
                                   "construction": Self::construction(c), "connect": false}),
                        )?;
                        let cid = created(&r, "curves")?;
                        self.created_point(c.center, format!("{cid}.center"));
                        self.created_point(a, format!("{cid}.start"));
                        self.created_point(b, format!("{cid}.end"));
                        cid
                    }
                };
                Ok(Some(cid))
            })();
            match res {
                Ok(Some(cid)) => {
                    self.cv.insert(c.id, cid);
                }
                Ok(None) => {}
                Err(e) => self.warn.push(format!("{} {}: {}", c.kind, c.id, cut(&e, 160))),
            }
        }
        // points no curve uses (sketch points, the origin elsewhere)
        let pts: Vec<Point> = self.sk.points.values().cloned().collect();
        for p in &pts {
            if self.pt.contains_key(&p.id) {
                continue;
            }
            let res: Result<(), E> = (|| {
                if p.projected && self.project_point(d, p)? {
                    return Ok(());
                }
                let r = d.cmd("sketch.point", json!({"point": self.xy(p.xy), "connect": false}))?;
                let id = created(&r, "points")?;
                self.pt.insert(p.id, id.clone());
                if p.origin {
                    d.cmd("sketch.constraint.fix", json!({"entity": id, "fixed": true}))?;
                }
                Ok(())
            })();
            if let Err(e) = res {
                self.warn.push(format!("point {}: {}", p.id, cut(&e, 160)));
            }
        }
        let texts = self.sk.texts.clone();
        for t in &texts {
            self.text(d, t)?;
        }
        // projected (reference) curves and points are fixed, as Fusion's are
        let mut proj: Vec<String> = order
            .iter()
            .filter(|c| c.projected)
            .filter_map(|c| self.cv.get(&c.id))
            .filter(|x| !self.fixed.contains(*x))
            .cloned()
            .collect();
        let used: HashSet<Option<u64>> = order.iter().filter(|c| c.projected).flat_map(|c| [c.start, c.end, c.center]).collect();
        for p in self.sk.points.values() {
            if !p.projected || used.contains(&Some(p.id)) {
                continue;
            }
            if let Some(r) = self.pt.get(&p.id) {
                if !self.fixed.contains(r) && r != "origin" && !r.contains('.') {
                    proj.push(r.clone());
                }
            }
        }
        self.fixed.extend(proj.iter().cloned());
        for c in &order {
            if c.projected {
                if let Some(cid) = self.cv.get(&c.id) {
                    for k in ["start", "end", "center"] {
                        self.fixed.insert(format!("{cid}.{k}"));
                    }
                }
            }
        }
        if !proj.is_empty() {
            if let Err(e) = d.cmd("sketch.constraint.fix", json!({"entities": proj, "fixed": true})) {
                self.warn.push(format!("fix projected: {}", cut(&e.0, 160)));
            }
        }
        Ok(())
    }

    /// How far the solved sketch's points sit from Fusion's: the largest
    /// miss; each point off by more than tol is a warning. A point the
    /// constraints leave free can solve elsewhere than where Fusion left it:
    /// such points are dragged back to Fusion's place, within the
    /// constraints, first.
    pub fn check_drift(&mut self, d: &mut Session, tol: f64, settle: bool) -> Option<f64> {
        if settle {
            let off = self.drifted(d, tol);
            for (_, pid, rf) in off.into_iter().take(20) {
                self.settle(d, pid, &rf, tol);
            }
        }
        self.report_drift(d, tol)
    }

    fn here(&self, d: &mut Session, rf: &str, to: &[f64; 2]) -> (Option<f64>, Option<Value>) {
        let Ok(info) = d.cmd("sketch.inspect", json!({"sketch": self.name})) else { return (None, None) };
        if let Some(ps) = info.get("points").and_then(|p| p.as_array()) {
            for p in ps {
                if p.get("id").and_then(s) == Some(rf) {
                    let at = p.get("at").and_then(xy_of).unwrap_or_default();
                    return (Some(vdist(&at, to)), Some(info));
                }
            }
        }
        (None, Some(info))
    }

    fn drag(&self, d: &mut Session, rf: &str, to: &[f64; 2]) -> (Option<f64>, Option<Value>) {
        let _ = d.cmd("sketch.drag", json!({"entity": rf, "to": to, "sketch": self.name}));
        self.here(d, rf, to)
    }

    /// Drag `rf` to Fusion's place. Where SolidCraft's solver holds it (a
    /// redundant pair), the redundant constraint on its curve goes (one whose
    /// removal leaves the degrees of freedom as they were), and the point is
    /// dragged again.
    fn settle(&mut self, d: &mut Session, pid: u64, rf: &str, tol: f64) {
        let to = self.xy(self.sk.points[&pid].xy);
        let (d0, info) = self.drag(d, rf, &to);
        let (Some(d0), Some(info)) = (d0, info) else { return };
        if d0 <= tol {
            return;
        }
        let curves: Vec<Value> = info.get("curves").and_then(|c| c.as_array()).cloned().unwrap_or_default();
        let cvs: Vec<String> = curves.iter().map(|c| c.get("id").and_then(s).unwrap_or("").to_string()).collect();
        let head = rf.split('.').next().unwrap();
        let mine: Vec<usize> = (0..curves.len()).filter(|&i| cvs[i] == head).collect();
        let cands: Vec<Value> = info
            .get("constraints")
            .and_then(|c| c.as_array())
            .map(|a| {
                a.iter()
                    .filter(|k| matches!(k.get("type").and_then(s), Some("perpendicular" | "parallel")))
                    .filter(|k| {
                        let hit = |f: &str| k.get(f).and_then(|v| v.as_u64()).map(|v| mine.contains(&(v as usize))).unwrap_or(false);
                        hit("a") || hit("b")
                    })
                    .cloned()
                    .collect()
            })
            .unwrap_or_default();
        let dof = info.get("dof").cloned();
        for k in cands {
            if d.cmd("edit.checkpoint", json!({"name": "settle"})).is_err() {
                continue;
            }
            if d.cmd("sketch.delete", json!({"entities": [k.get("id")], "sketch": self.name})).is_err() {
                continue;
            }
            let (d1, info1) = self.drag(d, rf, &to);
            if let (Some(d1), Some(info1)) = (d1, info1.as_ref()) {
                if d1 <= tol && truthy(Some(info1)) && info1.get("dof").cloned() == dof {
                    let first = mine.iter().min().copied().unwrap_or(0);
                    self.warn.push(format!(
                        "{} on {} left out: redundant, and SolidCraft's solver held point {} {:.3} mm from Fusion's place with it",
                        k.get("name").and_then(s).unwrap_or(""),
                        cvs.get(first).cloned().unwrap_or_default(),
                        pid,
                        d0
                    ));
                    return;
                }
            }
            if d.cmd("edit.restore_checkpoint", json!({"name": "settle"})).is_err() {
                return;
            }
        }
    }

    fn solved_at(info: &Value) -> IndexMap<String, Vec<f64>> {
        let mut at: IndexMap<String, Vec<f64>> = IndexMap::new();
        for p in info.get("points").and_then(|p| p.as_array()).into_iter().flatten() {
            if let (Some(id), Some(xy)) = (p.get("id").and_then(s), p.get("at").and_then(xy_of)) {
                at.insert(id.to_string(), xy);
            }
        }
        for c in info.get("curves").and_then(|p| p.as_array()).into_iter().flatten() {
            for k in ["start", "end", "center"] {
                let key = format!("{k}_at");
                if truthy(c.get(k)) && truthy(c.get(&key)) {
                    if let (Some(id), Some(xy)) = (c.get(k).and_then(s), c.get(&key).and_then(xy_of)) {
                        at.entry(id.to_string()).or_insert(xy);
                    }
                }
            }
        }
        at
    }

    fn misses(&self, at: &IndexMap<String, Vec<f64>>) -> Vec<Off> {
        let mut out = Vec::new();
        for (pid, rf) in &self.pt {
            if rf == "origin" || !at.contains_key(rf) || !self.sk.points.contains_key(pid) {
                continue;
            }
            out.push((vdist(&at[rf], &self.xy(self.sk.points[pid].xy)), *pid, rf.clone()));
        }
        out
    }

    fn drifted(&self, d: &mut Session, tol: f64) -> Vec<Off> {
        let Ok(info) = d.cmd("sketch.inspect", json!({"sketch": self.name})) else { return vec![] };
        let mut off: Vec<Off> = self.misses(&Self::solved_at(&info)).into_iter().filter(|o| o.0 > tol).collect();
        sort_desc(&mut off);
        off
    }

    fn report_drift(&mut self, d: &mut Session, tol: f64) -> Option<f64> {
        let info = d.cmd("sketch.inspect", json!({"sketch": self.name})).ok()?;
        let all = self.misses(&Self::solved_at(&info));
        let mut worst = 0.0f64;
        for o in &all {
            if o.0 > worst {
                worst = o.0;
            }
        }
        let mut off: Vec<Off> = all.into_iter().filter(|o| o.0 > tol).collect();
        sort_desc(&mut off);
        for (dd, pid, rf) in off.iter().take(5) {
            self.warn.push(format!("point {pid} ({rf}) solved {dd:.6} mm from Fusion's"));
        }
        if off.len() > 5 {
            self.warn.push(format!("{} more points off Fusion's", off.len() - 5));
        }
        Some(worst)
    }

    /// A SolidCraft point for Fusion point `pid`, made if needed.
    fn point_ref(&mut self, d: &mut Session, pid: Option<u64>) -> Result<String, E> {
        if let Some(r) = pid.and_then(|p| self.pt.get(&p)) {
            return Ok(r.clone());
        }
        let xy = self.xy(self.point(pid)?.xy);
        let r = d.cmd("sketch.point", json!({"point": xy, "connect": false}))?;
        let id = created(&r, "points")?;
        self.pt.insert(pid.unwrap(), id.clone());
        Ok(id)
    }

    /// Fusion's B-spline exactly: its degree, knots, control points (and
    /// weights); the ends are Fusion's end points.
    fn spline(&mut self, d: &mut Session, c: &Curve) -> Result<String, E> {
        let mut pts: Vec<Value> = c.poles.iter().map(|p| json!(self.xy(*p))).collect();
        if c.start.is_some() {
            pts[0] = json!(self.point_ref(d, c.start)?);
        }
        if c.end.is_some() {
            let n = pts.len();
            pts[n - 1] = json!(self.point_ref(d, c.end)?);
        }
        let mut kw = json!({"degree": c.degree, "knots": c.knots, "points": pts, "construction": Self::construction(c)});
        if let Some(w) = c.weights.as_ref().filter(|w| !w.is_empty()) {
            kw["weights"] = json!(w);
        }
        let r = d.cmd("sketch.spline.control_knots", kw)?;
        created(&r, "curves")
    }

    /// A full ellipse, or an elliptical arc as the exact rational quadratic
    /// B-spline through Fusion's end points.
    fn ellipse(&mut self, d: &mut Session, c: &Curve) -> Result<String, E> {
        let (u, v) = (c.xdir, c.minor_dir);
        let (a, b) = (c.radius, c.minor);
        let e = |t: f64, k: f64| -> P2 {
            (c.c.0 + k * a * t.cos() * u.0 + k * b * t.sin() * v.0, c.c.1 + k * a * t.cos() * u.1 + k * b * t.sin() * v.1)
        };
        if let Some(cp) = c.center.and_then(|i| self.sk.points.get(&i)).cloned() {
            if !self.pt.contains_key(&cp.id) && cp.projected {
                self.project_point(d, &cp)?;
            }
        }
        if c.start.is_none() {
            let r = d.cmd(
                "sketch.ellipse",
                json!({"center": self.xy(c.c), "major": self.xy(e(0.0, 1.0)), "minor_radius": round(b, 9),
                       "axes": false, "construction": Self::construction(c)}),
            )?;
            let cid = created(&r, "curves")?;
            match c.center.and_then(|i| self.pt.get(&i)).cloned() {
                Some(p) => {
                    d.cmd("sketch.constraint.coincident", json!({"a": p, "b": format!("{cid}.center")}))?;
                }
                None => self.created_point(c.center, format!("{cid}.center")),
            }
            return Ok(cid);
        }
        let n = ((c.sweep.abs() / (PI / 2.0) - 1e-9).ceil() as i64).max(1);
        let dt = c.sweep / n as f64;
        let w = (dt / 2.0).cos();
        let mut pts: Vec<Value> = Vec::new();
        let mut wts: Vec<f64> = Vec::new();
        for k in 0..n {
            let (t0, tm) = (c.a0 + k as f64 * dt, c.a0 + (k as f64 + 0.5) * dt);
            pts.push(json!(self.xy(e(t0, 1.0))));
            // the tangents' crossing: the mid point pushed out by 1/cos
            let q = e(tm, 1.0);
            let q = (c.c.0 + (q.0 - c.c.0) / w, c.c.1 + (q.1 - c.c.1) / w);
            pts.push(json!(self.xy(q)));
            wts.extend([1.0, w]);
        }
        pts.push(Value::Null);
        wts.push(1.0);
        pts[0] = json!(self.point_ref(d, c.start)?);
        let last = pts.len() - 1;
        pts[last] = json!(self.point_ref(d, c.end)?);
        let mut knots = vec![0.0; 3];
        for i in 1..n {
            knots.extend([i as f64, i as f64]);
        }
        knots.extend([n as f64; 3]);
        let r = d.cmd(
            "sketch.spline.control_knots",
            json!({"degree": 2, "knots": knots, "points": pts, "weights": wts, "construction": Self::construction(c)}),
        )?;
        created(&r, "curves")
    }

    // -- projected geometry --------------------------------------------------------

    /// sketch.project with a projection link; names the body when the pick
    /// lies on several (the first existing one is Fusion's source).
    fn project(&self, d: &mut Session, rf: Value) -> Option<Value> {
        static BODIES: Lazy<Regex> = Lazy::new(|| Regex::new(r"of \d+ bodies, (.+?): name").unwrap());
        static SPLIT: Lazy<Regex> = Lazy::new(|| Regex::new(r", | and ").unwrap());
        match d.cmd("sketch.project", json!({"refs": [rf], "projection_link": true})) {
            Ok(r) => Some(r),
            Err(e) => {
                let m = BODIES.captures(&e.0)?;
                for body in SPLIT.split(m.get(1).unwrap().as_str()) {
                    let mut r2 = rf.clone();
                    r2["body"] = json!(body.trim());
                    if let Ok(r) = d.cmd("sketch.project", json!({"refs": [r2], "projection_link": true})) {
                        return Some(r);
                    }
                }
                None
            }
        }
    }

    fn undo_projection(&self, d: &mut Session, r: &Value) {
        let mut ids = created_list(r, "curves");
        ids.extend(created_list(r, "points"));
        if !ids.is_empty() {
            let _ = d.cmd("sketch.delete", json!({"entities": ids}));
        }
    }

    fn world9(&self, p: P2) -> Vec<f64> {
        self.sk.to_world(p).iter().map(|v| round(*v, 9)).collect()
    }

    fn sketch_curves(&self, d: &mut Session) -> Result<Vec<Value>, E> {
        let info = d.cmd("sketch.inspect", json!({"sketch": self.name}))?;
        Ok(info.get("curves").and_then(|c| c.as_array()).cloned().ok_or("'curves'")?)
    }

    /// A projected Fusion curve as a linked projection of the model edge
    /// under it; false (nothing left behind) if that edge is not Fusion's.
    fn project_curve(&mut self, d: &mut Session, c: &Curve) -> Result<bool, E> {
        let mut want: IndexMap<u64, [f64; 2]> = IndexMap::new();
        let mid = if c.kind == "line" {
            let (Some(s0), Some(s1)) = (c.start, c.end) else { return Ok(false) };
            let (a, b) = (self.sk.points[&s0].xy, self.sk.points[&s1].xy);
            want.insert(s0, self.xy(a));
            want.insert(s1, self.xy(b));
            ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0)
        } else {
            let t = if c.kind == "circle" { c.a0 + PI / 3.0 } else { c.a0 + c.sweep / 2.0 };
            if let Some(s0) = c.start {
                want.insert(s0, self.xy(self.point(Some(s0))?.xy));
            }
            if let Some(e0) = c.end.filter(|e| Some(*e) != c.start) {
                want.insert(e0, self.xy(self.point(Some(e0))?.xy));
            }
            arc_point(c, t)
        };
        let Some(r) = self.project(d, json!({"edge": self.world9(mid)})) else { return Ok(false) };
        let curves = created_list(&r, "curves");
        if curves.len() != 1 {
            self.undo_projection(d, &r);
            return Ok(false);
        }
        let cid = curves[0].clone();
        let info = self.sketch_curves(d)?.into_iter().find(|x| x.get("id").and_then(s) == Some(&cid));
        let mut ends: Vec<(String, Option<Vec<f64>>)> = Vec::new();
        if let Some(info) = &info {
            for k in ["start", "end"] {
                if truthy(info.get(k)) {
                    ends.push((
                        info.get(k).and_then(s).unwrap_or("").to_string(),
                        info.get(format!("{k}_at").as_str()).filter(|v| truthy(Some(v))).and_then(xy_of),
                    ));
                }
            }
        }
        let mut got: IndexMap<u64, String> = IndexMap::new();
        for (fid, xy) in &want {
            let hit = ends.iter().find(|(_, at)| at.as_ref().map(|at| vdist(at, xy) < 1e-6).unwrap_or(false));
            match hit {
                Some((pid, _)) => {
                    got.insert(*fid, pid.clone());
                }
                None => {
                    self.undo_projection(d, &r);
                    return Ok(false);
                }
            }
        }
        if c.kind != "line" {
            if let Some(info) = &info {
                let rr = info.get("radius").and_then(|v| v.as_f64()).unwrap_or(c.radius);
                if (rr - c.radius).abs() > 1e-6 {
                    self.undo_projection(d, &r);
                    return Ok(false);
                }
            }
        }
        self.cv.insert(c.id, cid.clone());
        for (fid, pid) in &got {
            self.pt.entry(*fid).or_insert(pid.clone());
        }
        self.fixed.insert(cid.clone());
        self.fixed.extend(got.values().cloned());
        for k in ["start", "end", "center"] {
            self.fixed.insert(format!("{cid}.{k}"));
        }
        self.linked += 1;
        Ok(true)
    }

    // whole faces: one link per face loop survives upstream topology changes
    // better than one link per edge

    /// A Fusion curve in SolidCraft sketch coordinates.
    fn fusion_curve_2d(&self, c: &Curve) -> Option<Want> {
        if c.kind == "line" {
            let (s0, s1) = (c.start?, c.end?);
            return Some(Want::Line(self.xy(self.sk.points.get(&s0)?.xy), self.xy(self.sk.points.get(&s1)?.xy)));
        }
        let ctr = self.xy(c.c);
        let ends = if c.kind == "arc" {
            [c.start, c.end].iter().flatten().map(|i| self.sk.points.get(i).map(|p| self.xy(p.xy))).collect::<Option<Vec<_>>>()?
        } else {
            vec![]
        };
        Some(Want::Round { kind: c.kind.clone(), ctr, r: c.radius, ends })
    }

    fn same(info: &Value, want: &Want, tol: f64) -> Result<bool, E> {
        let t = info.get("type").and_then(s);
        let get = |k: &str| -> Result<Vec<f64>, E> { info.get(k).and_then(xy_of).ok_or_else(|| format!("'{k}'")) };
        match want {
            Want::Line(p, q) => {
                if t != Some("line") {
                    return Ok(false);
                }
                let (a, b) = (get("start_at")?, get("end_at")?);
                Ok((vdist(&a, p) < tol && vdist(&b, q) < tol) || (vdist(&a, q) < tol && vdist(&b, p) < tol))
            }
            Want::Round { kind, ctr, r, ends } => {
                if !matches!(t, Some("arc" | "circle")) || (t == Some("circle")) != (kind == "circle") {
                    return Ok(false);
                }
                let radius = info.get("radius").and_then(|v| v.as_f64()).unwrap_or(-1.0);
                if vdist(&get("center_at")?, ctr) > tol || (radius - r).abs() > tol {
                    return Ok(false);
                }
                let got: Vec<Vec<f64>> = ["start_at", "end_at"].iter().filter(|k| truthy(info.get(**k))).filter_map(|k| info.get(*k).and_then(xy_of)).collect();
                Ok(ends.iter().all(|e| got.iter().any(|g| vdist(g, e) < tol)))
            }
        }
    }

    fn project_faces(&mut self, d: &mut Session, projected: &[Curve]) -> Result<(), E> {
        if projected.len() < 2 {
            return Ok(());
        }
        let wants: IndexMap<u64, Want> = projected.iter().filter_map(|c| self.fusion_curve_2d(c).map(|w| (c.id, w))).collect();
        let mut tried: HashSet<[u64; 3]> = HashSet::new();
        for c in projected {
            if self.cv.contains_key(&c.id) || !wants.contains_key(&c.id) {
                continue;
            }
            for pick in self.face_picks(c) {
                let key = pick.map(|v| (round(v, 4) + 0.0).to_bits());
                if !tried.insert(key) {
                    continue;
                }
                if self.try_face(d, pick, &wants)? {
                    break;
                }
            }
        }
        Ok(())
    }

    /// Points just either side of a projected curve, on the sketch plane.
    fn face_picks(&self, c: &Curve) -> Vec<[f64; 3]> {
        let eps = 0.01;
        let pts: Vec<P2> = if c.kind == "line" {
            let (a, b) = (self.sk.points[&c.start.unwrap()].xy, self.sk.points[&c.end.unwrap()].xy);
            let m = ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0);
            let l = crate::sketchdb::dist(a, b);
            let l = if l == 0.0 { 1.0 } else { l };
            let (nx, ny) = (-(b.1 - a.1) / l, (b.0 - a.0) / l);
            vec![(m.0 + eps * nx, m.1 + eps * ny), (m.0 - eps * nx, m.1 - eps * ny)]
        } else {
            let t = c.a0 + if c.kind == "arc" { c.sweep / 2.0 } else { PI / 3.0 };
            let p = arc_point(c, t);
            let (ux, uy) = ((p.0 - c.c.0) / c.radius, (p.1 - c.c.1) / c.radius);
            vec![(p.0 - eps * ux, p.1 - eps * uy), (p.0 + eps * ux, p.1 + eps * uy)]
        };
        pts.into_iter().map(|q| self.sk.to_world(q)).collect()
    }

    fn try_face(&mut self, d: &mut Session, pick: [f64; 3], wants: &IndexMap<u64, Want>) -> Result<bool, E> {
        let pick9: Vec<f64> = pick.iter().map(|v| round(*v, 9)).collect();
        let Some(r) = self.project(d, json!({"face": pick9})) else { return Ok(false) };
        let cids = created_list(&r, "curves");
        let infos: IndexMap<String, Value> = self
            .sketch_curves(d)?
            .into_iter()
            .filter_map(|x| {
                let id = x.get("id").and_then(s)?.to_string();
                cids.contains(&id).then_some((id, x))
            })
            .collect();
        let mut matched: IndexMap<String, u64> = IndexMap::new();
        for cid in &cids {
            let info = infos.get(cid).ok_or_else(|| format!("'{cid}'"))?;
            let mut fid = None;
            for (f, w) in wants {
                if self.cv.contains_key(f) || matched.values().any(|x| x == f) {
                    continue;
                }
                if Self::same(info, w, 1e-6)? {
                    fid = Some(*f);
                    break;
                }
            }
            match fid {
                Some(f) => {
                    matched.insert(cid.clone(), f);
                }
                None => {
                    self.undo_projection(d, &r);
                    return Ok(false);
                }
            }
        }
        if matched.is_empty() {
            self.undo_projection(d, &r);
            return Ok(false);
        }
        for (cid, fid) in &matched {
            let c = self.sk.curves[fid].clone();
            let info = &infos[cid];
            self.cv.insert(*fid, cid.clone());
            self.fixed.insert(cid.clone());
            let ends: Vec<(String, Option<Vec<f64>>)> = ["start", "end", "center"]
                .iter()
                .filter(|k| truthy(info.get(**k)))
                .map(|k| {
                    (
                        info.get(*k).and_then(s).unwrap_or("").to_string(),
                        info.get(format!("{k}_at").as_str()).filter(|v| truthy(Some(v))).and_then(xy_of),
                    )
                })
                .collect();
            for pid in [c.start, c.end, c.center].into_iter().flatten() {
                if self.pt.contains_key(&pid) {
                    continue;
                }
                let xy = self.sk.points.get(&pid).map(|p| self.xy(p.xy));
                let hit = ends
                    .iter()
                    .find(|(_, at)| matches!((&xy, at), (Some(xy), Some(at)) if vdist(at, xy) < 1e-6))
                    .map(|(e, _)| e.clone());
                if let Some(h) = hit.filter(|h| !h.is_empty()) {
                    self.pt.insert(pid, h.clone());
                    self.fixed.insert(h);
                }
            }
            for k in ["start", "end", "center"] {
                self.fixed.insert(format!("{cid}.{k}"));
            }
        }
        self.linked += matched.len();
        self.faces_linked += 1;
        Ok(true)
    }

    fn project_point(&mut self, d: &mut Session, p: &Point) -> Result<bool, E> {
        let Some(r) = self.project(d, json!({"vertex": self.world9(p.xy)})) else { return Ok(false) };
        let pts = created_list(&r, "points");
        if pts.len() != 1 || !created_list(&r, "curves").is_empty() {
            self.undo_projection(d, &r);
            return Ok(false);
        }
        let at = self.point_at(d, &pts[0]);
        if at.map(|at| vdist(&at, &self.xy(p.xy)) > 1e-6).unwrap_or(true) {
            // the nearest model vertex is not Fusion's point (a projected
            // circle or ellipse centre has none)
            self.undo_projection(d, &r);
            return Ok(false);
        }
        self.pt.insert(p.id, pts[0].clone());
        self.fixed.insert(pts[0].clone());
        self.linked += 1;
        Ok(true)
    }

    fn point_at(&self, d: &mut Session, rf: &str) -> Option<Vec<f64>> {
        let info = d.cmd("sketch.inspect", json!({"sketch": self.name})).ok()?;
        info.get("points")?.as_array()?.iter().find(|q| q.get("id").and_then(s) == Some(rf)).and_then(|q| q.get("at").and_then(xy_of))
    }

    // -- constraints -------------------------------------------------------------

    fn op(&self, i: Option<u64>) -> Option<String> {
        let i = i?;
        self.cv.get(&i).or_else(|| self.pt.get(&i)).cloned()
    }

    /// Fusion's horizontal / vertical in SolidCraft's sketch axes.
    fn hv(&self, kind: &str) -> Option<&'static str> {
        let u = if kind == "horizontal" { self.ux } else { self.uy };
        if u[1].abs() < 1e-9 {
            Some("horizontal")
        } else if u[0].abs() < 1e-9 {
            Some("vertical")
        } else {
            None
        }
    }

    fn kind_letter(&self, i: u64) -> String {
        if self.sk.points.contains_key(&i) {
            "P".into()
        } else {
            self.sk.curves.get(&i).map(|c| c.kind[..1].to_uppercase()).unwrap_or_else(|| "?".into())
        }
    }

    pub fn constraints(&mut self, d: &mut Session) -> usize {
        let mut made = 0;
        let ks = self.sk.constraints.clone();
        for k in &ks {
            let ops: Vec<Option<String>> = k.refs.iter().map(|i| self.op(Some(*i))).collect();
            if ops.iter().any(|o| o.is_none()) {
                self.warn.push(format!("constraint {} ({}): operand not drawn", k.id, k.kind));
                continue;
            }
            let ops: Vec<String> = ops.into_iter().flatten().collect();
            let kinds: Vec<String> = k.refs.iter().map(|i| self.kind_letter(*i)).collect();
            if ops.iter().all(|o| self.fixed.contains(o) || o == "origin") {
                // already held by the model / fixed
                continue;
            }
            let res: Result<bool, E> = (|| {
                let c = |id: &str| format!("sketch.constraint.{id}");
                match k.kind.as_str() {
                    "coincident" => {
                        if kinds.iter().filter(|x| *x == "P").count() == 2 && ops[0] == ops[1] {
                            // already one point
                            return Ok(false);
                        }
                        if let Some(pi) = kinds.iter().position(|x| x == "P") {
                            d.cmd(&c("coincident"), json!({"a": ops[pi], "b": ops[1 - pi]}))?;
                        } else {
                            d.cmd(&c("coincident"), json!({"a": ops[0], "b": ops[1]}))?;
                        }
                    }
                    "horizontal" | "vertical" => {
                        let Some(hv) = self.hv(&k.kind) else {
                            self.warn.push(format!("constraint {}: {} axis not aligned", k.id, k.kind));
                            return Ok(false);
                        };
                        if ops.len() == 1 {
                            d.cmd(&c(hv), json!({"line": ops[0]}))?;
                        } else {
                            d.cmd(&c(hv), json!({"points": ops}))?;
                        }
                    }
                    "midpoint" => {
                        let pi = kinds.iter().position(|x| x == "P").ok_or("'P' is not in list")?;
                        d.cmd(&c("midpoint"), json!({"point": ops[pi], "line": ops[1 - pi]}))?;
                    }
                    "concentric" if kinds.iter().any(|x| x == "E") => {
                        // SolidCraft's concentric takes circles and arcs: an
                        // ellipse shares its centre point instead
                        let cs: Vec<Option<u64>> = k.refs.iter().map(|i| self.sk.curves.get(i).and_then(|c| c.center)).collect();
                        let (a, b) = (self.op(cs[0]), self.op(cs[1]));
                        let (Some(a), Some(b)) = (a, b) else {
                            self.warn.push(format!("constraint {}: centre not drawn", k.id));
                            return Ok(false);
                        };
                        if a != b {
                            d.cmd(&c("coincident"), json!({"a": a, "b": b}))?;
                        }
                    }
                    "concentric" => {
                        d.cmd(&c("concentric"), json!({"a": ops[0], "b": ops[1]}))?;
                    }
                    "polygon" => {
                        if !self.polygon(d, k)? {
                            return Ok(false);
                        }
                    }
                    "parallel" | "perpendicular" | "collinear" | "tangent" | "equal" => {
                        d.cmd(&c(&k.kind), json!({"a": ops[0], "b": ops[1]}))?;
                    }
                    "symmetry" => {
                        d.cmd(&c("symmetry"), json!({"a": ops[0], "b": ops[1], "line": ops[2]}))?;
                    }
                    _ => {
                        self.warn.push(format!("constraint {}: type {} not mapped", k.id, k.kind));
                        return Ok(false);
                    }
                }
                Ok(true)
            })();
            match res {
                Ok(true) => made += 1,
                Ok(false) => {}
                Err(e) => {
                    let ks: Vec<String> = kinds.iter().map(|x| format!("'{x}'")).collect();
                    self.warn.push(format!("constraint {} ({} [{}]): {}", k.id, k.kind, ks.join(", "), cut(&e, 140)));
                }
            }
        }
        made
    }

    /// Fusion's polygon: corners (in order) then the centre. The sides are
    /// the lines joining consecutive corners; SolidCraft's polygon constraint
    /// makes them equal on one circle, and the centre is held as the midpoint
    /// of a construction diagonal (even sides).
    fn polygon(&mut self, d: &mut Session, k: &crate::sketchdb::Constraint) -> Result<bool, E> {
        let (corners, centre) = (&k.refs[..k.refs.len() - 1], k.refs[k.refs.len() - 1]);
        let n = corners.len();
        let mut sides = Vec::new();
        for j in 0..n {
            let (a, b) = (corners[j], corners[(j + 1) % n]);
            let want: HashSet<Option<u64>> = [Some(a), Some(b)].into();
            let c = self.sk.curves.values().find(|c| c.kind == "line" && [c.start, c.end].into_iter().collect::<HashSet<_>>() == want && self.cv.contains_key(&c.id));
            let Some(c) = c else {
                self.warn.push(format!("constraint {}: polygon side {} not drawn", k.id, j));
                return Ok(false);
            };
            sides.push(self.cv[&c.id].clone());
        }
        d.cmd("sketch.constraint.polygon", json!({"lines": sides}))?;
        if n % 2 == 0 && self.pt.contains_key(&centre) {
            let a = self.pt.get(&corners[0]).ok_or_else(|| corners[0].to_string())?.clone();
            let b = self.pt.get(&corners[n / 2]).ok_or_else(|| corners[n / 2].to_string())?.clone();
            let r = d.cmd("sketch.line", json!({"points": [a, b], "construction": true, "infer": false, "connect": false}))?;
            let line = created(&r, "curves")?;
            d.cmd("sketch.constraint.midpoint", json!({"point": self.pt[&centre], "line": line}))?;
        } else if self.pt.contains_key(&centre) {
            self.warn.push(format!("constraint {}: odd polygon's centre left free", k.id));
        }
        Ok(true)
    }

    // -- texts -------------------------------------------------------------------

    /// Arial / Liberation Sans cap height per em
    const CAP_HEIGHT: f64 = 0.716;
    /// Liberation Sans's own capital height per em (1409 / 2048)
    const LIBERATION_CAP: f64 = 0.688;

    /// fonts with Arial's / Times' / Courier's metrics, for when the original
    /// is not installed
    fn substitute(font: &str) -> Option<&'static str> {
        match font.to_lowercase().as_str() {
            "arial" | "helvetica" => Some("Liberation Sans"),
            "times new roman" => Some("Liberation Serif"),
            "courier new" => Some("Liberation Mono"),
            _ => None,
        }
    }

    /// A sketch text where Fusion put it: centred in its box, along its
    /// baseline. Fusion's height is the font size; SolidCraft's is the
    /// capital height. A mirrored text is drawn, then mirrored about its up
    /// axis: SolidCraft keeps the mirrored copy as outlines, fixed in place.
    fn text(&mut self, d: &mut Session, t: &Text) -> Result<(), E> {
        if let Some(bx) = t.box_wh {
            if self.boxed_text(d, t, bx)? {
                return Ok(());
            }
        }
        let loc = match t.centre.and_then(|c| self.sk.points.get(&c)) {
            Some(p) => p.xy,
            None => (
                t.origin.0 + t.height / 2.0 * (t.xdir.0 + t.ydir.0),
                t.origin.1 + t.height / 2.0 * (t.xdir.1 + t.ydir.1),
            ),
        };
        let c = self.xy(loc);
        let up = self.xy((loc.0 + t.ydir.0, loc.1 + t.ydir.1));
        let (ux, uy) = (up[0] - c[0], up[1] - c[1]);
        let bx = self.xy((loc.0 + t.xdir.0, loc.1 + t.xdir.1));
        let mirrored = (bx[0] - c[0]) * uy - (bx[1] - c[1]) * ux < 0.0;
        // baseline = up turned -90 degrees
        let ang = (-ux).atan2(uy).to_degrees();
        let mut made: Option<Value> = None;
        for font in [Some(t.font.as_str()), Self::substitute(&t.font), Some("")] {
            let Some(font) = font else { continue };
            let kw = json!({"text": t.text, "at": c, "height": round(t.height * Self::CAP_HEIGHT, 9),
                            "angle": round(ang, 9), "align": "center", "vertical_align": "middle", "font": font});
            match d.cmd("sketch.text", kw) {
                Ok(r) => made = Some(r),
                Err(e) => {
                    if e.0.contains("font") {
                        continue;
                    }
                    self.warn.push(format!("text {} '{}': {}", t.id, t.text, cut(&e.0, 140)));
                    return Ok(());
                }
            }
            if font != t.font {
                let used = if font.is_empty() { "the built-in font" } else { font };
                self.warn.push(format!("text {} '{}': font {} not installed; used {}", t.id, t.text, t.font, used));
            }
            break;
        }
        let Some(made) = made.filter(|m| truthy(Some(m))) else { return Ok(()) };
        if !mirrored {
            return Ok(());
        }
        let curves = made.pointer("/created/curves").cloned().ok_or("'created'")?;
        let ax = created(
            &d.cmd("sketch.line", json!({"points": [c, [c[0] + ux, c[1] + uy]], "construction": true, "infer": false, "connect": false}))?,
            "curves",
        )?;
        let m = d.cmd("sketch.mirror", json!({"entities": curves, "line": ax}))?;
        d.cmd("sketch.delete", json!({"entities": [made.get("link").cloned().ok_or("'link'")?, ax]}))?;
        d.cmd("sketch.constraint.fix", json!({"entities": m.pointer("/created/curves").cloned().ok_or("'created'")?, "fixed": true}))?;
        self.warn.push(format!("text {} '{}': mirrored as in Fusion; kept as outlines (SolidCraft cannot mirror live text)", t.id, t.text));
        Ok(())
    }

    /// Fusion's line distance per em: Arial's ascent and descent
    /// ((1854 + 434) / 2048); SolidCraft's, Liberation Sans's with its line
    /// gap ((1854 + 434 + 67) / 2048)
    const LINE_PITCH: f64 = 2288.0 / 2048.0;
    const SC_LINE_PITCH: f64 = 2355.0 / 2048.0;

    /// A text in a box (later Fusion releases): its height is the capital
    /// height, it starts at the box's left edge with the first line's
    /// capitals reaching the box's top, and its words wrap at the box's
    /// width (a word wider than the box keeps a line of its own).
    /// False: mirrored, drawn the other way.
    fn boxed_text(&mut self, d: &mut Session, t: &Text, (w, h): (f64, f64)) -> Result<bool, E> {
        let o = t.origin;
        let up = (t.ydir.0, t.ydir.1);
        let base = (o.0 + (h - t.height) * up.0, o.1 + (h - t.height) * up.1);
        let c = self.xy(base);
        let u = self.xy((base.0 + up.0, base.1 + up.1));
        let (ux, uy) = (u[0] - c[0], u[1] - c[1]);
        let bx = self.xy((base.0 + t.xdir.0, base.1 + t.xdir.1));
        let along = (bx[0] - c[0], bx[1] - c[1]);
        if along.0 * uy - along.1 * ux < 0.0 {
            return Ok(false);
        }
        let ang = (-ux).atan2(uy).to_degrees();
        let spacing = round(Self::LINE_PITCH / Self::SC_LINE_PITCH, 9);
        let mut made: Option<Value> = None;
        let mut used = "";
        for font in [Some(t.font.as_str()), Self::substitute(&t.font), Some("")] {
            let Some(font) = font else { continue };
            // a substitute keeps Arial's advances per em, not its capital
            // height: drawn at Arial's em, so lines are as long as Fusion's
            let height = if font != t.font && Self::substitute(&t.font) == Some("Liberation Sans") { t.height * Self::LIBERATION_CAP / Self::CAP_HEIGHT } else { t.height };
            let kw = json!({"text": t.text, "at": c, "height": round(height, 9), "angle": round(ang, 9),
                            "align": "left", "vertical_align": "baseline", "line_spacing": spacing, "font": font});
            match d.cmd("sketch.text", kw) {
                Ok(r) => {
                    made = Some(r);
                    used = font;
                    break;
                }
                Err(e) => {
                    if e.0.contains("font") {
                        continue;
                    }
                    self.warn.push(format!("text {} '{}': {}", t.id, t.text, cut(&e.0, 140)));
                    return Ok(true);
                }
            }
        }
        let Some(made) = made.filter(|m| truthy(Some(m))) else { return Ok(true) };
        if used != t.font {
            let shown = if used.is_empty() { "the built-in font" } else { used };
            self.warn.push(format!("text {} '{}': font {} not installed; used {}", t.id, t.text, t.font, shown));
        }
        let Some(link) = made.get("link").cloned() else { return Ok(true) };
        // the words wrapped to the box, measured as drawn
        let text = t.text.replace("\r\n", "\n").replace('\r', "\n");
        let l = (along.0 * along.0 + along.1 * along.1).sqrt();
        let dirv = (along.0 / l, along.1 / l);
        let width = |d: &mut Session, s: &str| -> Result<(f64, f64), E> {
            d.cmd("sketch.edit_text", json!({"link": link, "text": s}))?;
            let ins = d.cmd("sketch.inspect", json!({}))?;
            let ps: Vec<f64> = ins
                .get("curves")
                .and_then(|c| c.as_array())
                .into_iter()
                .flatten()
                .filter(|cv| cv.get("link") == Some(&link))
                .flat_map(|cv| ["start_at", "end_at"].into_iter().filter_map(|k| cv.get(k).and_then(|p| p.as_array()).map(|p| p.iter().filter_map(|v| v.as_f64()).collect::<Vec<f64>>())).collect::<Vec<_>>())
                .filter(|p| p.len() == 2)
                .map(|p| (p[0] - c[0]) * dirv.0 + (p[1] - c[1]) * dirv.1)
                .collect();
            Ok((ps.iter().copied().fold(f64::INFINITY, f64::min), ps.iter().copied().fold(f64::NEG_INFINITY, f64::max)))
        };
        // Fusion's first glyph starts at the box's edge, with no side bearing
        let ink = |d: &mut Session, s: &str| -> Result<f64, E> { width(d, s).map(|(a, b)| if a.is_finite() { b - a } else { 0.0 }) };
        let shift = |d: &mut Session, s: &str| -> Result<(), E> {
            let (lsb, _) = width(d, s)?;
            if lsb.is_finite() && lsb.abs() > 1e-9 {
                d.cmd("sketch.edit_text", json!({"link": link, "at": [c[0] - lsb * dirv.0, c[1] - lsb * dirv.1]}))?;
            }
            Ok(())
        };
        if ink(d, &text)? <= w + 1e-3 {
            shift(d, &text)?;
            return Ok(true);
        }
        // each of Fusion's lines wrapped at the box's width
        let mut lines: Vec<String> = Vec::new();
        for para in text.split('\n') {
            let words: Vec<&str> = para.split(' ').filter(|w| !w.is_empty()).collect();
            let Some(first) = words.first() else {
                lines.push(String::new());
                continue;
            };
            let mut cur = first.to_string();
            for wd in &words[1..] {
                let trial = format!("{cur} {wd}");
                if ink(d, &trial)? <= w + 1e-3 {
                    cur = trial;
                } else {
                    lines.push(std::mem::replace(&mut cur, wd.to_string()));
                }
            }
            lines.push(cur);
        }
        if lines.join("\n") == text {
            shift(d, &text)?;
            return Ok(true);
        }
        shift(d, &lines.join("\n"))?;
        if lines.len() > 1 {
            self.warn.push(format!("text {} '{}': wrapped to its box as Fusion draws it ({} lines)", t.id, t.text, lines.len()));
        }
        Ok(true)
    }

    // -- dimensions ----------------------------------------------------------------

    pub fn dimensions(&mut self, d: &mut Session) -> usize {
        let mut made = 0;
        let dims = self.sk.dimensions.clone();
        for dm in &dims {
            let ops: Vec<Option<String>> = dm.refs.iter().map(|i| self.op(Some(*i))).collect();
            if ops.is_empty() || ops.iter().any(|o| o.is_none()) {
                self.warn.push(format!("dimension {}: operand not drawn", dm.id));
                continue;
            }
            let ops: Vec<String> = ops.into_iter().flatten().collect();
            let mut kw = serde_json::Map::new();
            kw.insert("entities".into(), json!(ops));
            kw.insert("value".into(), if dm.text.is_empty() { Value::Null } else { json!(dm.text) });
            if let Some(ta) = dm.text_at {
                if [ta.0, ta.1].iter().all(|v| v.is_finite() && v.abs() < 1e5) {
                    kw.insert("text_at".into(), json!(self.xy(ta)));
                }
            }
            let ty = match dm.kind.as_str() {
                "diameter" => "diameter",
                "radius" => "radius",
                "angular" => "angle",
                _ => self.linear_type(dm),
            };
            kw.insert("type".into(), json!(ty));
            if dm.driven {
                // a reference dimension, as in Fusion: it measures; it sets nothing
                kw.insert("driven".into(), json!(true));
                kw.shift_remove("value");
            }
            let r = match d.cmd("sketch.dimension", Value::Object(kw.clone())) {
                Ok(r) => r,
                Err(e) => {
                    let mut kw2 = kw.clone();
                    kw2.insert("if_redundant".into(), json!("driven"));
                    match d.cmd("sketch.dimension", Value::Object(kw2)) {
                        Ok(r) => {
                            self.warn.push(format!(
                                "dimension {}: driving in Fusion but already fixed by the other constraints (Fusion accepts a consistent redundant dimension, SolidCraft does not); placed as driven ({})",
                                dm.id,
                                cut(&e.0, 60)
                            ));
                            r
                        }
                        Err(e2) => {
                            self.warn.push(format!("dimension {} {}: {}", dm.id, Value::Object(kw), cut(&e2.0, 160)));
                            continue;
                        }
                    }
                }
            };
            made += 1;
            let fname = [dm.param_rec, dm.param, Some(dm.id + 1), Some(dm.id)]
                .into_iter()
                .flatten()
                .find_map(|k| self.pnames.get(&k).filter(|n| !n.is_empty()).cloned());
            if let (Some(p), Some(f)) = (r.get("param").filter(|p| truthy(Some(p))), fname) {
                self.renames.push((p.as_str().map(str::to_string).unwrap_or_else(|| p.to_string()), f));
            }
        }
        made
    }

    /// Aligned unless the value only matches the run along one axis.
    fn linear_type(&self, dm: &crate::sketchdb::Dimension) -> &'static str {
        let pts: Vec<P2> = dm.refs.iter().filter_map(|i| self.sk.points.get(i)).map(|p| p.xy).collect();
        if pts.len() != 2 {
            return "distance";
        }
        let dx = (pts[0].0 - pts[1].0).abs();
        let dy = (pts[0].1 - pts[1].1).abs();
        let dist = pyfmt::hypot(&[dx, dy]);
        if dx > 1e-7 && dy > 1e-7 {
            let Some(v) = dm.text.split_whitespace().next().and_then(pyfmt::py_float) else { return "distance" };
            let axis = if (v - dx).abs() < 1e-6 && (v - dist).abs() > 1e-6 {
                Some("horizontal")
            } else if (v - dy).abs() < 1e-6 && (v - dist).abs() > 1e-6 {
                Some("vertical")
            } else {
                None
            };
            if let Some(axis) = axis {
                return self.hv(axis).unwrap_or("distance");
            }
        }
        "distance"
    }

    pub fn run(&mut self, d: &mut Session) -> Result<Value, E> {
        self.draw(d)?;
        let nc = self.constraints(d);
        let nd = self.dimensions(d);
        let s = d.cmd("sketch.solve", json!({})).unwrap_or_else(|e| json!({"status": format!("error {}", e.0)}));
        self.drift = self.check_drift(d, 1e-6, true);
        Ok(json!({"name": self.name, "curves": self.cv.len(), "points": self.pt.len(), "drift": self.drift,
                  "projected_linked": self.linked, "faces_linked": self.faces_linked,
                  "constraints": nc, "dimensions": nd, "dof": s.get("dof"), "status": s.get("status"),
                  "warnings": self.warn}))
    }
}
