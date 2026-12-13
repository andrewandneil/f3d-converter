//! Write decoded ASM (SAB) bodies as an AP214 STEP file of solid B-reps.
//!
//! Fusion embeds the final bodies of an inserted (XRef) design as ASM
//! blobs. SolidCraft reads B-reps from STEP, so those bodies are written out
//! as STEP: the same faces, edges and vertices, on exact surfaces and curves.
//!
//! Covered: planes, cylinders, cones, spheres, tori, spline surfaces (the
//! B-spline ACIS keeps for each: exact, or the fit of a procedural one, as
//! Fusion's own STEP export has it); lines, circles, ellipses and B-spline
//! curves. A body with any other surface is left out and named in `skipped`.
//!
//! Orientation: STEP's elementary surfaces have fixed normals (away from the
//! axis or centre); ACIS marks an inward one with a negative cone cosine or
//! a negative radius. The face's sense is flipped to match.

use std::collections::HashMap;
use std::rc::Rc;

use crate::pyfmt;
use crate::sab::{Body, Curve, Edge, Face, Model, Surface, Tok, P3};

struct W {
    lines: Vec<String>,
    n: usize,
}

impl W {
    fn add(&mut self, text: String) -> String {
        self.n += 1;
        self.lines.push(format!("#{}={};", self.n, text));
        format!("#{}", self.n)
    }

    fn f(x: f64) -> String {
        if x == 0.0 {
            return "0.".into();
        }
        let s = pyfmt::repr(x);
        if let Some((m, e)) = s.to_lowercase().split_once('e') {
            let mut m = m.to_string();
            if !m.contains('.') {
                m.push('.');
            }
            return format!("{}E{}", m, e.parse::<i32>().unwrap());
        }
        if s.contains('.') {
            s
        } else {
            s + "."
        }
    }

    fn point(&mut self, p: P3) -> String {
        let t = format!("CARTESIAN_POINT('',({}))", p.iter().map(|v| W::f(*v)).collect::<Vec<_>>().join(","));
        self.add(t)
    }

    fn dir(&mut self, v: P3) -> String {
        let mut n = pyfmt::sum([v[0] * v[0], v[1] * v[1], v[2] * v[2]]).sqrt();
        if n == 0.0 {
            n = 1.0;
        }
        let t = format!("DIRECTION('',({}))", v.iter().map(|c| W::f(c / n)).collect::<Vec<_>>().join(","));
        self.add(t)
    }

    fn axis2(&mut self, o: P3, z: P3, x: P3) -> String {
        let x = perp(x, z);
        let p = self.point(o);
        let dz = self.dir(z);
        let dx = self.dir(x);
        self.add(format!("AXIS2_PLACEMENT_3D('',{p},{dz},{dx})"))
    }
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f64 {
    pyfmt::sum([a[0] * b[0], a[1] * b[1], a[2] * b[2]])
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}
/// `sum((x - y) ** 2 ...) ** 0.5`, as the Python writes it
fn dist(a: P3, b: P3) -> f64 {
    pyfmt::sum((0..3).map(|i| (a[i] - b[i]).powi(2))).powf(0.5)
}

/// x made perpendicular to z (any perpendicular if x is parallel).
fn perp(x: P3, z: P3) -> P3 {
    let mut zn = norm(z);
    if zn == 0.0 {
        zn = 1.0;
    }
    let z = [z[0] / zn, z[1] / zn, z[2] / zn];
    let d = dot(x, z);
    let mut x = sub(x, [z[0] * d, z[1] * d, z[2] * d]);
    if norm(x) < 1e-12 {
        x = cross(z, if z[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] });
    }
    x
}

type Xf = Box<dyn Fn(P3) -> P3>;

/// One body's STEP entities.
struct BodyW<'a> {
    w: &'a mut W,
    xf: Option<Xf>,
    verts: HashMap<[i64; 3], String>,
    edges: HashMap<usize, String>,
    curves: HashMap<*const Curve, String>,
    /// pieces cut from splines, kept alive (the curve cache is keyed by address)
    pieces: Vec<Rc<Curve>>,
}

fn knots_mult(knots: &[f64]) -> (Vec<usize>, Vec<f64>) {
    let mut ks: Vec<f64> = Vec::new();
    let mut mult: Vec<usize> = Vec::new();
    for &k in knots {
        if !ks.is_empty() && (k - ks.last().unwrap()).abs() < 1e-12 {
            *mult.last_mut().unwrap() += 1;
        } else {
            ks.push(k);
            mult.push(1);
        }
    }
    (mult, ks)
}

fn join(v: impl IntoIterator<Item = String>) -> String {
    v.into_iter().collect::<Vec<_>>().join(",")
}

impl<'a> BodyW<'a> {
    fn p(&self, p: P3) -> P3 {
        match &self.xf {
            Some(f) => f(p),
            None => p,
        }
    }
    fn v(&self, v: P3) -> P3 {
        match &self.xf {
            Some(f) => sub(f(v), f([0.0; 3])),
            None => v,
        }
    }

    fn vertex(&mut self, p: P3) -> String {
        let key = p.map(|c| (c * 1e9).round() as i64);
        if let Some(v) = self.verts.get(&key) {
            return v.clone();
        }
        let pt = self.w.point(self.p(p));
        let v = self.w.add(format!("VERTEX_POINT('',{pt})"));
        self.verts.insert(key, v.clone());
        v
    }

    fn curve(&mut self, c: Option<&Rc<Curve>>) -> Result<String, String> {
        let c = c.ok_or("edge without a curve")?;
        let key = Rc::as_ptr(c);
        if let Some(r) = self.curves.get(&key) {
            return Ok(r.clone());
        }
        let r = match c.kind.as_str() {
            "line" => {
                let d = self.w.dir(self.v(c.dir.ok_or("line")?));
                let vec = self.w.add(format!("VECTOR('',{d},1.)"));
                let p = self.w.point(self.p(c.point.ok_or("line")?));
                self.w.add(format!("LINE('',{p},{vec})"))
            }
            "circle" | "ellipse" => {
                let (o, z, x) = (self.p(c.point.ok_or("arc")?), self.v(c.dir.ok_or("arc")?), self.v(c.major.ok_or("arc")?));
                let ax = self.w.axis2(o, z, x);
                let r1 = c.radius().unwrap();
                if c.kind == "circle" {
                    self.w.add(format!("CIRCLE('',{ax},{})", W::f(r1)))
                } else {
                    self.w.add(format!("ELLIPSE('',{ax},{},{})", W::f(r1), W::f(r1 * c.ratio)))
                }
            }
            "spline" => self.bspline(c),
            k => return Err(format!("curve {k}")),
        };
        self.curves.insert(key, r.clone());
        Ok(r)
    }

    fn bspline(&mut self, c: &Curve) -> String {
        let pts = join(c.poles.iter().map(|p| {
            let q = self.p(*p);
            self.w.point(q)
        }).collect::<Vec<_>>());
        let (mult, ks) = knots_mult(&c.knots);
        let km = format!("({}),({})", join(mult.iter().map(|m| m.to_string())), join(ks.iter().map(|k| W::f(*k))));
        match &c.weights {
            Some(wts) if !wts.is_empty() => {
                let wt = join(wts.iter().map(|x| W::f(*x)));
                self.w.add(format!(
                    "(BOUNDED_CURVE() B_SPLINE_CURVE({},({pts}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({km},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({wt})) REPRESENTATION_ITEM(''))",
                    c.degree
                ))
            }
            _ => self.w.add(format!("B_SPLINE_CURVE_WITH_KNOTS('',{},({pts}),.UNSPECIFIED.,.F.,.F.,{km},.UNSPECIFIED.)", c.degree)),
        }
    }

    /// (STEP surface, flip): flip when ACIS's normal is the opposite of
    /// STEP's for that surface.
    fn surface(&mut self, s: Option<&Rc<Surface>>) -> Result<(String, bool), String> {
        let s = s.ok_or("face without a surface")?;
        let req = |v: Option<P3>| v.ok_or_else(|| format!("surface {}", s.kind));
        match s.kind.as_str() {
            "plane" => {
                let normal = req(s.normal)?;
                let x = match s.major {
                    Some(m) if norm(m) > 1e-12 => m,
                    _ => perp([1.0, 0.0, 0.0], normal),
                };
                let (o, z, x) = (self.p(req(s.point)?), self.v(normal), self.v(x));
                let ax = self.w.axis2(o, z, x);
                Ok((self.w.add(format!("PLANE('',{ax})")), false))
            }
            "cone" => {
                if (s.ratio - 1.0).abs() > 1e-9 {
                    return Err("elliptical cone".into());
                }
                let flip = s.cos_half < 0.0;
                let (normal, major) = (req(s.normal)?, req(s.major)?);
                if s.sin_half.abs() < 1e-12 {
                    let (o, z, x) = (self.p(req(s.point)?), self.v(normal), self.v(major));
                    let ax = self.w.axis2(o, z, x);
                    return Ok((self.w.add(format!("CYLINDRICAL_SURFACE('',{ax},{})", W::f(s.radius().unwrap()))), flip));
                }
                let ang = s.sin_half.abs().atan2(s.cos_half.abs());
                // STEP's cone widens along its axis: turn the axis round if
                // ACIS's narrows along it
                let widens = (s.sin_half > 0.0) == (s.cos_half > 0.0);
                let z = if widens { normal } else { normal.map(|c| -c) };
                let (o, z, x) = (self.p(req(s.point)?), self.v(z), self.v(major));
                let ax = self.w.axis2(o, z, x);
                Ok((self.w.add(format!("CONICAL_SURFACE('',{ax},{},{})", W::f(s.radius().unwrap()), W::f(ang))), flip))
            }
            "sphere" => {
                let (o, z, x) = (self.p(req(s.point)?), self.v(req(s.pole)?), self.v(req(s.uvdir)?));
                let ax = self.w.axis2(o, z, x);
                Ok((self.w.add(format!("SPHERICAL_SURFACE('',{ax},{})", W::f(s.r.abs()))), s.r < 0.0))
            }
            "torus" => {
                let normal = req(s.normal)?;
                let x = perp([1.0, 0.0, 0.0], normal);
                let (o, z, x) = (self.p(req(s.point)?), self.v(normal), self.v(x));
                let ax = self.w.axis2(o, z, x);
                Ok((
                    self.w.add(format!("TOROIDAL_SURFACE('',{ax},{},{})", W::f(s.major_r.abs()), W::f(s.minor_r.abs()))),
                    s.minor_r < 0.0,
                ))
            }
            "spline" => Ok((self.bsurface(s), false)),
            k => Err(format!("surface {k}")),
        }
    }

    fn bsurface(&mut self, s: &Surface) -> String {
        let rows: Vec<String> = s
            .poles
            .iter()
            .map(|row| {
                let pts: Vec<String> = row.iter().map(|p| {
                    let q = self.p(*p);
                    self.w.point(q)
                }).collect();
                format!("({})", pts.join(","))
            })
            .collect();
        let grid = format!("({})", rows.join(","));
        let km = |k: &[f64]| {
            let (m, ks) = knots_mult(k);
            (format!("({})", join(m.iter().map(|x| x.to_string()))), format!("({})", join(ks.iter().map(|x| W::f(*x)))))
        };
        let ((mu, ku), (mv, kv)) = (km(&s.uknots), km(&s.vknots));
        match &s.weights {
            Some(wts) if !wts.is_empty() => {
                let wt = format!("({})", join(wts.iter().map(|row| format!("({})", join(row.iter().map(|x| W::f(*x)))))));
                self.w.add(format!(
                    "(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},{grid},.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({mu},{mv},{ku},{kv},.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({wt}) REPRESENTATION_ITEM('') SURFACE())",
                    s.du, s.dv
                ))
            }
            _ => self.w.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{},{},{grid},.UNSPECIFIED.,.F.,.F.,.F.,{mu},{mv},{ku},{kv},.UNSPECIFIED.)",
                s.du, s.dv
            )),
        }
    }

    fn edge(&mut self, e: &Edge) -> Result<String, String> {
        if let Some(x) = self.edges.get(&e.index) {
            return Ok(x.clone());
        }
        let v0 = self.vertex(e.start);
        let v1 = self.vertex(e.end);
        let q = edge_piece(e);
        let c = match (&q, &e.curve) {
            (Some(q), Some(orig)) if !Rc::ptr_eq(q, orig) => {
                self.pieces.push(q.clone());
                self.curve(Some(q))?
            }
            _ => self.curve(q.as_ref())?,
        };
        let sense = if e.sense_reversed { ".F." } else { ".T." };
        let r = self.w.add(format!("EDGE_CURVE('',{v0},{v1},{c},{sense})"));
        self.edges.insert(e.index, r.clone());
        Ok(r)
    }

    fn face(&mut self, f: &Face) -> Result<String, String> {
        let (surf, flip) = self.surface(f.surface.as_ref())?;
        let mut bounds = Vec::new();
        for lp in &f.loops {
            let mut oes = Vec::new();
            for (e, rev) in lp {
                let ec = self.edge(e)?;
                oes.push(self.w.add(format!("ORIENTED_EDGE('',*,*,{ec},{})", if *rev { ".F." } else { ".T." })));
            }
            let lp = self.w.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
            bounds.push(self.w.add(format!("FACE_BOUND('',{lp},.T.)")));
        }
        let same = (!f.reversed) != flip;
        Ok(self.w.add(format!("ADVANCED_FACE('',({}),{surf},{})", bounds.join(","), if same { ".T." } else { ".F." })))
    }

    fn solid(&mut self, body: &Body, name: &str) -> Result<String, String> {
        let mut faces = Vec::new();
        for f in &body.faces {
            faces.push(self.face(f)?);
        }
        let shell = self.w.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        Ok(self.w.add(format!("MANIFOLD_SOLID_BREP('{}',{shell})", q(name))))
    }
}

/// The part of a spline an edge runs along, as a spline of its own: a
/// reader trims a closed curve between the edge's vertices whichever way
/// round it likes. ACIS keeps the edge's range on its curve, negated when
/// the edge runs against it (on some curves, not on others), and on a
/// closed curve as much as a period below its start; the range taken is the
/// one whose ends are the edge's vertices.
pub fn edge_piece(e: &Edge) -> Option<Rc<Curve>> {
    let c = e.curve.as_ref()?;
    if c.kind != "spline" || c.knots.is_empty() {
        return Some(c.clone());
    }
    let (k0, kn) = (c.knots[0], *c.knots.last().unwrap());
    let per = kn - k0;
    let eps = 1e-9 * per.abs().max(1.0);
    let closed = dist(c.poles[0], *c.poles.last().unwrap()) < 1e-9;
    let (a0, b0) = e.params;
    if (b0 - a0).abs() <= eps {
        return Some(c.clone());
    }
    let scale = c.poles.iter().flat_map(|p| p.iter().map(|x| x.abs())).fold(0.0, f64::max);
    let tol = 1e-6f64.max(1e-7 * scale);
    let cands = if e.sense_reversed { [(-b0, -a0), (a0, b0)] } else { [(a0, b0), (-b0, -a0)] };
    for (mut a, mut b) in cands {
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        if closed {
            while a < k0 - eps {
                a += per;
                b += per;
            }
            while b > kn + eps {
                a -= per;
                b -= per;
            }
        }
        if a < k0 - eps || b > kn + eps {
            continue;
        }
        let (a, b) = (a.max(k0), b.min(kn));
        if a <= k0 + eps && b >= kn - eps {
            if closed && dist(e.start, e.end) < tol {
                return Some(c.clone());
            }
            continue;
        }
        let Some(qc) = bspline_piece(c, a, b) else { continue };
        let ends = [qc.poles[0], *qc.poles.last().unwrap()];
        if [e.start, e.end].iter().all(|v| ends.iter().any(|x| dist(*v, *x) < tol)) && dist(ends[0], ends[1]) > tol {
            return Some(Rc::new(qc));
        }
    }
    if closed {
        // a range across the closed curve's start: the piece up to its end
        // and the piece on from its start, made one spline
        for (a, b) in cands {
            let (mut a, mut b) = if a > b { (b, a) } else { (a, b) };
            if b - a >= per - eps {
                continue;
            }
            while a < k0 - eps {
                a += per;
                b += per;
            }
            while a >= kn - eps {
                a -= per;
                b -= per;
            }
            if b <= kn + eps {
                continue;
            }
            let (Some(p1), Some(p2)) = (bspline_piece(c, a, kn), bspline_piece(c, k0, b - per)) else { continue };
            let Some(qc) = bspline_join(&p1, &p2) else { continue };
            let ends = [qc.poles[0], *qc.poles.last().unwrap()];
            if [e.start, e.end].iter().all(|v| ends.iter().any(|x| dist(*v, *x) < tol)) && dist(ends[0], ends[1]) > tol {
                return Some(Rc::new(qc));
            }
        }
    }
    Some(c.clone())
}

/// Two clamped splines of one degree, the second starting where the first
/// ends, as one (its knots run on from the first's; C0 at the join).
pub fn bspline_join(c1: &Curve, c2: &Curve) -> Option<Curve> {
    let p = c1.degree;
    if c2.degree != p || c1.weights.is_some() != c2.weights.is_some() || c1.poles.is_empty() || c2.poles.is_empty() {
        return None;
    }
    let e1 = *c1.knots.last()?;
    let shift = e1 - c2.knots[0];
    let mut knots: Vec<f64> = c1.knots[..c1.knots.len() - 1].to_vec();
    knots.extend(c2.knots[p + 1..].iter().map(|k| k + shift));
    let mut poles = c1.poles.clone();
    poles.extend(c2.poles[1..].iter().copied());
    let weights = match (&c1.weights, &c2.weights) {
        (Some(w1), Some(w2)) => {
            // a rational curve is the same with all its weights scaled: the
            // second's are scaled to meet the first's at the join
            let k = w1.last()? / w2[0];
            let mut w = w1.clone();
            w.extend(w2[1..].iter().map(|x| x * k));
            Some(w)
        }
        _ => None,
    };
    if knots.len() != poles.len() + p + 1 {
        return None;
    }
    let mut out = c1.clone();
    out.knots = knots;
    out.poles = poles;
    out.weights = weights;
    Some(out)
}

/// The spline c on [a, b]: a and b inserted to full multiplicity (Boehm),
/// the poles between taken (weights in homogeneous form).
pub fn bspline_piece(c: &Curve, a: f64, b: f64) -> Option<Curve> {
    let p = c.degree;
    let mut u: Vec<f64> = c.knots.clone();
    let w: Vec<f64> = c.weights.clone().unwrap_or_else(|| vec![1.0; c.poles.len()]);
    let mut pp: Vec<[f64; 4]> = c.poles.iter().zip(&w).map(|(pt, wi)| [pt[0] * wi, pt[1] * wi, pt[2] * wi, *wi]).collect();
    for t in [a, b] {
        let have = u.iter().filter(|k| (*k - t).abs() < 1e-12).count();
        for _ in 0..p.saturating_sub(have) {
            let last = *u.last()?;
            let k = if t < last {
                (0..u.len() - 1).filter(|&i| u[i] <= t + 1e-15).max()?
            } else {
                (0..u.len() - 1).filter(|&i| u[i] < last).max()?
            };
            let mut qv = Vec::with_capacity(pp.len() + 1);
            for i in 0..=pp.len() {
                if i + p <= k {
                    qv.push(pp[i]);
                } else if i > k {
                    qv.push(pp[i - 1]);
                } else {
                    let den = u[i + p] - u[i];
                    let al = if den != 0.0 { (t - u[i]) / den } else { 0.0 };
                    let (x, y) = (pp[i], pp[i - 1]);
                    qv.push([0, 1, 2, 3].map(|j| al * x[j] + (1.0 - al) * y[j]));
                }
            }
            u.insert(k + 1, t);
            pp = qv;
        }
    }
    // clamped on [a, b]; with a at multiplicity p the curve there is the
    // pole before a's first knot (the first pole when a is the start)
    let mut knots = vec![a; p + 1];
    knots.extend(u.iter().copied().filter(|&k| a + 1e-12 < k && k < b - 1e-12));
    knots.extend(vec![b; p + 1]);
    let n = knots.len() - p - 1;
    let start = (0..u.len()).find(|&i| (u[i] - a).abs() < 1e-12)?;
    let lo = if start >= 1 { start - 1 } else { 0 };
    let pi: Vec<[f64; 4]> = pp.iter().skip(lo).take(n).copied().collect();
    let mut out = c.clone();
    out.knots = knots;
    out.poles = pi.iter().map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]]).collect();
    out.weights = if c.weights.is_some() { Some(pi.iter().map(|q| q[3]).collect()) } else { None };
    if out.poles.is_empty() {
        return None;
    }
    Some(out)
}

fn q(s: &str) -> String {
    s.replace('\\', "\\\\").replace('\'', "''")
}

/// The body's ASM transform as a point map (mm), or None if identity.
fn xform(model: &Model, body_index: usize) -> Option<Xf> {
    let r = &model.records[body_index];
    let t = model.rec(r.f(2)?.as_int()?)?;
    if t.kind != "transform" {
        return None;
    }
    let row = |k: usize| t.tokens.get(k).and_then(|x| x.p3());
    let rows = [row(2)?, row(3)?, row(4)?];
    let tr = row(5)?.map(|x| x * model.scale);
    let sc = match t.tokens.get(6)? {
        Tok::F(f) => *f,
        x => x.as_f64()?,
    };
    let ident = (0..3).all(|i| (0..3).all(|j| (rows[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12));
    if ident && tr.iter().all(|c| c.abs() < 1e-12) && (sc - 1.0).abs() < 1e-12 {
        return None;
    }
    // ACIS: row vectors, p' = p * R * s + t
    Some(Box::new(move |p: P3| [0, 1, 2].map(|j| sc * pyfmt::sum((0..3).map(|i| p[i] * rows[i][j])) + tr[j])))
}

/// Write the bodies (from `model`) to a STEP file at `path`, each a
/// MANIFOLD_SOLID_BREP named from `names`. -> (written, skipped (name, why)).
pub fn write(path: &str, model: &Model, bodies: &[&Body], names: &[String], product: &str) -> std::io::Result<(Vec<String>, Vec<(String, String)>)> {
    let text = render(model, bodies, names, product);
    std::fs::write(path, text.0.as_bytes())?;
    Ok((text.1, text.2))
}

#[allow(clippy::type_complexity)]
pub fn render(model: &Model, bodies: &[&Body], names: &[String], product: &str) -> (String, Vec<String>, Vec<(String, String)>) {
    let mut w = W { lines: vec![], n: 0 };
    let ctx = w.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#4)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#5)) REPRESENTATION_CONTEXT('',''))".into(),
    );
    w.lines.push("#2=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));".into());
    w.lines.push("#3=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));".into());
    w.lines.push("#4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#2,'distance_accuracy_value','');".into());
    w.lines.push("#5=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());".into());
    w.n = 5;
    let (mut written, mut skipped, mut solids) = (Vec::new(), Vec::new(), Vec::new());
    for (b, name) in bodies.iter().zip(names) {
        let mark = (w.lines.len(), w.n);
        let res = {
            let mut bw = BodyW { w: &mut w, xf: xform(model, b.index), verts: HashMap::new(), edges: HashMap::new(), curves: HashMap::new(), pieces: vec![] };
            bw.solid(b, name)
        };
        match res {
            Ok(s) => {
                solids.push(s);
                written.push(name.clone());
            }
            Err(e) => {
                w.lines.truncate(mark.0);
                w.n = mark.1;
                skipped.push((name.clone(), e));
            }
        }
    }
    let origin = w.axis2([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    solids.push(origin);
    let rep = w.add(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('{}',({}),{ctx})", q(product), solids.join(",")));
    let app = w.add("APPLICATION_CONTEXT('automotive design')".into());
    w.add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})"));
    let pc = w.add(format!("PRODUCT_CONTEXT('',{app},'mechanical')"));
    let prod = w.add(format!("PRODUCT('{0}','{0}','',({pc}))", q(product)));
    let form = w.add(format!("PRODUCT_DEFINITION_FORMATION('','',{prod})"));
    let pdc = w.add(format!("PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')"));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',{form},{pdc})"));
    let pds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION({pds},{rep})"));
    let head = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('f3dconv inserted design'),'2;1');\nFILE_NAME('{}.step','',(''),(''),'f3dconv','f3dconv','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n",
        q(product)
    );
    let mut text = head + &w.lines.join("\n") + "\nENDSEC;\nEND-ISO-10303-21;\n";
    // the file is ASCII ("errors=replace")
    if !text.is_ascii() {
        text = text.chars().map(|c| if c.is_ascii() { c } else { '?' }).collect();
    }
    (text, written, skipped)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn step_spline_surface() {
        let s = Surface {
            kind: "spline".into(),
            du: 1,
            dv: 1,
            uknots: vec![0.0, 0.0, 1.0, 1.0],
            vknots: vec![0.0, 0.0, 1.0, 1.0],
            poles: vec![vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]], vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]],
            ..Default::default()
        };
        let mut w = W { lines: vec![], n: 0 };
        let mut b = BodyW { w: &mut w, xf: None, verts: HashMap::new(), edges: HashMap::new(), curves: HashMap::new(), pieces: vec![] };
        let (_, flip) = b.surface(Some(&Rc::new(s))).unwrap();
        let text = w.lines.join("\n");
        assert!(text.contains("B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((") && !flip);
        assert!(text.contains("(2,2),(2,2),(0.,1.0),(0.,1.0)"));
    }
}
