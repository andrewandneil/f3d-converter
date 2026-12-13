//! The replay's free helpers: 2D polygons, frames, arcs, profile loops,
//! chains, bounding boxes, names and expressions.

use std::f64::consts::PI;

use indexmap::IndexMap;
use serde_json::Value;

use crate::geom::{add, arc_points, cross, dot, mul, norm, sub, unit, Frame};
use crate::pyfmt::{self, round};
use crate::sab::{Edge, Face, P3};

pub type Q2 = [f64; 2];
pub type Poly = Vec<Q2>;
pub type BBox = [(f64, f64); 3];

/// mm
pub const TOL: f64 = 1e-4;

/// Python's `min(1, x)` then `max(0, ...)`, NaN behaviour included.
pub fn clamp01(x: f64) -> f64 {
    let m = if x < 1.0 { x } else { 1.0 };
    if m > 0.0 {
        m
    } else {
        0.0
    }
}

/// Even-odd point in polygon set.
pub fn pip(pt: Q2, polys: &[Poly]) -> bool {
    let [x, y] = pt;
    let mut inside = false;
    for poly in polys {
        let n = poly.len();
        for i in 0..n {
            let [x1, y1] = poly[i];
            let [x2, y2] = poly[(i + 1) % n];
            if (y1 > y) != (y2 > y) {
                let xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1);
                if xi > x {
                    inside = !inside;
                }
            }
        }
    }
    inside
}

pub fn seg_dist(p: Q2, a: Q2, b: Q2) -> f64 {
    let [ax, ay] = a;
    let [bx, by] = b;
    let [px, py] = p;
    let (dx, dy) = (bx - ax, by - ay);
    let l = dx * dx + dy * dy;
    let t = if l == 0.0 { 0.0 } else { clamp01(((px - ax) * dx + (py - ay) * dy) / l) };
    pyfmt::hypot(&[px - ax - t * dx, py - ay - t * dy])
}

/// A point well inside the region bounded by polys (even-odd).
pub fn interior_point(polys: &[Poly]) -> Option<Q2> {
    let xs: Vec<f64> = polys.iter().flatten().map(|p| p[0]).collect();
    let ys: Vec<f64> = polys.iter().flatten().map(|p| p[1]).collect();
    if xs.is_empty() {
        return None;
    }
    let (x0, x1) = (pymin(&xs), pymax(&xs));
    let (y0, y1) = (pymin(&ys), pymax(&ys));
    let mut best: Option<Q2> = None;
    let mut bd = -1.0;
    for n in [24usize, 60, 140] {
        for i in 1..n {
            for j in 1..n {
                let p = [x0 + (x1 - x0) * i as f64 / n as f64, y0 + (y1 - y0) * j as f64 / n as f64];
                if !pip(p, polys) {
                    continue;
                }
                let mut d = f64::INFINITY;
                let mut first = true;
                for poly in polys {
                    for k in 0..poly.len() {
                        let v = seg_dist(p, poly[k], poly[(k + 1) % poly.len()]);
                        if first || v < d {
                            d = v;
                            first = false;
                        }
                    }
                }
                if d > bd {
                    best = Some(p);
                    bd = d;
                }
            }
        }
        if best.is_some() && bd > 0.05 {
            break;
        }
    }
    best
}

/// Python `min()` of floats: the first of the smallest.
pub fn pymin(v: &[f64]) -> f64 {
    let mut m = v[0];
    for x in &v[1..] {
        if *x < m {
            m = *x;
        }
    }
    m
}

/// Python `max()` of floats: the first of the largest.
pub fn pymax(v: &[f64]) -> f64 {
    let mut m = v[0];
    for x in &v[1..] {
        if *x > m {
            m = *x;
        }
    }
    m
}

pub fn edge_world_pts(e: &Edge, n: usize) -> Vec<P3> {
    arc_points(e, n)
}

/// (start, mid, end, center, radius, full) of an arc edge, choosing the
/// parameter sense whose ends match the edge's vertices.
pub fn arc_eval(e: &Edge) -> (P3, Option<P3>, P3, P3, f64, bool) {
    let c = e.curve.as_ref().unwrap();
    let ax = unit(c.major.unwrap());
    let r = c.radius().unwrap();
    let by = cross(unit(c.dir.unwrap()), ax);
    let cp = c.point.unwrap();
    let at = |t: f64| add(cp, add(mul(ax, r * t.cos()), mul(by, r * t.sin())));
    let (t0, t1) = e.params;
    if norm(sub(e.start, e.end)) < 1e-9 {
        return (e.start, None, e.end, cp, r, true);
    }
    for (a, b) in [(t0, t1), (-t1, -t0)] {
        if norm(sub(at(a), e.start)) < 1e-6 && norm(sub(at(b), e.end)) < 1e-6 {
            return (e.start, Some(at((a + b) / 2.0)), e.end, cp, r, false);
        }
        if norm(sub(at(a), e.end)) < 1e-6 && norm(sub(at(b), e.start)) < 1e-6 {
            return (e.start, Some(at((a + b) / 2.0)), e.end, cp, r, false);
        }
    }
    (e.start, Some(at((t0 + t1) / 2.0)), e.end, cp, r, false)
}

/// An edge's ends and mid point.
pub type Ends = (P3, P3, P3);

/// Whether any two of the picked edges meet (a chain of rounds).
pub fn joined(ends: &[Ends]) -> bool {
    let pts: Vec<P3> = ends.iter().flat_map(|(a, b, _)| [*a, *b]).collect();
    for i in 0..pts.len() {
        for j in i + 1..pts.len() {
            if i / 2 != j / 2 && norm(sub(pts[i], pts[j])) < 1e-4 {
                return true;
            }
        }
    }
    false
}

/// `tuple(round(c, 6) ...)` as a hashable key (-0.0 and 0.0 are one).
pub fn pkey(p: P3) -> [u64; 3] {
    p.map(|c| (round(c, 6) + 0.0).to_bits())
}

/// A chain segment: kind, start, end, mid, the wall's outward normal, and
/// for an arc its circle (centre, radius).
#[derive(Debug, Clone, PartialEq)]
pub struct Seg {
    pub kind: String,
    pub a: P3,
    pub b: P3,
    pub m: P3,
    pub nw: P3,
    pub cyl: Option<(P3, f64)>,
}

pub fn flip_seg(sg: &Seg) -> Seg {
    Seg { a: sg.b, b: sg.a, ..sg.clone() }
}

/// The wall's outward normal at P of a chain segment.
pub fn seg_normal(sg: &Seg, p: P3) -> P3 {
    if sg.kind == "line" {
        return sg.nw;
    }
    let (cc, _) = sg.cyl.unwrap();
    let nm = sg.nw;
    let m = sg.m;
    let cr = cross(sub(m, cc), sub(p, cc));
    let ax = if norm(cr) > 1e-12 { Some(unit(cr)) } else { None };
    let mut w = sub(p, cc);
    if let Some(ax) = ax {
        w = sub(w, mul(ax, dot(w, ax)));
    }
    let rad = unit(w);
    // outward as at the mid: same sense relative to the radial direction
    let mr = unit(sub(m, cc));
    if dot(nm, mr) > 0.0 {
        rad
    } else {
        mul(rad, -1.0)
    }
}

/// The segment run on by L past its start or end (along its line or circle).
pub fn extend_seg(sg: &Seg, l: f64, at_start: bool) -> Seg {
    if sg.kind == "line" {
        let d = unit(sub(sg.b, sg.a));
        return if at_start { Seg { a: sub(sg.a, mul(d, l)), ..sg.clone() } } else { Seg { b: add(sg.b, mul(d, l)), ..sg.clone() } };
    }
    let (cc, r) = sg.cyl.unwrap();
    // rotate the end about the circle's axis by L/R
    let (u, v) = (sub(sg.a, cc), sub(sg.b, cc));
    let ax = if !at_start { unit(cross(sub(sg.m, cc), sub(sg.b, cc))) } else { unit(cross(sub(sg.a, cc), sub(sg.m, cc))) };
    let th = (l / r.max_py(1e-9)).min_py(0.6);
    let rot = |w: P3, ang: f64| add(add(mul(w, ang.cos()), mul(cross(ax, w), ang.sin())), mul(ax, dot(ax, w) * (1.0 - ang.cos())));
    if at_start {
        let na = add(cc, rot(u, -th));
        // a new mid between the new start and the end
        return Seg { a: na, m: add(cc, rot(u, ang(u, sub(sg.b, cc), ax) / 2.0 - th / 2.0)), ..sg.clone() };
    }
    let nb = add(cc, rot(v, th));
    Seg { b: nb, m: add(cc, rot(u, (ang(u, v, ax) + th) / 2.0)), ..sg.clone() }
}

pub fn ang(u: P3, v: P3, ax: P3) -> f64 {
    let a = dot(cross(u, v), ax).atan2(dot(u, v));
    if a >= 0.0 {
        a
    } else {
        a + 2.0 * PI
    }
}

/// The direction into the picked edge that goes on from X, if any.
pub fn joint_dir(x: P3, ends: &[Ends]) -> Option<P3> {
    for (a, b, m) in ends {
        for (p, q) in [(a, b), (b, a)] {
            if norm(sub(*p, x)) < 1e-4 && norm(sub(*q, x)) > 1e-4 {
                return Some(edge_tangent(*p, *q, *m));
            }
        }
    }
    None
}

/// The unit tangent at P of the edge P..Q (mid m), into the edge.
pub fn edge_tangent(p: P3, q: P3, m: P3) -> P3 {
    let (u, v) = (sub(m, p), sub(q, p));
    let nn = cross(u, v);
    if norm(nn) < 1e-9 * 1.0f64.max(norm(u) * norm(v)) {
        return unit(v);
    }
    // the circle through P, m, Q
    let (uu, vv, uv) = (dot(u, u), dot(v, v), dot(u, v));
    let den = 2.0 * (uu * vv - uv * uv);
    let al = vv * (uu - uv) / den;
    let be = uu * (vv - uv) / den;
    let c = add(p, add(mul(u, al), mul(v, be)));
    let t = unit(cross(nn, sub(p, c)));
    if dot(t, u) > 0.0 {
        t
    } else {
        mul(t, -1.0)
    }
}

/// A round: (axis point, axis, radius, s0, s1, convex).
pub type Round = (P3, P3, f64, f64, f64, bool);

/// Whether a round comes within reach of a ball of radius r rolled through pts.
pub fn near_round(k: &Round, pts: &[P3], r: f64) -> bool {
    let (a, b) = (add(k.0, mul(k.1, k.3)), add(k.0, mul(k.1, k.4)));
    let d: Vec<f64> = pts.iter().map(|p| seg_dist3(*p, a, b)).collect();
    pymin(&d) < k.2 + 2.0 * r
}

pub fn seg_dist3(p: P3, a: P3, b: P3) -> f64 {
    let ab = sub(b, a);
    let l = dot(ab, ab);
    let t = if l < 1e-18 { 0.0 } else { clamp01(dot(sub(p, a), ab) / l) };
    norm(sub(p, add(a, mul(ab, t))))
}

/// The point halfway along a polyline, by length.
pub fn arc_mid(pts: &[P3]) -> P3 {
    if pts.len() < 2 {
        return pts[0];
    }
    let segs: Vec<f64> = (0..pts.len() - 1).map(|i| norm(sub(pts[i + 1], pts[i]))).collect();
    let mut half = pyfmt::sum(segs.iter().copied()) / 2.0;
    for (i, d) in segs.iter().enumerate() {
        if half <= *d && *d > 0.0 {
            return add(pts[i], mul(sub(pts[i + 1], pts[i]), half / d));
        }
        half -= d;
    }
    pts[pts.len() - 1]
}

pub fn face_loops_2d(face: &Face, to2: &dyn Fn(P3) -> Q2, n: usize) -> Vec<Poly> {
    let mut polys = Vec::new();
    for lp in &face.loops {
        let mut segs: Vec<Vec<P3>> = lp.iter().map(|(e, _)| edge_world_pts(e, n)).collect();
        // orient each segment so the loop chains end to start
        let k = segs.len();
        for i in 0..k {
            let nxt = segs[(i + 1) % k].clone();
            let a = &segs[i];
            if k > 1 {
                let (al, a0) = (a[a.len() - 1], a[0]);
                let (n0, nl) = (nxt[0], nxt[nxt.len() - 1]);
                let lhs = norm(sub(al, n0)).min_py(norm(sub(al, nl)));
                let rhs = norm(sub(a0, n0)).min_py(norm(sub(a0, nl)));
                if lhs > rhs {
                    segs[i].reverse();
                }
            }
        }
        let mut pts: Vec<P3> = Vec::new();
        for seg in segs {
            let mut seg = seg;
            if let Some(last) = pts.last().copied() {
                if norm(sub(seg[0], last)) > norm(sub(seg[seg.len() - 1], last)) {
                    seg.reverse();
                }
                pts.extend_from_slice(&seg[1..]);
            } else {
                pts.extend(seg);
            }
        }
        polys.push(pts.into_iter().map(to2).collect());
    }
    polys
}

/// Python's two-argument `min(a, b)`: a unless b is smaller.
pub trait MinPy {
    fn min_py(self, b: f64) -> f64;
    fn max_py(self, b: f64) -> f64;
}

impl MinPy for f64 {
    fn min_py(self, b: f64) -> f64 {
        if b < self {
            b
        } else {
            self
        }
    }
    fn max_py(self, b: f64) -> f64 {
        if b > self {
            b
        } else {
            self
        }
    }
}

pub fn signed_area(poly: &[Q2]) -> f64 {
    let n = poly.len();
    0.5 * pyfmt::sum((0..n).map(|i| poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1]))
}

/// The area of one face's (or region's) loops: its outer loop, the largest,
/// less its holes, which never overlap but may touch (islands are faces of
/// their own), where an even-odd count misreads holes sharing an edge.
pub fn face_area(polys: &[Poly]) -> f64 {
    let a: Vec<f64> = polys.iter().filter(|p| p.len() >= 3).map(|p| signed_area(p).abs()).collect();
    let Some(outer) = a.iter().copied().reduce(f64::max) else { return 0.0 };
    2.0 * outer - pyfmt::sum(a.iter().copied())
}

/// Even-odd area of a polygon set (outer loops minus their holes).
pub fn polys_area(polys: &[Poly]) -> f64 {
    let mut total = 0.0;
    for (pi, poly) in polys.iter().enumerate() {
        if poly.len() < 3 {
            continue;
        }
        let a = signed_area(poly).abs();
        // depth: how many other loops contain one of this loop's points
        let depth = polys
            .iter()
            .enumerate()
            .filter(|(qi, q)| *qi != pi && q.len() >= 3 && pip(poly[0], std::slice::from_ref(*q)))
            .count();
        total += if depth % 2 == 0 { a } else { -a };
    }
    total
}

// -- SolidCraft sketch curves (sketch.inspect's curve dicts) --------------------

pub fn q2(v: &Value) -> Option<Q2> {
    let a = v.as_array()?;
    Some([a.first()?.as_f64()?, a.get(1)?.as_f64()?])
}

pub fn p3v(v: &Value) -> Option<P3> {
    let a = v.as_array()?;
    Some([a.first()?.as_f64()?, a.get(1)?.as_f64()?, a.get(2).and_then(|x| x.as_f64()).unwrap_or(0.0)])
}

fn at(c: &Value, k: &str) -> Q2 {
    c.get(k).and_then(q2).unwrap_or([f64::NAN, f64::NAN])
}

fn ty(c: &Value) -> &str {
    c.get("type").and_then(|t| t.as_str()).unwrap_or("")
}

fn has(c: &Value, k: &str) -> bool {
    !matches!(c.get(k), None | Some(Value::Null))
}

fn d2(a: Q2, b: Q2) -> f64 {
    pyfmt::dist(&a, &b)
}

/// A point of a conic (start, apex, end, rho): a rational quadratic.
pub fn conic_at(c: &Value, t: f64) -> Q2 {
    let (a, b, x) = (at(c, "start_at"), at(c, "end_at"), at(c, "apex_at"));
    let rho = c.get("rho").and_then(|r| r.as_f64()).unwrap_or(0.5).clamp(1e-6, 1.0 - 1e-6);
    let w = rho / (1.0 - rho);
    let (u, v, m) = ((1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t);
    let den = u + v + m;
    [(u * a[0] + v * x[0] + m * b[0]) / den, (u * a[1] + v * x[1] + m * b[1]) / den]
}

fn is_conic(c: &Value) -> bool {
    ty(c) == "conic" && has(c, "apex_at")
}

/// The roots in [0, 1] of f along a conic: sign changes on a fine sampling,
/// refined by bisection.
fn conic_roots(c: &Value, f: &dyn Fn(Q2) -> f64) -> Vec<Q2> {
    const N: usize = 256;
    let mut out = Vec::new();
    let mut t0 = 0.0;
    let mut f0 = f(conic_at(c, 0.0));
    for k in 1..=N {
        let t1 = k as f64 / N as f64;
        let f1 = f(conic_at(c, t1));
        if f0 == 0.0 {
            out.push(conic_at(c, t0));
        } else if f0 * f1 < 0.0 {
            let (mut lo, mut hi, mut flo) = (t0, t1, f0);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                let fm = f(conic_at(c, mid));
                if fm * flo <= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                    flo = fm;
                }
            }
            out.push(conic_at(c, 0.5 * (lo + hi)));
        }
        if k == N && f1 == 0.0 {
            out.push(conic_at(c, t1));
        }
        t0 = t1;
        f0 = f1;
    }
    out
}

/// The parameter of the point of a conic nearest p.
fn conic_param(c: &Value, p: Q2) -> f64 {
    const N: usize = 128;
    let dist = |t: f64| d2(p, conic_at(c, t));
    let k = (0..=N).min_by(|a, b| dist(*a as f64 / N as f64).total_cmp(&dist(*b as f64 / N as f64))).unwrap();
    let (mut lo, mut hi) = (((k as f64) - 1.0).max(0.0) / N as f64, ((k as f64) + 1.0).min(N as f64) / N as f64);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (m1, m2) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if dist(m1) < dist(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    0.5 * (lo + hi)
}

/// Distance from a point to a conic.
fn conic_dist(p: Q2, c: &Value) -> f64 {
    d2(p, conic_at(c, conic_param(c, p)))
}

pub fn on_curve(p: Q2, c: &Value, tol: f64) -> bool {
    if is_conic(c) {
        return conic_dist(p, c) < tol;
    }
    if ty(c) == "line" || !has(c, "center_at") {
        return seg_dist(p, at(c, "start_at"), at(c, "end_at")) < tol;
    }
    let o = at(c, "center_at");
    let r = radius(c);
    if (d2(p, o) - r).abs() > tol {
        return false;
    }
    if ty(c) == "circle" {
        return true;
    }
    arc_has(c, (p[1] - o[1]).atan2(p[0] - o[0]), 1e-6)
}

pub fn arc_span(c: &Value) -> (f64, f64) {
    let (o, a, b) = (at(c, "center_at"), at(c, "start_at"), at(c, "end_at"));
    let t0 = (a[1] - o[1]).atan2(a[0] - o[0]);
    let mut t1 = (b[1] - o[1]).atan2(b[0] - o[0]);
    while t1 <= t0 + 1e-12 {
        t1 += 2.0 * PI;
    }
    (t0, t1)
}

pub fn arc_has(c: &Value, t: f64, tol: f64) -> bool {
    let (t0, t1) = arc_span(c);
    let mut t = t;
    while t < t0 - tol {
        t += 2.0 * PI;
    }
    while t > t0 + 2.0 * PI - tol {
        t -= 2.0 * PI;
    }
    t <= t1 + tol
}

pub fn is_round(c: &Value) -> bool {
    has(c, "center_at") && ty(c) != "line"
}

pub fn radius(c: &Value) -> f64 {
    match c.get("radius").and_then(|r| r.as_f64()) {
        Some(r) if r != 0.0 => r,
        _ => d2(at(c, "center_at"), at(c, "start_at")),
    }
}

/// Intersections of the full lines / circles carrying two sketch curves.
pub fn crossings(a: &Value, b: &Value) -> Vec<Q2> {
    if is_conic(a) || is_conic(b) {
        let (cn, other) = if is_conic(a) { (a, b) } else { (b, a) };
        if is_conic(other) {
            // two conics meet at their ends here (glyph outlines)
            return vec![];
        }
        if is_round(other) {
            let (o, r) = (at(other, "center_at"), radius(other));
            return conic_roots(cn, &|p| d2(p, o) - r);
        }
        let (p, q) = (at(other, "start_at"), at(other, "end_at"));
        let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
        let l = (dx * dx + dy * dy).sqrt().max(1e-300);
        return conic_roots(cn, &|x| ((x[0] - p[0]) * dy - (x[1] - p[1]) * dx) / l);
    }
    if !is_round(a) && !is_round(b) {
        let ([x1, y1], [x2, y2]) = (at(a, "start_at"), at(a, "end_at"));
        let ([x3, y3], [x4, y4]) = (at(b, "start_at"), at(b, "end_at"));
        let den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4);
        if den.abs() < 1e-15 {
            return vec![];
        }
        let t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den;
        return vec![[x1 + t * (x2 - x1), y1 + t * (y2 - y1)]];
    }
    let (a, b) = if is_round(a) && !is_round(b) { (b, a) } else { (a, b) };
    if !is_round(a) {
        // line a, circle b
        let (p, q) = (at(a, "start_at"), at(a, "end_at"));
        let (o, r) = (at(b, "center_at"), radius(b));
        let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
        let (fx, fy) = (p[0] - o[0], p[1] - o[1]);
        let aa = dx * dx + dy * dy;
        let bb = 2.0 * (fx * dx + fy * dy);
        let cc = fx * fx + fy * fy - r * r;
        let disc = bb * bb - 4.0 * aa * cc;
        if aa < 1e-18 || disc < -1e-12 {
            return vec![];
        }
        let disc = disc.max_py(0.0).sqrt();
        return [(-bb - disc) / (2.0 * aa), (-bb + disc) / (2.0 * aa)].iter().map(|t| [p[0] + t * dx, p[1] + t * dy]).collect();
    }
    let (o1, r1, o2, r2) = (at(a, "center_at"), radius(a), at(b, "center_at"), radius(b));
    let d = d2(o1, o2);
    if d < 1e-12 || d > r1 + r2 + 1e-9 || d < (r1 - r2).abs() - 1e-9 {
        return vec![];
    }
    let m = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
    let h = (r1 * r1 - m * m).max_py(0.0).sqrt();
    let (ux, uy) = ((o2[0] - o1[0]) / d, (o2[1] - o1[1]) / d);
    let (bx, by) = (o1[0] + m * ux, o1[1] + m * uy);
    vec![[bx - h * uy, by + h * ux], [bx + h * uy, by - h * ux]]
}

/// A SolidCraft profile loop (curve ids, in loop order) as a 2D polygon.
/// A profile may use only part of a curve, so each curve is cut between its
/// junctions with its neighbours in the loop; for a piece of a full circle
/// the way round is the one that gives the profile's `area`.
pub fn profile_poly(ids: &[String], curves: &IndexMap<String, Value>, n: usize, area: Option<f64>) -> Option<Poly> {
    let cs: Vec<&Value> = ids.iter().map(|i| curves.get(i)).collect::<Option<Vec<_>>>()?;
    if cs.is_empty() || cs.iter().any(|c| c.get("start_at").is_none() && ty(c) != "circle") {
        return None;
    }
    if cs.len() == 1 {
        let c = cs[0];
        if !is_round(c) {
            return None;
        }
        let (o, r) = (at(c, "center_at"), radius(c));
        return Some(
            (0..4 * n)
                .map(|k| {
                    let t = 2.0 * PI * k as f64 / (4 * n) as f64;
                    [o[0] + r * t.cos(), o[1] + r * t.sin()]
                })
                .collect(),
        );
    }
    let m = cs.len();
    let mut junction: Vec<Q2> = Vec::new();
    for i in 0..m {
        let (a, b) = (cs[i], cs[(i + 1) % m]);
        let mut cand: Vec<Q2> = Vec::new();
        for c in [a, b] {
            for k in ["start_at", "end_at"] {
                if super::util::truthy(c.get(k)) {
                    if let Some(p) = c.get(k).and_then(q2) {
                        cand.push(p);
                    }
                }
            }
        }
        cand.extend(crossings(a, b));
        cand.retain(|p| on_curve(*p, a, 1e-6) && on_curve(*p, b, 1e-6));
        if cand.is_empty() {
            return None;
        }
        if let Some(last) = junction.last().copied() {
            if cand.len() > 1 {
                cand.sort_by(|p, q| (-d2(*p, last)).total_cmp(&(-d2(*q, last))));
            }
        }
        junction.push(cand[0]);
    }
    let free: Vec<usize> = (0..m).filter(|i| ty(cs[(i + 1) % m]) == "circle").collect();
    let mut best: Option<(f64, Poly)> = None;
    for mask in 0..(1usize << free.len().min(6)) {
        let mut pts: Poly = Vec::new();
        for i in 0..m {
            let c = cs[(i + 1) % m];
            let (p0, p1) = (junction[i], junction[(i + 1) % m]);
            if ty(c) == "conic" && has(c, "apex_at") {
                // a rational quadratic from start to end about its apex,
                // weight rho / (1 - rho) (text glyphs are drawn with these)
                // only the piece between this loop's junctions on it
                let (t0, t1) = (conic_param(c, p0), conic_param(c, p1));
                pts.push(p0);
                for k in 1..n {
                    pts.push(conic_at(c, t0 + (t1 - t0) * k as f64 / n as f64));
                }
                continue;
            }
            if !is_round(c) {
                pts.push(p0);
                continue;
            }
            let (o, r) = (at(c, "center_at"), radius(c));
            let u0 = (p0[1] - o[1]).atan2(p0[0] - o[0]);
            let u1 = (p1[1] - o[1]).atan2(p1[0] - o[0]);
            let mut ccw = u1 - u0;
            while ccw <= 1e-12 {
                ccw += 2.0 * PI;
            }
            let sweep = if ty(c) == "circle" {
                let k = free.iter().position(|x| *x == i).unwrap();
                if k >= usize::BITS as usize || (mask >> k) & 1 == 0 {
                    ccw
                } else {
                    ccw - 2.0 * PI
                }
            } else if arc_has(c, u0 + ccw / 2.0, 1e-6) {
                ccw
            } else {
                ccw - 2.0 * PI
            };
            for k in 0..n {
                let t = u0 + sweep * k as f64 / n as f64;
                pts.push([o[0] + r * t.cos(), o[1] + r * t.sin()]);
            }
        }
        if area.is_none() || free.is_empty() {
            return Some(pts);
        }
        let err = (polys_area(&[pts.clone()]) - area.unwrap()).abs();
        if best.as_ref().map(|b| err < b.0).unwrap_or(true) {
            best = Some((err, pts));
        }
    }
    best.map(|b| b.1)
}

/// (centre, unit normal, radius) of the circle through three points.
pub fn circle3(a: P3, b: P3, c: P3) -> Option<(P3, P3, f64)> {
    let (ab, ac) = (sub(b, a), sub(c, a));
    let n = cross(ab, ac);
    let nn = dot(n, n);
    if nn < 1e-18 {
        return None;
    }
    let t = add(mul(cross(n, ab), dot(ac, ac)), mul(cross(ac, n), dot(ab, ab)));
    let ctr = add(a, mul(t, 1.0 / (2.0 * nn)));
    Some((ctr, unit(n), norm(sub(a, ctr))))
}

/// Two unit axes spanning the plane with normal n.
pub fn plane_axes(n: P3) -> (P3, P3) {
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let x = unit(cross(a, n));
    (x, cross(n, x))
}

pub fn body_polys(faces: &[std::rc::Rc<Face>], to2: &dyn Fn(P3) -> Q2, n: usize) -> Vec<Poly> {
    faces.iter().flat_map(|f| face_loops_2d(f, to2, n)).collect()
}

/// Split an edge name into its two face names at the top-level separator
/// (face names can nest '|' inside brackets).
pub fn split_top(name: &str, sep: char) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    for ch in name.chars() {
        if ch == '(' || ch == '[' {
            depth += 1;
        } else if ch == ')' || ch == ']' {
            depth -= 1;
        }
        if ch == sep && depth == 0 {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(ch);
        }
    }
    out.push(cur);
    out
}

/// Drop a trailing '~N' edge-instance suffix (not one inside brackets).
pub fn strip_index(face_name: &str) -> String {
    let cs: Vec<char> = face_name.chars().collect();
    let mut depth = 0i32;
    for i in (0..cs.len()).rev() {
        let ch = cs[i];
        if ch == ')' || ch == ']' {
            depth += 1;
        } else if ch == '(' || ch == '[' {
            depth -= 1;
        } else if ch == '~' && depth == 0 {
            return cs[..i].iter().collect();
        }
    }
    face_name.to_string()
}

/// Vertices of a face set, plus arc centres; a full circle's seam point is
/// arbitrary, so only its centre counts.
pub fn key_points(faces: &[std::rc::Rc<Face>]) -> Vec<P3> {
    let mut out = Vec::new();
    for f in faces {
        for lp in &f.loops {
            for (e, _) in lp {
                let circ = e.curve.as_ref().map(|c| c.kind == "circle").unwrap_or(false);
                if circ {
                    out.push(e.curve.as_ref().unwrap().point.unwrap());
                }
                if !(circ && norm(sub(e.start, e.end)) < 1e-9) {
                    out.push(e.start);
                    out.push(e.end);
                }
            }
        }
    }
    out
}

pub fn reflect_bbox(bb: &BBox, n: P3, dd: f64) -> BBox {
    let mut pts = Vec::new();
    for x in [bb[0].0, bb[0].1] {
        for y in [bb[1].0, bb[1].1] {
            for z in [bb[2].0, bb[2].1] {
                let p = [x, y, z];
                let k = 2.0 * (dot(n, p) - dd);
                pts.push(sub(p, mul(n, k)));
            }
        }
    }
    [0, 1, 2].map(|i| {
        let v: Vec<f64> = pts.iter().map(|p| p[i]).collect();
        (round(pymin(&v), 6), round(pymax(&v), 6))
    })
}

pub fn union_bbox(a: &BBox, b: &BBox) -> BBox {
    [0, 1, 2].map(|i| (a[i].0.min_py(b[i].0), a[i].1.max_py(b[i].1)))
}

pub fn bbox_eq(a: &BBox, b: &BBox, tol: f64) -> bool {
    (0..3).all(|i| (a[i].0 - b[i].0).abs() < tol && (a[i].1 - b[i].1).abs() < tol)
}

pub fn mag(expr: &str) -> String {
    let e = expr.trim();
    match e.strip_prefix('-') {
        Some(r) => r.trim().to_string(),
        None => e.to_string(),
    }
}

/// An expression as Fusion holds it, sign included ("-0.1 mm").
pub fn signed(expr: &str) -> String {
    expr.trim().to_string()
}

pub fn num(expr: &str) -> f64 {
    use once_cell::sync::Lazy;
    static RE: Lazy<regex::Regex> = Lazy::new(|| regex::Regex::new(r"^\s*-?([\d.]+)\s*mm").unwrap());
    RE.captures(expr).and_then(|m| pyfmt::py_float(m.get(1).unwrap().as_str())).unwrap_or(0.0)
}

/// Python truthiness of a JSON value.
pub fn truthy(v: Option<&Value>) -> bool {
    match v {
        None | Some(Value::Null) => false,
        Some(Value::Bool(b)) => *b,
        Some(Value::String(s)) => !s.is_empty(),
        Some(Value::Array(a)) => !a.is_empty(),
        Some(Value::Object(o)) => !o.is_empty(),
        Some(Value::Number(n)) => n.as_f64().map(|f| f != 0.0).unwrap_or(true),
    }
}

/// A frame from an origin and an x direction in a plane with normal n.
pub fn frame_on(o: P3, x: P3, n: P3) -> Frame {
    Frame::new(o, x, cross(n, x))
}
