//! Vector helpers and curve evaluation shared by the decoders and replay.

use std::f64::consts::PI;

use crate::sab::{Body, Curve, Edge, Face, P3};

/// `sum(x * y ...)` as Python computes it
pub fn dot(a: P3, b: P3) -> f64 {
    crate::pyfmt::sum([a[0] * b[0], a[1] * b[1], a[2] * b[2]])
}
pub fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn mul(a: P3, k: f64) -> P3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
pub fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}
pub fn unit(a: P3) -> P3 {
    let n = norm(a);
    if n != 0.0 {
        // x / n (not x * (1 / n): the last bit differs)
        a.map(|x| x / n)
    } else {
        a
    }
}
/// `math.dist`
pub fn dist(a: P3, b: P3) -> f64 {
    crate::pyfmt::dist(&a, &b)
}

/// Every vertex of a body, and four points round each full circle edge.
pub fn body_points(b: &Body) -> Vec<P3> {
    faces_points(&b.faces)
}

/// `body_points` of a set of faces.
pub fn faces_points(faces: &[std::rc::Rc<crate::sab::Face>]) -> Vec<P3> {
    let mut pts = Vec::new();
    for f in faces {
        for lp in &f.loops {
            for (e, _) in lp {
                pts.push(e.start);
                pts.push(e.end);
                if let Some(c) = &e.curve {
                    if c.kind == "circle" && e.start == e.end {
                        let (cp, r) = (c.point.unwrap(), c.radius().unwrap());
                        let n = unit(c.dir.unwrap());
                        let a = unit(c.major.unwrap());
                        let bb = cross(n, a);
                        for k in 0..4 {
                            let t = k as f64 * PI / 2.0;
                            pts.push(add(cp, add(mul(a, r * t.cos()), mul(bb, r * t.sin()))));
                        }
                    }
                }
            }
        }
    }
    pts
}

pub fn bbox(points: &[P3]) -> [(f64, f64); 3] {
    [0, 1, 2].map(|i| {
        let lo = points.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let hi = points.iter().map(|p| p[i]).fold(f64::NEG_INFINITY, f64::max);
        (lo, hi)
    })
}

/// (unit outward normal, offset) of a planar face.
pub fn face_plane(face: &Face) -> (P3, f64) {
    let s = face.surface.as_ref().unwrap();
    let mut n = unit(s.normal.unwrap());
    if face.reversed {
        n = mul(n, -1.0);
    }
    (n, dot(n, s.point.unwrap()))
}

/// De Boor evaluation of a (rational) B-spline curve at u.
pub fn bspline_point(degree: usize, knots: &[f64], poles: &[P3], weights: Option<&[f64]>, u: f64) -> P3 {
    let p = degree;
    let n = poles.len();
    let w = |j: usize| weights.map(|w| w[j]).unwrap_or(1.0);
    let u = u.max(knots[p]).min(knots[n]);
    let k = (p..n).find(|&i| knots[i] <= u && u < knots[i + 1]).unwrap_or(n - 1);
    let mut d: Vec<[f64; 4]> = (k - p..=k)
        .map(|j| {
            let wj = w(j);
            [poles[j][0] * wj, poles[j][1] * wj, poles[j][2] * wj, wj]
        })
        .collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let den = knots[i + p - r + 1] - knots[i];
            let a = if den == 0.0 { 0.0 } else { (u - knots[i]) / den };
            let (x, y) = (d[j - 1], d[j]);
            d[j] = [0, 1, 2, 3].map(|q| (1.0 - a) * x[q] + a * y[q]);
        }
    }
    let h = d[p];
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

pub fn curve_point(c: &Curve, u: f64) -> P3 {
    bspline_point(c.degree, &c.knots, &c.poles, c.weights.as_deref(), u)
}

/// Polyline of an edge (lines: its two ends; arcs and splines: sampled).
pub fn arc_points(e: &Edge, n: usize) -> Vec<P3> {
    let Some(c) = &e.curve else { return vec![e.start, e.end] };
    if c.kind == "spline" && !c.poles.is_empty() {
        return spline_edge_points(e, n.max(64));
    }
    if !(c.kind == "circle" || c.kind == "ellipse") || c.major.is_none() {
        return vec![e.start, e.end];
    }
    let ax = unit(c.major.unwrap());
    let r = c.radius().unwrap();
    let nn = unit(c.dir.unwrap());
    let by = mul(cross(nn, ax), c.ratio);
    let (t0, mut t1) = e.params;
    if (t1 - t0).abs() < 1e-12 {
        t1 = t0 + 2.0 * PI;
    }
    let mut out: Vec<P3> = (0..=n)
        .map(|k| {
            let t = t0 + (t1 - t0) * k as f64 / n as f64;
            add(c.point.unwrap(), add(mul(ax, r * t.cos()), mul(by, r * t.sin())))
        })
        .collect();
    if e.sense_reversed {
        out.reverse();
    }
    out
}

/// The part of a spline edge's curve between its vertices, sampled.
fn spline_edge_points(e: &Edge, n: usize) -> Vec<P3> {
    let c = e.curve.as_ref().unwrap();
    let (lo, hi) = (c.knots[c.degree], c.knots[c.poles.len()]);
    let m = 8 * n;
    let pts: Vec<P3> = (0..=m).map(|k| curve_point(c, lo + (hi - lo) * k as f64 / m as f64)).collect();
    let nearest = |q: P3| (0..pts.len()).min_by(|&i, &j| dist(pts[i], q).total_cmp(&dist(pts[j], q))).unwrap();
    let (ia, ib) = (nearest(e.start), nearest(e.end));
    let mut seg: Vec<P3> = pts[ia.min(ib)..=ia.max(ib)].to_vec();
    if ia > ib {
        seg.reverse();
    }
    let step = (seg.len() / n).max(1);
    let mut out = vec![e.start];
    // seg[step:-1:step]
    let mut i = step;
    while i + 1 < seg.len() {
        out.push(seg[i]);
        i += step;
    }
    out.push(e.end);
    out
}

pub fn arc_mid(e: &Edge) -> P3 {
    arc_points(e, 2)[1]
}

/// A plane frame: origin, unit x and y, normal (mm).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Frame {
    pub o: P3,
    pub x: P3,
    pub y: P3,
    pub n: P3,
}

impl Frame {
    pub fn new(origin: P3, x: P3, y: P3) -> Frame {
        let (x, y) = (unit(x), unit(y));
        Frame { o: origin, x, y, n: cross(x, y) }
    }

    pub fn to2(&self, p: P3) -> [f64; 2] {
        let q = sub(p, self.o);
        [dot(q, self.x), dot(q, self.y)]
    }

    pub fn to3(&self, uv: [f64; 2]) -> P3 {
        add(self.o, add(mul(self.x, uv[0]), mul(self.y, uv[1])))
    }
}
