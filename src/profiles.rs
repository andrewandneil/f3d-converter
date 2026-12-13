//! Fusion extrude/revolve profile selections, as stored in the design.
//!
//! A feature's profile input is a pick record (the sketch's id as text and a
//! GUID) followed by a record holding the picked regions:
//!
//! ```text
//! [00 00 01][u64 pick id][00 00]
//! [u32 n] n x selected profile:
//!     loops                      its boundary
//!     [u32 m] m x loops          the elementary sketch regions it covers
//! loops:  [u32 loops] loops x ([u32 curves] curves x entry, [u8 outer])
//! entry:  [u32 3][u64 crv_primary_id][u64 split partner id]
//!         [u32 reversed][u32][u32][u64 0]                    (40 bytes)
//! ```
//!
//! Curves are named by their `crv_primary_id`, not their entity id.

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::geom::bspline_point;
use crate::sketchdb::{arc_point, dist, Curve, P2};

#[derive(Debug, Clone)]
pub struct LoopCurve {
    /// crv_primary_id of the sketch curve
    pub pid: u64,
    /// second id (a curve this piece is split by), 0 if none
    pub partner: u64,
    pub reversed: bool,
}

#[derive(Debug, Clone)]
pub struct Loop {
    pub curves: Vec<LoopCurve>,
    pub outer: bool,
}

#[derive(Debug, Clone, Default)]
pub struct Profile {
    pub loops: Vec<Loop>,
    /// elementary regions (Profiles)
    pub regions: Vec<Profile>,
}

/// -> (pick id, selected profiles) or None.
pub fn parse_profiles(r: &[u8]) -> Option<(u64, Vec<Profile>)> {
    if r.len() < 36 || &r[19..22] != b"\x00\x00\x01" {
        return None;
    }
    let pick = u64::from_le_bytes(r[22..30].try_into().ok()?);
    let mut q = 32usize;
    let u32_ = |q: &mut usize| -> Option<u32> {
        let v = u32::from_le_bytes(r.get(*q..*q + 4)?.try_into().ok()?);
        *q += 4;
        Some(v)
    };
    fn loops(r: &[u8], q: &mut usize, u32_: &dyn Fn(&mut usize) -> Option<u32>) -> Option<Profile> {
        let mut pr = Profile::default();
        let nl = u32_(q)?;
        if nl > 1000 {
            return None;
        }
        for _ in 0..nl {
            let nc = u32_(q)?;
            if nc > 10000 {
                return None;
            }
            let mut cs = Vec::new();
            for _ in 0..nc {
                let b = r.get(*q..*q + 24)?;
                let t = u32::from_le_bytes(b[0..4].try_into().ok()?);
                let pid = u64::from_le_bytes(b[4..12].try_into().ok()?);
                let sec = u64::from_le_bytes(b[12..20].try_into().ok()?);
                let rev = u32::from_le_bytes(b[20..24].try_into().ok()?);
                if t != 3 {
                    return None;
                }
                cs.push(LoopCurve { pid, partner: sec, reversed: rev == 1 });
                *q += 40;
            }
            let outer = *r.get(*q)? == 1;
            pr.loops.push(Loop { curves: cs, outer });
            *q += 1;
        }
        Some(pr)
    }
    let mut tops = Vec::new();
    let n = u32_(&mut q)?;
    for _ in 0..n {
        let mut top = loops(r, &mut q, &u32_)?;
        let m = u32_(&mut q)?;
        for _ in 0..m {
            top.regions.push(loops(r, &mut q, &u32_)?);
        }
        tops.push(top);
    }
    if q != r.len() {
        return None;
    }
    Some((pick, tops))
}

// --- geometry ----------------------------------------------------------------

pub fn ellipse_point(c: &Curve, t: f64) -> P2 {
    let (ux, uy) = c.xdir;
    let (vx, vy) = c.minor_dir;
    (
        c.c.0 + c.radius * t.cos() * ux + c.minor * t.sin() * vx,
        c.c.1 + c.radius * t.cos() * uy + c.minor * t.sin() * vy,
    )
}

/// Densely sampled points of a Fusion sketch curve in its own direction.
pub fn curve_pts(c: &Curve, n: usize) -> Option<Vec<P2>> {
    match c.kind.as_str() {
        "line" => Some(vec![c.p0, c.p1]),
        "arc" | "circle" => {
            let sw = if c.kind == "arc" { c.sweep } else { 2.0 * PI };
            let k = 4usize.max((n as f64 * sw.abs() / (2.0 * PI)) as usize + 1);
            Some((0..=k).map(|i| arc_point(c, c.a0 + sw * i as f64 / k as f64)).collect())
        }
        "ellipse" => {
            let sw = c.sweep;
            let k = 8usize.max((2.0 * n as f64 * sw.abs() / (2.0 * PI)) as usize + 1);
            Some((0..=k).map(|i| ellipse_point(c, c.a0 + sw * i as f64 / k as f64)).collect())
        }
        "spline" => {
            let poles: Vec<[f64; 3]> = c.poles.iter().map(|&(x, y)| [x, y, 0.0]).collect();
            let (u0, u1) = (c.knots[c.degree], c.knots[c.poles.len()]);
            let k = 16usize.max(n * 2);
            Some(
                (0..=k)
                    .map(|i| {
                        let p = bspline_point(c.degree, &c.knots, &poles, c.weights.as_deref(), u0 + (u1 - u0) * i as f64 / k as f64);
                        (p[0], p[1])
                    })
                    .collect(),
            )
        }
        _ => None,
    }
}

fn nearest_idx(pts: &[P2], p: P2) -> usize {
    (0..pts.len()).min_by(|&i, &j| dist(pts[i], p).total_cmp(&dist(pts[j], p))).unwrap()
}

/// The loop as a closed 2D polygon (sketch coords, mm), or None. Each curve
/// is clipped between its junctions with its loop neighbours (a curve may be
/// used only in part, between crossings).
pub fn loop_polygon(lp: &Loop, by_pid: &HashMap<u64, &Curve>, n: usize) -> Option<Vec<P2>> {
    let mut curves: Vec<&Curve> = lp.curves.iter().map(|lc| by_pid.get(&lc.pid).copied()).collect::<Option<_>>()?;
    if curves.is_empty() {
        return None;
    }
    let mut lcs: Vec<LoopCurve> = lp.curves.clone();
    let m = curves.len();
    if m > 2 && !(0..m).all(|i| meets(curves[i], curves[(i + 1) % m])) {
        // not stored in chain order: chain them by where they meet
        if let Some(order) = chain(&curves) {
            lcs = order.iter().map(|&i| lp.curves[i].clone()).collect();
            curves = order.iter().map(|&i| curves[i]).collect();
        }
    }
    if m == 1 {
        let pts = curve_pts(curves[0], n * 2)?;
        return Some(pts[..pts.len() - 1].to_vec());
    }
    let mut samples = Vec::new();
    for c in &curves {
        let mut pts = curve_pts(c, n * 4)?;
        if c.kind == "circle" {
            pts.pop();
        }
        samples.push(pts);
    }
    // junction between curve i and i+1: closest pair of sample points,
    // refined by exact intersection where they do not meet
    let mut junction = Vec::new();
    for i in 0..m {
        let (a, b) = (&samples[i], &samples[(i + 1) % m]);
        let ends = |s: &Vec<P2>, c: &Curve| -> Vec<P2> {
            if c.kind != "circle" {
                vec![s[0], *s.last().unwrap()]
            } else {
                s.clone()
            }
        };
        let mut best: Option<(f64, P2)> = None;
        for p in ends(a, curves[i]) {
            for q in ends(b, curves[(i + 1) % m]) {
                let d = dist(p, q);
                if best.is_none() || d < best.unwrap().0 {
                    best = Some((d, p));
                }
            }
        }
        let mut best = best.unwrap();
        if best.0 > 1e-3 {
            let x = intersect(curves[i], curves[(i + 1) % m]);
            if !x.is_empty() {
                let key = |p: &P2| a.iter().map(|s| dist(*p, *s)).fold(f64::INFINITY, f64::min);
                let pick = x.iter().copied().min_by(|p, q| key(p).total_cmp(&key(q))).unwrap();
                best = (0.0, pick);
            }
        }
        junction.push(best.1);
    }
    let mut poly = Vec::new();
    for i in 0..m {
        let c = curves[i];
        let p0 = junction[(i + m - 1) % m];
        let p1 = junction[i];
        let pts = &samples[i];
        if c.kind == "line" {
            poly.push(p0);
            continue;
        }
        let (i0, i1) = (nearest_idx(pts, p0), nearest_idx(pts, p1));
        let seg: Vec<P2> = if c.kind == "circle" {
            let k = pts.len() as i64;
            let (a0, a1) = (i0 as i64, i1 as i64);
            if lcs[i].reversed {
                (0..=((a0 - a1).rem_euclid(k))).map(|j| pts[((a0 - j).rem_euclid(k)) as usize]).collect()
            } else {
                (0..=((a1 - a0).rem_euclid(k))).map(|j| pts[((a0 + j).rem_euclid(k)) as usize]).collect()
            }
        } else if i0 <= i1 {
            pts[i0..=i1].to_vec()
        } else {
            let mut s = pts[i1..=i0].to_vec();
            s.reverse();
            s
        };
        poly.push(p0);
        if seg.len() > 2 {
            poly.extend_from_slice(&seg[1..seg.len() - 1]);
        }
    }
    Some(poly)
}

fn on_curve(c: &Curve, p: P2, tol: f64) -> bool {
    match c.kind.as_str() {
        "line" => {
            let ((x1, y1), (x2, y2)) = (c.p0, c.p1);
            let (dx, dy) = (x2 - x1, y2 - y1);
            let l2 = dx * dx + dy * dy;
            if l2 == 0.0 {
                return false;
            }
            let t = ((p.0 - x1) * dx + (p.1 - y1) * dy) / l2;
            let l = l2.sqrt();
            -tol / l <= t && t <= 1.0 + tol / l && ((p.0 - x1) * dy - (p.1 - y1) * dx).abs() / l < tol
        }
        "arc" | "circle" => {
            if (dist(p, c.c) - c.radius).abs() > tol {
                return false;
            }
            if c.kind == "circle" {
                return true;
            }
            let pts = curve_pts(c, 96).unwrap();
            pts.iter().map(|q| dist(p, *q)).fold(f64::INFINITY, f64::min) < tol.max(c.radius * c.sweep.abs() / 96.0)
        }
        _ => match curve_pts(c, 96) {
            Some(pts) if !pts.is_empty() => pts.iter().map(|q| dist(p, *q)).fold(f64::INFINITY, f64::min) < 0.05,
            _ => false,
        },
    }
}

/// Whether two loop curves touch: a shared end, or a crossing on both.
fn meets(a: &Curve, b: &Curve) -> bool {
    let tol = 1e-3;
    let (ea, eb) = (ends(a), ends(b));
    if ea.iter().any(|p| eb.iter().any(|q| dist(*p, *q) < tol)) {
        return true;
    }
    intersect(a, b).into_iter().any(|x| on_curve(a, x, 1e-3) && on_curve(b, x, 1e-3))
}

fn ends(c: &Curve) -> Vec<P2> {
    if c.kind == "circle" {
        return vec![];
    }
    match curve_pts(c, 8) {
        Some(p) if !p.is_empty() => vec![p[0], *p.last().unwrap()],
        _ => vec![],
    }
}

/// An order of the curves in which each meets the next (a closed cycle).
fn chain(curves: &[&Curve]) -> Option<Vec<usize>> {
    let m = curves.len();
    if m > 12 {
        return None;
    }
    let adj: Vec<Vec<usize>> = (0..m).map(|i| (0..m).filter(|&j| j != i && meets(curves[i], curves[j])).collect()).collect();
    fn walk(path: &mut Vec<usize>, seen: &mut Vec<bool>, adj: &[Vec<usize>], m: usize) -> bool {
        if path.len() == m {
            return adj[*path.last().unwrap()].contains(&path[0]);
        }
        let last = *path.last().unwrap();
        for &j in &adj[last] {
            if !seen[j] {
                path.push(j);
                seen[j] = true;
                if walk(path, seen, adj, m) {
                    return true;
                }
                path.pop();
                seen[j] = false;
            }
        }
        false
    }
    let mut path = vec![0];
    let mut seen = vec![false; m];
    seen[0] = true;
    if walk(&mut path, &mut seen, &adj, m) {
        Some(path)
    } else {
        None
    }
}

/// Intersections of two curves (line/arc/circle), as sketch points.
pub fn intersect(a: &Curve, b: &Curve) -> Vec<P2> {
    let circ = |c: &Curve| c.kind == "arc" || c.kind == "circle";
    if a.kind == "line" && b.kind == "line" {
        let ((x1, y1), (x2, y2)) = (a.p0, a.p1);
        let ((x3, y3), (x4, y4)) = (b.p0, b.p1);
        let d = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4);
        if d.abs() < 1e-12 {
            return vec![];
        }
        let t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / d;
        return vec![(x1 + t * (x2 - x1), y1 + t * (y2 - y1))];
    }
    if (a.kind == "line" && circ(b)) || (b.kind == "line" && circ(a)) {
        let (ln, c) = if a.kind == "line" { (a, b) } else { (b, a) };
        let ((x1, y1), (x2, y2)) = (ln.p0, ln.p1);
        let (dx, dy) = (x2 - x1, y2 - y1);
        let (fx, fy) = (x1 - c.c.0, y1 - c.c.1);
        let aa = dx * dx + dy * dy;
        let bb = 2.0 * (fx * dx + fy * dy);
        let cc = fx * fx + fy * fy - c.radius * c.radius;
        let disc = bb * bb - 4.0 * aa * cc;
        if disc < -1e-9 || aa == 0.0 {
            return vec![];
        }
        let s = disc.max(0.0).sqrt();
        return [(-bb - s) / (2.0 * aa), (-bb + s) / (2.0 * aa)].iter().map(|t| (x1 + t * dx, y1 + t * dy)).collect();
    }
    if circ(a) && circ(b) {
        let ((x0, y0), r0) = (a.c, a.radius);
        let ((x1, y1), r1) = (b.c, b.radius);
        let d = dist(a.c, b.c);
        if d < 1e-12 || d > r0 + r1 + 1e-9 || d < (r0 - r1).abs() - 1e-9 {
            return vec![];
        }
        let aa = (r0 * r0 - r1 * r1 + d * d) / (2.0 * d);
        let h = (r0 * r0 - aa * aa).max(0.0).sqrt();
        let (xm, ym) = (x0 + aa * (x1 - x0) / d, y0 + aa * (y1 - y0) / d);
        return vec![(xm + h * (y1 - y0) / d, ym - h * (x1 - x0) / d), (xm - h * (y1 - y0) / d, ym + h * (x1 - x0) / d)];
    }
    vec![]
}

pub fn poly_area(poly: &[P2]) -> f64 {
    let n = poly.len();
    0.5 * crate::pyfmt::sum((0..n).map(|i| poly[i].0 * poly[(i + 1) % n].1 - poly[(i + 1) % n].0 * poly[i].1))
}

/// [(polygon, outer)] for a profile, or None if any loop fails.
pub fn profile_polys(pr: &Profile, by_pid: &HashMap<u64, &Curve>) -> Option<Vec<(Vec<P2>, bool)>> {
    let mut out = Vec::new();
    for lp in &pr.loops {
        let p = loop_polygon(lp, by_pid, 24)?;
        if p.len() < 3 {
            return None;
        }
        out.push((p, lp.outer));
    }
    Some(out)
}
