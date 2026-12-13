//! Sketches and extrudes.

use std::collections::{BTreeSet, HashMap, HashSet};
use std::rc::Rc;

use indexmap::IndexMap;
use serde_json::{json, Map, Value};

use super::*;
use crate::fusion::Feature;
use crate::geom::{body_points, dot, mul, norm, sub, unit, Frame};
use crate::pyfmt::{self, fmt_g, round};
use crate::sab::{Body, Face, P3};
use crate::sketch_emit::{cut, SketchEmitter};
use crate::sketchdb::Curve;

/// Fusion's profile: a body's faces (each its own loops), or one loop set.
pub type Faces2 = Vec<Vec<Poly>>;

fn sorted2(a: Q2, b: Q2, k: i32) -> Vec<[u64; 2]> {
    let mut v = vec![[(round(a[0], k) + 0.0).to_bits(), (round(a[1], k) + 0.0).to_bits()], [(round(b[0], k) + 0.0).to_bits(), (round(b[1], k) + 0.0).to_bits()]];
    // tuples of floats sort by value, not bits
    v.sort_by(|x, y| {
        let (x0, x1, y0, y1) = (f64::from_bits(x[0]), f64::from_bits(x[1]), f64::from_bits(y[0]), f64::from_bits(y[1]));
        x0.total_cmp(&y0).then(x1.total_cmp(&y1))
    });
    v
}

fn area_of(pr: &Value) -> f64 {
    pr.get("area_mm2").and_then(|a| a.as_f64()).unwrap_or(0.0)
}

fn str_list(v: Option<&Value>) -> Vec<String> {
    v.and_then(|x| x.as_array()).map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_string)).collect()).unwrap_or_default()
}

/// A hole's curve list: a list, or a dict with "curves".
/// A point inside a profile that is a ring between two concentric circles
/// less than 0.01 mm apart, and points around the ring's middle.
fn sliver_ring_point(pr: &Value, curves: &IndexMap<String, Value>) -> Option<(Q2, Vec<Q2>)> {
    let outer = str_list(pr.get("curves"));
    let holes: Vec<Vec<String>> = pr.get("holes").and_then(|h| h.as_array()).into_iter().flatten().map(hole_curves).collect();
    if outer.len() != 1 || holes.len() != 1 || holes[0].len() != 1 {
        return None;
    }
    let circ = |id: &String| -> Option<(Q2, f64)> {
        let c = curves.get(id).filter(|c| c.get("type").and_then(|t| t.as_str()) == Some("circle"))?;
        let ca = c.get("center_at")?.as_array()?;
        Some(([ca.first()?.as_f64()?, ca.get(1)?.as_f64()?], c.get("radius")?.as_f64()?))
    };
    let (c1, r1) = circ(&outer[0])?;
    let (c2, r2) = circ(&holes[0][0])?;
    if (c1[0] - c2[0]).hypot(c1[1] - c2[1]) > 1e-6 || (r1 - r2).abs() > 1e-2 || r1 <= r2 {
        return None;
    }
    let r = (r1 + r2) / 2.0;
    let around = (0..16).map(|i| {
        let a = i as f64 * std::f64::consts::PI / 8.0;
        [c1[0] + r * a.cos(), c1[1] + r * a.sin()]
    });
    Some(([c1[0] + r, c1[1]], around.collect()))
}

/// Distance from a point to the nearest edge of polygons.
fn poly_dist(p: Q2, polys: &[Poly]) -> f64 {
    let mut best = f64::INFINITY;
    for poly in polys {
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 0.0 { (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
            best = best.min((p[0] - a[0] - t * dx).hypot(p[1] - a[1] - t * dy));
        }
    }
    best
}

fn hole_curves(h: &Value) -> Vec<String> {
    if h.is_array() {
        str_list(Some(h))
    } else {
        str_list(h.get("curves"))
    }
}

impl Replay {
    // -- sketches --------------------------------------------------------------------

    /// Find the Fusion sketch frame mapping region-set coords to world.
    fn region_frame(regions: &Body, profile: &Body, n: P3, dd: f64) -> Option<Frame> {
        let o = mul(n, dd);
        let prof = key_points(&profile.faces);
        let reg = key_points(&regions.faces);
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
        for u in axes {
            if dot(u, n).abs() > 1e-9 {
                continue;
            }
            for v in [crate::geom::cross(n, u), crate::geom::cross(u, n)] {
                let fr = Frame::new(o, u, v);
                let world: Vec<P3> = reg.iter().map(|p| fr.to3([p[0], p[1]])).collect();
                if prof.iter().all(|q| {
                    let d: Vec<f64> = world.iter().map(|w| norm(sub(*q, *w))).collect();
                    !d.is_empty() && pymin(&d) < 1e-5
                }) {
                    return Some(fr);
                }
            }
        }
        None
    }

    pub fn sketch(&mut self, f: &Feature) -> R {
        let Some(sid) = f.sketch else {
            self.warn(format!("{}: no cached profile; sketch skipped", f.name()));
            return Ok(());
        };
        let dz = self.dz.clone();
        let fsk = dz.sketches.get(&sid);
        if let Some(fsk) = fsk.filter(|s| !s.curves.is_empty()) {
            let n = fsk.normal();
            let dd = dot(n, fsk.to_world((0.0, 0.0)));
            if let Some((cn, cd)) = self.sketch_plane.get(&sid).copied() {
                if (dot(cn, n).abs() - 1.0).abs() > 1e-6 || (dot(cn, n) * cd - dd).abs() > TOL {
                    self.warn(format!("{}: sketch plane differs from cache", f.name()));
                }
            }
            self.sketch_plane.insert(sid, (n, dd));
        }
        let Some((n, dd)) = self.sketch_plane.get(&sid).copied() else {
            self.warn(format!("{}: no cached profile; sketch skipped", f.name()));
            return Ok(());
        };
        let name = f.name();
        self.free_name(&name);
        let hit = self.coplanar_face(n, dd, None, true);
        let named = |k: &([i64; 3], [i64; 3], [i64; 3])| -> Option<&'static str> {
            match k {
                ([0, 0, 1], [1, 0, 0], [0, 1, 0]) => Some("XY"),
                ([0, 1, 0], [1, 0, 0], [0, 0, -1]) => Some("XZ"),
                ([1, 0, 0], [0, 1, 0], [0, 0, 1]) => Some("YZ"),
                _ => None,
            }
        };
        if let Some((pt, body, idx)) = hit {
            self.cmd("sketch.create", json!({"plane": {"face": pt, "body": body, "index": idx}, "name": name, "project_edges": false}))?;
        } else if let Some(fsk) = fsk {
            let (ex, ey) = fsk.axes();
            let ri = |v: P3| v.map(|x| x.round_ties_even() as i64);
            let key = (ri(n), ri(ex), ri(ey));
            let exact = n.iter().chain(ex.iter()).chain(ey.iter()).all(|a| (a - a.round_ties_even()).abs() < 1e-12);
            let o = fsk.to_world((0.0, 0.0));
            match named(&key) {
                Some(pl) if exact && norm(o) < 1e-9 => {
                    self.cmd("sketch.create", json!({"plane": pl, "name": name}))?;
                }
                _ => {
                    self.cmd("sketch.create", json!({"plane": {"origin": o, "x_dir": ex, "y_dir": ey}, "name": name}))?;
                }
            }
        } else if (n[2].abs() - 1.0).abs() < 1e-9 && dd.abs() < TOL && n[2] > 0.0 {
            self.cmd("sketch.create", json!({"plane": "XY", "name": name}))?;
        } else {
            let o = mul(n, dd);
            let u = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let u = unit(sub(u, mul(n, dot(u, n))));
            let v = crate::geom::cross(n, u);
            self.cmd("sketch.create", json!({"plane": {"origin": o, "x_dir": u, "y_dir": v}, "name": name}))?;
        }
        let got = self.cmd("timeline.inspect", json!({"feature": name}))?;
        let mut pl = got.get("definition").and_then(|d| d.get("plane")).cloned().ok_or("'plane'")?;
        if let Some(inner) = pl.get("plane").cloned() {
            if pl.is_object() {
                pl = inner;
            }
        }
        let std_axes = |s: &str| -> Option<(P3, P3)> {
            match s {
                "XY" => Some(([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])),
                "XZ" => Some(([1.0, 0.0, 0.0], [0.0, 0.0, -1.0])),
                "YZ" => Some(([0.0, 1.0, 0.0], [0.0, 0.0, 1.0])),
                _ => None,
            }
        };
        let plane_name: Option<String> = match &pl {
            Value::Object(m) => Some(match m.get("name") {
                Some(Value::String(s)) => s.clone(),
                Some(v) if !v.is_null() => v.to_string(),
                _ => "None".into(),
            }),
            Value::String(s) => Some(s.clone()),
            _ => None,
        };
        let fr = if pl.is_object() && pl.get("x_dir").is_some() {
            let o = pl.get("origin").and_then(p3v).unwrap_or([0.0, 0.0, 0.0]);
            Frame::new(o, pl.get("x_dir").and_then(p3v).unwrap_or_default(), pl.get("y_dir").and_then(p3v).ok_or("'y_dir'")?)
        } else if let Some((x, y)) = plane_name.as_ref().and_then(|s| std_axes(&s.to_uppercase())) {
            Frame::new([0.0, 0.0, 0.0], x, y)
        } else {
            if !(pl.is_null() || pl == json!("XY")) {
                self.warn(format!("{}: sketch frame {} not read; XY assumed", name, pl));
            }
            Frame::new([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
        };
        self.sketch_name.insert(sid, name.clone());
        self.sketch_frame.insert(sid, fr);

        // Fusion's region set for this sketch (profile seeds for its extrudes)
        let mut edges: Vec<(Rc<crate::sab::Edge>, Xf)> = Vec::new();
        let mut have = false;
        if let Some((regions, profile)) = self.region_src.get(&sid).cloned() {
            match Self::region_frame(&regions, &profile, n, dd) {
                None => self.warn(format!("{}: region frame not matched; using profile", name)),
                Some(rf) => {
                    let xf = Xf::Rf(rf);
                    for face in &regions.faces {
                        for lp in &face.loops {
                            for (e, _) in lp {
                                edges.push((e.clone(), xf));
                            }
                        }
                    }
                    self.sketch_regions.insert(sid, regions.faces.iter().map(|fc| (fc.clone(), xf)).collect());
                    have = true;
                }
            }
        }
        if !have {
            let t = dz.features.iter().find(|g| g.kind == "extrude" && g.sketch == Some(sid) && self.tool_of.contains_key(&g.eid.unwrap_or(0))).map(|g| self.tool_of[&g.eid.unwrap_or(0)].clone());
            if let Some(profile) = t.and_then(|t| t.profile) {
                for face in &profile.faces {
                    for lp in &face.loops {
                        for (e, _) in lp {
                            edges.push((e.clone(), Xf::Id));
                        }
                    }
                }
                self.sketch_regions.insert(sid, profile.faces.iter().map(|fc| (fc.clone(), Xf::Id)).collect());
            }
        }

        if let Some(fsk) = fsk.filter(|s| !s.curves.is_empty()) {
            // Fusion's own sketch: entities, constraints, dimensions
            self.fusion_sketches.insert(sid);
            let mut em = SketchEmitter::new(fsk, &name, fr, &dz.param_names);
            let res = {
                let mut d = self.d.borrow_mut();
                em.run(&mut d)
            };
            let res = res?;
            self.param_renames.extend(em.renames.iter().cloned());
            self.emitters.insert(sid, em);
            self.push("sketches", res.clone());
            for w in res.get("warnings").and_then(|w| w.as_array()).into_iter().flatten() {
                self.warn(format!("{}: {}", name, w.as_str().unwrap_or("")));
            }
            return Ok(());
        }
        let mut seen: HashSet<Vec<u64>> = HashSet::new();
        let (mut nlines, mut narcs) = (0, 0);
        for (e, xf) in &edges {
            if e.curve.as_ref().map(|c| c.kind == "circle").unwrap_or(false) {
                let (s, m, t, c, r, full) = arc_eval(e);
                let (s2, t2, c2) = (fr.to2(xf.apply(s)), fr.to2(xf.apply(t)), fr.to2(xf.apply(c)));
                let b = |x: f64, k: i32| (round(x, k) + 0.0).to_bits();
                if full {
                    let key = vec![0, b(c2[0], 5), b(c2[1], 5), b(r, 5)];
                    if !seen.insert(key) {
                        continue;
                    }
                    self.cmd("sketch.circle.center", json!({"center": c2, "radius": r}))?;
                } else {
                    let m2 = fr.to2(xf.apply(m.unwrap()));
                    let mut key = vec![1];
                    for p in sorted2(s2, t2, 5) {
                        key.extend(p);
                    }
                    key.extend([b(m2[0], 4), b(m2[1], 4)]);
                    if !seen.insert(key) {
                        continue;
                    }
                    self.cmd("sketch.arc.three_point", json!({"start": s2, "through": m2, "end": t2}))?;
                }
                narcs += 1;
            } else {
                let (a, b2) = (fr.to2(xf.apply(e.start)), fr.to2(xf.apply(e.end)));
                let mut key = vec![2];
                for p in sorted2(a, b2, 5) {
                    key.extend(p);
                }
                if !seen.insert(key) {
                    continue;
                }
                self.cmd("sketch.line", json!({"points": [a, b2]}))?;
                nlines += 1;
            }
        }
        self.cmd("sketch.solve", json!({}))?;
        self.push("sketches", json!({"name": name, "lines": nlines, "arcs": narcs}));
        Ok(())
    }

    /// Seeds for the SolidCraft profiles that together make Fusion's profile:
    /// every profile inside it, when their areas add up to it. loose: if none
    /// add up, every profile inside it (self.loose_area then holds the area
    /// they make and the area wanted).
    pub fn profile_seeds(&mut self, sketch: &str, faces: &Faces2, loose: bool, as_index: bool) -> Option<Vec<Value>> {
        let ins = self.cmd("sketch.inspect", json!({"sketch": sketch})).ok()?;
        let curves: IndexMap<String, Value> = ins.get("curves").and_then(|c| c.as_array()).into_iter().flatten().filter_map(|c| Some((c.get("id")?.as_str()?.to_string(), c.clone()))).collect();
        let want = pyfmt::sum(faces.iter().map(|fc| face_area(fc)));
        let inside = |p: Q2| faces.iter().any(|fc| pip(p, fc));
        // (profile, polygons or None)
        let mut shapes: Vec<(Value, Option<Vec<Poly>>)> = Vec::new();
        let profiles: Vec<Value> = ins.get("profiles").and_then(|p| p.as_array()).cloned().unwrap_or_default();
        for pr in &profiles {
            let area = area_of(pr);
            let mut poly = profile_poly(&str_list(pr.get("curves")), &curves, 64, Some(area)).filter(|p| !p.is_empty());
            if let Some(p) = &poly {
                if !truthy(pr.get("holes")) && (polys_area(&[p.clone()]) - area).abs() > (5e-3 * area).max_py(1e-4) {
                    // the curve list is not one clean loop
                    poly = None;
                }
            }
            let mut polys = poly.map(|p| vec![p]);
            if let Some(ps) = polys.as_mut() {
                for h in pr.get("holes").and_then(|h| h.as_array()).into_iter().flatten() {
                    if let Some(hp) = profile_poly(&hole_curves(h), &curves, 64, None).filter(|p| !p.is_empty()) {
                        ps.push(hp);
                    }
                }
            }
            shapes.push((pr.clone(), polys));
        }
        let valid: Vec<usize> = (0..shapes.len())
            .filter(|&i| {
                let (pr, polys) = &shapes[i];
                // a region's holes never overlap (neighbouring holes share
                // edges, which an even-odd count misreads): outer less holes
                polys.as_ref().map(|ps| (region_area(ps) - area_of(pr)).abs() <= (5e-3 * area_of(pr)).max_py(1e-4)).unwrap_or(false)
            })
            .collect();
        let mut cands: Vec<(Value, f64)> = Vec::new();
        for (i, (pr, polys)) in shapes.iter().enumerate() {
            let c = pr.get("centroid_sketch").filter(|c| !c.is_null()).and_then(q2);
            let area = area_of(pr);
            let mut ip: Option<Q2> = None;
            if valid.contains(&i) {
                let ps = polys.as_ref().unwrap();
                ip = match c {
                    Some(c) if truthy(pr.get("centroid_sketch")) && pip(c, ps) => Some(c),
                    _ => interior_point(ps),
                };
            }
            if ip.map(|p| !inside(p)).unwrap_or(true) {
                if let Some(c) = c {
                    // a centroid stands in, unless it is plainly another profile's
                    if valid.iter().any(|&q| q != i && pip(c, shapes[q].1.as_ref().unwrap())) {
                        continue;
                    }
                    ip = Some(c);
                }
            }
            if let Some(ip) = ip.filter(|p| inside(*p)) {
                cands.push((if as_index { pr.get("index").cloned().unwrap_or(Value::Null) } else { json!(ip) }, area));
            }
        }
        // the profiles whose areas add up to Fusion's: the largest are kept,
        // the rest searched (a bent region's centroid can sit in another)
        let tol = (2e-3 * want).max_py(2e-3);
        cands.retain(|c| c.1 <= want + tol);
        cands.sort_by(|a, b| (-a.1).total_cmp(&(-b.1)));
        let k = cands.len().min(16);
        let (fixed, free) = cands.split_at(cands.len() - k);
        let base = pyfmt::sum(fixed.iter().map(|c| c.1));
        let mut best: Option<(f64, usize)> = None;
        for mask in 0..(1usize << k) {
            let tot = base + pyfmt::sum((0..k).filter(|i| mask >> i & 1 == 1).map(|i| free[i].1));
            let err = (tot - want).abs();
            if err <= tol && best.map(|b| err < b.0 - 1e-9).unwrap_or(true) {
                best = Some((err, mask));
            }
        }
        let Some((_, mask)) = best else {
            if loose && !cands.is_empty() {
                self.loose_area = Some((pyfmt::sum(cands.iter().map(|c| c.1)), want));
                return Some(cands.into_iter().map(|c| c.0).collect());
            }
            return None;
        };
        let mut picked: Vec<Value> = fixed.iter().map(|c| c.0.clone()).collect();
        picked.extend((0..k).filter(|i| mask >> i & 1 == 1).map(|i| free[i].0.clone()));
        if !picked.is_empty() && !as_index {
            // a hair-thin ring between two all but equal circles, well inside
            // Fusion's profile: no polygon finds a point in it
            for (pr, _) in &shapes {
                if let Some(p) = sliver_ring_point(pr, &curves).filter(|p| p.1.iter().all(|q| faces.iter().any(|fc| pip(*q, fc) && poly_dist(*q, fc) > 1e-3))) {
                    picked.push(json!(p.0));
                }
            }
        }
        if picked.is_empty() {
            None
        } else {
            Some(picked)
        }
    }

    // -- extrude -----------------------------------------------------------------------

    /// `solid.extrude`, with the inputs Fusion keeps as parameters even when
    /// they change nothing (a 0 degree taper, a 0 mm offset) for the extrude
    /// being built, so each of Fusion's dN has its place.
    pub fn solid_extrude(&self, kw: Map<String, Value>) -> R<Value> {
        let plain = |kw: &Map<String, Value>| self.cmd("solid.extrude", Value::Object(kw.clone())).map_err(E::from);
        let Some((fname, extra)) = &self.extrude_extra else { return plain(&kw) };
        if kw.get("name").and_then(|n| n.as_str()) != Some(fname.as_str()) || extra.is_empty() {
            return plain(&kw);
        }
        let add: Map<String, Value> = extra
            .iter()
            .filter(|(k, _)| !kw.contains_key(*k) && (k.as_str() != "to_offset" || kw.contains_key("to")) && (k.as_str() != "taper" || !truthy(kw.get("thin"))))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        if add.is_empty() {
            return plain(&kw);
        }
        let mut both = kw.clone();
        both.extend(add);
        match plain(&both) {
            Ok(r) => Ok(r),
            // as it was, without them
            Err(_) => plain(&kw),
        }
    }

    /// An extrude, with the inputs Fusion keeps as parameters even when they
    /// change nothing as SolidCraft parameters too.
    pub fn extrude(&mut self, f: &Feature) -> R {
        let mut extra = Map::new();
        if let Some(t) = f.params.get("TaperAngle").filter(|t| !t.is_empty()) {
            extra.insert("taper".into(), json!(signed(t)));
        }
        if let Some(t) = f.params.get("Side1Offset").filter(|t| !t.is_empty()) {
            extra.insert("to_offset".into(), json!(signed(t)));
        }
        if let Some(t) = f.params.get("ProfileOffset").filter(|t| !t.is_empty()) {
            if num(t) == 0.0 {
                extra.insert("start_offset".into(), json!(signed(t)));
            }
        }
        self.extrude_extra = Some((f.name(), extra));
        let r = self.extrude_inner(f);
        self.extrude_extra = None;
        r
    }

    fn extrude_inner(&mut self, f: &Feature) -> R {
        let name = f.name();
        if f.spec.is_some() && self.rep_list("tag_bound").contains(&name) {
            // tools found by tag: if they do not fit the sketch as it is now,
            // build as with nothing cached
            let mut why = Vec::new();
            let ok = match self.extrude_spec(f, &mut why) {
                Ok(ok) => ok,
                Err(e) => {
                    why = vec![cut(&e, 120)];
                    false
                }
            };
            if !ok {
                let eid = f.eid.unwrap_or(0);
                self.tool_bodies.shift_remove(&eid);
                self.tool_of.shift_remove(&eid);
                if let Some(Value::Array(a)) = self.rep.get_mut("tag_bound") {
                    if let Some(i) = a.iter().position(|x| x.as_str() == Some(name.as_str())) {
                        a.remove(i);
                    }
                }
                if self.extrude_spec(f, &mut Vec::new())? {
                    self.warn(format!("{}: Fusion's cached tool did not fit ({}); built without it", name, cut(&why.join("; "), 100)));
                    return Ok(());
                }
                self.warn(format!("{}: not built ({})", name, cut(&why.join("; "), 120)));
                return Ok(());
            }
            if f.spec.as_ref().unwrap().operation == "cut" {
                self.fix_empty_cut(f);
            }
            return Ok(());
        }
        if f.spec.is_some() && self.seq_bound {
            let mut why = Vec::new();
            if self.extrude_spec(f, &mut why)? {
                return Ok(());
            }
            let w = if why.is_empty() { "?".to_string() } else { why.join("; ") };
            self.warn(format!("{}: decoded extrude not used ({})", name, w));
        }
        let eid = f.eid.unwrap_or(0);
        let t = self.tool_of.get(&eid).cloned();
        let sid = f.sketch.unwrap_or(0);
        let (Some(t), true) = (t, f.sketch.map(|s| self.sketch_frame.contains_key(&s)).unwrap_or(false)) else {
            self.warn(format!("{}: no tool/sketch; skipped", name));
            return Ok(());
        };
        let (n, dd) = self.sketch_plane[&sid];
        let fr = self.sketch_frame[&sid];
        // extents along the sketch normal
        let s: Vec<f64> = body_points(&t.tool).iter().map(|p| dot(n, *p) - dd).collect();
        let (s0, s1) = (pymin(&s), pymax(&s));
        let (direction, near, far) = if s1.abs() >= s0.abs() { ("positive", s0, s1) } else { ("negative", s1, s0) };
        // profile regions -> seed points in sketch coords
        let profile = t.profile.clone().ok_or("'NoneType' object has no attribute 'faces'")?;
        let prof2 = body_polys(&profile.faces, &|p| fr.to2(p), 24);
        let mut seeds: Vec<Value> = Vec::new();
        for (face, xf) in self.sketch_regions.get(&sid).cloned().unwrap_or_default() {
            let polys = face_loops_2d(&face, &|p| fr.to2(xf.apply(p)), 24);
            if let Some(ip) = interior_point(&polys) {
                if pip(ip, &prof2) {
                    seeds.push(json!(ip));
                }
            }
        }
        if seeds.is_empty() {
            seeds = interior_point(&prof2).map(|ip| vec![json!(ip)]).unwrap_or_default();
        }
        if self.fusion_sketches.contains(&sid) {
            let sk = self.sketch_name[&sid].clone();
            if let Some(better) = self.profile_seeds(&sk, &vec![prof2.clone()], false, false) {
                seeds = better;
            }
        }
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(self.sketch_name[&sid]));
        kw.insert("profiles".into(), json!(seeds.iter().map(|p| json!({"point": p})).collect::<Vec<_>>()));
        kw.insert("direction".into(), json!(direction));
        kw.insert("name".into(), json!(name));
        let expr = f.params.get("AlongDistance").filter(|e| !e.is_empty()).cloned();
        let span = (far - near).abs();
        if near.abs() > TOL {
            match self.coplanar_face(n, dd + near, None, false) {
                Some((pt, _, _)) => {
                    kw.insert("from_".into(), pt);
                }
                None => {
                    kw.insert("start_offset".into(), json!(format!("{} mm", fmt_g(near, 6))));
                }
            }
        }
        let mut parts: Vec<String> = f
            .guids
            .iter()
            .filter_map(|g| self.dz.bodies.get(g))
            .filter(|b| Some(*b) != f.creates.as_ref())
            .map(|b| self.alias(b))
            .collect();
        if let Some(creates) = &f.creates {
            kw.insert("operation".into(), json!("new"));
            kw.insert("body_name".into(), json!(self.new_body_name(creates)));
            kw.insert("distance".into(), json!(match &expr { Some(e) => mag(e), None => format!("{} mm", fmt_g(span, 6)) }));
        } else {
            // cut or join: is the tool's interior inside existing material?
            let seed3 = seeds.first().and_then(q2).map(|p| fr.to3(p));
            let mut cls_in = Vec::new();
            if let Some(seed3) = seed3 {
                let probe = crate::geom::add(seed3, mul(n, near + (far - near) * 0.37));
                let bs = if parts.is_empty() { self.bodies() } else { parts.clone() };
                for b in bs {
                    if let Ok(r) = self.cmd("inspect.classify_points", json!({"body": b, "points": [probe]})) {
                        if r.pointer("/results/0/class").and_then(|c| c.as_str()) == Some("inside") {
                            cls_in.push(b);
                        }
                    }
                }
            }
            // the decoded operation, where there is one: a join over material
            // already there is not a cut
            let op = match f.spec.as_ref().map(|s| s.operation.as_str()) {
                Some(o @ ("join" | "cut" | "intersect")) => o,
                _ if cls_in.is_empty() => "join",
                _ => "cut",
            };
            if op != "cut" {
                cls_in.clear();
            }
            kw.insert("operation".into(), json!(op));
            if parts.is_empty() {
                parts = if !cls_in.is_empty() { cls_in } else { self.touching(&t.tool) };
            }
            if !parts.is_empty() {
                kw.insert("participants".into(), json!(parts));
            }
            match &expr {
                Some(e) => {
                    kw.insert("distance".into(), json!(mag(e)));
                }
                None if op == "cut" => {
                    kw.insert("through_all".into(), json!(true));
                }
                None => {
                    kw.insert("distance".into(), json!(format!("{} mm", fmt_g(span, 6))));
                }
            }
        }
        self.solid_extrude(kw)?;
        self.feature_done(&name);
        Ok(())
    }

    /// Fusion's selected regions as SolidCraft curve loops, or None when a
    /// curve they name is gone from the sketch (edited since).
    fn spec_profiles(&self, f: &Feature, sid: u64, regions: bool) -> Option<Vec<Value>> {
        let em = self.emitters.get(&sid)?;
        let fsk = self.dz.sketches.get(&sid)?;
        let by_pid = by_pid(&fsk.curves);
        let mut out = Vec::new();
        for top in &f.spec.as_ref()?.profiles {
            let rgs: Vec<&crate::profiles::Profile> = if regions && !top.regions.is_empty() { top.regions.iter().collect() } else { vec![top] };
            for rg in rgs {
                let mut loops = Vec::new();
                for lp in &rg.loops {
                    let mut ids: Vec<String> = Vec::new();
                    for lc in &lp.curves {
                        let c = by_pid.get(&lc.pid)?;
                        let cid = em.cv.get(&c.id)?;
                        if !ids.contains(cid) {
                            ids.push(cid.clone());
                        }
                    }
                    loops.push(json!({"curves": ids, "outer": lp.outer}));
                }
                out.push(json!({"loops": loops}));
            }
        }
        Some(out)
    }

    /// Drive an extrude from its decoded record: profiles, operation, extent,
    /// direction and start. Returns false to fall back.
    pub fn extrude_spec(&mut self, f: &Feature, why: &mut Vec<String>) -> R<bool> {
        let sp = f.spec.clone().unwrap();
        let name = f.name();
        let sid = self.spec_sketch(f);
        let tools = self.tool_bodies.get(&f.eid.unwrap_or(0)).cloned().unwrap_or_default();
        let expr = f.params.get("AlongDistance").filter(|e| !e.is_empty()).cloned();
        let val = expr.as_deref().map(num);
        if sp.profiles.is_empty() {
            // a sketch with no profile Fusion records (its text): the
            // regions Fusion's cached tool starts from
            let has_text = |s: &u64| self.dz.sketches.get(s).map(|k| !k.texts.is_empty()).unwrap_or(false);
            if let Some(s) = sid.filter(|s| self.sketch_frame.contains_key(s) && has_text(s)) {
                if self.extrude_tool_regions(f, s, &tools, expr.as_deref())? {
                    return Ok(true);
                }
            }
            let ok = self.extrude_face(f, &tools, expr.as_deref())?;
            if !ok {
                why.push("face extrude: no start face found".into());
            }
            return Ok(ok);
        }
        let Some(sid) = sid.filter(|s| self.sketch_frame.contains_key(s)) else {
            why.push(format!("sketch {} not built", sid.map(|s| s.to_string()).unwrap_or_else(|| "None".into())));
            return Ok(false);
        };
        let fr = self.sketch_frame[&sid];
        // with nothing cached to check them against, only the selected
        // profiles' own boundaries
        let mut profs = self.spec_profiles(f, sid, !tools.is_empty());
        if profs.is_none() && !tools.is_empty() {
            let Some(seeds) = self.cached_seeds(f, sid, &fr, false).filter(|s| !s.is_empty()) else {
                why.push("profile curves missing, cached profile not matched".into());
                return Ok(false);
            };
            profs = Some(seeds.into_iter().map(|p| json!({"point": p})).collect());
            self.warn(format!("{}: profile names edited curves; picked by Fusion's cached profile", name));
        }
        if profs.is_none() && tools.is_empty() {
            profs = self.region_seeds(f, sid);
            if profs.as_ref().map(|p| p.is_empty()).unwrap_or(true) {
                why.push("profile curves missing and nothing cached".into());
                return Ok(false);
            }
        }
        let mut profs = profs.unwrap();
        // Fusion's stored loops, when the cached profile's points replace them
        let mut stored_loops: Option<Vec<Value>> = None;
        if profs.first().map(|p| p.is_object() && p.get("loops").is_some()).unwrap_or(false) {
            if let Some(seeds) = self.check_loops(f, sid, &fr, &profs).filter(|s| !s.is_empty()) {
                stored_loops = Some(std::mem::replace(&mut profs, seeds.into_iter().map(|p| json!({"point": p})).collect()));
            }
        }
        let sv = match self.tool_side(f, sid, &tools) {
            Some(s) => s,
            None => {
                let mut sv = if dot(sp.direction, fr.n) >= 0.0 { 1 } else { -1 };
                sv *= if val.unwrap_or(0.0) >= 0.0 { 1 } else { -1 };
                if sp.operation == "cut" {
                    // Fusion's cuts run into the material, against the
                    // sketch normal; checked once built
                    sv = -sv;
                }
                sv
            }
        };
        let dirn = if sv > 0 { "positive" } else { "negative" };
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(self.sketch_name[&sid]));
        kw.insert("profiles".into(), json!(profs));
        kw.insert("name".into(), json!(name));
        if sp.extent == "distance" {
            let Some(v) = val else {
                why.push("no distance".into());
                return Ok(false);
            };
            if sp.symmetric {
                kw.insert("direction".into(), json!("symmetric"));
                let tot = self.tool_span(&tools, sp.direction);
                let conv = match tot {
                    Some(t) if (t - 2.0 * v.abs()).abs() < 1e-3 => "legacy_per_side",
                    _ => "total_distance",
                };
                kw.insert("convention".into(), json!(conv));
            } else {
                kw.insert("direction".into(), json!(dirn));
            }
            kw.insert("distance".into(), json!(mag(expr.as_deref().unwrap())));
        } else if sp.extent == "through_all" {
            kw.insert("direction".into(), json!(dirn));
            match self.through_all_stops(f, sid, &tools, sv) {
                Some(len) => {
                    // Fusion's cut stopped inside material SolidCraft's
                    // "through all" would go on through: its cached tool's
                    // length, kept as a distance
                    kw.insert("distance".into(), json!(format!("{} mm", fmt_g(len, 6))));
                    self.warn(format!(
                        "{name}: Fusion's through-all cut stops {:.3} mm in, with material beyond it; cut to that depth as a distance",
                        len
                    ));
                }
                None => {
                    kw.insert("through_all".into(), json!(true));
                }
            }
        } else {
            kw.insert("direction".into(), json!(dirn));
            // to an object: the face Fusion's cached tool ends on
            match self.tool_far(f, sid, &tools, sv) {
                Some(far) => {
                    kw.insert("to".into(), json!(far.0));
                }
                None => {
                    // nothing cached: the face Fusion's reference names
                    let skip: Vec<u64> = sp.from_ref.filter(|r| *r != 0).into_iter().collect();
                    let mut rf = None;
                    for rc in self.recipes(f, None, &skip) {
                        if rc.kind == "face" {
                            rf = self.ref_face(&rc.groups[0]);
                            if rf.is_some() {
                                break;
                            }
                        }
                    }
                    match rf {
                        Some(r) => {
                            kw.insert("to".into(), json!(r.0));
                        }
                        None => {
                            kw.insert("to_next".into(), json!(true));
                        }
                    }
                }
            }
            if let Some(off) = f.params.get("Side1Offset").filter(|o| !o.is_empty()) {
                if num(off).abs() > 1e-12 {
                    kw.insert("to_offset".into(), json!(off));
                }
            }
        }
        if sp.start == "offset" && f.params.get("ProfileOffset").map(|o| !o.is_empty()).unwrap_or(false) {
            let mut off = f.params["ProfileOffset"].clone();
            if let Some(sk) = self.dz.sketches.get(&sid) {
                if dot(sk.normal(), fr.n) < 0.0 {
                    off = format!("-({off})");
                }
            }
            kw.insert("start_offset".into(), json!(off));
        } else if sp.start == "entity" {
            let mut rf = None;
            for rc in self.recipes(f, sp.from_ref, &[]) {
                if rc.kind == "face" {
                    rf = self.ref_face(&rc.groups[0]);
                    if rf.is_some() {
                        break;
                    }
                }
            }
            let Some(rf) = rf else {
                why.push("starts from an entity: its face was not found".into());
                return Ok(false);
            };
            kw.insert("from_".into(), json!(rf.0));
            if !tools.is_empty() {
                // the start face at the far end of Fusion's tool: it runs
                // back from that face, to the tool's other end
                let n = mul(fr.n, sv as f64);
                let hs: Vec<f64> = tools.iter().flat_map(|t| body_points(t)).map(|p| dot(n, p)).collect();
                let (lo, hi) = (pymin(&hs), pymax(&hs));
                let hf = dot(n, rf.0);
                if hi - lo > TOL && (hf - hi).abs() < 1e-4 {
                    kw.insert("direction".into(), json!(if sv > 0 { "negative" } else { "positive" }));
                    if kw.contains_key("to") {
                        if let Some(back) = self.tool_far(f, sid, &tools, -sv) {
                            kw.insert("to".into(), json!(back.0));
                        }
                    }
                }
            }
            if let Some(off) = f.params.get("ProfileOffset").filter(|o| !o.is_empty()) {
                if num(off).abs() > 1e-12 {
                    kw.insert("start_offset".into(), json!(off));
                }
            }
        }
        if sp.operation == "new" {
            kw.insert("operation".into(), json!("new"));
            if let Some(c) = &f.creates {
                kw.insert("body_name".into(), json!(self.new_body_name(c)));
            }
        } else {
            kw.insert("operation".into(), json!(sp.operation));
        }
        let first_try: R<Value> = match self.solid_extrude(kw.clone()) {
            Ok(r) => Ok(r),
            Err(e) => {
                if !kw.contains_key("to") {
                    Err(e)
                } else {
                    // no model face there: Fusion's object was a face it
                    // made itself, so give the length the tool shows
                    (|| {
                        let far = self.tool_far(f, sid, &tools, sv).ok_or("'NoneType' object is not subscriptable")?;
                        kw.shift_remove("to");
                        kw.insert("distance".into(), json!(format!("{} mm", fmt_g(far.1, 9))));
                        let r = self.solid_extrude(kw.clone())?;
                        self.warn(format!("{}: to-object face not found; extruded the cached tool's length", name));
                        Ok(r)
                    })()
                }
            }
        };
        let first_try = match (first_try, stored_loops) {
            (Err(e), Some(loops)) if e.contains("profile") => {
                // the cached profile's points do not pick distinct regions
                // here: the loops Fusion stored, as SolidCraft reads them
                kw.insert("profiles".into(), json!(loops));
                let r = self.solid_extrude(kw.clone());
                if r.is_ok() {
                    self.warn(format!("{}: Fusion's stored loops used ({})", name, cut(&e, 90)));
                }
                r
            }
            (r, _) => r,
        };
        if let Err(e) = first_try {
            let p0 = profs.first().map(|p| py_repr(p)).unwrap_or_default();
            if p0.contains("point") || !e.contains("profile") {
                return Err(e);
            }
            if tools.is_empty() {
                // nothing cached (the feature is past the marker): the regions
                // Fusion stored, drawn from the sketch as it is now
                let Some(idx) = self.region_seeds(f, sid).filter(|i| !i.is_empty()) else { return Err(e) };
                kw.insert("profiles".into(), json!(idx));
                self.solid_extrude(kw)?;
                self.warn(format!("{}: stored regions re-found in the edited sketch ({})", name, cut(&e, 80)));
                self.feature_done(&name);
                return Ok(true);
            }
            // Fusion's stored regions no longer cut this sketch the way it
            // draws now, or name more than one profile: pick by Fusion's
            // cached profile face instead
            let idx = if e.contains("are bounded") { self.region_indices(f, sid, &fr, &profs) } else { None };
            let idx = idx.filter(|i| !i.is_empty());
            let mut seeds = if idx.is_some() { None } else { self.cached_seeds(f, sid, &fr, false) };
            if idx.is_none() && seeds.as_ref().map(|s| s.is_empty()).unwrap_or(true) && f.state.is_none() {
                // past the marker, sketch edited since: the regions inside
                // the profile Fusion last cached
                seeds = self.cached_seeds(f, sid, &fr, true);
            }
            let seeds = seeds.filter(|s| !s.is_empty());
            if seeds.is_none() && idx.is_none() {
                return Err(e);
            }
            let p = match idx {
                Some(i) => i,
                None => seeds.unwrap().into_iter().map(|p| json!({"point": p})).collect(),
            };
            kw.insert("profiles".into(), json!(p));
            self.solid_extrude(kw)?;
            self.warn(format!("{}: regions picked by Fusion's cached profile ({})", name, cut(&e, 90)));
        }
        if sp.operation == "cut" && tools.is_empty() && f.state.is_none() {
            self.fix_empty_cut(f);
        }
        self.feature_done(&name);
        Ok(true)
    }

    /// A cut built with nothing cached to show its side that takes no
    /// material is turned the other way (Fusion refuses a cut that misses).
    pub fn fix_empty_cut(&mut self, f: &Feature) {
        let name = f.name();
        let res: R<Option<String>> = (|| {
            let warning = |r: &Value| r.get("warning").and_then(|w| w.as_str()).unwrap_or("").to_string();
            let w = warning(&self.cmd("timeline.inspect", json!({"feature": name}))?);
            if !w.contains("removes no material") {
                return Ok(None);
            }
            let got = self.cmd("timeline.inspect", json!({"feature": name}))?;
            let def = got.get("definition").ok_or("'definition'")?;
            let ext = def.get("extent").cloned().unwrap_or(json!({}));
            let cur = ext.get("direction").and_then(|d| d.as_str()).unwrap_or("positive").to_string();
            let other = match cur.as_str() {
                "positive" => "negative",
                "negative" => "positive",
                _ => return Ok(None),
            };
            self.cmd("timeline.edit", json!({"feature": name, "set": {"extent": {"direction": other}}}))?;
            let w2 = warning(&self.cmd("timeline.inspect", json!({"feature": name}))?);
            if w2.contains("removes no material") {
                self.cmd("timeline.edit", json!({"feature": name, "set": {"extent": {"direction": cur}}}))?;
                Ok(Some(format!("{}: the cut removes no material either way", name)))
            } else {
                Ok(Some(format!("{}: cut turned to the side it removes material on (nothing cached shows its side)", name)))
            }
        })();
        if let Ok(Some(w)) = res {
            self.warn(w);
        }
    }

    /// The sketch an extrude's profile lies in: of the decoded ids, the one
    /// whose plane holds Fusion's cached profile face (any sketch's plane
    /// that does, if neither).
    fn spec_sketch(&mut self, f: &Feature) -> Option<u64> {
        let dz = self.dz.clone();
        let sks = &dz.sketches;
        let cands: Vec<u64> = [f.spec.as_ref().and_then(|s| s.sketch), f.sketch].into_iter().flatten().filter(|i| sks.contains_key(i)).collect();
        let t = self.tool_of.get(&f.eid.unwrap_or(0));
        let fc = t.and_then(|t| t.profile.as_ref()).and_then(|p| p.faces.iter().find(|x| x.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false)).cloned());
        let Some(fc) = fc else { return cands.first().copied().or(f.sketch) };
        let n = unit(fc.surface.as_ref().unwrap().normal.unwrap());
        let h = dot(n, fc.loops[0][0].0.start);
        let holds = |i: u64| {
            let sk = &sks[&i];
            let sn = sk.normal();
            (dot(sn, n).abs() - 1.0).abs() < 1e-6 && (dot(sn, n) * dot(sn, sk.to_world((0.0, 0.0))) - h).abs() < 1e-3
        };
        for &i in &cands {
            if holds(i) {
                return Some(i);
            }
        }
        let other: Vec<u64> = sks.keys().copied().filter(|i| holds(*i) && self.sketch_frame.contains_key(i)).collect();
        if let Some(o) = other.first() {
            let cs: Vec<String> = cands.iter().map(|c| c.to_string()).collect();
            self.warn(format!("{}: profile lies in sketch {}, not the decoded [{}]", f.name(), o, cs.join(", ")));
            return Some(*o);
        }
        cands.first().copied().or(f.sketch)
    }

    fn profile_area(&self, f: &Feature, fr: &Frame) -> Option<f64> {
        let t = self.tool_of.get(&f.eid.unwrap_or(0))?;
        let p = t.profile.as_ref()?;
        Some(pyfmt::sum(p.faces.iter().map(|fc| face_area(&face_loops_2d(fc, &|q| fr.to2(q), 128)))))
    }

    fn profiles_by_set(&self, sid: u64) -> Option<Vec<(BTreeSet<String>, Value)>> {
        let ins = self.cmd("sketch.inspect", json!({"sketch": self.sketch_name[&sid]})).ok()?;
        let mut out: Vec<(BTreeSet<String>, Value)> = Vec::new();
        for pr in ins.get("profiles").and_then(|p| p.as_array()).into_iter().flatten() {
            let mut ids: BTreeSet<String> = str_list(pr.get("curves")).into_iter().collect();
            for h in pr.get("holes").and_then(|h| h.as_array()).into_iter().flatten() {
                ids.extend(hole_curves(h));
            }
            out.push((ids, pr.clone()));
        }
        Some(out)
    }

    fn loop_set(pf: &Value) -> BTreeSet<String> {
        pf.get("loops").and_then(|l| l.as_array()).into_iter().flatten().flat_map(|lp| str_list(lp.get("curves"))).collect()
    }

    /// Where a stored region's curves bound several SolidCraft profiles: one
    /// of them per region, the set whose areas add up to Fusion's cached
    /// profile, as profile indices.
    fn region_indices(&self, f: &Feature, sid: u64, fr: &Frame, profs: &[Value]) -> Option<Vec<Value>> {
        let want = self.profile_area(f, fr)?;
        let by = self.profiles_by_set(sid)?;
        let mut by_set: IndexMap<BTreeSet<String>, Vec<(Value, f64)>> = IndexMap::new();
        for (ids, pr) in by {
            by_set.entry(ids).or_default().push((pr.get("index").cloned().unwrap_or(Value::Null), area_of(&pr)));
        }
        let mut choices = Vec::new();
        for pf in profs {
            let c = by_set.get(&Self::loop_set(pf)).filter(|c| !c.is_empty())?;
            choices.push(c.clone());
        }
        let mut n: usize = 1;
        for c in &choices {
            n = n.saturating_mul(c.len());
        }
        if n > 20000 {
            return None;
        }
        let mut best: Option<(f64, Vec<Value>)> = None;
        fn walk(i: usize, choices: &[Vec<(Value, f64)>], used: &mut Vec<Value>, tot: f64, want: f64, best: &mut Option<(f64, Vec<Value>)>) {
            if i == choices.len() {
                let err = (tot - want).abs();
                if best.as_ref().map(|b| err < b.0).unwrap_or(true) {
                    *best = Some((err, used.clone()));
                }
                return;
            }
            for (k, a) in &choices[i] {
                if !used.contains(k) {
                    used.push(k.clone());
                    walk(i + 1, choices, used, tot + a, want, best);
                    used.pop();
                }
            }
        }
        walk(0, &choices, &mut Vec::new(), 0.0, want, &mut best);
        let (err, b) = best?;
        if err > (2e-3 * want).max_py(2e-3) {
            return None;
        }
        Some(b)
    }

    /// Fusion's stored regions can be older than its sketch. If the profiles
    /// they name here do not add up to the area of Fusion's cached profile
    /// face, the seeds that do are returned instead.
    fn check_loops(&mut self, f: &Feature, sid: u64, fr: &Frame, profs: &[Value]) -> Option<Vec<Value>> {
        let want = self.profile_area(f, fr)?;
        let by = self.profiles_by_set(sid)?;
        let mut by_set: IndexMap<BTreeSet<String>, Vec<f64>> = IndexMap::new();
        for (ids, pr) in by {
            by_set.entry(ids).or_default().push(area_of(&pr));
        }
        let mut got = 0.0;
        let mut unknown = false;
        for pf in profs {
            match by_set.get(&Self::loop_set(pf)) {
                Some(areas) if areas.len() == 1 => got += areas[0],
                Some(_) => {
                    // SolidCraft will say what is wrong
                    return None;
                }
                None => {
                    // no region is bounded by these curves alone: a curve
                    // inside splits it, and SolidCraft would take one piece
                    unknown = true;
                }
            }
        }
        if !unknown && (got - want).abs() <= (2e-3 * want).max_py(2e-3) {
            return None;
        }
        let seeds = self.cached_seeds(f, sid, fr, false);
        if seeds.as_ref().map(|s| !s.is_empty()).unwrap_or(false) {
            if unknown {
                self.warn(format!("{}: a curve inside Fusion's stored region splits it here; picked by the cached profile ({:.3} mm2)", f.name(), want));
            } else {
                self.warn(format!("{}: Fusion's stored regions add up to {:.3} mm2, its profile is {:.3} mm2; picked by the cached profile", f.name(), got, want));
            }
        }
        seeds
    }

    /// Seeds for the SolidCraft profiles that fill the regions Fusion stored,
    /// drawn from the sketch's curves as they are now.
    fn region_seeds(&mut self, f: &Feature, sid: u64) -> Option<Vec<Value>> {
        let dz = self.dz.clone();
        let fsk = dz.sketches.get(&sid)?;
        let em = self.emitters.get(&sid)?;
        let bp = by_pid(&fsk.curves);
        let bp_ref: HashMap<u64, &Curve> = bp.iter().map(|(k, v)| (*k, *v)).collect();
        let mut faces: Faces2 = Vec::new();
        let mut seen: Vec<((f64, Vec<f64>), Vec<Poly>)> = Vec::new();
        for top in &f.spec.as_ref()?.profiles {
            let pp = crate::profiles::profile_polys(top, &bp_ref)?;
            let fc: Vec<Poly> = pp.iter().map(|(poly, _)| poly.iter().map(|q| em.xy(*q)).collect()).collect();
            // the same region selected twice counts once
            let key = (round(polys_area(&fc), 3), fc[0][0].iter().map(|v| round(*v, 2)).collect::<Vec<f64>>());
            if seen.iter().any(|(k, g)| ((key.0 - k.0).abs() < 1e-3 && pip(fc[0][0], g)) || *k == key) {
                continue;
            }
            seen.push((key, fc.clone()));
            faces.push(fc);
        }
        if faces.is_empty() {
            return None;
        }
        self.loose_area = None;
        let sk = self.sketch_name[&sid].clone();
        let seeds = self.profile_seeds(&sk, &faces, true, true);
        if seeds.as_ref().map(|s| !s.is_empty()).unwrap_or(false) {
            if let Some((got, want)) = self.loose_area {
                self.warn(format!("{}: the sketch changed after this feature; its stored regions ({:.2} mm2) re-found only approximately ({:.2} mm2)", f.name(), want, got));
            }
        }
        seeds
    }

    fn cached_seeds(&mut self, f: &Feature, sid: u64, fr: &Frame, loose: bool) -> Option<Vec<Value>> {
        let t = self.tool_of.get(&f.eid.unwrap_or(0))?.clone();
        let faces: Faces2 = match &t.profile {
            Some(p) => p.faces.iter().map(|fc| face_loops_2d(fc, &|q| fr.to2(q), 128)).collect(),
            // no profile cached with the tool: a straight extrude's start cap
            // is its profile
            None => tool_start_cap(f, &t.tool, fr).iter().map(|fc| face_loops_2d(fc, &|q| fr.to2(q), 128)).collect(),
        };
        if faces.is_empty() {
            return None;
        }
        self.loose_area = None;
        let sk = self.sketch_name[&sid].clone();
        let seeds = self.profile_seeds(&sk, &faces, loose, false);
        if seeds.as_ref().map(|s| !s.is_empty()).unwrap_or(false) && loose {
            if let Some((got, want)) = self.loose_area {
                if (got - want).abs() > (2e-3 * want).max_py(2e-3) {
                    self.warn(format!(
                        "{}: the sketch changed after Fusion cached this feature; the profiles inside its cached profile ({:.2} mm2) make {:.2} mm2",
                        f.name(),
                        want,
                        got
                    ));
                }
            }
        }
        seeds
    }

    /// (point on the far face, length) of Fusion's cached tool: the centre of
    /// its planar face furthest along the extrude.
    fn tool_far(&self, _f: &Feature, sid: u64, tools: &[Rc<Body>], sv: i32) -> Option<(P3, f64)> {
        if tools.is_empty() || !self.sketch_frame.contains_key(&sid) {
            return None;
        }
        let fr = self.sketch_frame[&sid];
        let n = mul(fr.n, sv as f64);
        let mut best: Option<(f64, P3, Rc<Face>)> = None;
        for t in tools {
            for fc in &t.faces {
                let Some(s) = fc.surface.as_ref().filter(|s| s.kind == "plane") else { continue };
                if (dot(unit(s.normal.unwrap()), n).abs() - 1.0).abs() > 1e-6 {
                    continue;
                }
                let pts: Vec<P3> = fc.loops.iter().flatten().flat_map(|(e, _)| [e.start, e.end]).collect();
                if pts.is_empty() {
                    continue;
                }
                let h = dot(n, pts[0]);
                if best.as_ref().map(|b| h > b.0 + TOL).unwrap_or(true) {
                    let c = [0, 1, 2].map(|k| pyfmt::sum(pts.iter().map(|p| p[k])) / pts.len() as f64);
                    best = Some((h, c, fc.clone()));
                }
            }
        }
        let (bh, bc, fc) = best?;
        let all: Vec<f64> = tools.iter().flat_map(|t| body_points(t)).map(|p| dot(n, p)).collect();
        let h0 = pymin(&all);
        let ff = Frame::new(bc, fr.x, fr.y);
        let polys = face_loops_2d(&fc, &|p| ff.to2(p), 32);
        let pt = match interior_point(&polys) {
            Some(ip) => ff.to3(ip),
            None => bc,
        };
        Some((pt, bh - h0))
    }

    /// The length of Fusion's cached through-all cut when it stops short of
    /// material: it starts on the sketch plane and the body goes on past its
    /// far face (Fusion's cut ended there; SolidCraft's would not).
    fn through_all_stops(&self, f: &Feature, sid: u64, tools: &[Rc<Body>], sv: i32) -> Option<f64> {
        if tools.is_empty() {
            return None;
        }
        let fr = *self.sketch_frame.get(&sid)?;
        let n = mul(fr.n, sv as f64);
        let d0 = dot(n, fr.o);
        let hs: Vec<f64> = tools.iter().flat_map(|t| body_points(t)).map(|p| dot(n, p) - d0).collect();
        let (lo, hi) = (pymin(&hs), pymax(&hs));
        if lo.abs() > 1e-4 || hi <= TOL {
            return None;
        }
        let (far, _) = self.tool_far(f, sid, tools, sv)?;
        let probe: Vec<f64> = (0..3).map(|k| far[k] + n[k] * 0.05).collect();
        let mut solid_beyond = false;
        for b in self.touching(&tools[0]) {
            let Ok(r) = self.cmd("inspect.classify_points", json!({"body": b, "points": [probe]})) else { continue };
            if r.pointer("/results/0/class").and_then(|c| c.as_str()) == Some("inside") {
                solid_beyond = true;
                break;
            }
        }
        solid_beyond.then_some(hi)
    }

    /// +1 / -1: the side of the start plane Fusion's cached tool lies on,
    /// along SolidCraft's sketch normal; None if it straddles the plane or
    /// there is no tool.
    fn tool_side(&self, f: &Feature, sid: u64, tools: &[Rc<Body>]) -> Option<i32> {
        if tools.is_empty() || !self.sketch_frame.contains_key(&sid) {
            return None;
        }
        let fr = self.sketch_frame[&sid];
        let mut d0 = dot(fr.n, fr.o);
        let off = if f.spec.as_ref().map(|s| s.start == "offset").unwrap_or(false) { f.params.get("ProfileOffset").filter(|o| !o.is_empty()) } else { None };
        if let (Some(off), Some(sk)) = (off, self.dz.sketches.get(&sid)) {
            // Fusion's offset runs along its own sketch normal
            d0 += num(off) * if dot(sk.normal(), fr.n) >= 0.0 { 1.0 } else { -1.0 };
        }
        let s: Vec<f64> = tools.iter().flat_map(|t| body_points(t)).map(|p| dot(fr.n, p) - d0).collect();
        let (lo, hi) = (pymin(&s), pymax(&s));
        if lo > -TOL && hi > TOL {
            return Some(1);
        }
        if hi < TOL && lo < -TOL {
            return Some(-1);
        }
        None
    }

    fn tool_span(&self, tools: &[Rc<Body>], v: P3) -> Option<f64> {
        if tools.is_empty() {
            return None;
        }
        let s: Vec<f64> = tools.iter().flat_map(|t| body_points(t)).map(|p| dot(v, p)).collect();
        Some(pymax(&s) - pymin(&s))
    }

    /// An extrude of a model face (no sketch profile). Fusion's cached tool
    /// starts on that face: of its two caps across the extrude, the one lying
    /// on the model. If neither does here, the face is drawn in a sketch of
    /// its own and that is extruded, so the feature stays.
    /// An extrude of a sketch's regions inside Fusion's cached profile, to
    /// the tool's side.
    fn extrude_tool_regions(&mut self, f: &Feature, sid: u64, tools: &[Rc<Body>], expr: Option<&str>) -> R<bool> {
        if tools.is_empty() {
            return Ok(false);
        }
        let sp = f.spec.clone().unwrap();
        let fr = self.sketch_frame[&sid];
        let Some(sv) = self.tool_side(f, sid, tools) else { return Ok(false) };
        let dist = match expr {
            Some(e) => mag(e),
            None => match self.tool_span(tools, sp.direction) {
                Some(t) if t > TOL => format!("{} mm", fmt_g(t, 6)),
                _ => return Ok(false),
            },
        };
        // every tool's start cap: Fusion caches one tool per letter
        let faces: Faces2 = tools.iter().flat_map(|t| tool_start_cap(f, t, &fr)).map(|fc| face_loops_2d(&fc, &|q| fr.to2(q), 128)).collect();
        if faces.is_empty() {
            return Ok(false);
        }
        let sk = self.sketch_name[&sid].clone();
        let mut seeds = self.profile_seeds(&sk, &faces, false, false).filter(|s| !s.is_empty());
        if seeds.is_none() {
            // the sketch draws differently now (a substitute font): the
            // regions inside Fusion's profile
            self.loose_area = None;
            seeds = self.profile_seeds(&sk, &faces, true, false).filter(|s| !s.is_empty());
            if let Some((got, want)) = self.loose_area {
                if got < 0.8 * want {
                    // not this sketch's regions (faces of the model, say)
                    return Ok(false);
                }
                self.warn(format!("{}: the sketch draws differently from Fusion's cached profile ({:.2} mm2); its regions inside it make {:.2} mm2", f.name(), want, got));
            }
        }
        let Some(seeds) = seeds else { return Ok(false) };
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(self.sketch_name[&sid]));
        kw.insert("profiles".into(), json!(seeds.into_iter().map(|p| json!({"point": p})).collect::<Vec<_>>()));
        kw.insert("name".into(), json!(f.name()));
        kw.insert("direction".into(), json!(if sv > 0 { "positive" } else { "negative" }));
        kw.insert("distance".into(), json!(dist));
        kw.insert("operation".into(), json!(sp.operation));
        if sp.operation == "new" {
            if let Some(c) = &f.creates {
                kw.insert("body_name".into(), json!(self.new_body_name(c)));
            }
        }
        if self.solid_extrude(kw).is_err() {
            return Ok(false);
        }
        self.feature_done(&f.name());
        Ok(true)
    }

    fn extrude_face(&mut self, f: &Feature, tools: &[Rc<Body>], expr: Option<&str>) -> R<bool> {
        if tools.is_empty() {
            if let Some(e) = expr {
                return self.extrude_ref_face(f, e);
            }
        }
        if tools.is_empty() {
            return Ok(false);
        }
        let sp = f.spec.as_ref().unwrap();
        let v = unit(sp.direction);
        // to an object: as far as Fusion's cached tool goes
        let own_expr;
        let expr = match expr {
            Some(e) => e,
            None => {
                let span = self.tool_span(tools, v).unwrap_or(0.0);
                if span <= TOL {
                    return Ok(false);
                }
                own_expr = format!("{} mm", fmt_g(span, 6));
                self.warn(format!("{}: extruded to an object from model faces; Fusion's cached length ({}) kept as a distance", f.name(), own_expr));
                own_expr.as_str()
            }
        };
        let mut picks: Vec<P3> = Vec::new();
        let mut fallback: Vec<(Cap, f64)> = Vec::new();
        for t in tools {
            let mut caps: Vec<Cap> = Vec::new();
            for fc in &t.faces {
                let Some(s) = fc.surface.as_ref().filter(|s| s.kind == "plane") else { continue };
                let nn = unit(s.normal.unwrap());
                if (dot(nn, v).abs() - 1.0).abs() > 1e-6 {
                    continue;
                }
                let o = fc.loops[0][0].0.start;
                let (ax, ay) = plane_axes(nn);
                let fr = Frame::new(o, ax, ay);
                let Some(ip) = interior_point(&face_loops_2d(fc, &|p| fr.to2(p), 32)) else { continue };
                caps.push((fc.clone(), fr, fr.to3(ip), dot(v, o)));
            }
            if caps.len() < 2 {
                return Ok(false);
            }
            caps.sort_by(|a, b| a.3.total_cmp(&b.3));
            let on: Vec<&Cap> = caps.iter().filter(|c| self.on_model(c.2)).collect();
            if on.len() == 1 {
                picks.push(on[0].2);
            } else {
                // the cap the tool grows away from: Fusion's v points along it
                let span = caps[caps.len() - 1].3 - caps[0].3;
                fallback.push((caps[0].clone(), span));
            }
        }
        if !fallback.is_empty() && picks.is_empty() {
            return self.extrude_face_sketch(f, &fallback, expr);
        }
        if picks.is_empty() {
            return Ok(false);
        }
        let mut kw = Map::new();
        kw.insert("faces".into(), json!(picks));
        kw.insert("distance".into(), json!(mag(expr)));
        if sp.operation == "cut" {
            // a cut from model faces runs into the body (SolidCraft's
            // positive is out along the face's normal)
            kw.insert("direction".into(), json!("negative"));
        }
        kw.insert("name".into(), json!(f.name()));
        kw.insert("operation".into(), json!(sp.operation));
        let r = self.solid_extrude(kw)?;
        self.name_face_sketch(f, &r);
        if sp.operation == "cut" {
            self.fix_empty_cut(f);
        }
        self.feature_done(&f.name());
        Ok(true)
    }

    /// A face extrude in SolidCraft draws the face in a sketch of its own,
    /// which takes the next free SketchN: a name Fusion gives a sketch of its
    /// own later on. Named after the extrude instead.
    fn name_face_sketch(&self, f: &Feature, r: &Value) {
        let fid = r.get("feature").cloned().unwrap_or(Value::Null);
        let Ok(got) = self.cmd("timeline.inspect", json!({"feature": fid})) else { return };
        let Some(sk) = got.get("definition").and_then(|d| d.get("sketch")).filter(|s| !s.is_null()).cloned() else { return };
        let name = format!("{} face", f.name());
        self.free_name(&name);
        let _ = self.cmd("timeline.rename", json!({"feature": sk, "name": name}));
    }

    /// A face extrude with nothing cached: the face Fusion's reference names.
    /// Fusion's direction is the face's outward normal; a negative distance
    /// runs into the body.
    fn extrude_ref_face(&mut self, f: &Feature, expr: &str) -> R<bool> {
        let sp = f.spec.clone().unwrap();
        let mut rf = None;
        if let Some(fr) = sp.from_ref.filter(|r| *r != 0) {
            for rc in self.recipes(f, Some(fr), &[]) {
                if rc.kind == "face" {
                    rf = self.ref_face(&rc.groups[0]);
                    if rf.is_some() {
                        break;
                    }
                }
            }
        }
        let Some(rf) = rf else { return Ok(false) };
        let val = num(expr);
        let out = dot(unit(sp.direction), rf.1) >= 0.0;
        let mut pos = (val >= 0.0) == out;
        if sp.operation == "cut" {
            // into the body
            pos = false;
        }
        let mut kw = Map::new();
        kw.insert("faces".into(), json!([rf.0]));
        kw.insert("distance".into(), json!(mag(expr)));
        kw.insert("direction".into(), json!(if pos { "positive" } else { "negative" }));
        kw.insert("name".into(), json!(f.name()));
        kw.insert("operation".into(), json!(sp.operation));
        let r = self.solid_extrude(kw)?;
        self.name_face_sketch(f, &r);
        if sp.operation == "cut" {
            self.fix_empty_cut(f);
        }
        self.feature_done(&f.name());
        Ok(true)
    }

    fn extrude_face_sketch(&mut self, f: &Feature, caps: &[(Cap, f64)], expr: &str) -> R<bool> {
        let ((_, fr, _, _), _) = &caps[0];
        let fr = *fr;
        // every cap in the first one's plane (a text's letters), in one sketch
        let mine: Vec<&(Cap, f64)> = caps.iter().filter(|((_, g, _, _), _)| (dot(g.n, fr.n).abs() - 1.0).abs() < 1e-9 && dot(fr.n, sub(g.o, fr.o)).abs() < 1e-6).collect();
        if mine.len() < caps.len() {
            self.warn(format!("{}: {} of Fusion's faces lie off the first one's plane; left out", f.name(), caps.len() - mine.len()));
        }
        let name = format!("{} face", f.name());
        self.free_name(&name);
        self.cmd("sketch.create", json!({"plane": {"origin": fr.o, "x_dir": fr.x, "y_dir": fr.y}, "name": name}))?;
        for ((fc, _, _, _), _) in &mine {
            self.draw_face(fc, &fr)?;
        }
        self.cmd("sketch.finish", json!({}))?;
        let side = if dot(unit(f.spec.as_ref().unwrap().direction), fr.n) >= 0.0 { "positive" } else { "negative" };
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(name));
        kw.insert("profiles".into(), json!(mine.iter().map(|((_, _, ip, _), _)| json!({"point": fr.to2(*ip)})).collect::<Vec<_>>()));
        kw.insert("distance".into(), json!(mag(expr)));
        kw.insert("direction".into(), json!(side));
        kw.insert("name".into(), json!(f.name()));
        kw.insert("operation".into(), json!(f.spec.as_ref().unwrap().operation));
        self.solid_extrude(kw)?;
        self.feature_done(&f.name());
        self.warn(format!("{}: its model face is not on the model here; extruded Fusion's face from a sketch", f.name()));
        Ok(true)
    }

    /// A spline edge drawn as itself: the piece of its curve the edge
    /// takes, as a clamped spline (weighted only as a rational quadratic,
    /// all SolidCraft draws weighted).
    fn draw_spline_exact(&self, e: &crate::sab::Edge, fr: &Frame) -> bool {
        let Some(pc) = crate::stepout::edge_piece(e) else { return false };
        if pc.kind != "spline" || pc.knots.len() != pc.poles.len() + pc.degree + 1 || !(1..=9).contains(&pc.degree) {
            return false;
        }
        // in the sketch's plane
        if pc.poles.iter().any(|p| dot(fr.n, sub(*p, fr.o)).abs() > 1e-6) {
            return false;
        }
        let w = pc.weights.clone().filter(|w| {
            let w0 = w[0];
            w.iter().any(|x| (x - w0).abs() > 1e-12 * w0.abs().max(1.0))
        });
        if w.is_some() && pc.degree != 2 {
            return false;
        }
        let mut kw = Map::new();
        kw.insert("points".into(), json!(pc.poles.iter().map(|p| fr.to2(*p)).collect::<Vec<_>>()));
        kw.insert("knots".into(), json!(pc.knots));
        kw.insert("degree".into(), json!(pc.degree));
        if let Some(w) = w {
            kw.insert("weights".into(), json!(w));
        }
        self.cmd("sketch.spline.control_knots", Value::Object(kw)).is_ok()
    }

    pub fn draw_face(&self, fc: &Face, fr: &Frame) -> R {
        for lp in &fc.loops {
            for (e, _) in lp {
                let c = e.curve.as_ref();
                let (a, b) = (fr.to2(e.start), fr.to2(e.end));
                match c {
                    Some(c) if (c.kind == "circle" || c.kind == "ellipse") && c.major.is_some() => {
                        let pts = crate::geom::arc_points(e, 4);
                        if norm(sub(e.start, e.end)) < 1e-9 {
                            let o = fr.to2(c.point.unwrap());
                            self.cmd("sketch.circle.center", json!({"center": o, "radius": c.radius()}))?;
                        } else {
                            self.cmd("sketch.arc.three_point", json!({"start": a, "through": fr.to2(pts[2]), "end": b}))?;
                        }
                    }
                    Some(c) if c.kind == "spline" && self.draw_spline_exact(e, fr) => {}
                    Some(c) if c.kind == "spline" => {
                        let pts = crate::geom::arc_points(e, 48);
                        let p2: Vec<Q2> = pts.iter().map(|p| fr.to2(*p)).collect();
                        self.cmd("sketch.spline.control_point", json!({"points": p2, "degree": 1}))?;
                    }
                    _ => {
                        self.cmd("sketch.line", json!({"points": [a, b]}))?;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn touching(&self, tool: &Body) -> Vec<String> {
        let bb = crate::geom::bbox(&body_points(tool));
        let mut out = Vec::new();
        for b in self.bodies() {
            let Ok(m) = self.cmd("inspect.measure", json!({"bodies": [b]})) else { continue };
            let (Some(lo), Some(hi)) = (m.pointer("/bodies/0/bbox/min").and_then(p3v), m.pointer("/bodies/0/bbox/max").and_then(p3v)) else { continue };
            if (0..3).all(|i| lo[i] <= bb[i].1 + TOL && hi[i] >= bb[i].0 - TOL) {
                out.push(b);
            }
        }
        out
    }
}

/// The area of a region drawn as its outer loop then its holes.
fn region_area(ps: &[Poly]) -> f64 {
    let Some(outer) = ps.first() else { return 0.0 };
    signed_area(outer).abs() - pyfmt::sum(ps[1..].iter().map(|h| signed_area(h).abs()))
}

/// A cap of a cached tool: its face, frame, a point inside it, its height.
pub type Cap = (Rc<Face>, Frame, P3, f64);

/// `{c.pid: c}`: later curves win, as in a dict comprehension.
pub fn by_pid(curves: &IndexMap<u64, Curve>) -> HashMap<u64, &Curve> {
    let mut m = HashMap::new();
    for c in curves.values() {
        if let Some(p) = c.pid {
            m.insert(p, c);
        }
    }
    m
}

/// Python's `str()` of a JSON value as a dict or list would print it.
pub fn py_repr(v: &Value) -> String {
    match v {
        Value::Null => "None".into(),
        Value::Bool(b) => if *b { "True" } else { "False" }.into(),
        Value::Number(n) => match n.as_f64() {
            Some(f) if n.is_f64() => pyfmt::repr(f),
            _ => n.to_string(),
        },
        Value::String(s) => format!("'{s}'"),
        Value::Array(a) => format!("[{}]", a.iter().map(py_repr).collect::<Vec<_>>().join(", ")),
        Value::Object(o) => format!("{{{}}}", o.iter().map(|(k, v)| format!("'{}': {}", k, py_repr(v))).collect::<Vec<_>>().join(", ")),
    }
}


/// The planar faces of an extrude's cached tool that cap it at its start:
/// square to the sketch normal, at the end nearest the start plane (the
/// sketch plane moved by the start offset). Empty for a tapered extrude,
/// whose caps differ from its profile.
fn tool_start_cap(f: &Feature, tool: &Body, fr: &Frame) -> Vec<Rc<Face>> {
    if f.params.get("TaperAngle").map(|a| num(a).abs() > 1e-12).unwrap_or(false) {
        return vec![];
    }
    let caps: Vec<(f64, &Rc<Face>)> = tool
        .faces
        .iter()
        .filter(|fc| fc.surface.as_ref().map(|s| s.kind == "plane").unwrap_or(false))
        .filter_map(|fc| {
            let (n, d) = crate::geom::face_plane(fc);
            let c = dot(n, fr.n);
            ((c.abs() - 1.0).abs() < 1e-9).then(|| (d * c.signum(), fc))
        })
        .collect();
    if caps.is_empty() {
        return vec![];
    }
    let d0 = dot(fr.n, fr.o);
    let off = f.params.get("ProfileOffset").filter(|o| !o.is_empty()).map(|o| num(o).abs()).unwrap_or(0.0);
    let gap = |h: f64| (h - d0 - off).abs().min((h - d0 + off).abs());
    let lo = caps.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
    let hi = caps.iter().map(|c| c.0).fold(f64::NEG_INFINITY, f64::max);
    let h = if gap(lo) <= gap(hi) { lo } else { hi };
    caps.into_iter().filter(|c| (c.0 - h).abs() < 1e-6).map(|c| c.1.clone()).collect()
}
