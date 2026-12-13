//! Chamfers, and the edge queries fillets share.

use serde_json::{json, Map, Value};

use super::*;
use crate::facerefs::Tag;
use crate::fusion::Feature;
use crate::geom::{add, cross, dot, mul, norm, sub, unit};
use crate::pyfmt::round;
use crate::sab::P3;
use crate::sketch_emit::{created, cut};

/// (body, edge, face, face) of a straight edge between two planar faces.
pub type EdgeCand = (String, Value, Value, Value);
/// (body, edge, plane face, cylinder face, axis origin, axis, radius).
pub type CircleCand = (String, Value, Value, Value, P3, P3, f64);

/// Python's repr of a list of floats rounded to `k` places.
pub fn rounded_repr(q: &[f64], k: i32) -> String {
    format!("[{}]", q.iter().map(|c| crate::pyfmt::repr(round(*c, k))).collect::<Vec<_>>().join(", "))
}

/// Python's repr of recipe tag groups.
pub fn groups_repr(groups: &[Vec<Tag>]) -> String {
    let g: Vec<String> = groups.iter().map(|g| format!("[{}]", g.iter().map(|(n, t)| format!("('{}', {})", n, t)).collect::<Vec<_>>().join(", "))).collect();
    format!("[{}]", g.join(", "))
}

fn pt(v: &Value, k: &str) -> P3 {
    v.get(k).and_then(p3v).unwrap_or([f64::NAN; 3])
}

impl Replay {
    pub fn edge_candidates(&self, bodies: Option<Vec<String>>) -> R<Vec<EdgeCand>> {
        let mut out = Vec::new();
        let bs = match bodies.filter(|b| !b.is_empty()) {
            Some(b) => b,
            None => self.bodies(),
        };
        for b in bs {
            let faces: IndexMap<String, Value> = self.try_faces(&b)?.into_iter().map(|f| (f.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string(), f)).collect();
            for e in self.try_edges(&b)? {
                let (a, c, m) = (pt(&e, "start"), pt(&e, "end"), pt(&e, "mid"));
                if norm(sub(mul(add(a, c), 0.5), m)) > 1e-6 || norm(sub(a, c)) < 1e-9 {
                    // not a straight edge
                    continue;
                }
                let names: Vec<String> = split_top(e.get("name").and_then(|n| n.as_str()).unwrap_or(""), '|').iter().map(|x| strip_index(x)).collect();
                if names.len() != 2 || !faces.contains_key(&names[0]) || !faces.contains_key(&names[1]) {
                    continue;
                }
                let (f1, f2) = (faces[&names[0]].clone(), faces[&names[1]].clone());
                if !truthy(f1.get("plane_normal")) || !truthy(f2.get("plane_normal")) {
                    continue;
                }
                out.push((b.clone(), e, f1, f2));
            }
        }
        Ok(out)
    }

    /// Circular edges where a planar face meets a cylinder (coaxial with the
    /// plane's normal).
    pub fn circle_candidates(&self, bodies: Option<Vec<String>>) -> R<Vec<CircleCand>> {
        let mut out = Vec::new();
        let bs = match bodies.filter(|b| !b.is_empty()) {
            Some(b) => b,
            None => self.bodies(),
        };
        for b in bs {
            let faces: IndexMap<String, Value> = self.try_faces(&b)?.into_iter().map(|f| (f.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string(), f)).collect();
            for e in self.try_edges(&b)? {
                let names: Vec<String> = split_top(e.get("name").and_then(|n| n.as_str()).unwrap_or(""), '|').iter().map(|x| strip_index(x)).collect();
                if names.len() != 2 || !faces.contains_key(&names[0]) || !faces.contains_key(&names[1]) {
                    continue;
                }
                let (mut fa, mut fb) = (faces[&names[0]].clone(), faces[&names[1]].clone());
                if fa.get("surface_type").and_then(|s| s.as_str()) == Some("cylinder") && truthy(fb.get("plane_normal")) {
                    std::mem::swap(&mut fa, &mut fb);
                }
                if !(truthy(fa.get("plane_normal")) && fb.get("surface_type").and_then(|s| s.as_str()) == Some("cylinder")) {
                    continue;
                }
                let cyl = fb.get("cylinder").filter(|c| truthy(Some(c))).cloned().unwrap_or(json!({}));
                let ax = unit(cyl.get("axis").and_then(p3v).unwrap_or([0.0; 3]));
                if norm(ax) < 0.5 || (dot(ax, pt(&fa, "plane_normal")).abs() - 1.0).abs() > 1e-7 {
                    continue;
                }
                let org = cyl.get("origin").and_then(p3v).ok_or("'origin'")?;
                let r = cyl.get("radius").and_then(|r| r.as_f64()).ok_or("'radius'")?;
                out.push((b.clone(), e, fa, fb, org, ax, r));
            }
        }
        Ok(out)
    }

    /// Is there a final cone on this axis through (level, r) and (level2, r2)?
    pub fn match_cone(&self, origin: P3, ax: P3, level: f64, r_at_level: f64, level2: f64, r_at_level2: f64) -> bool {
        for &(p, cax, _rr, t0, t1, r0, r1) in &self.final_cyls {
            if (r0 - r1).abs() < TOL || (dot(cax, ax).abs() - 1.0).abs() > 1e-7 {
                continue;
            }
            let q = sub(origin, p);
            if norm(sub(q, mul(cax, dot(q, cax)))) > TOL {
                continue;
            }
            // radius as a function of the position along cax
            let k = if t1 != t0 { (r1 - r0) / (t1 - t0) } else { 0.0 };
            let rad = |t: f64| r0 + k * (t - t0);
            let a = dot(sub(add(origin, mul(ax, level)), p), cax);
            let c = dot(sub(add(origin, mul(ax, level2)), p), cax);
            if (rad(a) - r_at_level).abs() < TOL && (rad(c) - r_at_level2).abs() < TOL {
                return true;
            }
        }
        false
    }

    /// Is plane (m, off) a final face plane whose face contains a probe?
    pub fn match_plane(&self, m: P3, off: f64, probes: &[P3]) -> bool {
        for (fnrm, fd, fr, polys) in &self.final_planes {
            let c = dot(*fnrm, m);
            if (c.abs() - 1.0).abs() < 1e-7 && (off * if c > 0.0 { 1.0 } else { -1.0 } - fd).abs() < TOL {
                if probes.is_empty() || probes.iter().any(|q| pip(fr.to2(*q), polys)) {
                    return true;
                }
            }
        }
        false
    }

    fn chamfer_kw(&self, mut kw: Map<String, Value>) -> Map<String, Value> {
        if !kw.contains_key("body") {
            let edges: Vec<P3> = kw.get("edges").and_then(|e| e.as_array()).into_iter().flatten().filter_map(p3v).collect();
            kw.extend(self.scope(&edges));
        }
        kw
    }

    pub(super) fn set_edges(&mut self, name: &str, v: Value) {
        let e = self.rep.entry("edges".to_string()).or_insert_with(|| json!({}));
        if let Some(m) = e.as_object_mut() {
            m.insert(name.to_string(), v);
        }
    }

    /// Pick the edges whose bevel plane is in the final BRep. Equal-distance
    /// chamfers use `Distance`; two-distance ones `Distance 1` / `Distance 2`
    /// (setback on the first / second face, tried both ways round).
    pub fn chamfer(&mut self, f: &Feature) -> R {
        let name = f.name();
        let pnum = |k: &str| num(f.params.get(k).map(String::as_str).unwrap_or(""));
        let pairs: Vec<(f64, f64)> = if f.params.contains_key("Distance") {
            let d = pnum("Distance");
            vec![(d, d)]
        } else {
            let (a, b) = (pnum("Distance 1"), pnum("Distance 2"));
            vec![(a, b), (b, a)]
        };
        let mut picks: Vec<P3> = Vec::new();
        let mut flips: Vec<usize> = Vec::new();
        let parts: Vec<String> = f.guids.iter().filter_map(|g| self.dz.bodies.get(g).cloned()).collect();
        let parts = if parts.is_empty() { None } else { Some(parts) };
        // body by body, as Python's generator runs: the loop's own model
        // queries come between one body's scan and the next
        let scan: Vec<String> = match parts.clone() {
            Some(p) => p,
            None => self.bodies(),
        };
        for sb in scan {
        for (b, e, f1, f2) in self.edge_candidates(Some(vec![sb]))? {
            let u = unit(sub(pt(&e, "end"), pt(&e, "start")));
            let (n1, n2) = (pt(&f1, "plane_normal"), pt(&f2, "plane_normal"));
            if (dot(n1, n2).abs() - 1.0).abs() < 1e-9 {
                continue;
            }
            let m0 = pt(&e, "mid");
            let t1 = unit(cross(n1, u));
            let t2 = unit(cross(n2, u));
            let mut hit = None;
            for (k, (d1, d2)) in pairs.iter().enumerate() {
                for s1 in [1.0, -1.0] {
                    for s2 in [1.0, -1.0] {
                        let p1 = add(m0, mul(t1, s1 * d1));
                        let p2 = add(m0, mul(t2, s2 * d2));
                        let mm = unit(cross(sub(p2, p1), u));
                        if norm(mm) < 0.5 {
                            continue;
                        }
                        let off = dot(mm, p1);
                        if (dot(mm, n1).abs() - 1.0).abs() < 1e-7 || (dot(mm, n2).abs() - 1.0).abs() < 1e-7 {
                            continue;
                        }
                        let (a, c2) = (pt(&e, "start"), pt(&e, "end"));
                        let probes: Vec<P3> = [-0.4, -0.2, 0.0, 0.2, 0.4].iter().map(|q| add(mul(add(p1, p2), 0.5), mul(sub(c2, a), *q))).collect();
                        if self.match_plane(mm, off, &probes) && !self.plane_in_model(mm, off, &b)? {
                            hit = Some(k);
                        }
                    }
                }
            }
            if let Some(k) = hit {
                picks.push(m0);
                flips.push(k);
            }
        }
        }
        // circular edges (a plane meeting a cylinder): the bevel is a cone
        for (_b, e, _fp, fc, org, ax, rr) in self.circle_candidates(parts)? {
            let m0 = pt(&e, "mid");
            let level = dot(sub(m0, org), ax);
            // which way along the axis the cylinder runs from this edge
            let side = dot(sub(pt(&fc, "point"), org), ax) - level;
            let sgn = if side > 0.0 { 1.0 } else { -1.0 };
            let mut hit = None;
            for (k, (d1, d2)) in pairs.iter().enumerate() {
                // d_plane: radial setback on the plane, d_cyl: axial on the cylinder
                for (d_plane, d_cyl) in [(*d1, *d2), (*d2, *d1)] {
                    for rs in [-1.0, 1.0] {
                        if self.match_cone(org, ax, level, rr + rs * d_plane, level + sgn * d_cyl, rr) {
                            hit = Some(k);
                        }
                    }
                }
            }
            if let Some(k) = hit {
                if !picks.contains(&m0) {
                    picks.push(m0);
                    flips.push(k);
                }
            }
        }
        if picks.is_empty() {
            if self.chamfer_refs(f)? {
                return Ok(());
            }
            self.warn(format!("{}: no edges matched", name));
            return Ok(());
        }
        let mut kw = Map::new();
        kw.insert("edges".into(), json!(picks));
        kw.insert("name".into(), json!(name));
        if f.params.contains_key("Distance") {
            kw.insert("distance".into(), json!(mag(&f.params["Distance"])));
        } else {
            kw.insert("distance".into(), json!(mag(&f.params["Distance 1"])));
            kw.insert("distance2".into(), json!(mag(&f.params["Distance 2"])));
            if !flips.is_empty() && flips.iter().all(|x| *x == 1) {
                kw.insert("flip".into(), json!(true));
            }
        }
        let kw = self.chamfer_kw(kw);
        self.cmd("solid.chamfer", Value::Object(kw))?;
        self.feature_done(&name);
        let rounded: Vec<Vec<f64>> = picks.iter().map(|q| q.iter().map(|c| round(*c, 4)).collect()).collect();
        self.set_edges(&name, json!(rounded));
        Ok(())
    }

    /// Midpoints of the model edges lying along a Fusion edge (sampled as
    /// `poly`): SolidCraft may split one Fusion edge into several.
    pub fn edge_pieces(&self, poly: &[P3], tol: f64) -> Option<Vec<P3>> {
        let dist = |p: P3| {
            let d: Vec<f64> = (0..poly.len().saturating_sub(1)).map(|i| seg_dist3(p, poly[i], poly[i + 1])).collect();
            pymin(&d)
        };
        let mut out = Vec::new();
        for body in self.bodies() {
            let Ok(edges) = self.try_edges(&body) else { continue };
            for e in edges {
                if ["start", "mid", "end"].iter().all(|k| dist(pt(&e, k)) < tol) {
                    out.push(pt(&e, "mid"));
                }
            }
        }
        if out.is_empty() {
            None
        } else {
            Some(out)
        }
    }

    /// [(point, first face faces up less)] on the edges Fusion's edge recipes
    /// name (an edge split by later features: every piece).
    pub fn recipe_edges(&mut self, f: &Feature) -> Vec<(P3, Option<bool>)> {
        let mut out = Vec::new();
        for rc in self.recipes(f, None, &[]) {
            if rc.kind != "edge" {
                continue;
            }
            let Some((mid, na, nb)) = self.ref_edge(&rc) else {
                let g = &rc.groups[..rc.groups.len().min(2)];
                self.warn(format!("{}: edge {} not found", f.name(), groups_repr(g)));
                continue;
            };
            let fl = match (na, nb) {
                (Some(a), Some(b)) => Some(a[2] < b[2] - 1e-9),
                _ => None,
            };
            let qs = match mid {
                EdgeAt::One(p) => vec![p],
                EdgeAt::Many(v) => v,
            };
            for q in qs {
                out.push((q.map(|c| round(c, 9)), fl));
            }
        }
        out
    }

    /// Chamfer the edges Fusion's edge recipes name; where SolidCraft refuses
    /// (the bevel's contact line runs off a short face, which Fusion's runs
    /// past), the edges it accepts natively and the rest as Fusion's bevel, a
    /// triangle cut along each edge.
    fn chamfer_refs(&mut self, f: &Feature) -> R<bool> {
        match self.chamfer_refs_native(f) {
            Ok(b) => Ok(b),
            Err(e) => {
                if !e.contains("not supported") && !e.contains("SMLib") {
                    return Err(e);
                }
                self.chamfer_emulate(f, e)
            }
        }
    }

    fn chamfer_emulate(&mut self, f: &Feature, err: E) -> R<bool> {
        let name = f.name();
        let rec = self.recipe_edges(f);
        let picks: Vec<P3> = rec.iter().map(|(q, _)| *q).collect();
        let fl_of = |q: &P3| rec.iter().rev().find(|(x, _)| x == q).and_then(|(_, fl)| *fl);
        let two = !f.params.contains_key("Distance");
        let p = |k: &str| f.params.get(k).cloned().ok_or_else(|| format!("'{k}'"));
        let d1 = num(&if two { p("Distance 1")? } else { p("Distance")? });
        let d2 = if two { num(&p("Distance 2")?) } else { d1 };
        let mut base = Map::new();
        base.insert("distance".into(), json!(mag(&if two { p("Distance 1")? } else { p("Distance")? })));
        base.insert("tangent_chain".into(), json!(false));
        if two {
            base.insert("distance2".into(), json!(mag(&p("Distance 2")?)));
        }
        let with = |edges: Vec<P3>, flip: bool| {
            let mut m = Map::new();
            m.insert("edges".into(), json!(edges));
            m.extend(base.clone());
            m.insert("flip".into(), json!(flip));
            Value::Object(m)
        };
        let mut ok2: Vec<(P3, bool)> = Vec::new();
        for q in &picks {
            let flips: &[bool] = if two { &[false, true] } else { &[false] };
            for &flip in flips {
                if self.dry("solid.chamfer", with(vec![*q], flip)) {
                    ok2.push((*q, flip));
                    break;
                }
            }
        }
        // one flip for every edge SolidCraft takes: the commonest
        let mut ok: Vec<P3> = Vec::new();
        let mut fl = false;
        if !ok2.is_empty() {
            fl = ok2.iter().filter(|(_, x)| *x).count() * 2 > ok2.len();
            ok = ok2.iter().filter(|(_, x)| *x == fl).map(|(q, _)| *q).collect();
            while !ok.is_empty() && !self.dry("solid.chamfer", with(ok.clone(), fl)) {
                ok.pop();
            }
        }
        let rest: Vec<P3> = picks.iter().copied().filter(|q| !ok.contains(q)).collect();
        let ends = self.edge_ends(&picks)?;
        let mut plans = Vec::new();
        for q in rest {
            let pl = self.chamfer_shape(q, d1, d2, fl_of(&q), &ends)?;
            plans.push((q, pl));
        }
        if !plans.iter().all(|(_, pl)| pl.is_some()) && ok.is_empty() {
            return Err(err);
        }
        if !ok.is_empty() {
            let mut kw = Map::new();
            kw.insert("edges".into(), json!(ok));
            kw.insert("name".into(), json!(name));
            kw.extend(base.clone());
            kw.insert("flip".into(), json!(fl));
            kw.extend(self.scope(&ok));
            self.cmd("solid.chamfer", Value::Object(kw))?;
        }
        let mut k = 0;
        let mut left: Vec<P3> = Vec::new();
        for (q, pl) in &plans {
            let Some(pl) = pl else {
                left.push(*q);
                continue;
            };
            let nm = if ok.is_empty() && k == 0 { name.clone() } else { format!("{} ({})", name, k + if ok.is_empty() { 1 } else { 2 }) };
            let cp = self.cmd("edit.checkpoint", json!({}))?.get("checkpoint").cloned().ok_or("'checkpoint'")?;
            match self.chamfer_by_profile(&nm, pl) {
                Ok(()) => k += 1,
                Err(e2) => {
                    self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}))?;
                    left.push(*q);
                    self.warn(format!("{}: Fusion's bevel of the edge at {} not built ({})", name, rounded_repr(q, 3), cut(&e2, 160)));
                }
            }
        }
        if k > 0 {
            self.warn(format!("{}: {} edge(s) SolidCraft cannot chamfer (the bevel runs past a short face) built as Fusion's bevel, a triangle cut along the edge", name, k));
        }
        if !left.is_empty() {
            let l: Vec<String> = left.iter().map(|q| rounded_repr(q, 3)).collect();
            self.warn(format!("{}: {} of {} edges left sharp: [{}]", name, left.len(), picks.len(), l.join(", ")));
        }
        self.feature_done(&name);
        let mut all: Vec<P3> = ok.clone();
        all.extend(plans.iter().filter(|(_, pl)| pl.is_some()).map(|(q, _)| *q));
        self.set_edges(&name, json!(all));
        Ok(true)
    }

    /// Fusion's bevel of the straight edge at q between two planes: (mid,
    /// along, T1, T2, body, start plane, end plane), T1 on Fusion's first face
    /// (the one facing up less when first_lower).
    fn chamfer_shape(&mut self, q: P3, d1: f64, d2: f64, first_lower: Option<bool>, ends: &[Ends]) -> R<Option<ChamferPlan>> {
        let (es, body) = self.chain_edges(&[q])?;
        let Some((e, fa, fb)) = es.into_iter().next() else { return Ok(None) };
        let body = body.unwrap_or_default();
        if !(truthy(fa.get("plane_normal")) && truthy(fb.get("plane_normal"))) {
            return Ok(None);
        }
        let (a, b, m) = (pt(&e, "start"), pt(&e, "end"), pt(&e, "mid"));
        let u = unit(sub(b, a));
        if norm(cross(sub(m, a), u)) > 1e-6 {
            return Ok(None);
        }
        let (mut fa, mut fb) = (fa, fb);
        let (mut na, mut nb) = (unit(pt(&fa, "plane_normal")), unit(pt(&fb, "plane_normal")));
        if let Some(fl) = first_lower {
            if (na[2] < nb[2] - 1e-9) != fl {
                std::mem::swap(&mut fa, &mut fb);
                std::mem::swap(&mut na, &mut nb);
            }
        }
        let mut ws = Vec::new();
        for n in [na, nb] {
            let mut w = unit(cross(n, u));
            if !self.inside(&body, sub(add(m, mul(w, 0.05)), mul(n, 0.01))) {
                w = mul(w, -1.0);
            }
            ws.push(w);
        }
        // a convex edge only: the bevel takes material away
        if !self.inside(&body, add(m, mul(add(ws[0], ws[1]), 0.01))) {
            return Ok(None);
        }
        let (t1, t2) = (add(m, mul(ws[0], d1)), add(m, mul(ws[1], d2)));
        let others: Vec<Ends> = ends.iter().copied().filter(|x| norm(sub(x.2, m)) > 1e-3).collect();
        let pa = self.round_end(&body, a, mul(u, -1.0), &others, (&fa, &fb))?;
        let pb = self.round_end(&body, b, u, &others, (&fa, &fb))?;
        Ok(Some((m, u, t1, t2, body, pa, pb)))
    }

    fn chamfer_by_profile(&mut self, name: &str, pl: &ChamferPlan) -> R {
        let (m, u, t1, t2, _body, pa, pb) = pl;
        let xd = unit(sub(*t1, *m));
        let yd = cross(*u, xd);
        let to2 = |w: P3| {
            let q = sub(w, *m);
            [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        };
        let sk = format!("{} profile", name);
        self.free_name(&sk);
        self.cmd("sketch.create", json!({"plane": {"origin": m, "x_dir": xd, "y_dir": yd}, "name": sk}))?;
        let l1 = created(&self.cmd("sketch.line", json!({"points": [to2(*t1), to2(*m)], "infer": false, "connect": false}))?, "curves")?;
        let l2 = created(&self.cmd("sketch.line", json!({"points": [format!("{l1}.end"), to2(*t2)], "infer": false, "connect": false}))?, "curves")?;
        self.cmd("sketch.line", json!({"points": [format!("{l2}.end"), format!("{l1}.start")], "infer": false, "connect": false}))?;
        self.cmd("sketch.finish", json!({}))?;
        let seed = mul(add(add(sub(*t1, *m), sub(*t2, *m)), [0.0, 0.0, 0.0]), 1.0 / 3.0);
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(sk));
        kw.insert("profiles".into(), json!([{"point": to2(add(*m, seed))}]));
        kw.insert("from_".into(), json!({"plane": {"origin": pa.0, "normal": pa.1}}));
        kw.insert("to".into(), json!({"plane": {"origin": pb.0, "normal": pb.1}}));
        kw.insert("operation".into(), json!("cut"));
        kw.insert("name".into(), json!(name));
        self.solid_extrude(kw)?;
        let w = self.cmd("timeline.inspect", json!({"feature": name}))?;
        let w = match w.get("warning") {
            Some(Value::String(s)) => s.clone(),
            Some(v) if truthy(Some(v)) => v.to_string(),
            _ => String::new(),
        };
        if w.contains("no material") {
            return Err("it removes no material".into());
        }
        self.feature_done(name);
        Ok(())
    }

    /// Chamfer the edges Fusion's edge recipes name. Fusion's first distance
    /// runs along the recipe's first face; SolidCraft's along the face that
    /// faces up most unless flipped.
    fn chamfer_refs_native(&mut self, f: &Feature) -> R<bool> {
        let name = f.name();
        let mut picks: Vec<P3> = Vec::new();
        let mut flips: Vec<bool> = Vec::new();
        for (q, fl) in self.recipe_edges(f) {
            picks.push(q);
            if let Some(fl) = fl {
                flips.push(fl);
            }
        }
        if picks.is_empty() {
            return Ok(false);
        }
        let mut kw = Map::new();
        kw.insert("edges".into(), json!(picks));
        kw.insert("name".into(), json!(name));
        kw.insert("tangent_chain".into(), json!(false));
        if f.params.contains_key("Distance") {
            kw.insert("distance".into(), json!(mag(&f.params["Distance"])));
        } else {
            kw.insert("distance".into(), json!(mag(f.params.get("Distance 1").ok_or("'Distance 1'")?)));
            kw.insert("distance2".into(), json!(mag(f.params.get("Distance 2").ok_or("'Distance 2'")?)));
            // Fusion's first face is the recipe's first; try that way round
            // first, then the other (one flip serves every edge)
            let first = !flips.is_empty() && flips.iter().filter(|x| **x).count() * 2 > flips.len();
            let mut used = first;
            for flip in [first, !first] {
                used = flip;
                kw.insert("flip".into(), json!(flip));
                let k2 = self.chamfer_kw(kw.clone());
                match self.cmd("solid.chamfer", Value::Object(k2)) {
                    Ok(_) => break,
                    Err(e) => {
                        if flip != first {
                            return Err(e.into());
                        }
                    }
                }
            }
            if used != first || (!flips.is_empty() && flips.iter().any(|x| *x) && !flips.iter().all(|x| *x)) {
                self.warn(format!("{}: distances set the other way round from the recipe's first face", name));
            }
            self.feature_done(&name);
            self.set_edges(&name, json!(picks));
            return Ok(true);
        }
        let k2 = self.chamfer_kw(kw);
        self.cmd("solid.chamfer", Value::Object(k2))?;
        self.feature_done(&name);
        self.set_edges(&name, json!(picks));
        Ok(true)
    }

    pub fn plane_in_model(&self, m: P3, off: f64, body: &str) -> R<bool> {
        for x in self.try_faces(body)? {
            if x.get("surface_type").and_then(|s| s.as_str()) != Some("plane") || !truthy(x.get("plane_normal")) {
                continue;
            }
            let c = dot(pt(&x, "plane_normal"), m);
            if (c.abs() - 1.0).abs() < 1e-7 && (dot(m, pt(&x, "point")) - off).abs() < TOL {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// A plane: a point on it and its normal.
pub type PlaneAt = (P3, P3);
/// (mid, along, T1, T2, body, start plane, end plane)
pub type ChamferPlan = (P3, P3, P3, P3, String, PlaneAt, PlaneAt);
