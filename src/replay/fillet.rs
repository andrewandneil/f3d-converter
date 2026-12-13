//! Fillets: the edges a round of the radius leaves a trace of in Fusion's
//! final B-rep, rounded natively, or (where SolidCraft refuses) as Fusion's
//! exact round: a profile cut along the edge, turned about an axis, or swept
//! along a chain.

use serde_json::{json, Map, Value};

use super::chamfer::{rounded_repr, PlaneAt};
use super::*;
use crate::fusion::Feature;
use crate::geom::{add, cross, dot, mul, norm, sub, unit};
use crate::pyfmt::{self, fmt_g, round};
use crate::sab::P3;
use crate::sketch_emit::{created, cut};

/// Fusion's round of a straight edge between two planes: the cylinder (axis
/// point, axis), the unit directions from its axis to the lines it touches
/// the planes along, whether it takes material away, its run along the axis,
/// the body, the edge's span, the planes it ends on; a run-out's end.
#[derive(Debug, Clone, PartialEq)]
pub struct Straight {
    pub o: P3,
    pub ax: P3,
    pub u1: P3,
    pub u2: P3,
    pub convex: bool,
    pub s0: f64,
    pub s1: f64,
    pub body: String,
    pub span: (f64, f64),
    pub pa: PlaneAt,
    pub pb: PlaneAt,
    pub end: Option<P3>,
}

/// Fusion's round of a circular edge where a plane meets a cylinder square
/// to it: axis point, axis, wall radius, the plane's outward normal, the side
/// of the wall the material is on, the edge's ends, body, end planes.
#[derive(Debug, Clone, PartialEq)]
pub struct Arc {
    pub c: P3,
    pub ax: P3,
    pub big_r: f64,
    pub t: P3,
    pub side: f64,
    pub a: P3,
    pub b: P3,
    pub body: String,
    pub pa: PlaneAt,
    pub pb: PlaneAt,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Plan {
    S(Straight),
    A(Arc),
}

impl Plan {
    fn is_arc(&self) -> bool {
        matches!(self, Plan::A(_))
    }
    fn body(&self) -> &str {
        match self {
            Plan::S(s) => &s.body,
            Plan::A(a) => &a.body,
        }
    }
}

fn pt(v: &Value, k: &str) -> P3 {
    v.get(k).and_then(p3v).unwrap_or([f64::NAN; 3])
}

fn sname(v: &Value) -> String {
    v.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string()
}

fn faces_by_name(faces: Vec<Value>) -> IndexMap<String, Value> {
    faces.into_iter().map(|f| (sname(&f), f)).collect()
}

fn edge_face_names(e: &Value) -> Vec<String> {
    split_top(e.get("name").and_then(|n| n.as_str()).unwrap_or(""), '|').iter().map(|x| strip_index(x)).collect()
}

fn mm(x: f64) -> String {
    format!("{} mm", fmt_g(x, 9))
}

/// A round kept of an earlier fillet: (axis point, axis, radius).
pub type Cyl = (P3, P3, f64);

impl Replay {
    pub fn fillet(&mut self, f: &Feature) -> R {
        let name = f.name();
        let r = num(f.params.get("Radius").map(String::as_str).unwrap_or(""));
        let mut picks: Vec<P3> = Vec::new();
        for (_b, e, f1, f2) in self.edge_candidates(None)? {
            let u = unit(sub(pt(&e, "end"), pt(&e, "start")));
            let (n1, n2) = (pt(&f1, "plane_normal"), pt(&f2, "plane_normal"));
            let c = dot(n1, n2);
            let m0 = pt(&e, "mid");
            let mut hit = false;
            for s1 in [1.0, -1.0] {
                for s2 in [1.0, -1.0] {
                    let den = 1.0 + s1 * s2 * c;
                    if den.abs() < 1e-9 {
                        continue;
                    }
                    let ctr = sub(m0, mul(add(mul(n1, s1), mul(n2, s2)), r / den));
                    for &(p, ax, rr, t0, t1, r0, r1) in &self.final_cyls {
                        if (dot(ax, u).abs() - 1.0).abs() > 1e-7 {
                            continue;
                        }
                        let q = sub(ctr, p);
                        let tq = dot(q, ax);
                        if norm(sub(q, mul(ax, tq))) > TOL {
                            continue;
                        }
                        if (r0 - r1).abs() < TOL {
                            // cylinder
                            if (rr - r).abs() < TOL && t0 - TOL <= tq && tq <= t1 + TOL {
                                hit = true;
                            }
                        } else if (r0 - r).abs() < TOL || (r1 - r).abs() < TOL {
                            // tilted later
                            hit = true;
                        }
                    }
                }
            }
            if hit {
                picks.push(m0);
            }
        }
        for q in self.round_edges(r)? {
            if picks.iter().all(|x| norm(sub(q, *x)) > 1e-6) {
                picks.push(q);
            }
        }
        if picks.len() > 1 {
            // rounds of this radius a later fillet makes leave the same
            // trace: where Fusion's recipes name edges that are all among
            // them, only those
            let nw = self.rep.get("warnings").and_then(|w| w.as_array()).map(|a| a.len()).unwrap_or(0);
            let rec: Vec<P3> = self.recipe_edges(f).into_iter().map(|(q, _)| q).collect();
            if let Some(a) = self.rep.get_mut("warnings").and_then(|w| w.as_array_mut()) {
                a.truncate(nw);
            }
            let near = |q: &P3, x: &P3| norm(sub(*q, *x)) < 1e-4;
            if !rec.is_empty() && rec.iter().all(|q| picks.iter().any(|x| near(q, x))) {
                let mine: Vec<P3> = picks.iter().filter(|x| rec.iter().any(|q| near(q, x))).cloned().collect();
                if mine.len() < picks.len() {
                    picks = mine;
                }
            }
        }
        if picks.is_empty() {
            // nothing in the final B-rep shows it: the edges Fusion's
            // recipes name
            picks = self.recipe_edges(f).into_iter().map(|(q, _)| q).collect();
            if !picks.is_empty() {
                self.warn(format!("{}: edges taken from Fusion's edge references (no trace in the final B-rep)", name));
            }
        }
        if picks.is_empty() {
            self.warn(format!("{}: no edges matched", name));
            return Ok(());
        }
        let rad = mag(f.params.get("Radius").ok_or("'Radius'")?);
        let runouts = match self.runout_plans(&name, &picks, num(&rad)) {
            Ok(r) => r,
            Err(e) => {
                self.warn(format!("{}: its run-outs not worked out ({})", name, cut(&e, 120)));
                vec![]
            }
        };
        let first: R = (|| {
            let mut kw = Map::new();
            kw.insert("edges".into(), json!(picks));
            kw.insert("radius".into(), json!(rad));
            kw.insert("name".into(), json!(name));
            kw.extend(self.scope(&picks));
            self.cmd("solid.fillet", Value::Object(kw))?;
            for (i, pl) in runouts.iter().enumerate() {
                let nm = format!("{} (run-out {})", name, i + 1);
                let cp = self.checkpoint()?;
                if let Err(e3) = self.fillet_by_profile(&nm, pl, &rad, true, true) {
                    self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}))?;
                    self.warn(format!("{}: its run-out past {} not built ({})", name, rounded_repr(&pl.end.unwrap(), 3), cut(&e3, 160)));
                }
            }
            if !runouts.is_empty() {
                self.warn(format!(
                    "{}: Fusion's ball runs on past {} free end(s) along the tangent of its path; built as the round's corner along that line",
                    name,
                    runouts.len()
                ));
            }
            Ok(())
        })();
        if let Err(e) = first {
            if !e.contains("not supported") && !e.contains("SMLib") {
                return Err(e);
            }
            match self.fillet_emulate(f, &name, r, &rad, picks, e)? {
                Some(p) => picks = p,
                None => return Ok(()),
            }
        }
        self.feature_done(&name);
        let rounded: Vec<Vec<f64>> = picks.iter().map(|q| q.iter().map(|c| round(*c, 4)).collect()).collect();
        self.set_edges(&name, json!(rounded));
        Ok(())
    }

    pub fn checkpoint(&self) -> R<Value> {
        let r = self.cmd("edit.checkpoint", json!({}))?;
        r.get("checkpoint").cloned().ok_or_else(|| "'checkpoint'".to_string())
    }

    fn restore(&self, cp: &Value) -> R {
        self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}))?;
        Ok(())
    }

    fn fillet_cmd(&self, edges: &[P3], rad: &str, name: &str) -> R<Value> {
        let mut kw = Map::new();
        kw.insert("edges".into(), json!(edges));
        kw.insert("radius".into(), json!(rad));
        kw.insert("tangent_chain".into(), json!(false));
        kw.insert("name".into(), json!(name));
        kw.extend(self.scope(edges));
        Ok(self.cmd("solid.fillet", Value::Object(kw))?)
    }

    /// The fillet as SolidCraft cannot make it: the edges it can, the rest as
    /// Fusion's exact rounds. The picks it ends with; None when it has
    /// reported the feature itself.
    fn fillet_emulate(&mut self, _f: &Feature, name: &str, r: f64, rad: &str, picks: Vec<P3>, e: E) -> R<Option<Vec<P3>>> {
        // keep the edges SolidCraft can round; name the rest. Fusion's
        // references name every edge of the round: no tangent propagation
        // here, so one refused edge does not take the rest
        let one = |edges: &[P3]| json!({"edges": edges, "radius": rad, "tangent_chain": false});
        let ends0 = self.edge_ends(&picks)?;
        if joined(&ends0) && self.fillet_past_ends(name, &picks, rad)? {
            self.feature_done(name);
            let rounded: Vec<Vec<f64>> = picks.iter().map(|q| q.iter().map(|c| round(*c, 4)).collect()).collect();
            self.set_edges(name, json!(rounded));
            return Ok(None);
        }
        let mut ok: Vec<P3> = picks.iter().copied().filter(|p| self.dry("solid.fillet", one(&[*p]))).collect();
        while !ok.is_empty() && !self.dry("solid.fillet", one(&ok)) {
            ok.pop();
        }
        let rest: Vec<P3> = picks.iter().copied().filter(|p| !ok.contains(p)).collect();
        // Fusion's round of each refused edge, cut (or added) exactly as its
        // final B-rep has it
        let ends = self.edge_ends(&picks)?;
        let mut plans: Vec<(P3, Option<Plan>)> = Vec::new();
        for p in &rest {
            let pl = self.any_shape(*p, r, &ends)?;
            plans.push((*p, pl));
        }
        // a round SolidCraft makes beside one it refuses ends square on a cap
        // of its own, leaving a wedge where Fusion's two meet on their mitre:
        // those neighbours are built the same way as the refused ones
        let ends_of = |q: P3| -> Vec<P3> { ends.iter().find(|e| norm(sub(e.2, q)) < 1e-3).map(|e| vec![e.0, e.1]).unwrap_or_default() };
        let touches = |q: P3, p: P3| ends_of(q).iter().any(|a| ends_of(p).iter().any(|b| norm(sub(*a, *b)) < 1e-4));
        let near: Vec<P3> = ok.iter().copied().filter(|q| rest.iter().any(|p| touches(*q, *p))).collect();
        let mut moved: Vec<P3> = Vec::new();
        for q in near {
            // (straight ones only: turned tools meeting on a mitre do not
            // survive SolidCraft's booleans)
            let pl = self.fillet_shape(q, r, &ends)?.map(Plan::S);
            if pl.is_some() && plans.iter().all(|(_, x)| x.is_some()) {
                plans.push((q, pl));
                if let Some(i) = ok.iter().position(|x| *x == q) {
                    ok.remove(i);
                }
                moved.push(q);
            }
        }
        // the turned rounds SolidCraft makes beside a refused one: their
        // shape, for the sliver between the cap SolidCraft ends them on and
        // Fusion's mitre
        let mut caps: Vec<(P3, Arc)> = Vec::new();
        let mut pairs: Vec<(P3, P3)> = Vec::new();
        let mut k = 0usize;
        let mut pre_done = false;
        for q in ok.clone() {
            if rest.iter().any(|p| touches(q, *p)) {
                if let Some(pl) = self.fillet_arc_shape(q, r, &ends)? {
                    caps.push((q, pl));
                    let prt: Vec<P3> = plans.iter().filter(|(p, x)| x.as_ref().map(|x| x.is_arc()).unwrap_or(false) && touches(q, *p)).map(|(p, _)| *p).collect();
                    if prt.len() == 1 {
                        pairs.push((q, prt[0]));
                    }
                }
            }
        }
        // two turned rounds meeting on a mitre: one corner profile swept
        // along both edges, mitred where they meet
        for (q, p) in pairs {
            if !ok.contains(&q) || ok.len() < 2 {
                continue;
            }
            let cp0 = self.checkpoint()?;
            let okq: Vec<P3> = ok.iter().copied().filter(|x| *x != q).collect();
            if self.fillet_cmd(&okq, rad, name).is_err() {
                self.restore(&cp0)?;
                continue;
            }
            if self.round_chain(&format!("{} (2)", name), &[q, p], &ends, rad)? {
                ok = okq;
                plans.retain(|(x, _)| *x != p);
                caps.retain(|(x, _)| *x != q);
                k += 2;
                pre_done = true;
            } else {
                self.restore(&cp0)?;
            }
        }
        if ok.is_empty() && !plans.iter().all(|(_, pl)| pl.is_some()) {
            return Err(e);
        }
        let mut names: std::collections::VecDeque<String> = std::collections::VecDeque::new();
        if !pre_done {
            names.push_back(name.to_string());
        }
        for i in (if pre_done { 3 } else { 2 })..99 {
            names.push_back(format!("{} ({})", name, i));
        }
        let mut next_name = move || names.pop_front().ok_or_else(|| "StopIteration".to_string());
        // every edge Fusion rounds as SolidCraft cannot: all of them as one
        // tool, each piece ending on the mitre with the next, so the rounds
        // meet as Fusion's do
        if !ok.is_empty() && joined(&ends) {
            let mut whole: Vec<(P3, Option<Plan>)> = Vec::new();
            for p in &picks {
                let pl = self.any_shape(*p, r, &ends)?;
                whole.push((*p, pl));
            }
            if whole.iter().all(|(_, pl)| pl.is_some()) && (self.round_chain(name, &picks, &ends, rad)? || self.round_all(name, &whole, rad)) {
                ok.clear();
                plans.clear();
                k = whole.len();
                self.warn(format!(
                    "{}: SolidCraft cannot round {} of its {} edges (Fusion's ball rolls past a short face); all built as Fusion's exact round, profiles cut along the edges",
                    name,
                    rest.len(),
                    picks.len()
                ));
            }
        }
        if !ok.is_empty() && !pre_done {
            let nm = next_name()?;
            self.fillet_cmd(&ok, rad, &nm)?;
        }
        let mut order: Vec<(P3, Option<Plan>)> = plans.clone();
        order.sort_by_key(|(_, pl)| pl.as_ref().map(|x| x.is_arc()).unwrap_or(false));
        for (p, pl) in order {
            let Some(pl) = pl else { continue };
            let nm = next_name()?;
            let cp = self.checkpoint()?;
            let res = match &pl {
                Plan::A(a) => self.fillet_by_revolve(&nm, a, rad, true).map(|_| ()),
                Plan::S(s) => self.fillet_by_profile(&nm, s, rad, true, false).map(|_| ()),
            };
            match res {
                Ok(()) => k += 1,
                Err(e2) => {
                    self.restore(&cp)?;
                    if moved.contains(&p) {
                        let cp2 = self.checkpoint()?;
                        // SolidCraft's own round of it, as before
                        if self.fillet_cmd(&[p], rad, &nm).is_ok() {
                            k += 1;
                            continue;
                        }
                        self.restore(&cp2)?;
                    }
                    for x in plans.iter_mut() {
                        if x.0 == p {
                            x.1 = None;
                        }
                    }
                    self.warn(format!("{}: Fusion's round of the edge at {} not built ({})", name, rounded_repr(&p, 3), cut(&e2, 160)));
                }
            }
        }
        for (q, pl) in &caps {
            let built: Vec<P3> = plans.iter().filter(|(_, x)| x.is_some()).map(|(p, _)| *p).collect();
            for (x, y) in [(pl.a, pl.b), (pl.b, pl.a)] {
                if !built.iter().any(|p| ends_of(*p).iter().any(|b| norm(sub(x, *b)) < 1e-4)) {
                    continue;
                }
                let Some(m) = ends.iter().find(|e| norm(sub(e.2, *q)) < 1e-3).map(|e| e.2) else { continue };
                let d = mul(edge_tangent(x, y, m), -1.0);
                let nm = if x == pl.a { pl.pa } else { pl.pb };
                if norm(sub(nm.0, x)) > 1e-6 || dot(unit(nm.1), d).abs() > 1.0 - 1e-9 {
                    // its end is not a mitre: no sliver
                    continue;
                }
                let sn = next_name()?;
                self.round_sliver(&sn, pl, x, d, nm.1, rad);
            }
        }
        let left: Vec<String> = plans.iter().filter(|(_, pl)| pl.is_none()).map(|(p, _)| rounded_repr(p, 3)).collect();
        if k > 0 {
            self.warn(format!("{}: {} edge(s) SolidCraft cannot round (Fusion's ball rolls past a short face) built as Fusion's exact round, a profile cut along the edge", name, k));
        }
        if !left.is_empty() {
            self.warn(format!(
                "{}: {} of {} edges left sharp, SolidCraft cannot round them: [{}] ({})",
                name,
                left.len(),
                picks.len(),
                left.join(", "),
                cut(&e, 100)
            ));
        }
        let mut out = ok;
        out.extend(plans.iter().filter(|(_, pl)| pl.is_some()).map(|(p, _)| *p));
        Ok(Some(out))
    }

    /// `_fillet_shape(p) or _fillet_arc_shape(p)`
    fn any_shape(&mut self, p: P3, r: f64, ends: &[Ends]) -> R<Option<Plan>> {
        if let Some(s) = self.fillet_shape(p, r, ends)? {
            return Ok(Some(Plan::S(s)));
        }
        Ok(self.fillet_arc_shape(p, r, ends)?.map(Plan::A))
    }

    /// Fusion's round of the straight edge at p between two planes, as its
    /// rolling ball makes it. Checked against a cylinder of Fusion's final
    /// B-rep where one is left.
    pub fn fillet_shape(&mut self, p: P3, r: f64, ends: &[Ends]) -> R<Option<Straight>> {
        let mut best: Option<(f64, Value, Value, Value, String)> = None;
        for (bname, e, f1, f2) in self.edge_candidates(None)? {
            let dd = norm(sub(pt(&e, "mid"), p));
            if dd < 1e-3 && best.as_ref().map(|b| dd < b.0).unwrap_or(true) {
                best = Some((dd, e, f1, f2, bname));
            }
        }
        let Some((_, e, f1, f2, body)) = best else { return Ok(None) };
        let (mut a, mut b) = (pt(&e, "start"), pt(&e, "end"));
        let ax = unit(sub(b, a));
        let (n1, n2) = (unit(pt(&f1, "plane_normal")), unit(pt(&f2, "plane_normal")));
        let c = dot(n1, n2);
        if (1.0 + c).abs() < 1e-9 || (1.0 - c).abs() < 1e-9 {
            return Ok(None);
        }
        let m = pt(&e, "mid");
        let off = |w: P3| norm(sub(w, mul(ax, dot(w, ax))));
        // Fusion's own cylinder: where the ball rolls past a short face it
        // touches a plane beyond the edge's own faces
        let mut fusion: Option<(f64, P3)> = None;
        for &(q, cax, rr, _t0, _t1, r0, r1) in &self.final_cyls {
            if (dot(cax, ax).abs() - 1.0).abs() > 1e-6 || (rr - r).abs() > 1e-6 || (r0 - r1).abs() > 1e-6 {
                continue;
            }
            let w = sub(q, m);
            let o = sub(q, mul(ax, dot(w, ax)));
            let d = off(sub(o, m));
            if d < 2.0 * r + 1e-6 && fusion.map(|f| d < f.0).unwrap_or(true) {
                fusion = Some((d, o));
            }
        }
        let (o, planes): (P3, Vec<(P3, P3)>) = match fusion {
            None => {
                // the rolling ball on the edge's own faces: convex where the
                // other face falls away below each plane
                let sgn = if dot(sub(pt(&f2, "centroid"), m), n1) < 0.0 { 1.0 } else { -1.0 };
                let o = sub(m, mul(add(n1, n2), sgn * r / (1.0 + c)));
                (o, vec![(n1, pt(&f1, "centroid")), (n2, pt(&f2, "centroid"))])
            }
            Some((_, o)) => {
                let mut planes: Vec<(P3, P3)> = Vec::new();
                for b2 in self.bodies() {
                    for fc in self.try_faces(&b2)? {
                        if !truthy(fc.get("plane_normal")) {
                            continue;
                        }
                        let n = unit(pt(&fc, "plane_normal"));
                        if dot(n, ax).abs() > 1e-6 {
                            continue;
                        }
                        // Fusion's ball touches to within a micron or so
                        let ctr = pt(&fc, "centroid");
                        if (dot(sub(o, ctr), n).abs() - r).abs() < 2e-3 {
                            planes.push((n, ctr));
                        }
                    }
                }
                // the edge's own faces first, then the nearest others
                let own: Vec<(P3, P3)> = planes.iter().copied().filter(|x| [n1, n2].iter().any(|nn| norm(sub(x.0, *nn)) < 1e-6)).collect();
                let mut rest: Vec<(P3, P3)> = planes.iter().copied().filter(|x| !own.contains(x)).collect();
                rest.sort_by(|x, y| norm(sub(x.1, m)).total_cmp(&norm(sub(y.1, m))));
                let mut uniq: Vec<(P3, P3)> = Vec::new();
                for x in own.into_iter().chain(rest) {
                    if uniq.iter().all(|y| norm(sub(x.0, y.0)) > 1e-6) {
                        uniq.push(x);
                    }
                }
                uniq.truncate(2);
                if uniq.len() < 2 {
                    return Ok(None);
                }
                (o, uniq)
            }
        };
        let mut us = Vec::new();
        let mut convex = Vec::new();
        for (n, ctr) in &planes {
            // -r: axis in the material
            let h = dot(sub(o, *ctr), *n);
            convex.push(h < 0.0);
            us.push(mul(*n, if h < 0.0 { 1.0 } else { -1.0 }));
        }
        if convex[0] != convex[1] {
            return Ok(None);
        }
        let (mut lo, mut hi) = (dot(sub(a, o), ax), dot(sub(b, o), ax));
        if lo > hi {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut lo, &mut hi);
        }
        let others: Vec<Ends> = ends.iter().copied().filter(|x| norm(sub(x.2, m)) > 1e-6).collect();
        let pa = self.round_end(&body, a, mul(ax, -1.0), &others, (&f1, &f2))?;
        let pb = self.round_end(&body, b, ax, &others, (&f1, &f2))?;
        Ok(Some(Straight { o, ax, u1: us[0], u2: us[1], convex: convex[0], s0: lo, s1: hi, body, span: (lo, hi), pa, pb, end: None }))
    }

    /// The plane a round ends on at its edge's end X (d: out of the edge):
    /// where another picked edge goes on, the mitre between the two walls;
    /// else the face the edge ends on, if it is flat; else square to d.
    pub fn round_end(&mut self, body: &str, x: P3, d: P3, others: &[Ends], own: (&Value, &Value)) -> R<PlaneAt> {
        if let Some(g) = joint_dir(x, others) {
            let m = add(d, g);
            if norm(m) < 1e-9 {
                return Ok((x, d));
            }
            return Ok((x, unit(m)));
        }
        let names = [sname(own.0), sname(own.1)];
        let faces = faces_by_name(self.try_faces(body)?);
        // the faces the edge ends on: one with material behind it stops the
        // round on its plane; failing that, a face whose plane the edge runs
        // into material through; failing that, the face it ends on with air
        // beyond
        let mut adj: Vec<P3> = Vec::new();
        for e in self.try_edges(body)? {
            if norm(sub(pt(&e, "start"), x)) > 1e-4 && norm(sub(pt(&e, "end"), x)) > 1e-4 {
                continue;
            }
            for nm in edge_face_names(&e) {
                let Some(fc) = faces.get(&nm) else { continue };
                if !truthy(Some(fc)) || names.contains(&sname(fc)) || !truthy(fc.get("plane_normal")) {
                    continue;
                }
                let n = unit(pt(fc, "plane_normal"));
                if dot(sub(pt(fc, "centroid"), x), n).abs() <= 1e-4 {
                    adj.push(n);
                }
            }
        }
        let into: Vec<P3> = adj.iter().copied().filter(|n| dot(*n, d) < -0.2).collect();
        if !into.is_empty() {
            let mut n = into[0];
            for c in &into[1..] {
                if dot(*c, d) < dot(n, d) {
                    n = *c;
                }
            }
            return Ok((x, mul(n, -1.0)));
        }
        if [0.02, 0.3, 1.0].iter().any(|h| self.inside(body, add(x, mul(d, *h)))) {
            let mut far: Option<P3> = None;
            for fc in faces.values() {
                if names.contains(&sname(fc)) || !truthy(fc.get("plane_normal")) {
                    continue;
                }
                let n = unit(pt(fc, "plane_normal"));
                if dot(sub(pt(fc, "centroid"), x), n).abs() > 1e-4 || dot(n, d) > -0.2 {
                    continue;
                }
                if far.map(|f| dot(n, d) < dot(f, d)).unwrap_or(true) {
                    far = Some(n);
                }
            }
            if let Some(far) = far {
                // where an earlier round of that face's edge runs below it,
                // Fusion's ball goes on down to that round: the tool runs on
                // and keeps only the material the face's feature had there
                if let Some(cyl) = self.tangent_round(x, far) {
                    let l = 4.0 * cyl.2.max_py(1.0) + 2.0;
                    let e = add(x, mul(d, l));
                    self.end_keeps.insert(pkey(e), (x, far, cyl));
                    return Ok((e, d));
                }
                return Ok((x, mul(far, -1.0)));
            }
        }
        let out: Vec<P3> = adj.iter().copied().filter(|n| dot(*n, d) > 0.2).collect();
        let mut best: Option<P3> = None;
        for n in out {
            if best.map(|b| dot(n, d) > dot(b, d)).unwrap_or(true) {
                best = Some(n);
            }
        }
        Ok((x, best.unwrap_or(d)))
    }

    /// Fusion's round (a final cylinder) whose surface meets the plane through
    /// X (outward normal m) tangentially, its axis along the plane, passing
    /// under X: (axis point, axis, radius).
    fn tangent_round(&self, x: P3, m: P3) -> Option<Cyl> {
        let mut best: Option<(f64, Cyl)> = None;
        for &(p, cax, rr, ..) in &self.final_cyls {
            let cax = unit(cax);
            if dot(cax, m).abs() > 1e-6 {
                continue;
            }
            // the axis under X
            let q = add(p, mul(cax, dot(sub(x, p), cax)));
            if (dot(sub(x, q), m) - rr).abs() > 2e-3 {
                continue;
            }
            let w = sub(sub(x, q), mul(m, dot(sub(x, q), m)));
            if norm(w) > rr {
                continue;
            }
            if best.map(|b| norm(w) < b.0).unwrap_or(true) {
                best = Some((norm(w), (q, cax, rr)));
            }
        }
        best.map(|b| b.1)
    }

    fn sketch_lines4(&self, sk: &str, pts: &[[f64; 2]; 4]) -> R<Vec<String>> {
        let mut ids: Vec<String> = Vec::new();
        for i in 0..4 {
            let a = if let Some(l) = ids.last() { json!(format!("{l}.end")) } else { json!(pts[0]) };
            let b = if i == 3 { json!(format!("{}.start", ids[0])) } else { json!(pts[i + 1]) };
            let r = self.cmd("sketch.line", json!({"points": [a, b], "infer": false, "connect": false}))?;
            ids.push(created(&r, "curves")?);
        }
        let _ = sk;
        Ok(ids)
    }

    /// Cut from the tool what the face's own feature had near X: below the
    /// face beyond the round's axis, below the axis, and inside the round.
    fn plate_keep(&mut self, name: &str, tool: &str, x: P3, m: P3, cyl: Cyl) -> R {
        let (q, cax, rr) = cyl;
        let w = sub(sub(x, q), mul(m, dot(sub(x, q), m)));
        let w = if norm(w) > 1e-9 { unit(w) } else { unit(cross(cax, m)) };
        let big = 8.0 * rr + 20.0;
        self.cmd(
            "solid.cylinder",
            json!({"base": sub(q, mul(cax, big)), "axis": cax, "radius": mm(rr), "height": mm(2.0 * big),
                   "operation": "new_body", "body_name": format!("{name} keep round"), "name": format!("{name} (keep round)")}),
        )?;
        self.cmd("solid.combine", json!({"target": tool, "tools": [format!("{name} keep round")], "operation": "cut", "name": format!("{name} (trim round)")}))?;
        // below the axis
        self.trim_beyond(&format!("{name} (keep below)"), tool, q, mul(m, -1.0), big)?;
        // below the face, on the far side of the axis from the round's corner
        let top = add(q, mul(m, dot(sub(x, q), m)));
        let (xd, mut yd) = (mul(w, -1.0), cax);
        if dot(cross(xd, yd), m) > 0.0 {
            yd = mul(yd, -1.0);
        }
        let sk = format!("{name} keep face");
        self.free_name(&sk);
        self.cmd("sketch.create", json!({"plane": {"origin": top, "x_dir": xd, "y_dir": yd}, "name": sk}))?;
        self.sketch_lines4(&sk, &[[0.0, -big], [big, -big], [big, big], [0.0, big]])?;
        self.cmd("sketch.finish", json!({}))?;
        let cutter = format!("{name} keep face cutter");
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(sk));
        kw.insert("profiles".into(), json!([{"point": [big / 2.0, 0]}]));
        kw.insert("distance".into(), json!(mm(big)));
        kw.insert("direction".into(), json!("positive"));
        kw.insert("operation".into(), json!("new_body"));
        kw.insert("body_name".into(), json!(cutter));
        kw.insert("name".into(), json!(format!("{name} (keep face)")));
        self.solid_extrude(kw)?;
        self.cmd("solid.combine", json!({"target": tool, "tools": [cutter], "operation": "cut", "name": format!("{name} (trim face)")}))?;
        Ok(())
    }

    /// The end points of the model edges at the picks.
    pub fn edge_ends(&self, picks: &[P3]) -> R<Vec<Ends>> {
        let mut out = Vec::new();
        for b in self.bodies() {
            for e in self.try_edges(&b)? {
                if picks.iter().any(|q| norm(sub(pt(&e, "mid"), *q)) < 1e-3) {
                    out.push((pt(&e, "start"), pt(&e, "end"), pt(&e, "mid")));
                }
            }
        }
        Ok(out)
    }

    /// Fusion's round of the circular edge at p where a plane meets a cylinder
    /// square to it. Fusion's torus confirms it.
    pub fn fillet_arc_shape(&mut self, p: P3, r: f64, ends: &[Ends]) -> R<Option<Arc>> {
        let mut hit: Option<(String, Value, Value, Value)> = None;
        for b in self.bodies() {
            let faces = faces_by_name(self.try_faces(&b)?);
            for e in self.try_edges(&b)? {
                if norm(sub(pt(&e, "mid"), p)) > 1e-3 {
                    continue;
                }
                let fs: Vec<Option<&Value>> = edge_face_names(&e).iter().map(|n| faces.get(n)).collect();
                let pl: Vec<&Value> = fs.iter().flatten().copied().filter(|f| truthy(Some(f)) && truthy(f.get("plane_normal"))).collect();
                let cy: Vec<&Value> = fs.iter().flatten().copied().filter(|f| truthy(Some(f)) && truthy(f.get("cylinder"))).collect();
                if pl.len() == 1 && cy.len() == 1 {
                    hit = Some((b.clone(), e.clone(), pl[0].clone(), cy[0].clone()));
                }
            }
        }
        let Some((b, e, fp, fc)) = hit else { return Ok(None) };
        let cyl = fc.get("cylinder").cloned().ok_or("'cylinder'")?;
        let ax = unit(pt(&cyl, "axis"));
        let t = unit(pt(&fp, "plane_normal"));
        if (dot(ax, t).abs() - 1.0).abs() > 1e-6 {
            return Ok(None);
        }
        let big_r = cyl.get("radius").and_then(|v| v.as_f64()).ok_or("'radius'")?;
        let c = pt(&cyl, "origin");
        let m = pt(&e, "mid");
        // material inside the wall (an outer wall) or outside it (a bore), as
        // the other face of the edge lies
        let mut side = None;
        for &(q, tax, major, minor) in &self.final_tori {
            if (minor - r).abs() > 1e-4 || (dot(unit(tax), ax).abs() - 1.0).abs() > 1e-6 {
                continue;
            }
            let w = sub(q, c);
            if norm(sub(w, mul(ax, dot(w, ax)))) > 1e-3 {
                continue;
            }
            if (major - (big_r - r)).abs() < 1e-3 {
                side = Some(1.0);
            } else if (major - (big_r + r)).abs() < 1e-3 {
                side = Some(-1.0);
            }
        }
        let Some(side) = side else { return Ok(None) };
        let (a, bb) = (pt(&e, "start"), pt(&e, "end"));
        let others: Vec<Ends> = ends.iter().copied().filter(|x| norm(sub(x.2, m)) > 1e-6).collect();
        let tang = [mul(edge_tangent(a, bb, m), -1.0), mul(edge_tangent(bb, a, m), -1.0)];
        let pa = self.round_end(&b, a, tang[0], &others, (&fp, &fc))?;
        let pb = self.round_end(&b, bb, tang[1], &others, (&fp, &fc))?;
        Ok(Some(Arc { c, ax, big_r, t, side, a, b: bb, body: b, pa, pb }))
    }

    /// SolidCraft will not end a round on a face narrower than the ball.
    /// Where a picked chain ends on such a flat face with only air past it,
    /// the body is run on past that face for a while, the round is made
    /// there natively, and the run-on is cut off again. False, with nothing
    /// changed, where it does not apply or does not build.
    fn fillet_past_ends(&mut self, name: &str, picks: &[P3], rad: &str) -> R<bool> {
        let r = num(rad);
        let (es, body) = self.chain_edges(picks)?;
        let (Some(body), false) = (body, es.is_empty()) else { return Ok(false) };
        let ends: Vec<Ends> = es.iter().map(|(e, _, _)| (pt(e, "start"), pt(e, "end"), pt(e, "mid"))).collect();
        let faces = faces_by_name(self.try_faces(&body)?);
        let alle = self.try_edges(&body)?;
        let mut runs: Vec<(P3, P3)> = Vec::new();
        for ((_e, f1, f2), (a, b, m)) in es.iter().zip(ends.iter()) {
            let others: Vec<Ends> = ends.iter().copied().filter(|x| x.2 != *m).collect();
            for (x, y) in [(*a, *b), (*b, *a)] {
                if joint_dir(x, &others).is_some() {
                    continue;
                }
                let d = mul(edge_tangent(x, y, *m), -1.0);
                // the flat face the edge ends on
                let mut endf: Option<(Value, P3)> = None;
                for e2 in &alle {
                    if norm(sub(pt(e2, "start"), x)) > 1e-4 && norm(sub(pt(e2, "end"), x)) > 1e-4 {
                        continue;
                    }
                    for nm in edge_face_names(e2) {
                        let Some(fc) = faces.get(&nm) else { continue };
                        if !truthy(Some(fc)) || nm == sname(f1) || nm == sname(f2) || !truthy(fc.get("plane_normal")) {
                            continue;
                        }
                        let n = unit(pt(fc, "plane_normal"));
                        if dot(sub(pt(fc, "centroid"), x), n).abs() < 1e-4 && dot(n, d) > 0.2 {
                            endf = Some((fc.clone(), n));
                        }
                    }
                }
                let Some((fc, n)) = endf else { continue };
                // a point on that face near X, and one just past it
                let mut into: Vec<P3> = Vec::new();
                for g in [f1, f2] {
                    let mut w;
                    if truthy(g.get("plane_normal")) {
                        w = mul(unit(pt(g, "plane_normal")), -1.0);
                    } else {
                        let cy = g.get("cylinder").filter(|c| truthy(Some(c))).cloned().unwrap_or(json!({}));
                        if !truthy(Some(&cy)) {
                            continue;
                        }
                        let cc = pt(&cy, "origin");
                        let cax = unit(pt(&cy, "axis"));
                        w = unit(sub(sub(x, cc), mul(cax, dot(sub(x, cc), cax))));
                        // tried a little back along the edge, off the end face
                        let xb = sub(x, mul(d, 0.05));
                        if self.inside(&body, add(xb, mul(w, -0.02))) {
                            w = mul(w, -1.0);
                        }
                    }
                    w = sub(w, mul(n, dot(w, n)));
                    if norm(w) > 1e-9 {
                        into.push(unit(w));
                    }
                }
                if into.len() < 2 {
                    continue;
                }
                let on = add(x, mul(add(into[0], into[1]), 0.02));
                if self.inside(&body, add(on, mul(n, 0.05))) {
                    // material past it: no room to run on
                    continue;
                }
                let mut pick = on;
                if let Ok(res) = self.cmd("inspect.classify_points", json!({"body": body, "points": [fc.get("centroid")]})) {
                    if let Some(cl) = res.pointer("/results/0") {
                        let face = cl.get("face").and_then(|f| f.as_str()).unwrap_or("");
                        if cl.get("class").and_then(|c| c.as_str()) == Some("on") && strip_index(face) == sname(&fc) {
                            pick = pt(&fc, "centroid");
                        }
                    }
                }
                runs.push((pick, n));
            }
        }
        if runs.is_empty() {
            return Ok(false);
        }
        let l = 2.0 * r + 1.0;
        let cp = self.checkpoint()?;
        let rounds = self.rounds.clone();
        let res: R = (|| {
            let mut cutters = Vec::new();
            let mut joins = Vec::new();
            for (i, (on, _n)) in runs.iter().enumerate() {
                for role in ["run-on", "run-off"] {
                    let bn = format!("{} {} {}", name, role, i + 1);
                    let mut kw = Map::new();
                    kw.insert("face".into(), json!(on));
                    kw.insert("face_body".into(), json!(body));
                    kw.insert("distance".into(), json!(mm(l)));
                    kw.insert("direction".into(), json!("positive"));
                    kw.insert("operation".into(), json!("new_body"));
                    kw.insert("body_name".into(), json!(bn));
                    kw.insert("name".into(), json!(format!("{} ({} {})", name, role, i + 1)));
                    self.solid_extrude(kw)?;
                    if role == "run-on" {
                        joins.push(bn);
                    } else {
                        cutters.push(bn);
                    }
                }
            }
            self.cmd("solid.combine", json!({"target": body, "tools": joins, "operation": "join", "name": format!("{name} (run on)")}))?;
            self.cmd("solid.fillet", json!({"edges": picks, "radius": rad, "tangent_chain": false, "body": body, "name": name}))?;
            self.cmd("solid.combine", json!({"target": body, "tools": cutters, "operation": "cut", "name": format!("{name} (run off)")}))?;
            Ok(())
        })();
        match res {
            Ok(()) => {
                self.warn(format!(
                    "{}: SolidCraft will not end a round on a face narrower than its radius; the body is run on past {} such end face(s) for the round and cut back after, so the round ends on the face as Fusion's does",
                    name,
                    runs.len()
                ));
                Ok(true)
            }
            Err(e) => {
                self.restore(&cp)?;
                self.rounds = rounds;
                self.warn(format!("{}: running the body on past its end faces did not build ({})", name, cut(&e, 160)));
                Ok(false)
            }
        }
    }

    pub fn inside(&self, body: &str, p: P3) -> bool {
        match self.cmd("inspect.classify_points", json!({"body": body, "points": [p]})) {
            Ok(r) => match r.pointer("/results/0/class") {
                Some(c) => c.as_str() == Some("inside"),
                None => true,
            },
            Err(_) => true,
        }
    }

    /// A Fusion fillet or chamfer makes no body. One that its emulation left
    /// is cut away whole by a box around it, aimed at it alone.
    pub fn drop_new_bodies(&mut self, name: &str, before: &[String]) {
        let Ok(m) = self.tool("measure", json!({})) else { return };
        let Some(bodies) = m.get("bodies").and_then(|b| b.as_array()).cloned() else { return };
        let new: Vec<Value> = bodies.into_iter().filter(|b| !before.contains(&sname(b))).collect();
        for (i, b) in new.iter().enumerate() {
            let (Some(mn), Some(mx)) = (b.pointer("/bbox/min").and_then(p3v), b.pointer("/bbox/max").and_then(p3v)) else { continue };
            let lo: Vec<f64> = mn.iter().map(|c| c - 0.5).collect();
            let res = self.cmd(
                "solid.box",
                json!({"corner": lo, "length": mx[0] - mn[0] + 1.0, "width": mx[1] - mn[1] + 1.0, "height": mx[2] - mn[2] + 1.0,
                       "operation": "cut", "targets": [sname(b)], "name": format!("{} (leftover {})", name, i + 1)}),
            );
            match res {
                Ok(_) => {
                    let v = b.get("volume_mm3").and_then(|v| v.as_f64()).unwrap_or(0.0);
                    self.warn(format!("{}: its emulation left a separate piece ({:.3} mm3) that Fusion's makes none of; cut away", name, v));
                }
                Err(e) => self.warn(format!("{}: leftover piece {} not removed ({})", name, sname(b), cut(&e.0, 120))),
            }
        }
    }

    /// The exact tangent of the model edge through mid at its start (t=0) or
    /// end (t=1), along the edge.
    fn end_tangent(&mut self, mid: P3, t: i64) -> R<P3> {
        let cp = self.checkpoint()?;
        let res: R<P3> = (|| {
            let nm = "f3dconv tangent probe";
            self.free_name(nm);
            self.cmd("construct.plane.along_path", json!({"path": {"edge": mid}, "t": t, "name": nm}))?;
            self.cmd("sketch.create", json!({"plane": nm, "name": format!("{nm} sketch")}))?;
            self.cmd("sketch.finish", json!({}))?;
            let info = self.tool("inspect_design", json!({"measure": false, "sketches": true}))?;
            let want = format!("{nm} sketch");
            let sk = info
                .get("sketches")
                .and_then(|s| s.as_array())
                .into_iter()
                .flatten()
                .find(|x| x.get("name").and_then(|n| n.as_str()) == Some(want.as_str()))
                .cloned()
                .ok_or("StopIteration")?;
            let pl = sk.get("plane").ok_or("'plane'")?;
            Ok(unit(cross(pt(pl, "x_dir"), pt(pl, "y_dir"))))
        })();
        self.restore(&cp)?;
        res
    }

    /// Fusion's ball runs on past a free end of the chain, along the straight
    /// tangent of its path there, while material is left in the corner: the
    /// round's corner along that line, as fillet_by_profile plans.
    fn runout_plans(&mut self, _name: &str, picks: &[P3], r: f64) -> R<Vec<Straight>> {
        let (es, body) = self.chain_edges(picks)?;
        let (Some(body), false) = (body, es.is_empty()) else { return Ok(vec![]) };
        let ends: Vec<Ends> = es.iter().map(|(e, _, _)| (pt(e, "start"), pt(e, "end"), pt(e, "mid"))).collect();
        let alle = self.try_edges(&body)?;
        let mut out = Vec::new();
        for ((e, f1, f2), (a, b, m)) in es.iter().zip(ends.iter()) {
            let others: Vec<Ends> = ends.iter().copied().filter(|x| x.2 != *m).collect();
            for (x, t) in [(*a, 0i64), (*b, 1)] {
                if joint_dir(x, &others).is_some() {
                    continue;
                }
                let flat: Vec<usize> = [f1, f2].iter().enumerate().filter(|(_, g)| truthy(g.get("plane_normal"))).map(|(i, _)| i).collect();
                if flat.len() != 1 {
                    continue;
                }
                let fp = if flat[0] == 0 { f1 } else { f2 };
                let m1 = unit(pt(fp, "plane_normal"));
                // the next edge on the flat face at X
                let mut nxt: Option<P3> = None;
                let fpn = sname(fp);
                for e2 in &alle {
                    let e2n = e2.get("name").and_then(|n| n.as_str()).unwrap_or("");
                    if e2.get("index") == e.get("index") || !e2n.contains(fpn.as_str()) {
                        continue;
                    }
                    for (p, q) in [(pt(e2, "start"), pt(e2, "mid")), (pt(e2, "end"), pt(e2, "mid"))] {
                        if norm(sub(p, x)) < 1e-4 {
                            nxt = Some(unit(sub(q, p)));
                        }
                    }
                }
                let Some(nxt) = nxt else { continue };
                let tg = self.end_tangent(*m, t)?;
                let d = if t == 0 { mul(tg, -1.0) } else { tg };
                if dot(d, nxt) < 30f64.to_radians().cos() {
                    continue;
                }
                if dot(d, m1).abs() > 1e-6 {
                    continue;
                }
                let mut m2 = unit(cross(d, m1));
                // outward: away from the material beside the edge
                let pb = sub(sub(x, mul(d, 0.05)), mul(m1, 0.02));
                if self.inside(&body, add(pb, mul(m2, 0.02))) {
                    m2 = mul(m2, -1.0);
                }
                // the side face square to the flat one
                let base = sub(sub(x, mul(d, 0.05)), mul(m1, 0.5 * r));
                if !self.inside(&body, sub(base, mul(m2, 0.002))) || self.inside(&body, add(base, mul(m2, 0.002))) {
                    continue;
                }
                let c = sub(sub(x, mul(m1, r)), mul(m2, r));
                // how far material is left in the corner
                let mut last: Option<f64> = None;
                let mut s = 0.25;
                let mut samples: Vec<P3> = Vec::new();
                for ph in [2.0f64, 6.0, 15.0, 45.0, 75.0, 84.0, 88.0] {
                    let (cc, sn) = (ph.to_radians().cos(), ph.to_radians().sin());
                    for k in [0.2, 0.6, 0.95] {
                        samples.push(mul(add(mul(m1, cc), mul(m2, sn)), r + k * (r / cc.max_py(sn) - r)));
                    }
                }
                while s <= 40.0 * r {
                    let pts: Vec<P3> = samples.iter().map(|w| add(add(c, mul(d, s)), *w)).collect();
                    let res: Vec<Value> = self
                        .cmd("inspect.classify_points", json!({"body": body, "points": pts}))
                        .ok()
                        .and_then(|r| r.get("results").and_then(|x| x.as_array()).cloned())
                        .unwrap_or_default();
                    if res.iter().any(|x| x.get("class").and_then(|c| c.as_str()) == Some("inside")) {
                        last = Some(s);
                    }
                    s += 0.25;
                }
                let Some(last) = last else { continue };
                // on past the last material found: the corner empties where
                // the next edge crosses the line the cylinder touches the flat
                // face along, a little beyond the last sample
                let l = last + r;
                out.push(Straight {
                    o: c,
                    ax: d,
                    u1: m1,
                    u2: m2,
                    convex: true,
                    s0: 0.0,
                    s1: l,
                    body: body.clone(),
                    span: (0.0, 0.0),
                    pa: (c, mul(d, -1.0)),
                    pb: (add(c, mul(d, l)), d),
                    end: Some(x),
                });
            }
        }
        Ok(out)
    }

    /// The model edges at the picks with their two faces, and their body.
    pub fn chain_edges(&self, picks: &[P3]) -> R<(Vec<(Value, Value, Value)>, Option<String>)> {
        let mut out = Vec::new();
        let mut body: Option<String> = None;
        for b in self.bodies() {
            let faces = faces_by_name(self.try_faces(&b)?);
            for e in self.try_edges(&b)? {
                if !picks.iter().any(|q| norm(sub(pt(&e, "mid"), *q)) < 1e-3) {
                    continue;
                }
                let fs: Vec<Option<Value>> = split_top(e.get("name").and_then(|n| n.as_str()).unwrap_or(""), '|').iter().map(|x| faces.get(&strip_index(x)).cloned()).collect();
                if fs.len() != 2 || !fs.iter().all(|f| f.as_ref().map(|v| truthy(Some(v))).unwrap_or(false)) || !(body.is_none() || body.as_deref() == Some(b.as_str())) {
                    return Ok((vec![], None));
                }
                out.push((e.clone(), fs[0].clone().unwrap(), fs[1].clone().unwrap()));
                body = Some(b.clone());
            }
        }
        if out.len() == picks.len() {
            Ok((out, body))
        } else {
            Ok((vec![], None))
        }
    }

    /// A chain of rounds along edges where one flat face (the top) meets
    /// walls square to it: the corner the ball takes away, swept along the
    /// chain (mitred where the edges meet at an angle), cut back to the faces
    /// a free end runs into, and cut from the body. False, with nothing
    /// changed, where it does not apply.
    pub fn round_chain(&mut self, name: &str, picks: &[P3], ends: &[Ends], rad: &str) -> R<bool> {
        let r = num(rad);
        let (es, body) = self.chain_edges(picks)?;
        let (Some(body), false) = (body, es.is_empty()) else { return Ok(false) };
        // the face all of them share, flat
        let mut common: Option<Value> = None;
        for cand in [&es[0].1, &es[0].2] {
            if truthy(cand.get("plane_normal")) && es.iter().all(|(_, f1, f2)| sname(cand) == sname(f1) || sname(cand) == sname(f2)) {
                common = Some(cand.clone());
            }
        }
        let Some(common) = common else { return Ok(false) };
        let t = unit(pt(&common, "plane_normal"));
        let top = dot(pt(&common, "centroid"), t);
        let mut segs: Vec<Seg> = Vec::new();
        for (e, f1, f2) in &es {
            let w = if sname(f1) == sname(&common) { f2 } else { f1 };
            let (a, b, m) = (pt(e, "start"), pt(e, "end"), pt(e, "mid"));
            if [a, b, m].iter().any(|p| (dot(*p, t) - top).abs() > 1e-6) {
                return Ok(false);
            }
            if truthy(w.get("plane_normal")) {
                let nw = unit(pt(w, "plane_normal"));
                if dot(nw, t).abs() > 1e-6 {
                    return Ok(false);
                }
                segs.push(Seg { kind: "line".into(), a, b, m, nw, cyl: None });
            } else if truthy(w.get("cylinder")) {
                let cy = &w["cylinder"];
                let cax = unit(pt(cy, "axis"));
                if (dot(cax, t).abs() - 1.0).abs() > 1e-6 {
                    return Ok(false);
                }
                let cc = pt(cy, "origin");
                // the wall's outward side, from the material's side of the edge
                let rad_m = unit(sub(sub(m, cc), mul(cax, dot(sub(m, cc), cax))));
                let probe = sub(sub(m, mul(rad_m, 0.01)), mul(t, 0.01));
                let Ok(res) = self.cmd("inspect.classify_points", json!({"body": body, "points": [probe]})) else { return Ok(false) };
                let Some(cls) = res.pointer("/results/0/class") else { return Ok(false) };
                let inside = cls.as_str() == Some("inside");
                let cr = cy.get("radius").and_then(|v| v.as_f64()).ok_or("'radius'")?;
                segs.push(Seg { kind: "arc".into(), a, b, m, nw: if inside { rad_m } else { mul(rad_m, -1.0) }, cyl: Some((cc, cr)) });
            } else {
                return Ok(false);
            }
        }
        // order them into one chain
        let mut chain = vec![segs.remove(0)];
        while !segs.is_empty() {
            let (head, tail) = (chain[0].a, chain[chain.len() - 1].b);
            let mut found = false;
            for i in 0..segs.len() {
                let sg = &segs[i];
                if norm(sub(sg.a, tail)) < 1e-4 {
                    chain.push(segs.remove(i));
                } else if norm(sub(sg.b, tail)) < 1e-4 {
                    let s = segs.remove(i);
                    chain.push(flip_seg(&s));
                } else if norm(sub(sg.b, head)) < 1e-4 {
                    chain.insert(0, segs.remove(i));
                } else if norm(sub(sg.a, head)) < 1e-4 {
                    let s = segs.remove(i);
                    chain.insert(0, flip_seg(&s));
                } else {
                    continue;
                }
                found = true;
                break;
            }
            if !found {
                return Ok(false);
            }
        }
        let closed = norm(sub(chain[0].a, chain[chain.len() - 1].b)) < 1e-4;
        let cp = self.checkpoint()?;
        match self.sweep_round(name, &chain, closed, t, r, rad, &body, ends) {
            Ok(()) => {
                self.feature_done(name);
                Ok(true)
            }
            Err(e) => {
                self.restore(&cp)?;
                self.warn(format!("{}: its rounds swept as one failed ({})", name, cut(&e, 160)));
                Ok(false)
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn sweep_round(&mut self, name: &str, chain: &[Seg], closed: bool, t: P3, r: f64, _rad: &str, body: &str, ends: &[Ends]) -> R {
        let o = chain[0].a;
        let xd = if chain[0].kind == "line" { unit(sub(chain[0].m, o)) } else { unit(cross(t, if t[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] })) };
        let xd = unit(sub(xd, mul(t, dot(xd, t))));
        let yd = cross(t, xd);
        let to2 = |p: P3| {
            let q = sub(p, o);
            [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        };
        let l = 2.0 * r + 1.0;
        // the path, run on past free ends
        let mut segs: Vec<Seg> = chain.to_vec();
        if !closed {
            let (s0, s1) = (segs[0].clone(), segs[segs.len() - 1].clone());
            segs[0] = extend_seg(&s0, l, true);
            let n = segs.len();
            let src = if n > 1 { s1 } else { segs[0].clone() };
            segs[n - 1] = extend_seg(&src, l, false);
        }
        let psk = format!("{name} path");
        self.free_name(&psk);
        self.cmd("sketch.create", json!({"plane": {"origin": o, "x_dir": xd, "y_dir": yd}, "name": psk}))?;
        let mut ids: Vec<String> = Vec::new();
        for (i, sg) in segs.iter().enumerate() {
            let st = if let Some(l) = ids.last() { json!(format!("{l}.end")) } else { json!(to2(sg.a)) };
            let en = if closed && i == segs.len() - 1 { json!(format!("{}.start", ids[0])) } else { json!(to2(sg.b)) };
            let cid = if sg.kind == "line" {
                created(&self.cmd("sketch.line", json!({"points": [st, en], "infer": false, "connect": false}))?, "curves")?
            } else {
                created(&self.cmd("sketch.arc.three_point", json!({"start": st, "through": to2(sg.m), "end": en, "connect": false}))?, "curves")?
            };
            ids.push(cid);
        }
        self.cmd("sketch.finish", json!({}))?;
        // the corner at the path's start, square to it
        let s0 = &segs[0];
        let p0 = s0.a;
        let tan0 = edge_tangent(s0.a, s0.b, s0.m);
        let nw = seg_normal(s0, p0);
        let q = sub(sub(p0, mul(nw, r)), mul(t, r));
        let (t1, t2) = (sub(p0, mul(t, r)), sub(p0, mul(nw, r)));
        let ask = format!("{name} profile");
        self.free_name(&ask);
        let (mut pxd, pyd) = (nw, t);
        if dot(cross(pxd, pyd), tan0) < 0.0 {
            pxd = mul(nw, -1.0);
        }
        let to2p = |p: P3| {
            let q = sub(p, p0);
            [round(dot(q, pxd), 9), round(dot(q, pyd), 9)]
        };
        self.cmd("sketch.create", json!({"plane": {"origin": p0, "x_dir": pxd, "y_dir": pyd}, "name": ask}))?;
        let l1 = created(&self.cmd("sketch.line", json!({"points": [to2p(t1), to2p(p0)], "infer": false, "connect": false}))?, "curves")?;
        let l2 = created(&self.cmd("sketch.line", json!({"points": [format!("{l1}.end"), to2p(t2)], "infer": false, "connect": false}))?, "curves")?;
        let (q2, a2, b2) = (to2p(q), to2p(t1), to2p(t2));
        let cw = (a2[0] - q2[0]) * (b2[1] - q2[1]) - (a2[1] - q2[1]) * (b2[0] - q2[0]);
        let (st, en) = if cw > 0.0 { (format!("{l1}.start"), format!("{l2}.end")) } else { (format!("{l2}.end"), format!("{l1}.start")) };
        self.cmd("sketch.arc.center_point", json!({"center": q2, "start": st, "end": en, "connect": false}))?;
        self.cmd("sketch.finish", json!({}))?;
        let seed = add(q, mul(unit(sub(p0, q)), r + 0.5 * (norm(sub(p0, q)) - r)));
        let tool = format!("{name} tool");
        self.cmd(
            "solid.sweep",
            json!({"sketch": ask, "profiles": [{"point": to2p(seed)}], "path_sketch": psk, "path": ids,
                   "operation": "new_body", "body_name": tool, "name": name}),
        )?;
        if !closed {
            let last = &chain[chain.len() - 1];
            let todo = [
                (chain[0].a, mul(edge_tangent(chain[0].a, chain[0].b, chain[0].m), -1.0), 1),
                (last.b, mul(edge_tangent(last.b, last.a, last.m), -1.0), 2),
            ];
            for (x, d, k) in todo {
                let mids: Vec<P3> = chain.iter().map(|sg| sg.m).collect();
                let others: Vec<Ends> = ends.iter().copied().filter(|e| mids.iter().all(|m| norm(sub(e.2, *m)) > 1e-3)).collect();
                let (fa, fb) = self.faces_at(body, chain, k)?;
                let (x2, n2) = self.round_end(body, x, d, &others, (&fa, &fb))?;
                self.trim_beyond(&format!("{name} (end {k})"), &tool, x2, n2, 4.0 * r + 2.0)?;
            }
        }
        let mut probe: Vec<P3> = chain.iter().map(|sg| sg.m).collect();
        probe.extend([chain[0].a, chain[chain.len() - 1].b]);
        let keep: Vec<Round> = self.rounds.clone().unwrap_or_default().into_iter().filter(|kk| kk.5 && near_round(kk, &probe, r)).collect();
        self.round_tool_keep(name, &tool, &keep, Some(body), true)?;
        Ok(())
    }

    /// The two faces of the chain's first (k=1) or last edge, as round_end
    /// wants them (by name).
    fn faces_at(&self, body: &str, chain: &[Seg], k: i32) -> R<(Value, Value)> {
        let sg = if k == 1 { &chain[0] } else { &chain[chain.len() - 1] };
        let m = sg.m;
        let faces = faces_by_name(self.try_faces(body)?);
        for e in self.try_edges(body)? {
            if norm(sub(pt(&e, "mid"), m)) < 1e-3 {
                let fs: Vec<Option<&Value>> = edge_face_names(&e).iter().map(|n| faces.get(n)).collect();
                if fs.len() == 2 && fs.iter().all(|f| f.map(|v| truthy(Some(v))).unwrap_or(false)) {
                    return Ok((fs[0].unwrap().clone(), fs[1].unwrap().clone()));
                }
            }
        }
        Ok((json!({"name": ""}), json!({"name": ""})))
    }

    /// Every edge's round as a tool body, joined, then cut from (or added to)
    /// the body: false, with nothing changed, if any step fails.
    fn round_all(&mut self, name: &str, plans: &[(P3, Option<Plan>)], rad: &str) -> bool {
        let Ok(cp) = self.checkpoint() else { return false };
        let rounds = self.rounds.clone();
        let mut step = "start".to_string();
        let res: R = (|| {
            let mut tools: [(bool, Vec<String>); 2] = [(true, vec![]), (false, vec![])];
            let mut body = String::new();
            for (i, (p, pl)) in plans.iter().enumerate() {
                let pl = pl.as_ref().ok_or("'NoneType' object is not subscriptable")?;
                let nm = format!("{} (edge {})", name, i + 1);
                let rp: Vec<String> = p.iter().map(|c| pyfmt::repr(round(*c, 2))).collect();
                step = format!("edge {} {} at [{}]", i + 1, if pl.is_arc() { "arc" } else { "line" }, rp.join(", "));
                let (t, cv) = match pl {
                    Plan::A(a) => self.fillet_by_revolve(&nm, a, rad, false)?.ok_or("None")?,
                    Plan::S(s) => self.fillet_by_profile(&nm, s, rad, false, false)?.ok_or("None")?,
                };
                body = pl.body().to_string();
                let slot = if cv { 0 } else { 1 };
                tools[slot].1.push(t);
            }
            let any_convex = !tools[0].1.is_empty();
            for (cv, ts) in tools.iter() {
                if ts.is_empty() {
                    continue;
                }
                step = "join tools".into();
                if ts.len() > 1 {
                    self.cmd(
                        "solid.combine",
                        json!({"target": ts[0], "tools": ts[1..], "operation": "join", "name": format!("{} (tools{})", name, if *cv { "" } else { ", added" })}),
                    )?;
                }
                step = "cut".into();
                let nm = if *cv || !any_convex { name.to_string() } else { format!("{name} (added)") };
                self.cmd("solid.combine", json!({"target": body, "tools": [ts[0]], "operation": if *cv { "cut" } else { "join" }, "name": nm}))?;
            }
            Ok(())
        })();
        match res {
            Ok(()) => {
                self.feature_done(name);
                true
            }
            Err(e) => {
                let _ = self.restore(&cp);
                self.rounds = rounds;
                self.warn(format!("{}: its rounds as one tool failed at {} ({})", name, step, cut(&e, 160)));
                false
            }
        }
    }

    /// Take from the tool body what lies inside the earlier rounds it runs
    /// into, then cut (or add) it.
    fn round_tool_keep(&mut self, name: &str, tool: &str, keep: &[Round], body: Option<&str>, convex: bool) -> R {
        for (i, (ko, kax, kr, ks0, ks1, _)) in keep.iter().enumerate() {
            let kb = format!("{} keep{}", name, i + 1);
            self.cmd(
                "solid.cylinder",
                json!({"base": add(*ko, mul(*kax, *ks0)), "axis": kax, "radius": mm(*kr), "height": mm(ks1 - ks0),
                       "operation": "new_body", "body_name": kb, "name": format!("{} (keep {})", name, i + 1)}),
            )?;
            self.cmd("solid.combine", json!({"target": tool, "tools": [kb], "operation": "cut", "name": format!("{} (trim {})", name, i + 1)}))?;
        }
        if let Some(body) = body {
            self.cmd("solid.combine", json!({"target": body, "tools": [tool], "operation": if convex { "cut" } else { "join" }, "name": format!("{name} (cut)")}))?;
        }
        Ok(())
    }

    /// Fusion's round of a circular edge: the corner profile turned about the
    /// wall's axis along the edge.
    fn fillet_by_revolve(&mut self, name: &str, pl: &Arc, rad: &str, apply: bool) -> R<Option<(String, bool)>> {
        let Arc { c, ax, big_r, t, side, a, b, body, pa, pb } = pl.clone();
        let r = num(rad);
        let radial = |x: P3| {
            let w = sub(x, c);
            unit(sub(w, mul(ax, dot(w, ax))))
        };
        let (ea, eb) = (radial(a), radial(b));
        let th = dot(cross(ea, eb), ax).atan2(dot(ea, eb));
        let n = if th >= 0.0 { ax } else { mul(ax, -1.0) };
        let th = th.abs();
        let o = add(c, mul(ax, dot(sub(a, c), ax)));
        // turned on a little past both ends, then cut back to the planes it
        // ends on
        let over = 0.5f64.min_py((2.0 * r + 1.0) / big_r);
        let (a0, a1) = (-over, th + over);
        // the profile in the plane through the axis at angle a0 from A
        let (ca, sa) = (a0.cos(), a0.sin());
        let e0 = add(mul(ea, ca), mul(cross(n, ea), sa));
        let e = add(o, mul(e0, big_r));
        let q = sub(sub(e, mul(e0, side * r)), mul(t, r));
        let (t1, t2) = (add(q, mul(t, r)), add(q, mul(e0, side * r)));
        let sk = format!("{name} profile");
        self.free_name(&sk);
        // the sketch's normal is the way the revolve turns (A towards B)
        let yv = mul(n, -1.0);
        self.cmd("sketch.create", json!({"plane": {"origin": o, "x_dir": e0, "y_dir": yv}, "name": sk}))?;
        let to2 = |w: P3| {
            let q = sub(w, o);
            [round(dot(q, e0), 9), round(dot(q, yv), 9)]
        };
        let l1 = created(&self.cmd("sketch.line", json!({"points": [to2(t1), to2(e)], "infer": false, "connect": false}))?, "curves")?;
        let l2 = created(&self.cmd("sketch.line", json!({"points": [format!("{l1}.end"), to2(t2)], "infer": false, "connect": false}))?, "curves")?;
        // the arc between the two touch points, the short way
        let cw = (to2(t1)[0] - to2(q)[0]) * (to2(t2)[1] - to2(q)[1]) - (to2(t1)[1] - to2(q)[1]) * (to2(t2)[0] - to2(q)[0]);
        let (st, en) = if cw > 0.0 { (format!("{l1}.start"), format!("{l2}.end")) } else { (format!("{l2}.end"), format!("{l1}.start")) };
        self.cmd("sketch.arc.center_point", json!({"center": to2(q), "start": st, "end": en, "connect": false}))?;
        self.cmd("sketch.finish", json!({}))?;
        let mid = unit(sub(e, q));
        let seed = add(q, mul(mid, r + 0.5 * (norm(sub(e, q)) - r)));
        let tool = format!("{name} tool");
        self.cmd(
            "solid.revolve",
            json!({"sketch": sk, "profiles": [{"point": to2(seed)}], "axis": {"origin": o, "dir": n},
                   "angle": format!("{} deg", fmt_g((a1 - a0).to_degrees(), 9)),
                   "operation": "new_body", "body_name": tool, "name": name}),
        )?;
        for (i, (x, nn)) in [pa, pb].iter().enumerate() {
            self.trim_beyond(&format!("{} (end {})", name, i + 1), &tool, *x, *nn, 4.0 * r + 2.0)?;
        }
        if !apply {
            return Ok(Some((tool, true)));
        }
        self.cmd("solid.combine", json!({"target": body, "tools": [tool], "operation": "cut", "name": format!("{name} (cut)")}))?;
        self.feature_done(name);
        Ok(None)
    }

    /// The sliver of a turned round between the cap SolidCraft ends it on and
    /// Fusion's mitre beyond it: the round's tool kept between the two
    /// planes, cut from the body.
    fn round_sliver(&mut self, name: &str, pl: &Arc, x: P3, d: P3, nm: P3, rad: &str) {
        let Ok(cp) = self.checkpoint() else { return };
        let res: R = (|| {
            let big = 2.0 * pl.big_r + 4.0 * num(rad) + 4.0;
            let tool = self.fillet_by_revolve(name, pl, rad, false)?.ok_or("None")?.0;
            self.trim_beyond(&format!("{name} (cap)"), &tool, x, mul(d, -1.0), big)?;
            self.trim_beyond(&format!("{name} (mitre)"), &tool, x, nm, big)?;
            self.cmd("solid.combine", json!({"target": pl.body, "tools": [tool], "operation": "cut", "name": format!("{name} (cut)")}))?;
            Ok(())
        })();
        if let Err(e) = res {
            let _ = self.restore(&cp);
            self.warn(format!("{}: the sliver between SolidCraft's round and Fusion's mitre at {} not cut ({})", name, rounded_repr(&x, 3), cut(&e, 160)));
        }
    }

    /// Cut from the tool body what lies past the plane through X (n pointing
    /// out).
    pub fn trim_beyond(&mut self, name: &str, tool: &str, x: P3, n: P3, size: f64) -> R {
        let xd = unit(cross(n, if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        let yd = cross(n, xd);
        let sk = format!("{name} plane");
        self.free_name(&sk);
        self.cmd("sketch.create", json!({"plane": {"origin": x, "x_dir": xd, "y_dir": yd}, "name": sk}))?;
        let h = size;
        self.sketch_lines4(&sk, &[[-h, -h], [h, -h], [h, h], [-h, h]])?;
        self.cmd("sketch.finish", json!({}))?;
        let cutter = format!("{name} cutter");
        let mut kw = Map::new();
        kw.insert("sketch".into(), json!(sk));
        kw.insert("profiles".into(), json!([{"point": [0, 0]}]));
        kw.insert("distance".into(), json!(mm(2.0 * size)));
        kw.insert("direction".into(), json!("positive"));
        kw.insert("operation".into(), json!("new_body"));
        kw.insert("body_name".into(), json!(cutter));
        kw.insert("name".into(), json!(name));
        self.solid_extrude(kw)?;
        self.cmd("solid.combine", json!({"target": tool, "tools": [cutter], "operation": "cut", "name": format!("{name} (trim)")}))?;
        Ok(())
    }

    /// Fusion's round as a cut (convex) or join (concave) of the region
    /// between the cylinder and its tangent planes, along the edge.
    fn fillet_by_profile(&mut self, name: &str, pl: &Straight, rad: &str, apply: bool, cut_only: bool) -> R<Option<(String, bool)>> {
        let Straight { o, ax, u1, u2, convex, s0, s1, body, span, pa, pb, .. } = pl.clone();
        let mut convex = convex;
        let r = num(rad);
        let org = add(o, mul(ax, 0.5 * (s0 + s1)));
        // from the plane it ends on at one end to the one at the other
        let ext_from = json!({"plane": {"origin": pa.0, "normal": pa.1}});
        let ext_to = json!({"plane": {"origin": pb.0, "normal": pb.1}});
        let xd = u1;
        let yd = cross(ax, xd);
        let to2 = |w: P3| {
            let q = sub(w, org);
            [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        };
        let (t1, t2) = (add(org, mul(u1, r)), add(org, mul(u2, r)));
        let mid = unit(add(u1, u2));
        let sk = format!("{name} profile");
        self.free_name(&sk);
        self.cmd("sketch.create", json!({"plane": {"origin": org, "x_dir": xd, "y_dir": yd}, "name": sk}))?;
        // the corner the round replaces: between the arc and the two tangent
        // planes, which meet at V (the edge)
        let c = dot(u1, u2);
        let v = add(org, mul(add(u1, u2), r / (1.0 + c)));
        let pts = [t1, v, t2];
        let seed = add(org, mul(mid, r + 0.5 * (norm(sub(v, org)) - r)));
        let mut ids: Vec<String> = Vec::new();
        for i in 0..pts.len() - 1 {
            let a = if let Some(l) = ids.last() { json!(format!("{l}.end")) } else { json!(to2(pts[i])) };
            let ln = self.cmd("sketch.line", json!({"points": [a, to2(pts[i + 1])], "infer": false, "connect": false}))?;
            ids.push(created(&ln, "curves")?);
        }
        // the arc T2 -> T1 about the axis
        let ang = dot(u2, yd).atan2(dot(u2, xd));
        let ccw_from_t2 = ang < 0.0;
        let (st, en) = if ccw_from_t2 { (format!("{}.end", ids[ids.len() - 1]), format!("{}.start", ids[0])) } else { (format!("{}.start", ids[0]), format!("{}.end", ids[ids.len() - 1])) };
        let arc = self.cmd("sketch.arc.center_point", json!({"center": to2(org), "start": st, "end": en, "connect": false}))?;
        let aid = created(&arc, "curves")?;
        let _ = self.cmd("sketch.dimension", json!({"entities": [aid], "type": "radius", "value": rad}));
        self.cmd("sketch.finish", json!({}))?;
        // an earlier round this one runs into: Fusion's ball stops on its
        // surface, so what lies inside that round stays
        let along: Vec<P3> = (0..41).map(|i| add(org, mul(ax, (s1 - s0) * i as f64 / 40.0))).collect();
        let keep: Vec<Round> = self.rounds.clone().unwrap_or_default().into_iter().filter(|k| convex && k.5 && near_round(k, &along, r)).collect();
        let ek: Vec<(P3, P3, Cyl)> = [self.end_keeps.get(&pkey(pa.0)).copied(), self.end_keeps.get(&pkey(pb.0)).copied()].into_iter().flatten().collect();
        let me: Round = (o, ax, r, span.0, span.1, convex);
        let extrude = |this: &mut Self, op: &str, body_name: Option<&str>| -> R<Value> {
            let mut kw = Map::new();
            kw.insert("sketch".into(), json!(sk));
            kw.insert("profiles".into(), json!([{"point": to2(seed)}]));
            kw.insert("from_".into(), ext_from.clone());
            kw.insert("to".into(), ext_to.clone());
            kw.insert("operation".into(), json!(op));
            if let Some(b) = body_name {
                kw.insert("body_name".into(), json!(b));
            }
            kw.insert("name".into(), json!(name));
            this.solid_extrude(kw)
        };
        if !ek.is_empty() && convex {
            let tool = format!("{name} tool");
            extrude(self, "new_body", Some(&tool))?;
            for (i, (x, m, cyl)) in ek.iter().enumerate() {
                self.plate_keep(&format!("{} end{}", name, i + 1), &tool, *x, *m, *cyl)?;
            }
            self.round_tool_keep(name, &tool, &keep, if apply { Some(&body) } else { None }, true)?;
            self.rounds.get_or_insert_with(Vec::new).push(me);
            if !apply {
                return Ok(Some((tool, convex)));
            }
            self.feature_done(name);
            return Ok(None);
        }
        if !apply {
            let tool = format!("{name} tool");
            extrude(self, "new_body", Some(&tool))?;
            if !keep.is_empty() {
                self.round_tool_keep(name, &tool, &keep, None, true)?;
            }
            self.rounds.get_or_insert_with(Vec::new).push(me);
            return Ok(Some((tool, convex)));
        }
        if keep.is_empty() {
            extrude(self, if convex { "cut" } else { "join" }, None)?;
            let w = self.cmd("timeline.inspect", json!({"feature": name}))?;
            let w = match w.get("warning") {
                Some(Value::String(s)) => s.clone(),
                Some(v) if truthy(Some(v)) => v.to_string(),
                _ => String::new(),
            };
            if convex && w.contains("no material") {
                if cut_only {
                    return Err("it removes no material".into());
                }
                self.cmd("timeline.edit", json!({"feature": name, "set": {"operation": "join"}}))?;
                convex = false;
            }
        } else {
            let tool = format!("{name} tool");
            extrude(self, "new_body", Some(&tool))?;
            self.round_tool_keep(name, &tool, &keep, Some(&body), true)?;
        }
        self.feature_done(name);
        // what a later round keeps of this one: its own edge's run, not the
        // little the tool ran on past it
        self.rounds.get_or_insert_with(Vec::new).push((o, ax, r, span.0, span.1, convex));
        Ok(None)
    }

    /// Whether a command would succeed here (run and rolled back).
    pub fn dry(&self, command: &str, params: Value) -> bool {
        let mut params = params;
        if (command == "solid.fillet" || command == "solid.chamfer") && params.get("body").is_none() {
            let edges: Vec<P3> = params.get("edges").and_then(|e| e.as_array()).into_iter().flatten().filter_map(p3v).collect();
            if let Some(m) = params.as_object_mut() {
                m.extend(self.scope(&edges));
            }
        }
        self.tool("batch", json!({"commands": [{"command": command, "params": params}], "dry_run": true})).is_ok()
    }

    /// Edges a fillet of radius r rounds, of any kind: a straight edge running
    /// along a final round (cylinder) of that radius, or a circular one about
    /// a final torus of it, a little way off the round's spine.
    pub fn round_edges(&self, r: f64) -> R<Vec<P3>> {
        let mut picks: Vec<P3> = Vec::new();
        let tol = (0.03 * r).max_py(1e-3);
        for b in self.bodies() {
            let faces = faces_by_name(self.try_faces(&b)?);
            for e in self.try_edges(&b)? {
                let (a, c, m) = (pt(&e, "start"), pt(&e, "end"), pt(&e, "mid"));
                let nrm: Vec<Option<P3>> = edge_face_names(&e).iter().map(|x| faces.get(x).filter(|f| truthy(f.get("plane_normal"))).map(|f| pt(f, "plane_normal"))).collect();
                let want = |rr: f64| -> Option<f64> {
                    if nrm.len() == 2 && nrm.iter().all(|n| n.is_some()) {
                        let cphi = (-1.0f64).max_py(1.0f64.min_py(dot(unit(nrm[0].unwrap()), unit(nrm[1].unwrap()))));
                        if cphi > 5f64.to_radians().cos() {
                            // (nearly) tangent faces: no corner
                            return None;
                        }
                        let h = (cphi.acos() / 2.0).cos();
                        return if h > 1e-6 { Some(rr / h) } else { None };
                    }
                    Some(rr * 2f64.sqrt())
                };
                let length = e.get("length").and_then(|l| l.as_f64()).unwrap_or(0.0);
                if norm(sub(a, c)) < 1e-9 && length < 1e-9 {
                    continue;
                }
                let chord = norm(sub(a, c));
                let straight = norm(sub(mul(add(a, c), 0.5), m)) < 1e-6;
                if straight {
                    let u = unit(sub(c, a));
                    for &(p, ax, rr, t0, t1, r0, r1) in &self.final_cyls {
                        if (r0 - r1).abs() > TOL || (rr - r).abs() > tol {
                            continue;
                        }
                        if (dot(ax, u).abs() - 1.0).abs() > 1e-6 {
                            continue;
                        }
                        let q = sub(m, p);
                        let tq = dot(q, ax);
                        let dist = norm(sub(q, mul(ax, tq)));
                        if let Some(w) = want(rr).filter(|w| *w != 0.0) {
                            if (dist - w).abs() < (5e-3 * r).max_py(1e-3) && t0 - TOL <= tq && tq <= t1 + TOL {
                                picks.push(m);
                                break;
                            }
                        }
                    }
                    continue;
                }
                let circ = if chord > 1e-9 { circle3(a, m, c) } else { None };
                let Some((cc, nn, _rho)) = circ else { continue };
                for &(p, ax, big_r, rm) in &self.final_tori {
                    if (rm - r).abs() > tol || (dot(ax, nn).abs() - 1.0).abs() > 1e-6 {
                        continue;
                    }
                    let w = sub(cc, p);
                    if norm(sub(w, mul(ax, dot(w, ax)))) > TOL {
                        // not on the torus's axis
                        continue;
                    }
                    let q = sub(m, p);
                    let z = dot(q, ax);
                    let rad = norm(sub(q, mul(ax, z)));
                    let dist = pyfmt::hypot(&[rad - big_r, z]);
                    if let Some(w) = want(rm).filter(|w| *w != 0.0) {
                        if (dist - w).abs() < (5e-3 * rm).max_py(1e-3) {
                            picks.push(m);
                            break;
                        }
                    }
                }
            }
        }
        Ok(picks)
    }
}
