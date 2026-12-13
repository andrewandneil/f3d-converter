//! The driver: the timeline (this design's and its other components') in
//! Fusion's order, the parts it places, inserted designs, materials, the
//! recompute check, Fusion's parameter names, and `build`.

use std::cell::RefCell;
use std::collections::HashSet;
use std::rc::Rc;

use indexmap::IndexMap;
use once_cell::sync::Lazy;
use regex::Regex;
use serde_json::{json, Map, Value};

use super::*;
use crate::features::component_name;
use crate::fusion::{self as fx, Design, Feature};
use crate::sc::Session;
use crate::sketch_emit::cut;
use crate::xref::{self, Mat, Occ, Placed, Written};

/// The driver's own state: hidden parts, occurrences, inserted designs.
#[derive(Default)]
pub struct RunState {
    pub hidden_parts: Vec<(usize, Occ)>,
    pub occs: Vec<Occ>,
    pub ins_pending: Vec<(f64, Placed)>,
    pub ins_world: IndexMap<String, Mat>,
    pub ins_steps: std::collections::HashMap<u64, Written>,
    /// (component, occurrence, 3x4 matrix in mm): components with timelines
    /// of their own, moved where Fusion places them once every timeline is
    /// built (their features and the cached geometry are in their own frame)
    pub placements: Vec<(String, Value, Vec<f64>)>,
}

/// SolidCraft's feature input -> the role tags Fusion gives that input's dN.
fn roles(input: &str) -> &'static [&'static str] {
    match input {
        "Distance" => &["AlongDistance", "Distance", "Distance 1", "distance"],
        "Radius" => &["Radius"],
        "Distance 2" => &["Distance 2"],
        "Taper angle" => &["TaperAngle"],
        "Start offset" => &["ProfileOffset"],
        "To offset" => &["Side1Offset"],
        _ => &[],
    }
}

/// A fresh directory `<dir>/<prefix>XXXXXXXX` (tempfile.mkdtemp).
fn mkdtemp(prefix: &str, dir: &str) -> R<String> {
    use std::sync::atomic::{AtomicU64, Ordering};
    static N: AtomicU64 = AtomicU64::new(0);
    let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos() as u64).unwrap_or(0);
    for _ in 0..100 {
        let k = N.fetch_add(1, Ordering::Relaxed);
        let h = (t ^ (std::process::id() as u64) << 32).wrapping_add(k.wrapping_mul(0x9e3779b97f4a7c15));
        let p = format!("{}/{}{:08x}", dir.trim_end_matches('/'), prefix, h & 0xffff_ffff);
        match std::fs::create_dir(&p) {
            Ok(()) => return Ok(p),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e.to_string()),
        }
    }
    Err("no temporary directory".into())
}

/// A 4x4 world matrix (cm) as SolidCraft's 3x4 (mm).
fn mat34(w: &Mat) -> Value {
    json!((0..3).map(|r| vec![w[4 * r], w[4 * r + 1], w[4 * r + 2], w[4 * r + 3] * 10.0]).collect::<Vec<_>>())
}

fn comp_val(c: &Option<String>) -> Value {
    match c {
        Some(s) if !s.is_empty() => json!(s),
        _ => json!(0),
    }
}

fn names_of(v: &Value, key: &str) -> Vec<String> {
    v.get(key).and_then(|x| x.as_array()).into_iter().flatten().filter_map(|b| b.get("name").and_then(|n| n.as_str()).map(str::to_string)).collect()
}

/// Who runs a feature: this replay or one of its others.
#[derive(Clone, Copy, PartialEq)]
enum Who {
    Me,
    Other(usize),
}

impl Replay {
    fn design_of(&self, w: Who) -> Rc<Design> {
        match w {
            Who::Me => self.dz.clone(),
            Who::Other(i) => self.others[i].dz.clone(),
        }
    }

    /// Run `g` on another component's replay, with the report it shares with
    /// this one: all the replays write the one report.
    fn with_other<T>(&mut self, i: usize, g: impl FnOnce(&mut Replay) -> T) -> T {
        std::mem::swap(&mut self.rep, &mut self.others[i].rep);
        let out = g(&mut self.others[i]);
        std::mem::swap(&mut self.rep, &mut self.others[i].rep);
        out
    }

    pub fn run(&mut self) {
        self.bind_cache();
        self.bind_tags();
        self.run_state.hidden_parts = self.hidden_placements();
        let comp = self.dz.component.clone();
        if comp.is_some() && (!self.dz.others.is_empty() || !self.run_state.hidden_parts.is_empty()) {
            // Fusion's features act on their own component's bodies: not on a
            // copy lying on them, nor on the parts placed in or beside it
            self.only_component = comp.clone();
        }
        // what Fusion's timeline places in the root before this component
        let first = self.dz.features.iter().filter_map(|f| f.tpos).min();
        let mut early: Vec<Occ> = Vec::new();
        let hp = std::mem::take(&mut self.run_state.hidden_parts);
        for (k, occ) in hp {
            if occ.parent.is_none() && first.map(|f| k < f).unwrap_or(false) {
                early.push(occ);
            } else {
                self.run_state.hidden_parts.push((k, occ));
            }
        }
        if let Some(c) = &comp {
            // the timeline builds in a component of the root, as in Fusion
            match self.cmd("component.create", json!({"name": c, "activate": true, "parent": 0})) {
                Ok(r) => {
                    self.rep.insert("component".into(), json!(c));
                    self.place_component(c, &r);
                }
                Err(e) => self.warn(format!("component {}: {}", c, e)),
            }
        }
        let mut marker: Option<i64> = None;
        let mut here = comp.clone();
        let mut subs: IndexMap<String, usize> = IndexMap::new();
        self.plan_inserts();
        for (who, fi) in self.merged_order() {
            let dz = self.design_of(who);
            let f = &dz.features[fi];
            if let Some(tp) = f.tpos {
                // inserted designs, where Fusion's timeline places them
                self.insert_upto(Some(tp), &here);
            }
            while let (Some(tp), Some(h)) = (f.tpos, self.run_state.hidden_parts.first()) {
                if !(h.0 < tp && (who == Who::Me || !f.rolled_back)) {
                    break;
                }
                let (_, occ) = self.run_state.hidden_parts.remove(0);
                let in_mine = match occ.parent {
                    None => true,
                    Some(p) => self.comp_name(p) == comp,
                };
                if in_mine {
                    if here != comp {
                        here = self.enter(Who::Me, &mut subs);
                    }
                    self.place_tree(&occ);
                }
            }
            if f.rolled_back && marker.is_none() {
                marker = self.last_feature();
            }
            if dz.component != here {
                here = self.enter(who, &mut subs);
            }
            let ids0 = self.feature_ids();
            match who {
                Who::Me => self.do_(f),
                Who::Other(i) => self.do_other(i, f),
            }
            self.fold(f, ids0);
        }
        if here != comp && comp.is_some() {
            let _ = self.cmd("component.activate", json!({"component": comp}));
        }
        for i in subs.values() {
            let pr = self.others[*i].param_renames.clone();
            self.param_renames.extend(pr);
        }
        self.insert_upto(None, &comp);
        if !early.is_empty() && std::env::var_os("F3D_NOEARLY").map(|v| v.is_empty()).unwrap_or(true) {
            let res: R = (|| {
                let n0 = self.last_feature().unwrap_or(0);
                let ids0 = self.feature_ids().unwrap_or_default();
                self.cmd("timeline.roll_to", json!({"position": 0}))?;
                for occ in &early {
                    self.place_tree(occ);
                }
                // suppressed: a hidden body lying over this component's own
                // catches SolidCraft's face and edge references when the
                // timeline recomputes, and breaks them
                let mut new: Vec<Value> = self.feature_ids().unwrap_or_default().into_iter().filter(|x| !ids0.contains(x)).collect();
                sort_ids(&mut new);
                if !new.is_empty() {
                    self.cmd("timeline.suppress", json!({"features": new}))?;
                    let names: Vec<&str> = early.iter().map(|o| o.name.as_str()).collect();
                    self.warn(format!(
                        "{}: placed at the start of the timeline, suppressed (Fusion keeps it hidden; lying over this component's body it would catch SolidCraft's face references on recompute)",
                        names.join(", ")
                    ));
                }
                let n1 = self.last_feature().unwrap_or(0);
                if let Some(m) = marker.as_mut() {
                    *m += n1 - n0;
                }
                Ok(())
            })();
            if let Err(e) = res {
                self.warn(format!("parts placed before the component: {}", cut(&e, 160)));
            }
        }
        self.apply_placements();
        let mut reps = vec![Who::Me];
        reps.extend(subs.values().map(|i| Who::Other(*i)));
        self.materials(&reps);
        self.recompute_check();
        if let Some(m) = marker {
            // Fusion's timeline marker: the features after it are in the
            // timeline but not computed
            match self.cmd("timeline.roll_to", json!({"position": m})) {
                Ok(_) => {
                    self.rep.insert("marker".into(), json!(m));
                }
                Err(e) => self.warn(format!("timeline marker: {}", e)),
            }
        }
        // a rename rebuilds every feature after the marker: rolled to the
        // start, nothing is rebuilt until the marker goes back
        let back = match marker {
            Some(m) if self.rep.contains_key("marker") => json!({"position": m}),
            _ => json!({"position": "end"}),
        };
        let rolled = self.cmd("timeline.roll_to", json!({"position": 0})).is_ok();
        self.rename_params();
        if rolled {
            if let Err(e) = self.cmd("timeline.roll_to", back) {
                self.warn(format!("timeline marker after renaming parameters: {}", e));
            }
        }
    }

    /// Each timeline's bodies get the physical material its body records name
    /// (Fusion's asset, matched to SolidCraft's by name).
    fn materials(&mut self, reps: &[Who]) {
        let got: R<(Vec<u8>, IndexMap<String, Vec<String>>, Vec<String>)> = (|| {
            let src = fx::Source::open(&self.dz.path).map_err(|e| e.to_string())?;
            let bulk = src.bulk().to_vec();
            let names = fx::material_names(&src.container);
            let known = names_of(&self.cmd("material.list", json!({}))?, "materials");
            Ok((bulk, names, known))
        })();
        let (bulk, names, known) = match got {
            Ok(x) => x,
            Err(e) => {
                self.warn(format!("materials not read ({})", cut(&e, 120)));
                return;
            }
        };
        let n = self.last_feature();
        let _ = self.cmd("timeline.roll_to", json!({"position": n}));
        for &w in reps {
            let dz = self.design_of(w);
            let Some(mid) = fx::design_material(&bulk, &dz.features).filter(|m| !m.is_empty()) else { continue };
            let cands = names.get(&mid).cloned().unwrap_or_default();
            let who = dz.component.clone().filter(|c| !c.is_empty()).unwrap_or_else(|| "design".into());
            let Some(mat) = fx::material_name(&cands, &known) else {
                self.warn(format!("{}: material {} ({}) has no match here; left as default", who, mid, cands.join(", ")));
                continue;
            };
            let bodies = match w {
                Who::Me => self.bodies(),
                Who::Other(i) => self.others[i].bodies(),
            };
            if bodies.is_empty() {
                continue;
            }
            match self.cmd("material.assign", json!({"bodies": bodies, "material": mat})) {
                Ok(_) => {
                    let e = self.rep.entry("materials".to_string()).or_insert_with(|| json!({}));
                    if let Some(m) = e.as_object_mut() {
                        m.insert(who, json!(mat));
                    }
                }
                Err(e) => self.warn(format!("material {}: {}", mat, cut(&e.0, 120))),
            }
        }
    }

    fn timeline(&self) -> R<Vec<Value>> {
        let r = self.tool("inspect_design", json!({"measure": false, "sketches": false}))?;
        r.get("timeline").and_then(|t| t.as_array()).cloned().ok_or_else(|| "'timeline'".to_string())
    }

    /// Recompute the whole timeline from its start, as reopening the document
    /// and rolling it forward does, and report every feature that fails then.
    fn recompute_check(&mut self) {
        let res: R<Vec<Value>> = (|| {
            let n = self.timeline()?.len();
            self.cmd("timeline.roll_to", json!({"position": 0}))?;
            self.cmd("timeline.roll_to", json!({"position": n}))?;
            self.timeline()
        })();
        let tl = match res {
            Ok(t) => t,
            Err(e) => {
                self.warn(format!("recompute check not run ({})", cut(&e, 120)));
                return;
            }
        };
        let bad: Vec<(String, String)> = tl
            .iter()
            .filter(|t| truthy(t.get("error")))
            .map(|t| {
                let nm = t.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string();
                let err = match &t["error"] {
                    Value::String(s) => s.clone(),
                    v => py_str(v),
                };
                (nm, cut(&err, 160))
            })
            .collect();
        self.rep.insert("recompute_errors".into(), json!(bad.len()));
        for (nm, why) in bad.iter().take(20) {
            self.warn(format!("{nm}: fails when the timeline recomputes ({why})"));
        }
    }

    fn comp_name(&mut self, comp: u64) -> Option<String> {
        let (ix, _) = self.refs_index().ok()?;
        component_name(&ix, comp)
    }

    /// [(timeline position, occurrence)]: the parts Fusion places in the root
    /// or in this component that it does not draw, in timeline order.
    fn hidden_placements(&mut self) -> Vec<(usize, Occ)> {
        let got = self.refs_index().map(|(ix, _)| {
            let occs = xref::tree(&ix);
            let at = xref::created_at(&ix, &occs);
            (occs, at)
        });
        let (occs, at) = match got {
            Ok(x) => x,
            Err(e) => {
                self.warn(format!("placed parts: {}", cut(&e, 160)));
                self.run_state.occs = vec![];
                return vec![];
            }
        };
        self.run_state.occs = occs.clone();
        let others: HashSet<Option<String>> = self.dz.others.iter().map(|e| e.component.clone()).collect();
        let mine: HashSet<u64> = occs.iter().filter(|o| Some(&o.name) == self.dz.component.as_ref()).map(|o| o.comp).collect();
        let mut out = Vec::new();
        for o in &occs {
            if o.shown || !at.contains_key(&o.occ) || others.contains(&Some(o.name.clone())) || Some(&o.name) == self.dz.component.as_ref() {
                continue;
            }
            if o.parent.map(|p| mine.contains(&p)).unwrap_or(true) {
                out.push((at[&o.occ], o.clone()));
            }
        }
        out.sort_by_key(|x| x.0);
        out
    }

    /// A part Fusion keeps as bodies, and the parts placed under it, each a
    /// component with its bodies, where Fusion places it; hidden, as Fusion
    /// has it.
    fn place_tree(&mut self, top: &Occ) {
        let mut kids: IndexMap<Option<u64>, Vec<Occ>> = IndexMap::new();
        for o in &self.run_state.occs {
            kids.entry(o.parent).or_default().push(o.clone());
        }
        let parent = if top.parent.is_some() { self.dz.component.clone() } else { None };
        let tmp = match mkdtemp(".f3dconv-part-", &self.work_dir) {
            Ok(t) => t,
            Err(e) => {
                self.warn(format!("{}: {}", top.name, cut(&e, 160)));
                return;
            }
        };
        self.tmp_dirs.push(tmp.clone());
        let container = crate::container::open(&self.dz.path).ok();
        let mut todo: std::collections::VecDeque<(Occ, Option<String>, Mat)> = std::collections::VecDeque::from([(top.clone(), parent.clone(), xref::IDENTITY)]);
        let mut hide: Vec<String> = Vec::new();
        let mut made: Vec<String> = Vec::new();
        while let Some((o, par, pw)) = todo.pop_front() {
            let w = match &o.local {
                Some(l) => xref::mat_mul(&pw, l),
                None => pw,
            };
            let res: R = (|| {
                self.cmd("component.activate", json!({"component": comp_val(&par)}))?;
                let before: HashSet<String> = self.bodies_all().into_iter().collect();
                let steps = match (&o.guid, &container) {
                    (Some(_), Some(c)) => xref::write_steps(c, &[(o.comp, o.name.clone(), o.guid.clone())], &tmp),
                    (Some(_), None) => return Err("not a Fusion archive".into()),
                    _ => Default::default(),
                };
                if let Some(st) = steps.get(&o.comp) {
                    let r = self.cmd("file.insert_step", json!({"path": st.path, "name": o.name, "matrix": mat34(&w), "tolerance": 1e-6}))?;
                    for sb in r.get("surface_bodies").and_then(|s| s.as_array()).cloned().unwrap_or_default() {
                        let why = sb.get("reason").map(py_str).unwrap_or_else(|| "None".into());
                        let nm = sb.get("name").map(py_str).unwrap_or_else(|| "None".into());
                        self.warn(format!("{}: {} came in as surfaces, not a solid ({})", o.name, nm, cut(&why, 120)));
                    }
                    for (nm, why) in &st.skipped {
                        self.warn(format!("{}: {} not converted ({})", o.name, nm, why));
                    }
                } else {
                    self.cmd("component.create", json!({"name": o.name, "parent": comp_val(&par), "activate": false}))?;
                }
                hide.extend(self.bodies_all().into_iter().filter(|b| !before.contains(b)));
                made.push(o.name.clone());
                Ok(())
            })();
            if let Err(e) = res {
                self.warn(format!("{}: {}", o.name, cut(&e, 160)));
                continue;
            }
            for c in kids.get(&Some(o.comp)).cloned().unwrap_or_default() {
                if !c.shown {
                    todo.push_back((c, Some(o.name.clone()), w));
                }
            }
        }
        // back in the component the timeline builds in
        let back = if parent.is_some() { self.dz.component.clone() } else { None };
        let _ = self.cmd("component.activate", json!({"component": comp_val(&back)}));
        if !hide.is_empty() {
            if let Err(e) = self.cmd("browser.visibility", json!({"visible": false, "items": hide})) {
                self.warn(format!("{}: not hidden ({})", top.name, cut(&e.0, 120)));
            }
        }
        let e = self.rep.entry("hidden_parts".to_string()).or_insert_with(|| json!([]));
        if let Some(a) = e.as_array_mut() {
            a.extend(made.iter().map(|m| json!(m)));
        }
        self.warn(format!(
            "{}: placed hidden, with {} part(s) under it: Fusion draws none of it (it keeps no placed path for them) and leaves it out of an export",
            top.name,
            made.len() as i64 - 1
        ));
    }

    pub fn bodies_all(&self) -> Vec<String> {
        match self.cmd("inspect.measure", json!({})) {
            Ok(r) => names_of(&r, "bodies"),
            Err(_) => vec![],
        }
    }

    /// Build one timeline feature.
    pub fn do_(&mut self, f: &Feature) {
        let res: R = match f.kind.as_str() {
            "sketch" => self.sketch(f),
            "extrude" => self.extrude(f),
            "fillet" | "chamfer" => {
                let before = self.bodies_all();
                let r = if f.kind == "fillet" { self.fillet(f) } else { self.chamfer(f) };
                self.drop_new_bodies(&f.name(), &before);
                r
            }
            "work_plane" => self.work_plane(f),
            "mirror" => self.mirror(f),
            "offset_faces" => self.offset_faces(f),
            _ => {
                self.warn(format!("{}: unsupported feature type", f.name()));
                Ok(())
            }
        };
        if let Err(e) = res {
            self.warn(format!("{}: {}", f.name(), e));
        }
    }

    /// [(replay, feature)]: this design's timeline with the other components'
    /// (their own replays) in Fusion's timeline order.
    fn merged_order(&mut self) -> Vec<(Who, usize)> {
        let mut out: Vec<(f64, usize, Who, usize)> = Vec::new();
        let mut key = -1.0;
        for i in Self::order_of(&self.dz) {
            // a feature Fusion's timeline does not list keeps its place
            key = match self.dz.features[i].tpos {
                Some(t) => t as f64,
                None => key + 1e-3,
            };
            out.push((key, 0, Who::Me, i));
        }
        let others = self.dz.others.clone();
        for (k, e) in others.into_iter().enumerate() {
            let comp = e.component.clone();
            let ed = Rc::new(e);
            let mut rp = Replay::new(ed.clone(), self.d.clone(), Map::new());
            rp.work_dir = self.work_dir.clone();
            rp.tmp_dirs = vec![];
            rp.only_component = comp.clone();
            rp.body_alias = Some(IndexMap::new());
            let copy = std::env::var("F3D_COPYFIN").map(|v| v == "1").unwrap_or(true);
            if ed.cache.is_some() && rp.cache.finals.is_empty() && self.dz.cache.is_some() && copy {
                // a pasted copy keeps no final bodies of its own; it lies
                // where the original does and shares its history up to the
                // paste, so the original's final rounds and faces stand in
                rp.cache.finals = self.cache.finals.clone();
                rp.final_tori = vec![];
                let (p, c) = rp.final_geometry();
                rp.final_planes = p;
                rp.final_cyls = c;
            }
            self.exclude_components.push(comp.unwrap_or_default());
            let idx = self.others.len();
            self.others.push(rp);
            let mut key = -1.0;
            for i in Self::order_of(&ed) {
                key = match ed.features[i].tpos {
                    Some(t) => t as f64,
                    None => key + 1e-3,
                };
                out.push((key, k + 1, Who::Other(idx), i));
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        out.into_iter().map(|(_, _, w, f)| (w, f)).collect()
    }

    /// Make the component rp builds in the active one (made, under the root,
    /// the first time: Fusion's Create Component).
    /// A component with a timeline of its own, just made: to be moved where
    /// Fusion places it.
    fn place_component(&mut self, c: &str, made: &Value) {
        let at = self.refs_index().ok().and_then(|(ix, _)| xref::timeline_placements(&ix).into_iter().find(|(n, _)| n == c).and_then(|(_, m)| m));
        let (Some(m), Some(occ)) = (at.filter(|m| *m != xref::IDENTITY), made.get("occurrence").cloned()) else { return };
        let flat: Vec<f64> = (0..3).flat_map(|r| vec![m[4 * r], m[4 * r + 1], m[4 * r + 2], m[4 * r + 3] * 10.0]).collect();
        self.run_state.placements.push((c.to_string(), occ, flat));
    }

    fn apply_placements(&mut self) {
        for (c, occ, flat) in std::mem::take(&mut self.run_state.placements) {
            if let Err(e) = self.cmd("occurrence.move", json!({"occurrence": occ, "matrix": flat})) {
                self.warn(format!("component {}: not placed where Fusion places it ({})", c, cut(&e.0, 120)));
            }
        }
    }

    fn enter(&mut self, who: Who, subs: &mut IndexMap<String, usize>) -> Option<String> {
        let name = self.design_of(who).component.clone();
        let key = name.clone().unwrap_or_default();
        let res: ScResult = match who {
            Who::Other(i) if !subs.contains_key(&key) => {
                let r = self.cmd("component.create", json!({"name": name, "parent": 0, "activate": true}));
                if let Ok(made) = &r {
                    self.place_component(&key, made);
                    subs.insert(key.clone(), i);
                    self.with_other(i, |rp| {
                        rp.bind_cache();
                        rp.bind_tags();
                    });
                    self.push("components", json!(name));
                }
                r
            }
            // None: the root's own timeline
            _ => self.cmd("component.activate", json!({"component": name.clone().map(Value::from).unwrap_or(json!(0))})),
        };
        if let Err(e) = res {
            let n = name.clone().map(|s| s).unwrap_or_else(|| "None".into());
            self.warn(format!("component {}: {}", n, cut(&e.0, 160)));
        }
        name
    }

    fn param_list(&self) -> R<Vec<Value>> {
        let r = self.cmd("parameters.list", json!({}))?;
        Ok(r.get("parameters").and_then(|p| p.as_array()).cloned().unwrap_or_default())
    }

    /// A feature of another component: its parameters take Fusion's names
    /// here, as feature names repeat between components.
    fn do_other(&mut self, i: usize, f: &Feature) {
        let before: Option<HashSet<String>> = self.param_list().ok().map(|l| names_of(&json!({ "p": l }), "p").into_iter().collect());
        let n0 = self.rep_list("warnings").len();
        self.with_other(i, |rp| rp.do_(f));
        let comp = self.others[i].dz.component.clone().unwrap_or_else(|| "None".into());
        if let Some(Value::Array(ws)) = self.rep.get_mut("warnings") {
            for w in ws.iter_mut().skip(n0) {
                let s = w.as_str().unwrap_or("").to_string();
                *w = json!(format!("{comp}: {s}"));
            }
        }
        let Some(before) = before else { return };
        let Ok(plist) = self.param_list() else { return };
        for p in plist {
            let nm = p.get("name").and_then(|n| n.as_str()).unwrap_or("").to_string();
            if before.contains(&nm) {
                continue;
            }
            self.claimed_params.insert(nm.clone());
            if p.get("source").and_then(|s| s.as_str()) != Some("feature") {
                continue;
            }
            let input = p.get("input").and_then(|s| s.as_str()).unwrap_or("");
            for tag in roles(input) {
                if let Some(pn) = f.param_names.get(*tag) {
                    self.others[i].param_renames.push((nm.clone(), pn.clone()));
                    break;
                }
            }
        }
    }

    /// Inserted (XRef) designs: their components, their bodies imported from
    /// the blobs Fusion keeps (as STEP), each at the timeline position of the
    /// item that places it, under the component it sits in.
    fn plan_inserts(&mut self) {
        self.run_state.ins_pending = vec![];
        self.rep.entry("inserted".to_string()).or_insert_with(|| json!([]));
        let got = self.refs_index().map(|(ix, _)| {
            let placed = xref::find(&ix);
            let occs = xref::tree(&ix);
            let at = xref::created_at(&ix, &occs);
            (placed, occs, at)
        });
        let (placed, occs, at) = match got {
            Ok(x) => x,
            Err(e) => {
                self.warn(format!("inserted designs: {}", e));
                return;
            }
        };
        let mut tops: Vec<String> = vec![];
        for c in std::iter::once(&self.dz.component).chain(self.dz.others.iter().map(|e| &e.component)) {
            if let Some(c) = c.as_ref().filter(|c| !c.is_empty()) {
                tops.push(c.clone());
            }
        }
        // the root's own timeline: parts placed in the root ("" names it)
        let root = self.dz.component.as_ref().map(|c| c.is_empty()).unwrap_or(true);
        let placed: Vec<Placed> = placed
            .into_iter()
            .filter(|p| if p.ancestors.is_empty() { root } else { root || tops.is_empty() || tops.contains(&p.ancestors[0]) })
            .collect();
        if placed.is_empty() {
            return;
        }
        let tmp = match mkdtemp(".f3dconv-xref-", &self.work_dir) {
            Ok(t) => t,
            Err(e) => {
                self.warn(format!("inserted designs: {}", e));
                return;
            }
        };
        self.tmp_dirs.push(tmp.clone());
        let c = match crate::container::open(&self.dz.path) {
            Ok(c) => c,
            Err(e) => {
                self.warn(format!("inserted designs: {}", e));
                return;
            }
        };
        let todo: Vec<(u64, String, Option<String>)> = placed.iter().map(|p| (p.comp, p.name.clone(), p.guid.clone())).collect();
        self.run_state.ins_steps = xref::write_steps(&c, &todo, &tmp);
        let mut pos_of: IndexMap<u64, usize> = IndexMap::new();
        for o in &occs {
            if o.shown {
                if let Some(a) = at.get(&o.occ) {
                    pos_of.entry(o.comp).or_insert(*a);
                }
            }
        }
        let mut k_of: IndexMap<String, f64> = IndexMap::new();
        let mut out: Vec<(f64, usize, Placed)> = Vec::new();
        for p in placed {
            // parents first
            let k = match pos_of.get(&p.comp) {
                Some(k) => *k as f64,
                // placed with its parent (inside the inserted design)
                None => k_of.get(p.ancestors.last().unwrap()).copied().unwrap_or(f64::INFINITY),
            };
            k_of.insert(p.name.clone(), k);
            out.push((k, p.ancestors.len(), p));
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        self.run_state.ins_pending = out.into_iter().map(|(k, _, p)| (k, p)).collect();
        self.run_state.ins_world = tops.iter().map(|t| (t.clone(), xref::IDENTITY)).collect();
        if root {
            self.run_state.ins_world.insert(String::new(), xref::IDENTITY);
        }
    }

    /// Place the inserted designs Fusion's timeline places before tpos (None:
    /// all that are left), then go back to the component `here`.
    fn insert_upto(&mut self, tpos: Option<usize>, here: &Option<String>) {
        if self.run_state.ins_pending.is_empty() {
            return;
        }
        let mut moved = false;
        while let Some(head) = self.run_state.ins_pending.first() {
            if let Some(t) = tpos {
                if !(head.0 < t as f64) {
                    break;
                }
            }
            let (_, p) = self.run_state.ins_pending.remove(0);
            let parent = p.ancestors.last().cloned().unwrap_or_default();
            let Some(pw) = self.run_state.ins_world.get(&parent).copied() else {
                self.warn(format!("{}: its parent {} was not made", p.name, parent));
                continue;
            };
            let m = xref::mat_mul(&xref::mat_inv(&pw), &p.matrix);
            moved = true;
            let res: R = (|| {
                if let Some(st) = self.run_state.ins_steps.get(&p.comp) {
                    let (path, skipped) = (st.path.clone(), st.skipped.clone());
                    // a STEP file goes into the active component
                    self.cmd("component.activate", json!({"component": if parent.is_empty() { "root" } else { parent.as_str() }}))?;
                    let got = self.cmd("file.insert_step", json!({"path": path, "name": p.name, "matrix": mat34(&m), "tolerance": 1e-6}))?;
                    self.run_state.ins_world.insert(p.name.clone(), p.matrix);
                    // a placed part is not this timeline's to work on: its
                    // features never take its bodies in
                    let cn = got.get("component_name").and_then(|c| c.as_str()).unwrap_or(&p.name).to_string();
                    if !self.exclude_components.contains(&cn) {
                        self.exclude_components.push(cn);
                    }
                    for (nm, why) in skipped {
                        self.warn(format!("{}: {} not converted ({})", p.name, nm, why));
                    }
                } else {
                    self.cmd("component.create", json!({"name": p.name, "parent": if parent.is_empty() { "root" } else { parent.as_str() }, "activate": false}))?;
                    self.run_state.ins_world.insert(p.name.clone(), pw);
                }
                self.push("inserted", json!(p.name));
                Ok(())
            })();
            if let Err(e) = res {
                self.warn(format!("{}: {}", p.name, cut(&e, 160)));
            }
        }
        if moved {
            if let Some(h) = here.as_ref().filter(|h| !h.is_empty()) {
                let _ = self.cmd("component.activate", json!({"component": h}));
            }
        }
    }

    fn feature_ids(&self) -> Option<Vec<Value>> {
        let tl = self.timeline().ok()?;
        let mut out: Vec<Value> = Vec::new();
        for t in tl {
            let id = t.get("id").cloned().unwrap_or(Value::Null);
            if !out.contains(&id) {
                out.push(id);
            }
        }
        Some(out)
    }

    /// One Fusion feature is one item in its timeline: the steps SolidCraft
    /// takes to build it go in a folder named after it.
    fn fold(&mut self, f: &Feature, ids0: Option<Vec<Value>>) {
        let Some(ids0) = ids0 else { return };
        let Some(ids1) = self.feature_ids() else { return };
        let mut new: Vec<Value> = ids1.into_iter().filter(|x| !ids0.contains(x)).collect();
        if new.len() < 2 {
            return;
        }
        sort_ids(&mut new);
        let name = f.name();
        match self.cmd("timeline.group", json!({"name": name, "features": new})) {
            Ok(_) => self.push("folders", json!(name)),
            Err(e) => self.warn(format!("{}: its steps not put in a folder ({})", name, cut(&e.0, 120))),
        }
    }

    /// How many features SolidCraft's timeline holds now, or None.
    fn last_feature(&self) -> Option<i64> {
        self.cmd("timeline.roll_to_end", json!({})).ok()?.get("features")?.as_i64()
    }

    /// Give SolidCraft's dimension parameters Fusion's names (d1, d2, ...),
    /// moving any SolidCraft parameter that already holds such a name aside.
    pub fn rename_params(&mut self) {
        static DN: Lazy<Regex> = Lazy::new(|| Regex::new(r"^d\d+$").unwrap());
        let dz = self.dz.clone();
        let mut by_name: IndexMap<String, &Feature> = IndexMap::new();
        for f in &dz.features {
            by_name.insert(f.name(), f);
        }
        let plist = self.param_list().unwrap_or_default();
        let s = |p: &Value, k: &str| p.get(k).and_then(|x| x.as_str()).map(str::to_string);
        for p in &plist {
            let Some(f) = s(p, "feature").and_then(|n| by_name.get(&n).copied()) else { continue };
            let nm = s(p, "name").unwrap_or_default();
            if s(p, "source").as_deref() != Some("feature") || self.claimed_params.contains(&nm) {
                continue;
            }
            for tag in roles(&s(p, "input").unwrap_or_default()) {
                if let Some(pn) = f.param_names.get(*tag) {
                    self.param_renames.push((nm.clone(), pn.clone()));
                    break;
                }
            }
        }
        let mut want: IndexMap<String, String> = IndexMap::new();
        for (a, b) in &self.param_renames {
            want.insert(a.clone(), b.clone());
        }
        let plist = self.param_list().unwrap_or_default();
        let have: Vec<String> = plist.iter().filter_map(|p| s(p, "name")).collect();
        let targets: HashSet<String> = want.values().cloned().collect();
        let mut taken: HashSet<String> = have.iter().cloned().collect();
        // SolidCraft names a feature's parameters d1, d2, ... on its own: a dN
        // left on a step Fusion has no parameter for would read as Fusion's dN
        let auto: HashSet<String> = plist
            .iter()
            .filter(|p| matches!(s(p, "source").as_deref(), Some("feature") | Some("sketch")))
            .filter_map(|p| s(p, "name"))
            .filter(|n| DN.is_match(n) && !want.contains_key(n) && !targets.contains(n))
            .collect();
        let mut failed: Option<String> = None;
        for nm in &have {
            if (targets.contains(nm) || auto.contains(nm)) && !want.contains_key(nm) {
                let mut k = 1;
                while taken.contains(&format!("sc_{nm}_{k}")) {
                    k += 1;
                }
                if let Err(e) = self.cmd("parameters.change", json!({"name": nm, "new_name": format!("sc_{nm}_{k}")})) {
                    failed = Some(e.0);
                    break;
                }
                taken.insert(format!("sc_{nm}_{k}"));
            }
        }
        if failed.is_none() {
            if !auto.is_empty() {
                self.rep.insert("parameters_set_aside".into(), json!(auto.len()));
            }
            let mut tmp: IndexMap<String, String> = IndexMap::new();
            for (src, dst) in &want {
                let t = format!("tmp_{dst}");
                if let Err(e) = self.cmd("parameters.change", json!({"name": src, "new_name": t})) {
                    failed = Some(e.0);
                    break;
                }
                tmp.insert(t, dst.clone());
            }
            if failed.is_none() {
                for (t, dst) in &tmp {
                    if let Err(e) = self.cmd("parameters.change", json!({"name": t, "new_name": dst})) {
                        failed = Some(e.0);
                        break;
                    }
                }
                if failed.is_none() {
                    self.rep.insert("renamed_parameters".into(), json!(tmp.len()));
                }
            }
        }
        if let Some(e) = failed {
            // a failed rename fails the build
            self.run_error = Some(e);
        }
    }
}

/// `sorted()` of timeline ids (ints, or strings).
fn sort_ids(v: &mut [Value]) {
    v.sort_by(|a, b| match (a.as_i64(), b.as_i64()) {
        (Some(x), Some(y)) => x.cmp(&y),
        _ => a.as_str().unwrap_or("").cmp(b.as_str().unwrap_or("")),
    });
}

/// Python's `str()` of a JSON value.
pub fn py_str(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Null => "None".into(),
        Value::Bool(b) => if *b { "True" } else { "False" }.into(),
        Value::Number(n) => match n.as_f64() {
            Some(f) if !n.is_i64() && !n.is_u64() => crate::pyfmt::repr(f),
            _ => n.to_string(),
        },
        _ => super::extrude::py_repr(v),
    }
}

/// Order user parameters so a parameter is defined after the ones its
/// expression references (simple dependency sort; falls back to input order).
pub fn ordered_params(params: &[(String, String)]) -> Vec<(String, String)> {
    let names: Vec<&String> = params.iter().map(|p| &p.0).collect();
    let mut remaining: std::collections::VecDeque<(String, String)> = params.iter().cloned().collect();
    let mut ordered = Vec::new();
    let mut placed: HashSet<String> = HashSet::new();
    let mut guard = 0;
    while !remaining.is_empty() && guard < params.len() * params.len() + 10 {
        guard += 1;
        let p = remaining.pop_front().unwrap();
        let deps = names.iter().filter(|n| ***n != p.0 && !p.1.is_empty() && p.1.contains(n.as_str()));
        if deps.into_iter().all(|n| placed.contains(*n)) {
            placed.insert(p.0.clone());
            ordered.push(p);
        } else {
            remaining.push_back(p);
        }
    }
    // any cycle: append as-is
    ordered.extend(remaining);
    ordered
}

/// Convert the F3D at `path` to the SolidCraft document `out_path`; the
/// report.
pub fn build(path: &str, out_path: &str, session: Session) -> Result<Map<String, Value>, String> {
    let design = fx::load(path).map_err(|e| e.to_string())?;
    let mut report = Map::new();
    report.insert("mode".into(), json!("timeline"));
    report.insert("parameters_added".into(), json!(0));
    report.insert("sketches".into(), json!([]));
    report.insert("features".into(), json!([]));
    report.insert("warnings".into(), json!([]));
    if design.cache.is_none() {
        return Err("no BRep cache in this F3D".into());
    }
    let d = Rc::new(RefCell::new(session));
    let mut added = 0;
    for (n, e) in ordered_params(&design.params) {
        d.borrow_mut().cmd("parameters.add", json!({"name": n, "expression": e, "comment": "from F3D"})).map_err(|e| e.0)?;
        added += 1;
    }
    report.insert("parameters_added".into(), json!(added));
    let mut rp = Replay::new(Rc::new(design), d.clone(), report);
    let abs = std::path::absolute(out_path).map_err(|e| e.to_string())?;
    rp.work_dir = abs.parent().map(|p| p.to_string_lossy().to_string()).unwrap_or_else(|| ".".into());
    rp.run();
    let saved = match rp.run_error.take() {
        Some(e) => Err(e),
        None => d.borrow_mut().cmd("file.save", json!({"path": out_path})).map(|_| ()).map_err(|e| e.0),
    };
    let mut dirs = rp.tmp_dirs.clone();
    for o in &rp.others {
        dirs.extend(o.tmp_dirs.iter().cloned());
    }
    for t in dirs {
        let _ = std::fs::remove_dir_all(t);
    }
    saved?;
    let mut report = std::mem::take(&mut rp.rep);
    report.insert("out_path".into(), json!(out_path));
    Ok(report)
}
