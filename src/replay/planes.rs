//! Construction planes, offset faces and mirrors.

use serde_json::{json, Map, Value};

use super::*;
use crate::facerefs as fref;
use crate::fusion::Feature;
use crate::geom::{cross, dot, mul, norm, sub, unit};
use crate::pyfmt;
use crate::sab::P3;
use crate::sketch_emit::cut;

impl Replay {
    pub fn work_plane(&mut self, f: &Feature) -> R {
        let name = f.name();
        let mut users: Vec<&Feature> = self
            .dz
            .features
            .iter()
            .filter(|g| g.kind == "mirror" && !g.face_ref && g.eid.map(|e| self.mirror_plane.contains_key(&e)).unwrap_or(false))
            .collect();
        users.sort_by_key(|g| g.state);
        let eid = f.eid.unwrap_or(0);
        if users.is_empty() {
            let Some((o, x, y)) = f.frame else {
                self.warn(format!("{name}: no use found; skipped"));
                return Ok(());
            };
            if self.plane_at_angle(f)? || self.plane_tangent(f)? {
                return Ok(());
            }
            // where Fusion placed it (how it was defined is not decoded)
            self.cmd("construct.plane.offset", json!({"base": {"x_dir": x, "y_dir": y}, "through": {"point": o}, "name": name}))?;
            self.work_planes.insert(eid, name.clone());
            self.feature_done(&name);
            return Ok(());
        }
        let (n, dd) = self.mirror_plane[&users[0].eid.unwrap()];
        match self.coplanar_face(n, dd, None, false) {
            Some((pt, body, idx)) => {
                self.cmd("construct.plane.offset", json!({"base": {"face": pt, "body": body, "index": idx}, "offset": 0, "name": name}))?;
            }
            None => {
                let base = if (n[2].abs() - 1.0).abs() < 1e-9 {
                    "XY"
                } else if (n[1].abs() - 1.0).abs() < 1e-9 {
                    "XZ"
                } else {
                    "YZ"
                };
                self.cmd("construct.plane.offset", json!({"base": base, "offset": dd * pyfmt::sum(n), "name": name}))?;
            }
        }
        self.work_planes.insert(eid, name.clone());
        self.feature_done(&name);
        Ok(())
    }

    /// Fusion's plane at an angle about a sketch line, driven by its own
    /// parameter. Fusion measures the angle from the line's sketch plane,
    /// SolidCraft from square to it: the plane's angle is Fusion's less 90°,
    /// written against a parameter holding Fusion's value and name.
    fn plane_at_angle(&mut self, f: &Feature) -> R<bool> {
        let name = f.name();
        let Some((sid, cid)) = f.angle_axis else { return Ok(false) };
        if !f.params.get("RotateAngle").map(|s| !s.is_empty()).unwrap_or(false) {
            return Ok(false);
        }
        let Some(curve) = self.emitters.get(&sid).and_then(|em| em.cv.get(&cid)).cloned() else { return Ok(false) };
        let Some(sk) = self.sketch_name.get(&sid).cloned() else { return Ok(false) };
        let pname = f.param_names.get("RotateAngle").filter(|s| !s.is_empty()).cloned();
        let expr = signed(&f.params["RotateAngle"]);
        let cp = self.checkpoint()?;
        // a scratch parameter, named after the feature's entity id; it takes
        // Fusion's name when the parameters are renamed at the end
        let tmp = pname.as_ref().map(|p| format!("fusion_{}_{}", p, f.eid.unwrap_or(0) % 100000));
        let res: R = (|| {
            let angle = match &tmp {
                Some(t) => {
                    self.cmd("parameters.add", json!({"name": t, "expression": expr}))?;
                    format!("{t} - 90 deg")
                }
                None => format!("({expr}) - 90 deg"),
            };
            self.cmd("construct.plane.at_angle", json!({"axis": {"sketch": sk, "curve": curve}, "angle": angle, "name": name}))?;
            Ok(())
        })();
        if let Err(e) = res {
            self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}))?;
            self.warn(format!("{}: plane at angle not built ({}); placed where Fusion has it", name, cut(&e, 120)));
            return Ok(false);
        }
        if let (Some(t), Some(p)) = (tmp, pname) {
            self.param_renames.push((t, p));
        }
        self.work_planes.insert(f.eid.unwrap_or(0), name.clone());
        self.feature_done(&name);
        Ok(true)
    }

    /// Fusion's Tangent Plane: a plane touching a curved model face where
    /// Fusion placed it (the frame's origin), turned by its own angle
    /// parameter.
    fn plane_tangent(&mut self, f: &Feature) -> R<bool> {
        let name = f.name();
        let (Some(fin), Some((o, x, y))) = (f.face_input.filter(|v| *v != 0), f.frame) else { return Ok(false) };
        let Ok((ix, fi)) = self.refs_index() else { return Ok(false) };
        let recs = fref::input_recipes(&ix, fin, 3);
        let rc = recs.iter().find(|r| r.kind == "face" && !r.groups.is_empty());
        let snap = rc.map(|rc| fi.faces(&rc.groups[0])).unwrap_or_default();
        if snap.is_empty() || !snap.iter().all(|fc| fc.surface.as_ref().map(|s| s.kind != "plane").unwrap_or(false)) {
            return Ok(false);
        }
        let pname = f.param_names.get("RotateAngle").filter(|s| !s.is_empty()).cloned();
        let ra = f.params.get("RotateAngle").filter(|s| !s.is_empty()).map(String::as_str).unwrap_or("0 deg");
        let expr = signed(ra);
        let cp = self.checkpoint()?;
        let tmp = pname.as_ref().map(|p| format!("fusion_{}_{}", p, f.eid.unwrap_or(0) % 100000));
        let res: R = (|| {
            let angle = match &tmp {
                Some(t) => {
                    self.cmd("parameters.add", json!({"name": t, "expression": expr}))?;
                    t.clone()
                }
                None => expr.clone(),
            };
            // Fusion turns the plane from where it touches at the picked
            // point; SolidCraft from a reference it is parallel to at 0
            let nf = cross(x, y);
            self.cmd(
                "construct.plane.tangent",
                json!({"face": {"face": o}, "at": o, "reference": {"plane": {"normal": nf}}, "angle": angle, "name": name}),
            )?;
            let got = self.plane_frame(&name);
            let bad = match got {
                None => true,
                Some((go, gn)) => (dot(gn, nf).abs() - 1.0).abs() > 1e-6 || dot(nf, sub(go, o)).abs() > 1e-4,
            };
            if bad {
                let g = match got {
                    None => "None".to_string(),
                    Some((go, gn)) => format!("({}, {})", py_tuple(&go), py_tuple(&gn)),
                };
                return Err(format!("it lies elsewhere than Fusion's ({g})"));
            }
            Ok(())
        })();
        if let Err(e) = res {
            self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}))?;
            self.warn(format!("{}: tangent plane not built ({}); placed where Fusion has it", name, cut(&e, 140)));
            return Ok(false);
        }
        if let (Some(t), Some(p)) = (tmp, pname) {
            self.param_renames.push((t, p));
        }
        self.work_planes.insert(f.eid.unwrap_or(0), name.clone());
        self.feature_done(&name);
        Ok(true)
    }

    /// (origin, normal) of a construction plane as SolidCraft built it: read
    /// from a scratch sketch on it, then undone.
    fn plane_frame(&self, name: &str) -> Option<(P3, P3)> {
        let cp = self.checkpoint().ok()?;
        let res: R<(P3, P3)> = (|| {
            let tmp = format!("_frame_{name}");
            self.cmd("sketch.create", json!({"plane": name, "name": tmp}))?;
            let r = self.cmd("sketch.inspect", json!({"sketch": tmp}))?;
            let wp = r.get("world_plane").ok_or("'world_plane'")?;
            let g = |k: &str| wp.get(k).and_then(p3v).ok_or_else(|| format!("'{k}'"));
            Ok((g("origin")?, unit(cross(g("x_dir")?, g("y_dir")?))))
        })();
        let _ = self.cmd("sketch.finish", json!({}));
        let _ = self.cmd("edit.restore_checkpoint", json!({"checkpoint": cp}));
        res.ok()
    }

    /// Fusion's Offset Faces: the faces its recipes name, moved along their
    /// normals by its distance.
    pub fn offset_faces(&mut self, f: &Feature) -> R {
        let name = f.name();
        let Some(dist) = f.params.get("distance").cloned() else {
            self.warn(format!("{name}: no distance decoded; skipped"));
            return Ok(());
        };
        let mut pts: Vec<P3> = Vec::new();
        for rc in self.recipes(f, None, &[]) {
            if rc.kind != "face" || rc.groups.is_empty() {
                continue;
            }
            if let Some(got) = self.ref_face(&rc.groups[0]) {
                if pts.iter().all(|q| norm(sub(got.0, *q)) > 1e-6) {
                    pts.push(got.0);
                }
            }
        }
        if pts.is_empty() {
            self.warn(format!("{name}: its faces not found; skipped"));
            return Ok(());
        }
        let mut kw = Map::new();
        kw.insert("faces".into(), json!(pts));
        kw.insert("distance".into(), json!(signed(&dist)));
        kw.insert("name".into(), json!(name));
        kw.extend(self.scope(&pts));
        self.cmd("solid.offset_face", Value::Object(kw))?;
        self.feature_done(&name);
        Ok(())
    }

    pub fn mirror(&mut self, f: &Feature) -> R {
        let name = f.name();
        let Some(&(n, dd)) = f.eid.and_then(|e| self.mirror_plane.get(&e)) else { return Ok(()) };
        let parts: Vec<String> = f.guids.iter().filter_map(|g| self.dz.bodies.get(g)).filter(|b| Some(*b) != f.creates.as_ref()).cloned().collect();
        let mut plane: Option<Value> = None;
        if f.face_ref {
            if let Some((pt, body, idx)) = self.coplanar_face(n, dd, Some(&parts), false) {
                plane = Some(json!({"face": pt, "body": body, "index": idx}));
            }
        }
        if plane.is_none() {
            if let Some(w) = self.work_planes.values().next() {
                plane = Some(json!(w));
            }
        }
        let plane = plane.unwrap_or_else(|| json!({"origin": mul(n, dd), "normal": n}));
        let mut kw = Map::new();
        kw.insert("bodies".into(), json!(parts));
        kw.insert("plane".into(), plane);
        kw.insert("name".into(), json!(name));
        match &f.creates {
            Some(c) if !c.is_empty() => {
                let bn = self.new_body_name(c);
                kw.insert("body_name".into(), json!(bn));
            }
            _ => {
                kw.insert("combine".into(), json!(true));
            }
        }
        self.cmd("solid.mirror", Value::Object(kw))?;
        self.feature_done(&name);
        Ok(())
    }
}

/// A Python tuple's repr of a point.
fn py_tuple(p: &P3) -> String {
    format!("({}, {}, {})", pyfmt::repr(p[0]), pyfmt::repr(p[1]), pyfmt::repr(p[2]))
}
