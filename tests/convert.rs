//! End to end: each sample converted in a headless SolidCraft, the document
//! reopened, and its bodies, sketches and parameters checked against Fusion's
//! (volumes from the STEP exports Fusion made of the same designs). Needs
//! SolidCraft and the private samples; passes without checking anything
//! where either is missing.

use std::collections::BTreeMap;

use f3dconv::replay::run::build;
use f3dconv::sc::{find_cli, Session};
use serde_json::{json, Map, Value};

const DIR: &str = env!("CARGO_MANIFEST_DIR");

fn ready(sample: &str) -> Option<String> {
    let path = format!("{DIR}/samples/{sample}.f3d");
    if !std::path::Path::new(&path).exists() || find_cli().is_err() {
        eprintln!("{sample}: sample or SolidCraft not here; skipped");
        return None;
    }
    Some(path)
}

fn out_path(name: &str) -> String {
    let dir = format!("{DIR}/build/test-out");
    std::fs::create_dir_all(&dir).unwrap();
    format!("{dir}/{name}.sc")
}

fn session(out: &str) -> Session {
    let dir = std::path::Path::new(out).parent().unwrap().to_string_lossy().into_owned();
    Session::headless(&[dir]).unwrap()
}

fn convert(path: &str, out: &str) -> Map<String, Value> {
    build(path, out, session(out)).unwrap()
}

fn warnings(rep: &Map<String, Value>) -> Vec<Value> {
    rep["warnings"].as_array().unwrap().clone()
}

fn reopen(out: &str) -> Session {
    let mut d = session(out);
    d.cmd("doc.open", json!({"path": out})).unwrap();
    d
}

fn check_bodies(sample: &str, want: &[(&str, f64, Option<usize>)]) {
    let Some(path) = ready(sample) else { return };
    let out = out_path(sample);
    let rep = convert(&path, &out);
    assert_eq!(warnings(&rep), Vec::<Value>::new());
    let mut d = reopen(&out);
    let m = d.cmd("inspect.measure", json!({})).unwrap();
    let got: BTreeMap<String, f64> = m["bodies"].as_array().unwrap().iter().map(|b| (b["name"].as_str().unwrap().to_string(), b["volume_mm3"].as_f64().unwrap())).collect();
    assert_eq!(got.keys().cloned().collect::<Vec<_>>(), {
        let mut k: Vec<String> = want.iter().map(|w| w.0.to_string()).collect();
        k.sort();
        k
    });
    for (name, vol, faces) in want {
        assert!((got[*name] - vol).abs() <= 1e-3, "{name}: {} vs {vol}", got[*name]);
        if let Some(n) = faces {
            let f = d.cmd("model.faces", json!({"body": name})).unwrap();
            assert_eq!(f["faces"].as_array().unwrap().len(), *n, "{name} faces");
        }
    }
}

#[test]
fn cob_geometry() {
    check_bodies(
        "cob_led_assembly",
        &[("Clip 1", 1174.8708, Some(40)), ("End Piece Wire", 908.3748, Some(31)), ("Spacer", 12308.2524, Some(23)), ("Clip 2", 1174.8708, Some(40)), ("End Piece Blank", 1181.4351, Some(21))],
    );
}

#[test]
fn lever_geometry() {
    check_bodies("panasonic-ju-455-lever", &[("ju455-lever", 1054.4532, None)]);
}

fn check_sketches(sample: &str, dofs: &[(&str, i64)], params: &[(&str, Option<&str>)]) {
    let Some(path) = ready(sample) else { return };
    let out = out_path(&format!("sk_{sample}"));
    let rep = convert(&path, &out);
    assert_eq!(warnings(&rep), Vec::<Value>::new());
    let got: BTreeMap<String, i64> = rep["sketches"].as_array().unwrap().iter().map(|s| (s["name"].as_str().unwrap().to_string(), s["dof"].as_i64().unwrap())).collect();
    let want: BTreeMap<String, i64> = dofs.iter().map(|(n, k)| (n.to_string(), *k)).collect();
    assert_eq!(got, want);
    let mut d = reopen(&out);
    let pl = d.cmd("parameters.list", json!({})).unwrap();
    let have: BTreeMap<String, String> = pl["parameters"].as_array().unwrap().iter().map(|p| (p["name"].as_str().unwrap().to_string(), p["expression"].as_str().unwrap_or("").to_string())).collect();
    for (name, expr) in params {
        assert!(have.contains_key(*name), "parameter {name} missing");
        if let Some(e) = expr {
            assert_eq!(have[*name], *e, "{name}");
        }
    }
}

#[test]
fn cob_sketches_and_parameters() {
    check_sketches(
        "cob_led_assembly",
        &[("Sketch1", 1), ("Sketch2", 0), ("Sketch3", 0), ("Sketch4", 0), ("Sketch5", 0)],
        &[("d1", Some("13 mm")), ("d32", None)],
    );
}

#[test]
fn lever_sketches_and_parameters() {
    check_sketches("panasonic-ju-455-lever", &[("Sketch1", 0)], &[("d1", Some("4.05 mm")), ("d2", Some("7.5 mm")), ("d15", Some("0.5 mm")), ("d16", Some("7.5 mm"))]);
}

/// Sketch5 projects a whole face loop: editing Sketch1's d2 must not lose it.
#[test]
fn face_projection_survives_upstream_edit() {
    let Some(path) = ready("cob_led_assembly") else { return };
    let out = out_path("edit_cob");
    let rep = convert(&path, &out);
    let linked = rep["sketches"].as_array().unwrap().iter().find(|s| s["name"] == "Sketch5").unwrap()["faces_linked"].as_i64();
    assert_eq!(linked, Some(1));
    let mut d = reopen(&out);
    let r = d.cmd("parameters.change", json!({"name": "d2", "expression": "0.9 mm"})).unwrap();
    assert!(r.get("errors").map(|e| e.is_null() || e.as_array().map(|a| a.is_empty()).unwrap_or(false)).unwrap_or(true), "{r}");
}
