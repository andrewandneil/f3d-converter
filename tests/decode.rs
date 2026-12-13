//! The decoded timeline, bodies, sketches and references of the sample
//! designs. The samples are private (not in the repository): each test
//! passes without checking anything when its sample is absent.

use std::collections::BTreeMap;

use f3dconv::facerefs::{assign_tags, parse_recipe_body};
use f3dconv::fusion::{self, Design};
use f3dconv::replay::Replay;
use f3dconv::sketchdb::Sketch;
use indexmap::IndexMap;

const COB: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/samples/cob_led_assembly.f3d");
const LEVER: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/samples/panasonic-ju-455-lever.f3d");

fn load(path: &str) -> Option<Design> {
    if !std::path::Path::new(path).exists() {
        eprintln!("{path}: not here; skipped");
        return None;
    }
    Some(fusion::load(path).unwrap())
}

fn order(d: &Design) -> Vec<String> {
    Replay::order_of(d).iter().map(|i| d.features[*i].name()).collect()
}

/// (points, lines, circles, arcs, construction, constraints, dimensions)
fn counts(sk: &Sketch) -> (usize, usize, usize, usize, usize, usize, usize) {
    let kind = |k: &str| sk.curves.values().filter(|c| c.kind == k).count();
    (sk.points.len(), kind("line"), kind("circle"), kind("arc"), sk.curves.values().filter(|c| c.construction).count(), sk.constraints.len(), sk.dimensions.len())
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn cob_timeline_order() {
    let Some(d) = load(COB) else { return };
    let want = [
        "Sketch1", "Extrude1", "Fillet1", "Sketch3", "Extrude3", "Sketch2", "Extrude2", "Sketch4", "Extrude8", "Extrude7", "Mirror3", "Plane1", "Extrude6", "Extrude4", "Mirror1",
        "Mirror2", "Extrude5", "Chamfer2", "Chamfer1", "Sketch5", "Extrude9", "Chamfer4", "Chamfer3",
    ];
    assert_eq!(order(&d), want);
}

#[test]
fn cob_body_names_and_creators() {
    let Some(d) = load(COB) else { return };
    let made: BTreeMap<String, String> = d.features.iter().filter_map(|f| f.creates.clone().map(|c| (f.name(), c))).collect();
    let want: BTreeMap<String, String> =
        [("Extrude1", "Clip 1"), ("Extrude3", "End Piece Wire"), ("Extrude2", "Spacer"), ("Mirror1", "Clip 2"), ("Mirror2", "End Piece Blank")].iter().map(|(a, b)| (a.to_string(), b.to_string())).collect();
    assert_eq!(made, want);
}

#[test]
fn cob_final_bodies_in_cache() {
    let Some(d) = load(COB) else { return };
    let mut faces: Vec<usize> = d.cache.as_ref().unwrap().finals.iter().map(|b| b.faces.len()).collect();
    faces.sort();
    assert_eq!(faces, vec![21, 23, 31, 40, 40]);
}

#[test]
fn lever_timeline() {
    let Some(d) = load(LEVER) else { return };
    assert_eq!(order(&d), ["Sketch1", "Extrude1", "Extrude2", "Fillet1", "Chamfer1"]);
    assert_eq!(d.bodies.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect::<Vec<_>>(), [("0c36ca6c-bc54-4680-a792-d33e7d3ebf8c", "ju455-lever")]);
    let ch = d.features.iter().find(|f| f.kind == "chamfer").unwrap();
    assert_eq!(ch.params["Distance 1"], "0.5 mm");
    assert_eq!(ch.params["Distance 2"], "7.5 mm");
}

#[test]
fn cob_sketch_entities() {
    let Some(d) = load(COB) else { return };
    let got: BTreeMap<u64, _> = d.sketches.iter().map(|(k, s)| (*k, counts(s))).collect();
    let want: BTreeMap<u64, _> = [
        (199, (58, 75, 0, 0, 37, 75, 32)),
        (1216, (42, 36, 0, 2, 0, 2, 0)),
        (1664, (42, 36, 0, 2, 0, 2, 0)),
        (2025, (36, 27, 2, 0, 7, 26, 7)),
        (5373, (14, 10, 0, 1, 0, 2, 0)),
    ]
    .into_iter()
    .collect();
    assert_eq!(got, want);
}

#[test]
fn lever_sketch_entities() {
    let Some(d) = load(LEVER) else { return };
    let sk = &d.sketches[&201];
    assert_eq!(counts(sk), (24, 25, 2, 0, 16, 36, 7));
    let mut kinds: Vec<&str> = sk.dimensions.iter().map(|x| x.kind.as_str()).collect();
    kinds.sort();
    assert_eq!(kinds, ["diameter", "diameter", "linear", "linear", "linear", "linear", "linear"]);
    let mut dia: Vec<&str> = sk.dimensions.iter().filter(|x| x.kind == "diameter").map(|x| x.text.as_str()).collect();
    dia.sort();
    assert_eq!(dia, ["4.05 mm", "7.5 mm"]);
}

#[test]
fn sketch_planes() {
    let (Some(cob), Some(lever)) = (load(COB), load(LEVER)) else { return };
    // the lever is drawn on XZ: local y runs along world -Z
    let l = &lever.sketches[&201];
    assert_eq!(l.normal(), [0.0, 1.0, 0.0]);
    let p = l.to_world((0.0, 1.0));
    assert!(close(p[0], 0.0, 1e-9) && close(p[1], 0.0, 1e-9) && close(p[2], -1.0, 1e-9));
    assert!(close(cob.sketches[&1216].to_world((0.0, 0.0))[2], 10.0, 1e-9));
    assert_eq!(cob.sketches[&2025].normal(), [0.0, 0.0, -1.0]);
    assert!(close(cob.sketches[&2025].to_world((0.0, 0.0))[2], -10.0, 1e-9));
}

#[test]
fn constraint_kinds() {
    let Some(d) = load(COB) else { return };
    let mut kinds: BTreeMap<&str, usize> = BTreeMap::new();
    for k in &d.sketches[&199].constraints {
        *kinds.entry(k.kind.as_str()).or_default() += 1;
    }
    let want: BTreeMap<&str, usize> = [("perpendicular", 40), ("coincident", 18), ("parallel", 8), ("equal", 4), ("midpoint", 3), ("vertical", 1), ("horizontal", 1)].into_iter().collect();
    assert_eq!(kinds, want);
}

#[test]
fn dimension_texts_and_names() {
    let Some(d) = load(COB) else { return };
    let sk = &d.sketches[&199];
    assert_eq!(sk.dimensions.iter().filter(|x| x.text == "( 15 / 2 ) * 1 mm").count(), 2);
    assert_eq!(sk.dimensions.iter().find(|x| x.kind == "angular").unwrap().text, "45 deg");
    let names: std::collections::HashSet<Option<&String>> = sk.dimensions.iter().map(|x| d.param_names.get(&(x.id + 1))).collect();
    assert_eq!(names.len(), 32);
    assert!(names.contains(&Some(&"d1".to_string())) && !names.contains(&None));
}

#[test]
fn projected_flags() {
    let Some(d) = load(COB) else { return };
    let sk = &d.sketches[&2025];
    assert_eq!(sk.curves.values().filter(|c| c.projected).count(), 13);
    let mut loose: Vec<u64> = sk.points.values().filter(|p| p.projected && !sk.curves.values().any(|c| c.start == Some(p.id) || c.end == Some(p.id))).map(|p| p.id).collect();
    loose.sort();
    assert_eq!(loose, [2234, 2244]);
}

#[test]
fn feature_parameter_names() {
    let (Some(cob), Some(lever)) = (load(COB), load(LEVER)) else { return };
    let by: IndexMap<String, &IndexMap<String, String>> = lever.features.iter().map(|f| (f.name(), &f.param_names)).collect();
    assert_eq!(by["Chamfer1"].iter().map(|(a, b)| (a.as_str(), b.as_str())).collect::<Vec<_>>(), [("Distance 1", "d15"), ("Distance 2", "d16")]);
    assert_eq!(by["Fillet1"]["Radius"], "d14");
    let ex1 = cob.features.iter().find(|f| f.kind == "extrude" && f.name() == "Extrude1").unwrap();
    assert_eq!(ex1.param_names.get("AlongDistance").map(String::as_str), Some("d32"));
}

#[test]
fn dimension_text_positions() {
    let Some(d) = load(COB) else { return };
    // Fusion's label sits between the two dimensioned points (x) of d49
    let dm = d.sketches[&2025].dimensions.iter().find(|x| x.id == 2265).unwrap();
    let at = dm.text_at.unwrap();
    assert!(close(at.0, -4.3, 1e-3) && close(at.1, -1.7422, 1e-3), "{at:?}");
}

#[test]
fn assign_tags_fills_gaps_in_creation_order() {
    // a(10) b ? c ? d(20) e ?  -- tools tagged 12, 15, 25
    let known: IndexMap<u64, i128> = [(1, 10), (4, 20)].into_iter().collect();
    let out = assign_tags(&[1, 2, 3, 4, 5], &known, [10, 12, 15, 20, 25]);
    let got: BTreeMap<u64, i128> = out.into_iter().collect();
    assert_eq!(got, [(1, 10), (2, 12), (3, 15), (4, 20), (5, 25)].into_iter().collect());
}

#[test]
fn assign_tags_leaves_unequal_gaps() {
    let known: IndexMap<u64, i128> = [(1, 10), (4, 20)].into_iter().collect();
    let out = assign_tags(&[1, 2, 3, 4], &known, [10, 12, 20]);
    assert!(!out.contains_key(&2) && !out.contains_key(&3));
}

#[test]
fn parse_face_recipe() {
    let groups: Vec<Vec<(&str, u64)>> = vec![vec![("9", 595)], vec![("3", 598)], vec![("5", 592), ("6", 595)]];
    let mut body = vec![0u8; 21];
    for v in [1u32, 3, groups.len() as u32] {
        body.extend(v.to_le_bytes());
    }
    for g in &groups {
        body.extend((g.len() as u32).to_le_bytes());
        for (name, tag) in g {
            body.extend((name.len() as u32).to_le_bytes());
            body.extend(name.as_bytes());
            body.extend(0u32.to_le_bytes());
            body.extend(1u32.to_le_bytes());
            body.extend(tag.to_le_bytes());
        }
    }
    body.extend(24u32.to_le_bytes());
    body.extend(b"bounded_face_recipe_data");
    let rc = parse_recipe_body(&body, 7).unwrap();
    assert_eq!(rc.kind, "face");
    let got: Vec<Vec<(String, i128)>> = rc.groups.iter().map(|g| g.iter().map(|(n, t)| (n.clone(), *t)).collect()).collect();
    let want: Vec<Vec<(String, i128)>> = groups.iter().map(|g| g.iter().map(|(n, t)| (n.to_string(), *t as i128)).collect()).collect();
    assert_eq!(got, want);
}
