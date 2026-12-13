// Region outlines drawn from SolidCraft's sketch curves: conics (as text
// glyphs use) and holes that share edges.
use f3dconv::replay::util::{crossings, face_area, on_curve, profile_poly, signed_area};
use indexmap::IndexMap;
use serde_json::json;

fn parabola() -> serde_json::Value {
    // rho 0.5: a parabola from (0, 0) to (2, 0) about the apex (1, 2); its
    // top is (1, 1)
    json!({"id": "n1", "type": "conic", "start_at": [0.0, 0.0], "end_at": [2.0, 0.0], "apex_at": [1.0, 2.0], "rho": 0.5})
}

#[test]
fn a_conic_region_has_the_parabolic_segments_area() {
    let mut curves = IndexMap::new();
    curves.insert("n1".to_string(), parabola());
    curves.insert("l1".to_string(), json!({"id": "l1", "type": "line", "start_at": [2.0, 0.0], "end_at": [0.0, 0.0]}));
    let poly = profile_poly(&["n1".into(), "l1".into()], &curves, 256, None).unwrap();
    // 2/3 of base times height
    assert!((signed_area(&poly).abs() - 4.0 / 3.0).abs() < 1e-4, "{}", signed_area(&poly));
}

#[test]
fn a_line_crosses_a_conic_where_it_meets_the_curve() {
    let line = json!({"id": "l2", "type": "line", "start_at": [-1.0, 0.75], "end_at": [3.0, 0.75]});
    let mut got = crossings(&parabola(), &line);
    got.sort_by(|a, b| a[0].total_cmp(&b[0]));
    // y = 2x(1 - x/2) = 0.75: x = 1 -+ 0.5
    assert_eq!(got.len(), 2);
    assert!((got[0][0] - 0.5).abs() < 1e-9 && (got[1][0] - 1.5).abs() < 1e-9, "{got:?}");
    for p in &got {
        assert!(on_curve(*p, &parabola(), 1e-6) && on_curve(*p, &line, 1e-6));
    }
    // the chord's midpoint is not on the curve
    assert!(!on_curve([1.0, 0.0], &parabola(), 1e-6));
}

#[test]
fn holes_sharing_an_edge_both_count() {
    let outer = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let h1 = vec![[2.0, 2.0], [5.0, 2.0], [5.0, 5.0], [2.0, 5.0]];
    let h2 = vec![[5.0, 2.0], [8.0, 2.0], [8.0, 5.0], [5.0, 5.0]];
    assert!((face_area(&[outer, h1, h2]) - (100.0 - 18.0)).abs() < 1e-12);
}
