//! A piece cut from a B-spline curve for STEP traces the curve exactly.

use f3dconv::sab::Curve;
use f3dconv::stepout::bspline_piece;

/// The curve at t, by de Boor's algorithm (homogeneous for weights).
fn deboor(knots: &[f64], poles: &[[f64; 3]], p: usize, t: f64, weights: Option<&[f64]>) -> [f64; 3] {
    let w: Vec<f64> = weights.map(|w| w.to_vec()).unwrap_or(vec![1.0; poles.len()]);
    let pw: Vec<[f64; 4]> = poles.iter().zip(&w).map(|(q, wi)| [q[0] * wi, q[1] * wi, q[2] * wi, *wi]).collect();
    let last = *knots.last().unwrap();
    let k = (0..knots.len() - 1).filter(|&i| knots[i] < last && (t >= last || knots[i] <= t)).max().unwrap();
    let mut d: Vec<[f64; 4]> = (0..=p).map(|j| pw[j + k - p]).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let den = knots[i + p + 1 - r] - knots[i];
            let al = if den != 0.0 { (t - knots[i]) / den } else { 0.0 };
            let (a, b) = (d[j - 1], d[j]);
            d[j] = [0, 1, 2, 3].map(|c| (1.0 - al) * a[c] + al * b[c]);
        }
    }
    [d[p][0] / d[p][3], d[p][1] / d[p][3], d[p][2] / d[p][3]]
}

#[test]
fn bspline_piece_matches_the_curve() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.55, 0.8, 1.3, 1.3, 1.3, 1.3];
    let poles = vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 3.0, 1.0], [4.0, 1.0, 0.0], [5.0, 0.0, 2.0], [6.0, 2.0, 1.0], [7.0, 0.0, 0.0]];
    for weights in [None, Some(vec![1.0, 0.8, 1.2, 1.0, 0.9, 1.1, 1.0])] {
        let c = Curve { kind: "spline".into(), degree: 3, knots: knots.clone(), poles: poles.clone(), weights: weights.clone(), ..Default::default() };
        for (a, b) in [(0.0, 0.38), (0.4, 1.3), (0.31, 0.79)] {
            let q = bspline_piece(&c, a, b).unwrap();
            assert_eq!((q.knots[0], *q.knots.last().unwrap()), (a, b));
            assert_eq!(q.knots.len(), q.poles.len() + 4);
            for i in 0..=10 {
                let t = a + (b - a) * i as f64 / 10.0;
                let x = deboor(&knots, &poles, 3, t, weights.as_deref());
                let y = deboor(&q.knots, &q.poles, 3, t, q.weights.as_deref());
                let miss = (0..3).map(|k| (x[k] - y[k]).abs()).fold(0.0, f64::max);
                assert!(miss < 1e-9, "{a}..{b} at {t}: {miss}");
            }
        }
    }
}

/// An edge's range across a closed spline's start (ACIS keeps it so: from
/// below the start to past it) becomes one spline through the start.
#[test]
fn edge_across_a_closed_splines_start() {
    use f3dconv::sab::Edge;
    use f3dconv::stepout::edge_piece;
    use std::rc::Rc;
    // a closed cubic: first and last poles the same
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let poles = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.5], [-1.0, 0.0, 1.0], [-1.0, -1.0, 0.5], [1.0, -1.0, 0.0], [1.0, 0.0, 0.0]];
    for weights in [None, Some(vec![1.0, 0.7, 1.3, 1.0, 1.3, 0.7, 1.0])] {
        let c = Rc::new(Curve { kind: "spline".into(), degree: 3, knots: knots.clone(), poles: poles.clone(), weights: weights.clone(), ..Default::default() });
        let at = |t: f64| deboor(&knots, &poles, 3, t.rem_euclid(1.0), weights.as_deref());
        let (a, b) = (-0.3, 0.2);
        let e = Edge { index: 0, start: at(a), end: at(b), curve: Some(c.clone()), params: (a, b), sense_reversed: false };
        let q = edge_piece(&e).unwrap();
        assert_ne!(q.poles.len(), poles.len(), "the whole curve was kept");
        let (q0, q1) = (q.knots[0], *q.knots.last().unwrap());
        assert_eq!(q.knots.len(), q.poles.len() + 4);
        for i in 0..=20 {
            let s = i as f64 / 20.0;
            let x = at(a + (b - a) * s);
            let y = deboor(&q.knots, &q.poles, 3, q0 + (q1 - q0) * s, q.weights.as_deref());
            let miss = (0..3).map(|k| (x[k] - y[k]).abs()).fold(0.0, f64::max);
            assert!(miss < 1e-9, "at {s}: {miss}");
        }
    }
}
