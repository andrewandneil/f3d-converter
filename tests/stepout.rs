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
