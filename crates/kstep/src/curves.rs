//! Curve arithmetic the reader and the writer share.

use kgeom::vec::Vec3;
use kmodel::freeform::SplineCurve;
use kmodel::ssi::SsiCurve;

/// `½ ∫ p × dp` along an intersection curve from `ta` to `tb` (Simpson on
/// `p × p'`), about the arc's start to keep the terms small.
pub(crate) fn section_area_vector(c: &SsiCurve, ta: f64, tb: f64) -> Vec3 {
    const PANELS: u32 = 64;
    let prep = c.prepare();
    let start = prep.eval(ta);
    let h = (tb - ta) / f64::from(2 * PANELS);
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for k in 0..=2 * PANELS {
        let d = prep.derivs(ta + h * f64::from(k), 1).d;
        let weight = match k {
            0 => 1.0,
            _ if k == 2 * PANELS => 1.0,
            _ if k % 2 == 1 => 4.0,
            _ => 2.0,
        };
        sum += (d[0] - start).cross(d[1]) * (weight * h / 3.0);
    }
    (sum + start.cross(prep.eval(tb) - start)) * 0.5
}

/// `½ ∫ p × dp` along a spline from `ta` to `tb` (Gauss–Legendre on every
/// polynomial piece).
pub(crate) fn spline_area_vector(c: &SplineCurve, ta: f64, tb: f64) -> Vec3 {
    const NODES: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    let (lo, hi) = (ta.min(tb), ta.max(tb));
    let start = c.eval(ta);
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for (a, b, ..) in c.spans((lo, hi)) {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        for (x, w) in NODES {
            for t in [m - h * x, m + h * x] {
                let d = c.eval_derivs(t, 1).d;
                sum += (d[0] - start).cross(d[1]) * (w * h);
            }
        }
    }
    let along = if tb >= ta { sum } else { -sum };
    (along + start.cross(c.eval(tb) - start)) * 0.5
}
