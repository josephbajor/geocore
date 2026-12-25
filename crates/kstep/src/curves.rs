//! Curve arithmetic the reader and the writer share.

use kgeom::vec::Vec3;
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
