//! General intersection curves as edges to divide; see [`super::course`].
//!
//! The curve is sampled where its tangent and each periodic parameter of
//! its faces are certified to turn little between neighbouring samples.

use kgeom::vec::Vec3;

use super::course::{Course, between, follow};
use super::surface::angles_of;
use crate::brep::BrepSurface;
use crate::ssi::metric::{self, Angle, Bend};
use crate::ssi::{Prepared, SsiCurve};

/// Pieces the sampling starts from.
const PIECES: u32 = 8;

/// An intersection curve ready for division over one edge.
#[derive(Debug, Clone)]
pub(super) struct Section {
    prep: Prepared,
    /// Parameter length of the edge.
    length: f64,
    /// Samples over the edge, ends included.
    dense: Vec<(f64, Vec3)>,
}

impl Section {
    /// `None` when the curve cannot be followed, as where a
    /// periodic parameter of a face is undefined on it.
    pub fn of(curve: &SsiCurve, range: (f64, f64), surfaces: &[&BrepSurface]) -> Option<Section> {
        let prep = curve.prepare();
        let angles: Vec<Angle> = surfaces
            .iter()
            .flat_map(|s| angles_of(s))
            .flatten()
            .collect();
        let at = |k: u32| {
            if k == PIECES {
                range.1
            } else {
                range.0 + (range.1 - range.0) * (f64::from(k) / f64::from(PIECES))
            }
        };
        let starts: Vec<f64> = (0..=PIECES).map(at).collect();
        let mut section = Section {
            prep,
            length: range.1 - range.0,
            dense: Vec::new(),
        };
        section.dense = follow(&section, &starts, &angles)?;
        Some(section)
    }

    /// Parameter length of the edge, a ring's period.
    pub fn period(&self) -> f64 {
        self.length
    }
}

impl Course for Section {
    fn eval(&self, t: f64) -> Vec3 {
        self.prep.eval(t)
    }

    fn samples(&self, s: f64, t: f64) -> Vec<(f64, Vec3)> {
        between(self, &self.dense, self.length, (s, t))
    }

    fn derivs(&self, t: f64) -> [Vec3; 2] {
        let d = self.prep.derivs(t, 2).d;
        [d[1], d[2]]
    }

    fn offset(&self, t: f64, p: Vec3) -> Option<f64> {
        metric::point_distance(&self.prep, t, p)
    }

    fn bend(&self, range: (f64, f64), slack: (f64, f64)) -> Option<Bend> {
        metric::bend(&self.prep, range, slack)
    }

    fn turning(&self, range: (f64, f64), angle: Angle) -> Option<(f64, f64)> {
        metric::turning(&self.prep, range, angle)
    }
}
