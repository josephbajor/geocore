//! Edges on intersection curves, written as B-splines.
//!
//! STEP has no entity for the exact curve, so each such edge gets a quintic
//! `B_SPLINE_CURVE_WITH_KNOTS` over its own span, parametrized by the exact
//! curve's parameter, twice continuously differentiable, and proven to stay
//! within [`RELATIVE`] times the edge's size (at most [`ABSOLUTE`] metres) of
//! it. [`crate::read_step`] recovers the exact curve from it.

use std::collections::BTreeMap;

use kmodel::brep::BrepCurve;
use kmodel::ssi::approx::{QuinticSpline, quintic_spline};

use super::plan::{CurveRef, Plan};
use super::{Writer, format_real, refs};
use crate::error::StepWriteError;

/// Accuracy of a written spline relative to the size of its edge.
const RELATIVE: f64 = 1e-9;

/// Accuracy of a written spline in metres: well inside the reader's
/// tolerance, which is at least the kernel's linear resolution (1e-8 m).
const ABSOLUTE: f64 = 1e-9;

/// The splines of all edges on intersection curves, by plan edge.
pub(super) fn splines(plan: &Plan<'_>) -> Result<BTreeMap<usize, QuinticSpline>, StepWriteError> {
    let mut out = BTreeMap::new();
    for (e, edge) in plan.edges.iter().enumerate() {
        let (BrepCurve::Intersection(c), CurveRef::Carrier(curve)) =
            (plan.curve(edge.curve), edge.curve)
        else {
            continue;
        };
        let (t0, t1) = edge.range;
        let at = |k: u32| plan.eval(e, t0 + (t1 - t0) * (f64::from(k) / 8.0));
        let start = at(0);
        let size = (1..8).map(|k| at(k).dist(start)).fold(0.0, f64::max);
        let spline = quintic_spline(c, t0, t1, (RELATIVE * size).min(ABSOLUTE))
            .map_err(|error| StepWriteError::CurveApproximation { curve, error })?;
        out.insert(e, spline);
    }
    Ok(out)
}

impl Writer<'_> {
    pub(super) fn spline(&mut self, s: &QuinticSpline) -> u64 {
        let poles: Vec<u64> = s.poles.iter().map(|&p| self.text.point(p)).collect();
        let multiplicities: Vec<String> = (0..s.breaks.len())
            .map(|k| s.multiplicity(k).to_string())
            .collect();
        let knots: Vec<String> = s.breaks.iter().map(|&t| format_real(t)).collect();
        let closed = if s.poles.first() == s.poles.last() {
            ".T."
        } else {
            ".F."
        };
        self.text.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',5,({}),.UNSPECIFIED.,{closed},.F.,({}),({}),.UNSPECIFIED.)",
            refs(&poles),
            multiplicities.join(","),
            knots.join(",")
        ))
    }
}
