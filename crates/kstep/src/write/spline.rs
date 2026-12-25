//! Edges on intersection curves, written as B-splines.
//!
//! STEP has no entity for the exact curve, so each such edge gets a quintic
//! `B_SPLINE_CURVE_WITH_KNOTS` over its own span, parametrized by the exact
//! curve's parameter, twice continuously differentiable, and proven to stay
//! within [`RELATIVE`] times the edge's size (at most [`ABSOLUTE`] metres) of
//! it. [`crate::read_step`] recovers the exact curve from it.
//!
//! Spline carriers are written exactly, here too.

use std::collections::BTreeMap;

use kgeom::nurbs::KnotVector;
use kgeom::surface::Dir;
use kgeom::vec::Point3;
use kmodel::brep::BrepCurve;
use kmodel::freeform::{SplineCurve, SplineSurface};
use kmodel::ssi::approx::{QuinticSpline, quintic_spline};

use super::plan::{CurveRef, Plan};
use super::{Text, Writer, bool_enum, format_real, patch, refs};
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

/// Copies of closed splines for the edges that are not the whole curve from
/// its own origin, by plan edge.
pub(super) fn stretches(plan: &Plan<'_>) -> Result<BTreeMap<usize, SplineCurve>, StepWriteError> {
    let mut out = BTreeMap::new();
    for (e, edge) in plan.edges.iter().enumerate() {
        let BrepCurve::Spline(handle) = plan.curve(edge.curve) else {
            continue;
        };
        let Some(curve) = plan.splines.curve(*handle) else {
            continue;
        };
        let made = patch::stretch(curve, edge.range)
            .map_err(|error| StepWriteError::SplineStretch { edge: e, error })?;
        if let Some(made) = made {
            out.insert(e, made);
        }
    }
    Ok(out)
}

/// Multiplicities and distinct knots in STEP syntax.
fn knots(k: &KnotVector) -> (String, String) {
    let mut distinct: Vec<(f64, usize)> = Vec::new();
    for &x in k.as_slice() {
        match distinct.last_mut() {
            Some((last, count)) if *last == x => *count += 1,
            _ => distinct.push((x, 1)),
        }
    }
    let join = |parts: Vec<String>| parts.join(",");
    (
        join(distinct.iter().map(|d| d.1.to_string()).collect()),
        join(distinct.iter().map(|d| format_real(d.0)).collect()),
    )
}

fn reals(x: &[f64]) -> String {
    let parts: Vec<String> = x.iter().map(|x| format_real(*x)).collect();
    parts.join(",")
}

impl Text {
    fn points(&mut self, points: &[Point3]) -> String {
        let ids: Vec<u64> = points.iter().map(|&p| self.point(p)).collect();
        refs(&ids)
    }

    /// A spline curve, exactly.
    pub(super) fn spline_curve(&mut self, curve: &SplineCurve) -> u64 {
        let c = curve.nurbs();
        let points = self.points(c.points());
        let (counts, distinct) = knots(c.knots());
        let degree = c.degree();
        let closed = bool_enum(c.points().first() == c.points().last());
        self.add(match c.weights() {
            None => format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({points}),.UNSPECIFIED.,{closed},.F.,({counts}),({distinct}),.UNSPECIFIED.)"
            ),
            Some(w) => format!(
                "( BOUNDED_CURVE() B_SPLINE_CURVE({degree},({points}),.UNSPECIFIED.,{closed},.F.) B_SPLINE_CURVE_WITH_KNOTS(({counts}),({distinct}),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM('') )",
                reals(w)
            ),
        })
    }

    /// A spline surface, exactly.
    pub(super) fn spline_surface(&mut self, surface: &SplineSurface) -> u64 {
        let s = surface.nurbs();
        let (_, across) = s.net_size();
        let rows: Vec<String> = s
            .points()
            .chunks(across)
            .map(|row| format!("({})", self.points(row)))
            .collect();
        let rows = rows.join(",");
        let [(cu, ku), (cv, kv)] = [Dir::U, Dir::V].map(|d| knots(s.knots(d)));
        let (du, dv) = (s.degree_u(), s.degree_v());
        let [u, v] = [0, 1].map(|k| bool_enum(surface.period(k).is_some()));
        self.add(match s.weights() {
            None => format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{du},{dv},({rows}),.UNSPECIFIED.,{u},{v},.F.,({cu}),({cv}),({ku}),({kv}),.UNSPECIFIED.)"
            ),
            Some(w) => {
                let w: Vec<String> = w.chunks(across).map(|r| format!("({})", reals(r))).collect();
                format!(
                    "( BOUNDED_SURFACE() B_SPLINE_SURFACE({du},{dv},({rows}),.UNSPECIFIED.,{u},{v},.F.) B_SPLINE_SURFACE_WITH_KNOTS(({cu}),({cv}),({ku}),({kv}),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE() )",
                    w.join(",")
                )
            }
        })
    }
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
