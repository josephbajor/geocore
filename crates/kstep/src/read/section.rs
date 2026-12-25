//! Edge curves the neutral form has no class for: B-splines, polylines,
//! hyperbolas and parabolas.
//!
//! Between two analytic faces such a curve is (an approximation of) a
//! component of the intersection of their surfaces, which
//! [`kmodel::ssi::recover`] finds and proves. This module reads the curve
//! into the form that takes, [`Approximant`]:
//!
//! * `B_SPLINE_CURVE_WITH_KNOTS`, `BEZIER_CURVE`, `UNIFORM_CURVE` and
//!   `QUASI_UNIFORM_CURVE` as simple instances, or as complex instances with
//!   `RATIONAL_B_SPLINE_CURVE`;
//! * `POLYLINE`;
//! * `HYPERBOLA(position, semi_axis, semi_imag_axis)`, the branch
//!   `(a cosh t, b sinh t)`, and `PARABOLA(position, focal_dist)`,
//!   `(f t², 2 f t)`: the stretch between two points is a rational quadratic,
//!   exactly.
//!
//! A straight polyline or degree-1 B-spline is exactly a `LINE` and is read
//! as one (systems write lines this way).

use std::rc::Rc;

use kgeom::curve::Line;
use kgeom::frame::Frame;
use kgeom::vec::Point3;
use kmodel::brep::BrepCurve;
use kmodel::ssi::recover::{Approximant, MAX_DEGREE, RecoverError};

use super::geom::{FileCurve, invalid, placement, point, unsupported};
use super::model::{Model, Rec};
use super::placement::Rigid;
use crate::error::{At, StepReadError};
use crate::part21::{Body, Param};

/// Simple entities read here.
pub(crate) const NAMES: [&str; 7] = [
    "B_SPLINE_CURVE_WITH_KNOTS",
    "BEZIER_CURVE",
    "UNIFORM_CURVE",
    "QUASI_UNIFORM_CURVE",
    "POLYLINE",
    "HYPERBOLA",
    "PARABOLA",
];

/// Bound on the control points of a B-spline read as a straight line.
const MAX_LINE_POLES: usize = 4096;

/// A curve to be matched with an intersection.
pub(crate) enum SectionCurve {
    /// B-spline or polyline, whole.
    Whole(Approximant, Poles),
    /// The branch `(a cosh t, b sinh t)` in the frame.
    Hyperbola(Frame, f64, f64),
    /// `(f t², 2 f t)` in the frame.
    Parabola(Frame, f64),
}

/// The data a whole curve was made from.
#[derive(Clone)]
pub(crate) struct Poles {
    /// 0 for a polyline.
    pub degree: usize,
    pub knots: Vec<f64>,
    pub points: Vec<Point3>,
    pub weights: Option<Vec<f64>>,
}

impl Poles {
    fn curve(&self) -> Result<Approximant, RecoverError> {
        match self.degree {
            0 => Approximant::polyline(&self.points),
            degree => {
                Approximant::spline(degree, &self.knots, &self.points, self.weights.as_deref())
            }
        }
    }
}

impl SectionCurve {
    /// The curve carried along by a rigid motion.
    pub fn moved(&self, motion: &Rigid) -> Result<SectionCurve, RecoverError> {
        let frame = |f: &Frame| motion.frame(f).map_err(RecoverError::InvalidCurve);
        Ok(match self {
            SectionCurve::Whole(_, p) => {
                let poles = Poles {
                    degree: p.degree,
                    knots: p.knots.clone(),
                    points: p.points.iter().map(|q| motion.point(*q)).collect(),
                    weights: p.weights.clone(),
                };
                SectionCurve::Whole(poles.curve()?, poles)
            }
            SectionCurve::Hyperbola(f, a, b) => SectionCurve::Hyperbola(frame(f)?, *a, *b),
            SectionCurve::Parabola(f, focal) => SectionCurve::Parabola(frame(f)?, *focal),
        })
    }

    /// Control points matching this curve costs.
    pub fn size(&self) -> usize {
        match self {
            SectionCurve::Whole(_, poles) => poles.points.len(),
            SectionCurve::Hyperbola(..) | SectionCurve::Parabola(..) => 3,
        }
    }

    /// The curve, or its stretch between `ends` (in either order).
    pub fn between(&self, ends: [Point3; 2]) -> Result<Approximant, RecoverError> {
        match self {
            SectionCurve::Whole(whole, _) => Ok(whole.clone()),
            _ => self.stretch(ends)?.curve(),
        }
    }

    /// The data of [`Self::between`].
    pub fn stretch(&self, ends: [Point3; 2]) -> Result<Poles, RecoverError> {
        // Homogeneous quadratics in `q`, given by their blossom: the control
        // points between `q₀` and `q₁` are its values at (q₀, q₀), (q₀, q₁)
        // and (q₁, q₁).
        let (frame, [q0, q1]) = match self {
            SectionCurve::Whole(_, poles) => return Ok(poles.clone()),
            SectionCurve::Hyperbola(f, _, b) => {
                // q = tanh(t/2).
                let q = ends.map(|p| {
                    let y = f.to_local(p).y / b;
                    y / (1.0 + (1.0 + y * y).sqrt())
                });
                (f, q)
            }
            SectionCurve::Parabola(f, focal) => (f, ends.map(|p| f.to_local(p).y / (2.0 * focal))),
        };
        let blossom = |r: f64, s: f64| match *self {
            // (a (1 + q²), 2 b q) / (1 − q²).
            SectionCurve::Hyperbola(_, a, b) => [a * (1.0 + r * s), b * (r + s), 1.0 - r * s],
            SectionCurve::Parabola(_, focal) => [focal * r * s, focal * (r + s), 1.0],
            SectionCurve::Whole(..) => [0.0; 3],
        };
        if q0 == q1 {
            return Err(RecoverError::Extent("the ends coincide"));
        }
        // Keep the curve's own direction, as for whole curves.
        let (lo, hi) = (q0.min(q1), q0.max(q1));
        let control = [blossom(lo, lo), blossom(lo, hi), blossom(hi, hi)];
        let poles = control.map(|[x, y, w]| frame.point_at(x / w, y / w, 0.0));
        Ok(Poles {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points: poles.to_vec(),
            weights: Some(control.map(|c| c[2]).to_vec()),
        })
    }
}

/// Read a simple instance named in [`NAMES`].
pub(crate) fn curve(m: &Model<'_>, rec: &Rec<'_>, scale: f64) -> Result<FileCurve, StepReadError> {
    let size = |i: usize| -> Result<f64, StepReadError> {
        let x = rec.real(i)? * scale;
        if x.is_finite() && x > 0.0 {
            Ok(x)
        } else {
            Err(invalid(rec.at, "conic size is not positive"))
        }
    };
    let curve = match rec.name() {
        "HYPERBOLA" => {
            rec.arity(4)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            SectionCurve::Hyperbola(frame, size(2)?, size(3)?)
        }
        "PARABOLA" => {
            rec.arity(3)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            SectionCurve::Parabola(frame, size(2)?)
        }
        "POLYLINE" => {
            rec.arity(2)?;
            let points = points(m, rec, 1, scale)?;
            if let Some(line) = straight(&points) {
                return Ok(FileCurve::exact(BrepCurve::Line(line)));
            }
            let poles = Poles {
                degree: 0,
                knots: Vec::new(),
                points,
                weights: None,
            };
            SectionCurve::Whole(checked(rec.at, poles.curve())?, poles)
        }
        name => {
            let explicit = name == "B_SPLINE_CURVE_WITH_KNOTS";
            rec.arity(if explicit { 9 } else { 6 })?;
            let degree = degree(rec, 1)?;
            let poles = points(m, rec, 2, scale)?;
            if degree == 1
                && let Some(line) = straight(&poles)
            {
                return Ok(FileCurve::exact(BrepCurve::Line(line)));
            }
            let knots = if explicit {
                knots(rec, [6, 7], degree, poles.len())?
            } else {
                implied_knots(rec, name, degree, poles.len())?
            };
            spline(rec.at, degree, knots, poles, None)?
        }
    };
    Ok(FileCurve::Section(Rc::new(curve)))
}

/// Read a complex instance that is a B-spline curve; `None` for any other
/// instance.
pub(crate) fn complex_spline(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<Option<SectionCurve>, StepReadError> {
    let inst = m.inst(id, from)?;
    let (Body::Complex(_), Some(base)) = (&inst.body, inst.part("B_SPLINE_CURVE")) else {
        return Ok(None);
    };
    let at = m.at(id);
    let part = |name: &str| inst.part(name).map(|rec| Rec { at, rec });
    let base = Rec { at, rec: base };
    base.arity(5)?;
    let degree = degree(&base, 0)?;
    let poles = points(m, &base, 1, scale)?;
    let knots = match part("B_SPLINE_CURVE_WITH_KNOTS") {
        Some(rec) => {
            rec.arity(3)?;
            knots(&rec, [0, 1], degree, poles.len())?
        }
        None => {
            let form = NAMES[1..4].iter().find(|n| inst.part(n).is_some());
            let name = form.ok_or(invalid(at, "B-spline curve without knots"))?;
            implied_knots(&base, name, degree, poles.len())?
        }
    };
    let weights = match part("RATIONAL_B_SPLINE_CURVE") {
        Some(rec) => {
            rec.arity(1)?;
            Some(rec.reals(0)?)
        }
        None => None,
    };
    spline(at, degree, knots, poles, weights).map(Some)
}

fn checked<T>(at: At, r: Result<T, RecoverError>) -> Result<T, StepReadError> {
    r.map_err(|e| match e {
        RecoverError::InvalidCurve(why) => invalid(at, why),
        _ => invalid(at, "curve data is not usable"),
    })
}

fn spline(
    at: At,
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Point3>,
    weights: Option<Vec<f64>>,
) -> Result<SectionCurve, StepReadError> {
    let curve = Approximant::spline(degree, &knots, &points, weights.as_deref());
    let poles = Poles {
        degree,
        knots,
        points,
        weights,
    };
    Ok(SectionCurve::Whole(checked(at, curve)?, poles))
}

pub(super) fn degree(rec: &Rec<'_>, i: usize) -> Result<usize, StepReadError> {
    match rec.get(i)? {
        Param::Int(d) => usize::try_from(*d)
            .ok()
            .filter(|d| (1..=MAX_DEGREE).contains(d))
            .ok_or(invalid(rec.at, "B-spline degree out of range")),
        _ => Err(StepReadError::WrongParameterType {
            at: rec.at,
            entity: rec.name().to_owned(),
            index: i,
            expected: "an integer",
        }),
    }
}

fn points(
    m: &Model<'_>,
    rec: &Rec<'_>,
    i: usize,
    scale: f64,
) -> Result<Vec<Point3>, StepReadError> {
    rec.refs(i)?
        .iter()
        .map(|&id| point(m, id, scale, rec.at))
        .collect()
}

/// The expanded knot vector from the parameters holding multiplicities and
/// distinct knots.
pub(super) fn knots(
    rec: &Rec<'_>,
    [i, j]: [usize; 2],
    degree: usize,
    poles: usize,
) -> Result<Vec<f64>, StepReadError> {
    let bad = |why| Err(invalid(rec.at, why));
    let (multiplicities, distinct) = (rec.reals(i)?, rec.reals(j)?);
    if multiplicities.len() != distinct.len() {
        return bad("knot and multiplicity counts disagree");
    }
    let most = (degree + 1) as f64;
    let whole = |m: &f64| *m == m.round() && (1.0..=most).contains(m);
    if !multiplicities.iter().all(whole) {
        return bad("knot multiplicity out of range");
    }
    // Checked before expanding: the sum bounds the result.
    if multiplicities.iter().sum::<f64>() != (poles + degree + 1) as f64 {
        return bad("knot, control point and degree counts disagree");
    }
    if distinct.windows(2).any(|w| w[0] >= w[1]) {
        return bad("knots do not increase");
    }
    Ok(multiplicities
        .iter()
        .zip(&distinct)
        .flat_map(|(&m, &k)| core::iter::repeat_n(k, m as usize))
        .collect())
}

/// The knots ISO 10303-42 prescribes for the forms that omit them.
pub(super) fn implied_knots(
    rec: &Rec<'_>,
    name: &str,
    degree: usize,
    poles: usize,
) -> Result<Vec<f64>, StepReadError> {
    if poles <= degree {
        return Err(invalid(rec.at, "too few control points"));
    }
    let count = poles + degree + 1;
    let at = |k: usize| k as f64;
    Ok(match name {
        "UNIFORM_CURVE" | "UNIFORM_SURFACE" => (0..count).map(at).collect(),
        "QUASI_UNIFORM_CURVE" | "QUASI_UNIFORM_SURFACE" => (0..count)
            .map(|k| at(k.clamp(degree, poles) - degree))
            .collect(),
        "BEZIER_CURVE" | "BEZIER_SURFACE" => {
            if !(poles - 1).is_multiple_of(degree) {
                return Err(invalid(rec.at, "control points do not fill Bezier pieces"));
            }
            let pieces = (poles - 1) / degree;
            (0..count)
                .map(|k| at((k.max(1) - 1) / degree).min(at(pieces)))
                .collect()
        }
        _ => return Err(unsupported(rec)),
    })
}

/// The line through points that lie, strictly advancing, on one line within
/// the kernel's linear resolution.
fn straight(points: &[Point3]) -> Option<Line> {
    if points.len() > MAX_LINE_POLES {
        return None;
    }
    let (first, last) = (*points.first()?, *points.last()?);
    let line = Line::new(first, last - first).ok()?;
    let mut along = f64::NEG_INFINITY;
    for &p in points {
        let t = (p - first).dot(line.dir());
        let off = (p - first - line.dir() * t).norm();
        if !(t > along && off <= kcore::tolerance::LINEAR_RESOLUTION) {
            return None;
        }
        along = t;
    }
    Some(line)
}
