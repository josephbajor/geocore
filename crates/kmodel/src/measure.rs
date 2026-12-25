//! Closed-form mass properties of [`Brep`] solids.
//!
//! Volume, surface area, and centroid by the divergence theorem, reduced to
//! boundary-loop integrals by Green's theorem in each face's chart:
//!
//! * planar faces bounded by lines and arcs: exact polygon terms (Simpson's
//!   rule is exact for the cubic integrands of straight edges) plus exact
//!   circular-sector terms for arcs;
//! * cylindrical faces bounded by rulings and coaxial circles: in the
//!   `(θ, h)` chart only circles contribute (`dθ = 0` on rulings), with a
//!   single-valued potential so bands bounded by two rings integrate
//!   correctly;
//! * elliptical arcs on planar faces, and every face on a cone, a sphere or
//!   a torus (and cylindrical faces with other boundaries, such as oblique
//!   elliptical cuts): the same boundary integrals evaluated by adaptive
//!   Gauss–Legendre quadrature of analytic integrands (see [`revolved`]),
//!   resolved to about `1e-13` relative rather than exact to rounding;
//! * edges on general intersection curves by the same quadratures on every
//!   carrier, the curve's own parametrization being analytic.
//!
//! The integrals are taken about a point near the form and in charts near
//! each face ([`chart`]), so the measures do not lose digits with the
//! distance from the world origin.
//!
//! Volume uses `V = ⅓∮ x·n dA`; the centroid uses `∫x_i dV = ½∮ x_i² n_i dA`;
//! the second moments and the inertia tensor use cubic integrands (see
//! [`inertia`]).
//!
//! The input is assumed to satisfy the neutral conventions
//! ([`crate::check::check_brep`]); edges are taken to lie on their faces.

mod chart;
pub mod freeform;
pub mod inertia;
pub(crate) mod planar;
pub(crate) mod quad;
mod revolved;
mod sphere;
mod torus;

#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
mod tests_charts;
#[cfg(test)]
mod tests_enclosed;
#[cfg(test)]
mod tests_inertia;

pub use freeform::{EnclosedMass, enclosed};
pub use inertia::{AXIS_SEPARATION, PrincipalInertia, face_second_moments, principal_inertia};

use crate::brep::{Brep, BrepCurve, BrepFace, BrepSurface, EdgeSpan, FaceIx, SplineTable};
use crate::freeform::SplineCurve;
use crate::geom::Fr;
use crate::ssi::Prepared;
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;
use revolved::Meridian;
use std::rc::Rc;
use std::sync::Arc;

/// Samples per intersection arc for its extent in a plane chart.
const PLANE_SAMPLES: u32 = 32;

/// One traversed edge use: its carrier and the parameter path `t_s → t_e`.
type Use = (Path, f64, f64);

/// One edge carrier, as a parametric path.
#[derive(Debug, Clone)]
enum Path {
    /// `o + d·t`.
    Line {
        /// Point at `t = 0`.
        o: Vec3,
        /// Direction.
        d: Vec3,
    },
    /// `fr.o + r (cos t · fr.x + sin t · fr.y)`.
    Circle {
        /// Circle frame.
        fr: Fr,
        /// Radius.
        r: f64,
    },
    /// `fr.o + a cos t · fr.x + b sin t · fr.y`.
    Ellipse {
        /// Ellipse frame, major axis along `x`.
        fr: Fr,
        /// Major radius.
        a: f64,
        /// Minor radius.
        b: f64,
    },
    /// A general intersection curve, prepared for repeated evaluation, less
    /// the reference point.
    Section {
        /// The curve in world coordinates.
        curve: Rc<Prepared>,
        /// The reference point.
        about: Vec3,
    },
    /// A spline, less the reference point; one use covers one polynomial
    /// piece.
    Spline {
        /// The curve in world coordinates.
        curve: Arc<SplineCurve>,
        /// The reference point.
        about: Vec3,
    },
}

impl Path {
    /// The carrier in coordinates relative to `about`; `None` for a
    /// spline that is not in the table.
    fn of(c: &BrepCurve, splines: &SplineTable, about: Vec3) -> Option<Path> {
        let local = |frame: &Frame| {
            let mut fr = Fr::of(frame);
            fr.o -= about;
            fr
        };
        Some(match c {
            BrepCurve::Line(l) => Path::Line {
                o: l.origin() - about,
                d: l.dir(),
            },
            BrepCurve::Circle(c) => Path::Circle {
                fr: local(c.frame()),
                r: c.radius(),
            },
            BrepCurve::Ellipse(e) => Path::Ellipse {
                fr: local(e.frame()),
                a: e.major_radius(),
                b: e.minor_radius(),
            },
            BrepCurve::Intersection(c) => Path::Section {
                curve: Rc::new(c.prepare()),
                about,
            },
            BrepCurve::Spline(handle) => Path::Spline {
                curve: splines.curve(*handle)?.clone(),
                about,
            },
        })
    }

    fn eval(&self, t: f64) -> Vec3 {
        match *self {
            Path::Line { o, d } => o + d * t,
            Path::Circle { fr, r } => {
                let (s, c) = sincos(t);
                fr.o + (fr.x * c + fr.y * s) * r
            }
            Path::Ellipse { fr, a, b } => {
                let (s, c) = sincos(t);
                fr.o + fr.x * (a * c) + fr.y * (b * s)
            }
            Path::Section { ref curve, about } => curve.eval(t) - about,
            Path::Spline { ref curve, about } => curve.eval(t) - about,
        }
    }

    /// Point and derivative with respect to the parameter.
    fn at(&self, t: f64) -> (Vec3, Vec3) {
        match self {
            Path::Section { curve, about } => {
                let d = curve.derivs(t, 1).d;
                (d[0] - *about, d[1])
            }
            _ => (self.eval(t), self.deriv(t)),
        }
    }

    /// Derivative with respect to the parameter.
    fn deriv(&self, t: f64) -> Vec3 {
        match *self {
            Path::Line { d, .. } => d,
            Path::Circle { fr, r } => {
                let (s, c) = sincos(t);
                (fr.y * c - fr.x * s) * r
            }
            Path::Ellipse { fr, a, b } => {
                let (s, c) = sincos(t);
                fr.y * (b * c) - fr.x * (a * s)
            }
            Path::Section { ref curve, .. } => curve.derivs(t, 1).d[1],
            Path::Spline { ref curve, .. } => curve.eval_derivs(t, 1).d[1],
        }
    }
}

/// Why a measurement could not be taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureError {
    /// An index in the form is out of range.
    InvalidIndex,
    /// A face's boundary cannot be integrated on its surface: an edge that
    /// does not lie on the face's surface, torus loops whose turns around
    /// the torus do not cancel, a face area indistinguishable from zero or
    /// from the whole closed surface, or a boundary integral that did not
    /// resolve.
    UnsupportedEdge {
        /// Offending face.
        face: usize,
    },
    /// The solid has zero volume, so the centroid is undefined.
    ZeroVolume,
}

/// Per-face contributions to the mass properties.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FaceTerms {
    /// Face area.
    pub area: f64,
    /// Contribution `⅓∫ x·n dA` to the enclosed volume.
    pub volume: f64,
    /// Contribution `½∫ x_i² n_i dA` to the first moments of volume.
    pub moment: [f64; 3],
}

/// Mass properties of a solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassProperties {
    /// Enclosed volume (cavities subtracted).
    pub volume: f64,
    /// Total boundary area.
    pub area: f64,
    /// Centroid of the enclosed volume.
    pub centroid: Vec3,
    /// Second moments `∫ x_i x_j dV` about the world origin.
    pub second_moments: [[f64; 3]; 3],
    /// Unit-density inertia tensor about the world origin,
    /// `I_ij = ∫ (|x|² δ_ij − x_i x_j) dV`.
    pub inertia_origin: [[f64; 3]; 3],
    /// Unit-density inertia tensor about the centroid.
    pub inertia_centroid: [[f64; 3]; 3],
    /// Principal moments and axes of [`MassProperties::inertia_centroid`].
    pub principal: PrincipalInertia,
}

/// Contributions of one face to the measures about the world origin.
///
/// Only their sums over closed shells are geometric; the volume and moments
/// of a face far from the origin for its size are large and cancel in the
/// sum. [`volume`], [`shell_volume`] and [`mass_properties`] measure from a
/// point near the form instead.
pub fn face_terms(b: &Brep, face: usize) -> Result<FaceTerms, MeasureError> {
    face_terms_about(b, face, Vec3::default())
}

/// [`face_terms`] in coordinates relative to `about`.
pub(crate) fn face_terms_about(
    b: &Brep,
    face: usize,
    about: Vec3,
) -> Result<FaceTerms, MeasureError> {
    let (f, s) = face_of(b, face)?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    if let BrepSurface::Spline(_) = s {
        let t = freeform::terms(b, face, about)?;
        return Ok(FaceTerms {
            area: t[0],
            volume: t[1],
            moment: [t[2], t[3], t[4]],
        });
    }
    let loops = use_loops(b, f, face, about)?;
    let (fr, meridian) =
        chart::chart(s, about, &loops).ok_or(MeasureError::UnsupportedEdge { face })?;
    match meridian {
        None => plane_terms(&loops, &fr, sign, face),
        Some(Meridian::Cylinder { radius: r })
            if loops
                .iter()
                .flatten()
                .all(|(c, ts, te)| on_cylinder_exactly(c, &fr, r) && !shallow(c, *ts, *te)) =>
        {
            cyl_terms(&loops, &fr, r, sign)
        }
        Some(meridian) => revolved::terms(meridian, &fr, sign, &loops, face),
    }
}

fn face_of(b: &Brep, face: usize) -> Result<(&BrepFace, &BrepSurface), MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let s = b.surfaces.get(f.surface.0);
    Ok((f, s.ok_or(MeasureError::InvalidIndex)?))
}

/// A point near the form (or the world origin when that is near enough) to
/// measure its faces about.
pub(crate) fn reference(b: &Brep) -> Vec3 {
    chart::reference(b, (0..b.faces.len()).map(FaceIx))
}

/// How one loop of a face lies on the face's carrier.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum LoopShape {
    /// It bounds a disc of the carrier: the disc's area, positive when the
    /// disc is on the loop's left seen against the outward normal of the
    /// face (an outer boundary), negative when it is on the right (a hole).
    Closed {
        /// Signed area.
        area: f64,
    },
    /// It runs around the carrier.
    Winding {
        /// Turns around the axis.
        axis: i64,
        /// Turns around a torus's tube.
        tube: i64,
    },
}

/// The shapes of a face's loops, in order. `None` when one could not be
/// resolved, and for a sphere, where every loop bounds a disc on either
/// side.
pub(crate) fn loop_shapes(b: &Brep, face: usize) -> Option<Vec<LoopShape>> {
    let (f, s) = face_of(b, face).ok()?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    if let BrepSurface::Spline(_) = s {
        return freeform::shapes(b, face);
    }
    let about = chart::reference(b, core::iter::once(FaceIx(face)));
    let loops = use_loops(b, f, face, about).ok()?;
    let (fr, meridian) = chart::chart(s, about, &loops)?;
    let shape = |uses: &Vec<Use>| match meridian {
        None => {
            let terms = plane_terms(core::slice::from_ref(uses), &fr, sign, face).ok()?;
            Some(LoopShape::Closed { area: terms.area })
        }
        Some(Meridian::Sphere { .. }) => None,
        Some(meridian) => Some(match revolved::loop_shape(meridian, &fr, uses)? {
            LoopShape::Closed { area } => LoopShape::Closed { area: sign * area },
            winding => winding,
        }),
    };
    loops.iter().map(shape).collect()
}

/// The first loop of a spherical face that does not run around the face on
/// its left, `Some(None)` when every loop does, `None` when that could not
/// be decided or the face is not spherical (see [`sphere`]).
pub(crate) fn misplaced_spherical_loop(b: &Brep, face: usize) -> Option<Option<usize>> {
    let (f, s) = face_of(b, face).ok()?;
    let BrepSurface::Sphere(sphere) = s else {
        return None;
    };
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    let about = sphere.frame().origin();
    let loops = use_loops(b, f, face, about).ok()?;
    let (fr, _) = chart::chart(s, about, &loops)?;
    sphere::misplaced_loop(&fr, sphere.radius(), sign, &loops)
}

/// The face's loops as traversed edge uses: carrier and parameter path
/// `t_s → t_e`, in coordinates relative to `about`.
fn use_loops(
    b: &Brep,
    f: &BrepFace,
    face: usize,
    about: Vec3,
) -> Result<Vec<Vec<Use>>, MeasureError> {
    let mut out = Vec::new();
    for lp in &f.loops {
        let mut uses = Vec::new();
        for u in &lp.uses {
            let e = b.edges.get(u.edge.0).ok_or(MeasureError::InvalidIndex)?;
            let c = b.curves.get(e.curve.0).ok_or(MeasureError::InvalidIndex)?;
            let (t0, t1) = match (e.span, c.period()) {
                (EdgeSpan::Bounded { range, .. }, _) => range,
                (EdgeSpan::Ring, Some(period)) => (0.0, period),
                (EdgeSpan::Ring, None) => return Err(MeasureError::UnsupportedEdge { face }),
            };
            let c = Path::of(c, &b.splines, about).ok_or(MeasureError::InvalidIndex)?;
            // A spline is analytic only between its knots.
            let mut parts = match &c {
                Path::Spline { curve, .. } => curve
                    .spans((t0, t1))
                    .into_iter()
                    .map(|(lo, hi, ..)| (lo, hi))
                    .collect(),
                _ => vec![(t0, t1)],
            };
            if u.sense == Sense::Forward {
                uses.extend(parts.into_iter().map(|(lo, hi)| (c.clone(), lo, hi)));
            } else {
                parts.reverse();
                uses.extend(parts.into_iter().map(|(lo, hi)| (c.clone(), hi, lo)));
            }
        }
        out.push(uses);
    }
    Ok(out)
}

/// Whether `c` is a ruling or a coaxial circle of the cylinder, the edges
/// the closed-form cylinder terms cover.
fn on_cylinder_exactly(c: &Path, fr: &Fr, r: f64) -> bool {
    match *c {
        Path::Line { d, .. } => d.cross(fr.z).norm() <= 1e-6,
        Path::Circle { fr: cf, r: rr } => {
            let l = fr.local(cf.o);
            cf.z.cross(fr.z).norm() <= 1e-6
                && (l.x * l.x + l.y * l.y).sqrt() <= 1e-6
                && (rr - r).abs() <= 1e-6
        }
        Path::Ellipse { .. } | Path::Section { .. } | Path::Spline { .. } => false,
    }
}

/// Whether an arc of a circle or ellipse spans so little of it that the
/// closed forms, sums over the whole radius, would cancel: `arc³` against
/// `radius³` and more. The quadratures only see the arc.
fn shallow(path: &Path, ts: f64, te: f64) -> bool {
    let radius = match *path {
        Path::Circle { r, .. } => r,
        Path::Ellipse { a, .. } => a,
        Path::Line { .. } | Path::Section { .. } | Path::Spline { .. } => return false,
    };
    let start = path.eval(ts);
    let spread = [0.5 * (ts + te), te].map(|t| (path.eval(t) - start).norm());
    (te - ts).abs() < 1.0 && 8.0 * spread[0].max(spread[1]) < radius
}

/// Largest chart coordinate over samples of a path, or `None` when a sample
/// lies off the chart plane.
fn plane_reach(path: &Path, fr: &Fr, ts: f64, te: f64) -> Option<f64> {
    let (mut reach, mut off) = (0.0_f64, 0.0_f64);
    for index in 0..=PLANE_SAMPLES {
        let t = ts + (te - ts) * (f64::from(index) / f64::from(PLANE_SAMPLES));
        let p = fr.local(path.eval(t));
        reach = reach.max(p.x.abs()).max(p.y.abs());
        off = off.max(p.z.abs());
    }
    (reach.is_finite() && off <= 1e-6 * (1.0 + reach)).then_some(reach)
}

/// Green integrals of an elliptical, general intersection or shallow
/// circular arc in the plane chart, by quadrature of the same six forms [`line_green`]
/// integrates exactly.
fn curve_green(path: &Path, fr: &Fr, ts: f64, te: f64) -> Option<[f64; 6]> {
    let reach = plane_reach(path, fr, ts, te)?;
    let (r2, r3, r4) = (
        reach * reach,
        reach * reach * reach,
        reach * reach * reach * reach,
    );
    let tolerance = [r2, r3, r3, r4, r4, r4].map(|scale| 1e-10 * scale);
    let panels = ((te - ts).abs() / (0.25 * core::f64::consts::PI)) as usize + 1;
    quad::adaptive(
        &mut |t| {
            let (p, d) = path.at(t);
            let p = fr.local(p);
            let (u, v) = (p.x, p.y);
            let (du, dv) = (d.dot(fr.x), d.dot(fr.y));
            Some([
                u * dv,
                0.5 * u * u * dv,
                -0.5 * v * v * du,
                u * u * u / 3.0 * dv,
                -(v * v * v) / 3.0 * du,
                0.5 * u * u * v * dv,
            ])
        },
        ts,
        te,
        panels,
        tolerance,
    )
}

/// Green integrals `[∮u dv, ∫∫u, ∫∫v, ∫∫u², ∫∫v², ∫∫uv]` of a straight path.
fn line_green(a: [f64; 2], b: [f64; 2]) -> [f64; 6] {
    let du = b[0] - a[0];
    let dv = b[1] - a[1];
    let f = |s: f64| {
        let u = a[0] + s * du;
        let v = a[1] + s * dv;
        [
            u * dv,
            0.5 * u * u * dv,
            -0.5 * v * v * du,
            u * u * u / 3.0 * dv,
            -(v * v * v) / 3.0 * du,
            0.5 * u * u * v * dv,
        ]
    };
    let (f0, fm, f1) = (f(0.0), f(0.5), f(1.0));
    let mut out = [0.0; 6];
    for k in 0..6 {
        out[k] = (f0[k] + 4.0 * fm[k] + f1[k]) / 6.0;
    }
    out
}

/// Green integrals of a circular arc about chart center `c`, radius `r`,
/// chart angle `a0 → a1`, as the signed sector minus its two radii.
fn arc_green(c: [f64; 2], r: f64, a0: f64, a1: f64) -> [f64; 6] {
    let (s0, c0) = sincos(a0);
    let (s1, c1) = sincos(a1);
    let d = a1 - a0;
    let r2 = r * r;
    let r3 = r2 * r;
    let r4 = r2 * r2;
    let area = 0.5 * r2 * d;
    let mu = r3 / 3.0 * (s1 - s0);
    let mv = -r3 / 3.0 * (c1 - c0);
    let sin2 = 2.0 * s1 * c1 - 2.0 * s0 * c0;
    let muu = r4 / 4.0 * (0.5 * d + 0.25 * sin2);
    let mvv = r4 / 4.0 * (0.5 * d - 0.25 * sin2);
    let muv = r4 / 8.0 * (s1 * s1 - s0 * s0);
    let (cu, cv) = (c[0], c[1]);
    let sector = [
        area,
        cu * area + mu,
        cv * area + mv,
        cu * cu * area + 2.0 * cu * mu + muu,
        cv * cv * area + 2.0 * cv * mv + mvv,
        cu * cv * area + cu * mv + cv * mu + muv,
    ];
    let p0 = [cu + r * c0, cv + r * s0];
    let p1 = [cu + r * c1, cv + r * s1];
    let l0 = line_green(c, p0);
    let l1 = line_green(p1, c);
    let mut out = [0.0; 6];
    for k in 0..6 {
        out[k] = sector[k] - l0[k] - l1[k];
    }
    out
}

fn plane_terms(
    loops: &[Vec<Use>],
    fr: &Fr,
    sign: f64,
    face: usize,
) -> Result<FaceTerms, MeasureError> {
    let chart = |p: Vec3| {
        let l = fr.local(p);
        [l.x, l.y]
    };
    let mut g = [0.0; 6];
    for (c, ts, te) in loops.iter().flatten() {
        let (ts, te) = (*ts, *te);
        let add = match *c {
            Path::Line { .. } => line_green(chart(c.eval(ts)), chart(c.eval(te))),
            Path::Circle { fr: cf, r } => {
                if cf.z.cross(fr.z).norm() > 1e-6 {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
                if shallow(c, ts, te) {
                    curve_green(c, fr, ts, te).ok_or(MeasureError::UnsupportedEdge { face })?
                } else {
                    let sg = if cf.z.dot(fr.z) > 0.0 { 1.0 } else { -1.0 };
                    let ax = atan2(cf.x.dot(fr.y), cf.x.dot(fr.x));
                    arc_green(chart(cf.o), r, ax + sg * ts, ax + sg * te)
                }
            }
            Path::Ellipse { fr: ef, .. } => {
                if ef.z.cross(fr.z).norm() > 1e-6 {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
                curve_green(c, fr, ts, te).ok_or(MeasureError::UnsupportedEdge { face })?
            }
            Path::Section { .. } | Path::Spline { .. } => {
                curve_green(c, fr, ts, te).ok_or(MeasureError::UnsupportedEdge { face })?
            }
        };
        for k in 0..6 {
            g[k] += add[k];
        }
    }
    let o = fr.o.to_array();
    let x = fr.x.to_array();
    let y = fr.y.to_array();
    let z = fr.z.to_array();
    let mut moment = [0.0; 3];
    for i in 0..3 {
        moment[i] = 0.5
            * z[i]
            * (o[i] * o[i] * g[0]
                + 2.0 * o[i] * (x[i] * g[1] + y[i] * g[2])
                + x[i] * x[i] * g[3]
                + 2.0 * x[i] * y[i] * g[5]
                + y[i] * y[i] * g[4]);
    }
    Ok(FaceTerms {
        area: sign * g[0],
        volume: fr.o.dot(fr.z) * g[0] / 3.0,
        moment,
    })
}

/// `[∫w, ∫w², ∫w³]` over `θ_s → θ_e` for `w = p cos θ + q sin θ`.
fn trig_powers(p: f64, q: f64, ts: f64, te: f64) -> [f64; 3] {
    let anti = |t: f64| {
        let (s, c) = sincos(t);
        let w1 = p * s - q * c;
        let w2 = p * p * 0.5 * (t + s * c) + 2.0 * p * q * 0.5 * s * s + q * q * 0.5 * (t - s * c);
        let w3 = p * p * p * (s - s * s * s / 3.0)
            + 3.0 * p * p * q * (-(c * c * c) / 3.0)
            + 3.0 * p * q * q * (s * s * s / 3.0)
            + q * q * q * (-c + c * c * c / 3.0);
        [w1, w2, w3]
    };
    let (a, bb) = (anti(te), anti(ts));
    [a[0] - bb[0], a[1] - bb[1], a[2] - bb[2]]
}

/// Closed-form terms of a cylindrical face bounded by rulings and coaxial
/// circles (see [`on_cylinder_exactly`]), none of them [`shallow`].
fn cyl_terms(loops: &[Vec<Use>], fr: &Fr, r: f64, sign: f64) -> Result<FaceTerms, MeasureError> {
    let o = fr.o.to_array();
    let x = fr.x.to_array();
    let y = fr.y.to_array();
    let a = fr.z.to_array();
    let (po, qo) = (fr.o.dot(fr.x), fr.o.dot(fr.y));
    let mut area_g = 0.0;
    let mut vol_g = 0.0;
    let mut mom_g = [0.0; 3];
    for (c, ts, te) in loops.iter().flatten() {
        let (ts, te) = (*ts, *te);
        match *c {
            // `dθ = 0` on a ruling; the caller admitted nothing else.
            Path::Line { .. }
            | Path::Ellipse { .. }
            | Path::Section { .. }
            | Path::Spline { .. } => {}
            Path::Circle { fr: cf, .. } => {
                let h = fr.local(cf.o).z;
                let sg = if cf.z.dot(fr.z) > 0.0 { 1.0 } else { -1.0 };
                let tx = atan2(cf.x.dot(fr.y), cf.x.dot(fr.x));
                let (th_s, th_e) = (tx + sg * ts, tx + sg * te);
                let dth = th_e - th_s;
                let (ss, cs) = sincos(th_s);
                let (se, ce) = sincos(th_e);
                area_g -= r * h * dth;
                vol_g -= h * r * (r * dth + po * (se - ss) - qo * (ce - cs));
                for i in 0..3 {
                    let w = trig_powers(x[i], y[i], th_s, th_e);
                    let g = r
                        * h
                        * ((o[i] * o[i] + a[i] * o[i] * h + a[i] * a[i] * h * h / 3.0) * w[0]
                            + (2.0 * o[i] * r + a[i] * r * h) * w[1]
                            + r * r * w[2]);
                    mom_g[i] -= g;
                }
            }
        }
    }
    Ok(FaceTerms {
        area: sign * area_g,
        volume: vol_g / 3.0,
        moment: [0.5 * mom_g[0], 0.5 * mom_g[1], 0.5 * mom_g[2]],
    })
}

/// Signed volume enclosed by a set of faces (positive for outward-oriented
/// closed shells, negative for cavity shells). The faces must form closed
/// shells: the sum over an open set of faces has no meaning of its own.
pub fn shell_volume(b: &Brep, faces: &[FaceIx]) -> Result<f64, MeasureError> {
    let about = chart::reference(b, faces.iter().copied());
    let mut v = 0.0;
    for f in faces {
        v += face_terms_about(b, f.0, about)?.volume;
    }
    Ok(v)
}

/// Total enclosed volume of every solid in `b`.
pub fn volume(b: &Brep) -> Result<f64, MeasureError> {
    let about = reference(b);
    let mut v = 0.0;
    for f in 0..b.faces.len() {
        v += face_terms_about(b, f, about)?.volume;
    }
    Ok(v)
}

/// Total boundary area of `b`.
pub fn area(b: &Brep) -> Result<f64, MeasureError> {
    let mut a = 0.0;
    for f in 0..b.faces.len() {
        a += face_terms(b, f)?.area;
    }
    Ok(a)
}

/// Second moments `[S_xx, S_yy, S_zz, S_xy, S_yz, S_zx]` of the volume
/// enclosed by every solid in `b`, about the world origin.
pub fn second_moments(b: &Brep) -> Result<[f64; 6], MeasureError> {
    let about = reference(b);
    let s = second_moments_about(b, about)?;
    if about == Vec3::default() {
        return Ok(s);
    }
    let (v, m) = first_moments_about(b, about)?;
    let moved = shifted(&inertia::symmetric(s), v, m, about);
    Ok([
        moved[0][0],
        moved[1][1],
        moved[2][2],
        moved[0][1],
        moved[1][2],
        moved[2][0],
    ])
}

fn second_moments_about(b: &Brep, about: Vec3) -> Result<[f64; 6], MeasureError> {
    let mut s = [0.0; 6];
    for f in 0..b.faces.len() {
        let t = inertia::face_second_moments_about(b, f, about)?;
        for (total, term) in s.iter_mut().zip(t) {
            *total += term;
        }
    }
    Ok(s)
}

/// Volume and first moments about `about`.
fn first_moments_about(b: &Brep, about: Vec3) -> Result<(f64, [f64; 3]), MeasureError> {
    let (mut v, mut m) = (0.0, [0.0; 3]);
    for f in 0..b.faces.len() {
        let t = face_terms_about(b, f, about)?;
        v += t.volume;
        for (total, term) in m.iter_mut().zip(t.moment) {
            *total += term;
        }
    }
    Ok((v, m))
}

/// Second moments about the world origin from volume, first and second
/// moments about `about`: `S + o mᵀ + m oᵀ + v o oᵀ`.
fn shifted(s: &[[f64; 3]; 3], v: f64, m: [f64; 3], about: Vec3) -> [[f64; 3]; 3] {
    let o = about.to_array();
    core::array::from_fn(|i| {
        core::array::from_fn(|j| s[i][j] + o[i] * m[j] + m[i] * o[j] + v * o[i] * o[j])
    })
}

/// Volume, area, centroid, and inertia of `b`.
pub fn mass_properties(b: &Brep) -> Result<MassProperties, MeasureError> {
    let about = reference(b);
    let mut v = 0.0;
    let mut a = 0.0;
    let mut m = [0.0; 3];
    for f in 0..b.faces.len() {
        let t = face_terms_about(b, f, about)?;
        v += t.volume;
        a += t.area;
        for (total, term) in m.iter_mut().zip(t.moment) {
            *total += term;
        }
    }
    if v.abs() <= f64::MIN_POSITIVE || !v.is_finite() {
        return Err(MeasureError::ZeroVolume);
    }
    let near = inertia::symmetric(second_moments_about(b, about)?);
    // About the centroid, from the moments about the near point; carrying
    // them to the world origin first would cancel twice.
    let c = m.map(|moment| moment / v);
    let mut central = near;
    for i in 0..3 {
        for j in 0..3 {
            central[i][j] -= v * c[i] * c[j];
        }
    }
    let second = if about == Vec3::default() {
        near
    } else {
        shifted(&near, v, m, about)
    };
    let inertia_centroid = inertia::inertia_of(&central);
    Ok(MassProperties {
        volume: v,
        area: a,
        centroid: Vec3::from_array(c) + about,
        second_moments: second,
        inertia_origin: inertia::inertia_of(&second),
        inertia_centroid,
        principal: principal_inertia(&inertia_centroid),
    })
}
