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
//! Volume uses `V = ⅓∮ x·n dA`; the centroid uses `∫x_i dV = ½∮ x_i² n_i dA`;
//! the second moments and the inertia tensor use cubic integrands (see
//! [`inertia`]).
//!
//! The input is assumed to satisfy the neutral conventions
//! ([`crate::check::check_brep`]); edges are taken to lie on their faces.

pub mod inertia;
pub(crate) mod planar;
pub(crate) mod quad;
mod revolved;

#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
mod tests_inertia;

pub use inertia::{AXIS_SEPARATION, PrincipalInertia, face_second_moments, principal_inertia};

use crate::brep::{Brep, BrepCurve, BrepFace, BrepSurface, EdgeSpan, FaceIx};
use crate::geom::Fr;
use crate::ssi::Prepared;
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::surface::Cone;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;
use revolved::Meridian;
use std::rc::Rc;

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
    /// A general intersection curve, prepared for repeated evaluation.
    Section(Rc<Prepared>),
}

impl Path {
    fn of(c: &BrepCurve) -> Path {
        match c {
            BrepCurve::Line(l) => Path::Line {
                o: l.origin(),
                d: l.dir(),
            },
            BrepCurve::Circle(c) => Path::Circle {
                fr: Fr::of(c.frame()),
                r: c.radius(),
            },
            BrepCurve::Ellipse(e) => Path::Ellipse {
                fr: Fr::of(e.frame()),
                a: e.major_radius(),
                b: e.minor_radius(),
            },
            BrepCurve::Intersection(c) => Path::Section(Rc::new(c.prepare())),
        }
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
            Path::Section(ref curve) => curve.eval(t),
        }
    }

    /// Point and derivative with respect to the parameter.
    fn at(&self, t: f64) -> (Vec3, Vec3) {
        match self {
            Path::Section(curve) => {
                let d = curve.derivs(t, 1).d;
                (d[0], d[1])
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
            Path::Section(ref curve) => curve.derivs(t, 1).d[1],
        }
    }
}

/// Why a measurement could not be taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureError {
    /// An index in the form is out of range.
    InvalidIndex,
    /// A face's boundary cannot be integrated on its surface: an edge that
    /// does not lie in the face's plane, a boundary through the axis of a
    /// cone or torus chart, torus loops winding both around the axis and
    /// around the tube, a face area indistinguishable from zero or from the
    /// whole closed surface, or a boundary integral that did not resolve.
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

/// Contributions of one face.
pub fn face_terms(b: &Brep, face: usize) -> Result<FaceTerms, MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let s = b
        .surfaces
        .get(f.surface.0)
        .ok_or(MeasureError::InvalidIndex)?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    let loops = use_loops(b, f, face)?;
    match s {
        BrepSurface::Plane(plane) => plane_terms(&loops, &Fr::of(plane.frame()), sign, face),
        BrepSurface::Cylinder(cylinder) => {
            let (fr, r) = (Fr::of(cylinder.frame()), cylinder.radius());
            if loops
                .iter()
                .flatten()
                .all(|(c, ..)| on_cylinder_exactly(c, &fr, r))
            {
                cyl_terms(&loops, &fr, r, sign)
            } else {
                revolved::terms(Meridian::Cylinder { radius: r }, &fr, sign, &loops, face)
            }
        }
        BrepSurface::Cone(cone) => {
            let cone = near_nappe(cone, &loops);
            revolved::terms(
                cone_meridian(&cone),
                &Fr::of(cone.frame()),
                sign,
                &loops,
                face,
            )
        }
        BrepSurface::Sphere(sphere) => revolved::terms(
            Meridian::Sphere {
                radius: sphere.radius(),
            },
            &Fr::of(sphere.frame()),
            sign,
            &loops,
            face,
        ),
        BrepSurface::Torus(torus) => revolved::terms(
            Meridian::Torus {
                major: torus.major_radius(),
                minor: torus.minor_radius(),
            },
            &Fr::of(torus.frame()),
            sign,
            &loops,
            face,
        ),
    }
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
    let f = b.faces.get(face)?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    let loops = use_loops(b, f, face).ok()?;
    let (meridian, fr) = match b.surfaces.get(f.surface.0)? {
        BrepSurface::Plane(plane) => {
            let fr = Fr::of(plane.frame());
            return loops
                .iter()
                .map(|uses| {
                    let terms = plane_terms(core::slice::from_ref(uses), &fr, sign, face).ok()?;
                    Some(LoopShape::Closed { area: terms.area })
                })
                .collect();
        }
        BrepSurface::Cylinder(cylinder) => (
            Meridian::Cylinder {
                radius: cylinder.radius(),
            },
            Fr::of(cylinder.frame()),
        ),
        BrepSurface::Cone(cone) => {
            let cone = near_nappe(cone, &loops);
            (cone_meridian(&cone), Fr::of(cone.frame()))
        }
        BrepSurface::Torus(torus) => (
            Meridian::Torus {
                major: torus.major_radius(),
                minor: torus.minor_radius(),
            },
            Fr::of(torus.frame()),
        ),
        BrepSurface::Sphere(_) => return None,
    };
    loops
        .iter()
        .map(|uses| {
            Some(match revolved::loop_shape(meridian, &fr, uses)? {
                LoopShape::Closed { area } => LoopShape::Closed { area: sign * area },
                winding => winding,
            })
        })
        .collect()
}

fn cone_meridian(cone: &Cone) -> Meridian {
    let (sin, cos) = sincos(cone.half_angle());
    Meridian::Cone {
        radius: cone.radius(),
        sin,
        cos,
    }
}

/// The cone framed so that the face bounded by `loops` lies on the nappe
/// its chart covers. A cone carrier is the whole double cone and a face may
/// lie on either nappe; the natural normal points away from the axis on
/// both, so the mirrored frame (origin reflected through the apex, axis
/// reversed) keeps the face's sense.
fn near_nappe(cone: &Cone, loops: &[Vec<Use>]) -> Cone {
    let Some((path, start, _)) = loops.iter().flatten().next() else {
        return *cone;
    };
    let (apex, frame) = (cone.apex(), cone.frame());
    if (path.eval(*start) - apex).dot(frame.z()) >= 0.0 {
        return *cone;
    }
    let mirrored = apex + (apex - frame.origin());
    Frame::new(mirrored, -frame.z(), frame.x())
        .and_then(|flipped| Cone::new(flipped, cone.radius(), cone.half_angle()))
        .unwrap_or(*cone)
}

/// The face's loops as traversed edge uses: carrier and parameter path
/// `t_s → t_e`.
fn use_loops(b: &Brep, f: &BrepFace, face: usize) -> Result<Vec<Vec<Use>>, MeasureError> {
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
            let c = Path::of(c);
            if u.sense == Sense::Forward {
                uses.push((c, t0, t1));
            } else {
                uses.push((c, t1, t0));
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
        Path::Ellipse { .. } | Path::Section(_) => false,
    }
}

/// Largest chart coordinate over samples of a path (all of an ellipse), or
/// `None` when a sample of an intersection curve lies off the chart plane.
fn plane_reach(path: &Path, fr: &Fr, ts: f64, te: f64) -> Option<f64> {
    if let Path::Ellipse { fr: ef, a, .. } = path {
        let centre = fr.local(ef.o);
        return Some(centre.x.abs().max(centre.y.abs()) + a);
    }
    let (mut reach, mut off) = (0.0_f64, 0.0_f64);
    for index in 0..=PLANE_SAMPLES {
        let t = ts + (te - ts) * (f64::from(index) / f64::from(PLANE_SAMPLES));
        let p = fr.local(path.eval(t));
        reach = reach.max(p.x.abs()).max(p.y.abs());
        off = off.max(p.z.abs());
    }
    (reach.is_finite() && off <= 1e-6 * (1.0 + reach)).then_some(reach)
}

/// Green integrals of an elliptical or general intersection arc in the
/// plane chart, by quadrature of the same six forms [`line_green`]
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
                let sg = if cf.z.dot(fr.z) > 0.0 { 1.0 } else { -1.0 };
                let ax = atan2(cf.x.dot(fr.y), cf.x.dot(fr.x));
                arc_green(chart(cf.o), r, ax + sg * ts, ax + sg * te)
            }
            Path::Ellipse { fr: ef, .. } => {
                if ef.z.cross(fr.z).norm() > 1e-6 {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
                curve_green(c, fr, ts, te).ok_or(MeasureError::UnsupportedEdge { face })?
            }
            Path::Section(_) => {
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
/// circles (see [`on_cylinder_exactly`]).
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
            Path::Line { .. } | Path::Ellipse { .. } | Path::Section(_) => {}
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
/// closed shells, negative for cavity shells).
pub fn shell_volume(b: &Brep, faces: &[FaceIx]) -> Result<f64, MeasureError> {
    let mut v = 0.0;
    for f in faces {
        v += face_terms(b, f.0)?.volume;
    }
    Ok(v)
}

/// Total enclosed volume of every solid in `b`.
pub fn volume(b: &Brep) -> Result<f64, MeasureError> {
    let mut v = 0.0;
    for f in 0..b.faces.len() {
        v += face_terms(b, f)?.volume;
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
    let mut s = [0.0; 6];
    for f in 0..b.faces.len() {
        let t = face_second_moments(b, f)?;
        for (total, term) in s.iter_mut().zip(t) {
            *total += term;
        }
    }
    Ok(s)
}

/// Volume, area, centroid, and inertia of `b`.
#[allow(clippy::needless_range_loop)]
pub fn mass_properties(b: &Brep) -> Result<MassProperties, MeasureError> {
    let mut v = 0.0;
    let mut a = 0.0;
    let mut m = [0.0; 3];
    for f in 0..b.faces.len() {
        let t = face_terms(b, f)?;
        v += t.volume;
        a += t.area;
        for i in 0..3 {
            m[i] += t.moment[i];
        }
    }
    if v.abs() <= f64::MIN_POSITIVE || !v.is_finite() {
        return Err(MeasureError::ZeroVolume);
    }
    let centroid = Vec3::new(m[0] / v, m[1] / v, m[2] / v);
    let second = inertia::symmetric(second_moments(b)?);
    let c = centroid.to_array();
    let mut central = second;
    for i in 0..3 {
        for j in 0..3 {
            central[i][j] -= v * c[i] * c[j];
        }
    }
    let inertia_centroid = inertia::inertia_of(&central);
    Ok(MassProperties {
        volume: v,
        area: a,
        centroid,
        second_moments: second,
        inertia_origin: inertia::inertia_of(&second),
        inertia_centroid,
        principal: principal_inertia(&inertia_centroid),
    })
}
