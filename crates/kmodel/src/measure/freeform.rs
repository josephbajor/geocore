//! Measures of forms with spline carriers.
//!
//! A face on a spline surface is integrated over the parameter region its
//! traced edges bound ([`crate::freeform::quad2`]), with an estimated error
//! for [`super::mass_properties`]. [`enclosed`] measures a
//! whole form in interval arithmetic: its bounds contain the measures of the
//! solid whose faces are bounded by the stored edges, whatever the carriers.

use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::{LoopShape, MeasureError};
use crate::brep::{Brep, BrepFace, BrepSurface, EdgeSpan};
use crate::freeform::arc::{Arc, Span};
use crate::freeform::form::Form;
use crate::freeform::quad2::{
    Step, TERMS, Terms, loop_area, region, region_about, trace_loops, widen,
};
use crate::freeform::{FreeformError, SplineCurve, SplineSurface, make};
use crate::ssi::num::{Iv, Jet, Num};
use crate::transform::{Transform, transform};

/// Distance an edge may keep from its face, as the checks allow it.
const TOLERANCE: f64 = 1e-7;

/// Distance traces are refined to.
const AIM: f64 = 1e-11;

/// [`AIM`], or what the rounding of the coordinates allows.
pub(crate) fn aim(surface: &SplineSurface) -> f64 {
    AIM.max(128.0 * f64::EPSILON * surface.reach())
}

/// Measures of a form with certified bounds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnclosedMass {
    /// The point the integrals were taken about: near the form, or the world
    /// origin when that is near enough.
    pub about: Point3,
    /// Enclosed volume.
    pub volume: Iv,
    /// Boundary area.
    pub area: Iv,
    /// Centroid in world coordinates.
    pub centroid: [Iv; 3],
    /// Second moments `∫y_i y_j dV` with `y` taken from
    /// [`EnclosedMass::about`].
    pub second_moments: [[Iv; 3]; 3],
    /// Unit-density inertia tensor about [`EnclosedMass::about`].
    pub inertia_about: [[Iv; 3]; 3],
    /// Unit-density inertia tensor about the centroid.
    pub inertia_centroid: [[Iv; 3]; 3],
}

/// The face's loops with the region on the left as seen against the
/// carrier's natural normal.
pub(crate) fn steps(b: &Brep, f: &BrepFace, face: usize) -> Result<Vec<Vec<Step>>, MeasureError> {
    let mut out = Vec::with_capacity(f.loops.len());
    for l in &f.loops {
        let mut steps = Vec::with_capacity(l.uses.len());
        for u in &l.uses {
            let e = b.edges.get(u.edge.0).ok_or(MeasureError::InvalidIndex)?;
            let c = b.curves.get(e.curve.0).ok_or(MeasureError::InvalidIndex)?;
            let arc = Arc::of(c, &b.splines).ok_or(MeasureError::InvalidIndex)?;
            let range = match (e.span, c.period()) {
                (EdgeSpan::Bounded { range, .. }, _) => range,
                (EdgeSpan::Ring, Some(period)) => (0.0, period),
                (EdgeSpan::Ring, None) => return Err(MeasureError::UnsupportedEdge { face }),
            };
            steps.push(Step {
                arc,
                range,
                forward: u.sense == f.sense,
            });
        }
        if f.sense == Sense::Reversed {
            steps.reverse();
        }
        out.push(steps);
    }
    Ok(out)
}

fn refused(face: usize) -> impl Fn(FreeformError) -> MeasureError {
    move |_| MeasureError::UnsupportedEdge { face }
}

/// Whether the angle around an axis, and around the tube of a torus of this
/// major radius, certifiably changes by less than about a radian along a
/// range of a spline.
pub(super) fn steady(
    curve: &std::sync::Arc<SplineCurve>,
    range: (f64, f64),
    [o, x, y, z]: [Vec3; 4],
    major: Option<f64>,
) -> bool {
    let p = Arc::Spline(curve.clone()).place(range);
    let along = |axis: Vec3| {
        (0..3).fold(Iv::ZERO, |s, k| {
            s + (p[k] - Iv::pt(o.to_array()[k])) * Iv::pt(axis.to_array()[k])
        })
    };
    let calm = |u: Iv, v: Iv| {
        let away = (u.mig() * u.mig() + v.mig() * v.mig()).sqrt();
        away > 0.0 && u.width() + v.width() < away
    };
    let (u, v) = (along(x), along(y));
    let rho = Num::sqrt(u.sqr() + v.sqr());
    calm(u, v) && major.is_none_or(|r| calm(rho - Iv::pt(r), along(z)))
}

/// The surface of a face on a spline carrier.
fn carrier<'a>(b: &'a Brep, f: &BrepFace) -> Option<&'a SplineSurface> {
    match b.surfaces.get(f.surface.0)? {
        BrepSurface::Spline(handle) => b.splines.surface(*handle).map(|s| &**s),
        _ => None,
    }
}

/// Lower bound of the distance from a point to a spline over `range`.
pub(super) fn clearance(
    curve: &std::sync::Arc<SplineCurve>,
    (lo, hi): (f64, f64),
    point: Vec3,
) -> f64 {
    const CELLS: u32 = 64;
    let arc = Arc::Spline(curve.clone());
    let at = |k: u32| {
        if k == CELLS {
            hi
        } else {
            lo + (hi - lo) * f64::from(k) / f64::from(CELLS)
        }
    };
    (0..CELLS).fold(f64::INFINITY, |least, k| {
        let p = arc.place((at(k), at(k + 1)));
        let q = point.to_array();
        let square = (0..3).fold(Iv::ZERO, |s, i| s + (p[i] - Iv::pt(q[i])).sqr());
        // NaN counts as no distance.
        let d = Num::sqrt(square).lo();
        if d >= 0.0 { least.min(d) } else { 0.0 }
    })
}

/// Integrals of a face on a spline surface with the outward normal, in
/// coordinates relative to `about`.
pub(super) fn terms(b: &Brep, face: usize, about: Vec3) -> Result<[f64; TERMS], MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let surface = carrier(b, f).ok_or(MeasureError::InvalidIndex)?;
    let loops = trace_loops(surface, &steps(b, f, face)?, TOLERANCE, aim(surface), false)
        .map_err(refused(face))?;
    let found = region_about(surface, &loops, false, about).map_err(refused(face))?;
    Ok(oriented(found, f.sense).map(Iv::mid))
}

/// Every integral but the area changes sign with the normal.
fn oriented(mut terms: Terms, sense: Sense) -> Terms {
    if sense == Sense::Reversed {
        for t in &mut terms[1..] {
            *t = -*t;
        }
    }
    terms
}

/// The shapes of the loops of a face on a spline surface.
pub(super) fn shapes(b: &Brep, face: usize) -> Option<Vec<LoopShape>> {
    let f = b.faces.get(face)?;
    let surface = carrier(b, f)?;
    let loops = trace_loops(
        surface,
        &steps(b, f, face).ok()?,
        TOLERANCE,
        aim(surface),
        false,
    )
    .ok()?;
    loops
        .iter()
        .map(|l| {
            Some(match l.turns {
                [0, 0] => LoopShape::Closed {
                    area: loop_area(surface, l).ok()?.mid(),
                },
                [axis, tube] => LoopShape::Winding { axis, tube },
            })
        })
        .collect()
}

/// Area of a surface without boundary.
pub(crate) fn whole_area(surface: &SplineSurface) -> Option<f64> {
    if !surface.is_closed() {
        return None;
    }
    region(surface, &[], false).ok().map(|t| t[0].mid())
}

/// Volume, area, centroid and inertia with certified bounds, for every class
/// of carriers.
///
/// The bounds account for the quadrature, for rounding, and for the distance
/// between the edges and the surfaces they bound: any boundary within that
/// distance gives measures inside them. A form far from the world origin is
/// measured from a point near it, and the bounds are as narrow there. They
/// cost from ten to some hundred times what [`super::mass_properties`] takes on spline
/// faces, most on doubly curved ones.
pub fn enclosed(b: &Brep) -> Result<EnclosedMass, MeasureError> {
    let about = super::reference(b);
    // Positions relative to `about` are formed once, on the stored data: in
    // an enclosure of `X / w − about` the distance would swamp the shape.
    let near = if about == Point3::default() {
        None
    } else {
        let back = Transform::translation(-about).and_then(|t| transform(b, &t));
        Some(back.map_err(|_| MeasureError::InvalidIndex)?)
    };
    let b = near.as_ref().unwrap_or(b);
    let mut sum = [Iv::ZERO; TERMS];
    for face in 0..b.faces.len() {
        for (s, t) in sum.iter_mut().zip(enclosed_face(b, face)?) {
            *s = *s + t;
        }
    }
    if near.is_some() {
        // The differences round at the scale of the form, and directions of
        // frames turn by rounding about their origins.
        let lever = lever(b);
        let size = b.vertices.iter().map(|v| v.point.norm());
        let size = size.fold(lever.1, f64::max);
        let slack = 16.0 * f64::EPSILON * (lever.0 + size) * size;
        sum = widen(sum, slack * b.faces.len() as f64, size);
    }
    let volume = sum[1];
    if volume.has_zero() || !volume.is_finite() {
        return Err(MeasureError::ZeroVolume);
    }
    let c: [Iv; 3] = core::array::from_fn(|k| sum[2 + k].div(volume));
    // The pairs are `xy, yz, zx`.
    let near: [[Iv; 3]; 3] = core::array::from_fn(|i| {
        core::array::from_fn(|j| match (i.min(j), i.max(j)) {
            (i, j) if i == j => sum[5 + i],
            (0, 1) => sum[8],
            (1, 2) => sum[9],
            _ => sum[10],
        })
    });
    let central = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            let part = if i == j { c[i].sqr() } else { c[i] * c[j] };
            near[i][j] - volume * part
        })
    });
    let o = about.to_array();
    Ok(EnclosedMass {
        about,
        volume,
        area: sum[0],
        centroid: core::array::from_fn(|k| {
            if o[k] == 0.0 {
                c[k]
            } else {
                c[k] + Iv::pt(o[k])
            }
        }),
        second_moments: near,
        inertia_about: inertia(&near),
        inertia_centroid: inertia(&central),
    })
}

/// `tr(S) 1 − S`.
fn inertia(s: &[[Iv; 3]; 3]) -> [[Iv; 3]; 3] {
    core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if i == j {
                s[(i + 1) % 3][(i + 1) % 3] + s[(i + 2) % 3][(i + 2) % 3]
            } else {
                -s[i][j]
            }
        })
    })
}

/// Largest distance of a carrier's frame from the origin, and a bound of the
/// size of the form from its curves and spline surfaces.
fn lever(b: &Brep) -> (f64, f64) {
    use crate::brep::BrepCurve;
    let mut far = 0.0_f64;
    let mut size = 0.0_f64;
    for s in &b.surfaces {
        match s {
            BrepSurface::Plane(s) => far = far.max(s.frame().origin().norm()),
            BrepSurface::Cylinder(s) => far = far.max(s.frame().origin().norm()),
            BrepSurface::Cone(s) => far = far.max(s.frame().origin().norm()),
            BrepSurface::Sphere(s) => size = size.max(s.frame().origin().norm() + s.radius()),
            BrepSurface::Torus(s) => {
                let r = s.major_radius() + s.minor_radius();
                size = size.max(s.frame().origin().norm() + r);
            }
            BrepSurface::Spline(_) => {}
        }
    }
    for c in &b.curves {
        match c {
            BrepCurve::Line(l) => far = far.max(l.origin().norm()),
            BrepCurve::Circle(c) => size = size.max(c.frame().origin().norm() + c.radius()),
            BrepCurve::Ellipse(e) => {
                size = size.max(e.frame().origin().norm() + e.major_radius());
            }
            BrepCurve::Intersection(_) | BrepCurve::Spline(_) => {}
        }
    }
    for s in &b.splines.surfaces {
        size = size.max(1.8 * s.reach());
    }
    for c in &b.splines.curves {
        size = size.max(1.8 * c.reach());
    }
    (far, size)
}

/// Integrals of one face about the world origin with the outward normal:
/// area, volume, first and second moments (the order of
/// [`crate::freeform::quad2`]).
pub fn enclosed_face(b: &Brep, face: usize) -> Result<Terms, MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let loops = steps(b, f, face)?;
    let surface = b
        .surfaces
        .get(f.surface.0)
        .ok_or(MeasureError::InvalidIndex)?;
    let found = match surface {
        BrepSurface::Plane(plane) => planar(plane.frame(), surface, &loops),
        BrepSurface::Spline(_) => {
            let surface = carrier(b, f).ok_or(MeasureError::InvalidIndex)?;
            trace_loops(surface, &loops, TOLERANCE, aim(surface), true)
                .and_then(|loops| region(surface, &loops, true))
        }
        _ => cover(surface, &loops).and_then(|cover| {
            let traced = trace_loops(&cover, &loops, TOLERANCE, aim(&cover), true)?;
            let found = region(&cover, &traced, true)?;
            // The copy differs from the carrier by rounding of its controls.
            let r = cover.reach();
            Ok(widen(found, 1e-14 * r * r, r))
        }),
    }
    .map_err(refused(face))?;
    Ok(oriented(found, f.sense))
}

/// The carrier of a face as a spline surface: itself, or an exact copy, up to
/// rounding, of the part that holds the face, with room around its loops.
pub(crate) fn carrier_sheet(b: &Brep, face: usize) -> Option<std::sync::Arc<SplineSurface>> {
    let f = b.faces.get(face)?;
    let surface = b.surfaces.get(f.surface.0)?;
    if let BrepSurface::Spline(handle) = surface {
        return b.splines.surface(*handle).cloned();
    }
    let loops = steps(b, f, face).ok()?;
    let made = if let BrepSurface::Plane(plane) = surface {
        let fr = plane.frame();
        let (x, y) = (
            heights(fr.origin(), fr.x(), &loops).ok()?,
            heights(fr.origin(), fr.y(), &loops).ok()?,
        );
        let at = |a: f64, b: f64| fr.origin() + fr.x() * a + fr.y() * b;
        let side = make::segment(at(x.0, y.0), at(x.1, y.0)).ok()?;
        make::extrusion(&side, fr.y() * (y.1 - y.0))
    } else {
        cover(surface, &loops)
    };
    made.ok().map(std::sync::Arc::new)
}

/// An exact spline copy, up to rounding, of the part of a curved analytic
/// carrier that holds the loops.
fn cover(surface: &BrepSurface, loops: &[Vec<Step>]) -> Result<SplineSurface, FreeformError> {
    let turn = (0.0, core::f64::consts::TAU);
    let line = |a: Point3, b: Point3| {
        NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![a, b], None)
            .map_err(|_| FreeformError::Invalid("carrier copy"))
            .and_then(SplineCurve::new)
    };
    let (frame, profile) = match surface {
        BrepSurface::Cylinder(s) => {
            let f = s.frame();
            let (lo, hi) = heights(f.origin(), f.z(), loops)?;
            let at = |h: f64| f.origin() + f.x() * s.radius() + f.z() * h;
            (f, line(at(lo), at(hi))?)
        }
        BrepSurface::Cone(s) => {
            let f = s.frame();
            let (lo, hi) = heights(f.origin(), f.z(), loops)?;
            let (sin, cos) = kcore::math::sincos(s.half_angle());
            let radius = |h: f64| s.radius() + h * sin / cos;
            if radius(lo) <= 0.0 {
                return Err(FreeformError::NotSupported("cone beyond its apex"));
            }
            let at = |h: f64| f.origin() + f.x() * radius(h) + f.z() * h;
            (f, line(at(lo), at(hi))?)
        }
        BrepSurface::Sphere(s) => {
            let (f, r) = (s.frame(), s.radius());
            let half = make::conic(
                f.origin(),
                f.z() * -r,
                f.x() * r,
                (0.0, core::f64::consts::PI),
            )?;
            (f, half)
        }
        BrepSurface::Torus(s) => {
            let (f, r) = (s.frame(), s.minor_radius());
            let centre = f.origin() + f.x() * s.major_radius();
            (f, make::conic(centre, f.x() * r, f.z() * r, turn)?)
        }
        BrepSurface::Plane(_) | BrepSurface::Spline(_) => {
            return Err(FreeformError::NotSupported("carrier copy"));
        }
    };
    let snap = 1e-12 * profile.reach().max(1.0);
    make::revolution(&profile, frame.origin(), frame.z(), turn, snap)
}

/// Range of the loops along an axis, with a margin.
fn heights(o: Point3, axis: Vec3, loops: &[Vec<Step>]) -> Result<(f64, f64), FreeformError> {
    const CELLS: usize = 16;
    let mut range: Option<Iv> = None;
    for step in loops.iter().flatten() {
        for span in step.arc.spans(step.range) {
            for i in 0..CELLS {
                let at = |i: usize| span.lo + (span.hi - span.lo) * i as f64 / CELLS as f64;
                let hi = if i + 1 == CELLS { span.hi } else { at(i + 1) };
                let p = step.arc.over(&span, Iv::new(at(i), hi))[0];
                let (o, a) = (o.to_array(), axis.to_array());
                let h = (0..3).fold(Iv::ZERO, |h, k| h + (p[k] - Iv::pt(o[k])) * Iv::pt(a[k]));
                range = Some(range.map_or(h, |r| r.hull(h)));
            }
        }
    }
    let range = range
        .filter(|r| r.is_finite())
        .ok_or(FreeformError::Invalid("face without loops"))?;
    let margin = 1e-3 * range.width() + 1e-6;
    Ok((range.lo() - margin, range.hi() + margin))
}

/// Signed area that closed loops in the plane `z = 0` enclose, positive
/// counter-clockwise, enclosed.
pub(crate) fn plane_area(loops: &[Vec<Step>]) -> Result<Iv, FreeformError> {
    let axis = |k: usize| core::array::from_fn(|i| Iv::pt(if i == k { 1.0 } else { 0.0 }));
    let (mut sum, mut reach) = (Iv::ZERO, 0.0);
    for step in loops.iter().flatten() {
        for span in step.arc.spans(step.range) {
            let part = boundary_moments(
                &step.arc,
                &span,
                [[Iv::ZERO; 3], axis(0), axis(1)],
                &mut reach,
            )?;
            sum = if step.forward {
                sum + part[0][0]
            } else {
                sum - part[0][0]
            };
        }
    }
    Ok(sum)
}

/// Integrals over a planar region from the moments of its boundary.
fn planar(
    frame: &kgeom::frame::Frame,
    surface: &BrepSurface,
    loops: &[Vec<Step>],
) -> Result<Terms, FreeformError> {
    let v = |p: Vec3| p.to_array().map(Iv::pt);
    let (x, y, z) = (v(frame.x()), v(frame.y()), v(frame.z()));
    // The point of the plane next to the origin is the chart's.
    let w = -frame.origin();
    let (a, b) = (Iv::pt(w.dot(frame.x())), Iv::pt(w.dot(frame.y())));
    let base = v(frame.origin());
    let o: [Iv; 3] = core::array::from_fn(|k| base[k] + x[k] * a + y[k] * b);
    let form = Form::of(surface).ok_or(FreeformError::Invalid("plane"))?;
    let mut m = [[Iv::ZERO; 4]; 4];
    let (mut slack, mut reach) = (0.0, 0.0_f64);
    for step in loops.iter().flatten() {
        let off = form
            .deviation(&step.arc, step.range, 1e-12)
            .filter(|d| *d <= TOLERANCE)
            .ok_or(FreeformError::Apart {
                distance: TOLERANCE,
            })?;
        slack += 2.0 * off * step.arc.speed(step.range) * (step.range.1 - step.range.0);
        for span in step.arc.spans(step.range) {
            let part = boundary_moments(&step.arc, &span, [o, x, y], &mut reach)?;
            for (row, part) in m.iter_mut().zip(part) {
                for (m, part) in row.iter_mut().zip(part) {
                    *m = if step.forward { *m + part } else { *m - part };
                }
            }
        }
    }
    let affine = |i: usize| [o[i], x[i], y[i]];
    let product = |forms: &[[Iv; 3]]| {
        // Coefficients of `u^a v^b` in the product of affine forms.
        let mut c = [[Iv::ZERO; 4]; 4];
        c[0][0] = Iv::pt(1.0);
        for f in forms {
            let mut next = [[Iv::ZERO; 4]; 4];
            for a in 0..3 {
                for b in 0..3 - a {
                    next[a][b] = next[a][b] + c[a][b] * f[0];
                    next[a + 1][b] = next[a + 1][b] + c[a][b] * f[1];
                    next[a][b + 1] = next[a][b + 1] + c[a][b] * f[2];
                }
            }
            c = next;
        }
        let mut sum = Iv::ZERO;
        for a in 0..4 {
            for b in 0..4 - a {
                sum = sum + c[a][b] * m[a][b];
            }
        }
        sum
    };
    let third = |x: Iv| x.div(Iv::pt(3.0));
    let half = |x: Iv| x.scale(0.5);
    let square = |i: usize, j: usize| product(&[affine(i), affine(i), affine(j)]);
    let flux = (0..3).fold(Iv::ZERO, |s, i| s + product(&[affine(i)]) * z[i]);
    let mut out = [Iv::ZERO; TERMS];
    out[0] = m[0][0];
    out[1] = third(flux);
    for i in 0..3 {
        out[2 + i] = half(product(&[affine(i), affine(i)]) * z[i]);
        out[5 + i] = third(square(i, i) * z[i]);
        out[8 + i] = half(square(i, (i + 1) % 3) * z[i]);
    }
    // The reach so far is from the chart's origin; the stored frame is
    // orthonormal up to rounding.
    let reach = reach + o.iter().fold(0.0_f64, |m, x| m.max(x.mag()));
    Ok(widen(out, slack + 1e-14 * reach * reach, reach))
}

/// `∫ u^{a+1}/(a+1) v^b dv` along one analytic span, `a + b ≤ 3`: Taylor
/// polynomials about the middle of cells with the last coefficient enclosed.
fn boundary_moments(
    arc: &Arc,
    span: &Span,
    [o, x, y]: [[Iv; 3]; 3],
    reach: &mut f64,
) -> Result<[[Iv; 4]; 4], FreeformError> {
    const N: usize = 12;
    const CELLS: usize = 20_000;
    let mut sum = [[Iv::ZERO; 4]; 4];
    let mut stack = vec![(span.lo, span.hi)];
    let mut cells = 0;
    while let Some((a, b)) = stack.pop() {
        cells += 1;
        let middle = 0.5 * (a + b);
        if cells > CELLS || !(a < middle && middle < b) {
            return Err(FreeformError::Limit("planar face integral"));
        }
        let low = (Iv::pt(a) - Iv::pt(middle)).div(Iv::pt(b) - Iv::pt(middle));
        let forms = |t: Iv| -> [[Jet<Iv, N>; 4]; 4] {
            let p = arc.about::<N>(span, middle, b, Jet::var(t));
            let along = |axis: &[Iv; 3]| {
                (0..3).fold(Jet::cst(Iv::ZERO), |s, k| {
                    s + p[k].add_s(-o[k]).mul_s(axis[k])
                })
            };
            let (u, v) = (along(&x), along(&y));
            // `dv/dt` loses one order: the top coefficient is not used.
            let mut rate = Jet::cst(Iv::ZERO);
            for k in 0..N - 1 {
                rate.c[k] = v.c[k + 1].scale((k + 1) as f64);
            }
            let mut out = [[Jet::cst(Iv::ZERO); 4]; 4];
            let mut power = u * rate;
            for (i, row) in out.iter_mut().enumerate() {
                let mut term = power.mul_s(Iv::pt(1.0).div(Iv::pt((i + 1) as f64)));
                for slot in row.iter_mut().take(4 - i) {
                    *slot = term;
                    term = term * v;
                }
                power = power * u;
            }
            out
        };
        let place = arc.about::<2>(span, middle, b, Jet::var(low.hull(Iv::pt(1.0))));
        let size = (0..3).fold(0.0_f64, |m, k| m.max((place[k].c[0] - o[k]).mag()));
        *reach = reach.max(size);
        let (centre, whole) = (forms(Iv::ZERO), forms(low.hull(Iv::pt(1.0))));
        let mut part = [[Iv::ZERO; 4]; 4];
        let mut rest = 0.0_f64;
        for i in 0..4 {
            for j in 0..4 - i {
                let mut power = [Iv::pt(1.0), low];
                for k in 0..N - 1 {
                    // ∫ x^k over [low, 1].
                    let weight = (power[0] - power[1]).div(Iv::pt((k + 1) as f64));
                    power[1] = power[1] * low;
                    let c = if k + 2 == N {
                        whole[i][j].c[k]
                    } else {
                        centre[i][j].c[k]
                    };
                    if k + 2 == N {
                        let bound = c.mag() * 2.01 / (k + 1) as f64;
                        part[i][j] = part[i][j].inflate(bound);
                        rest = rest.max(bound / (0..i + j + 2).fold(1.0, |p, _| p * size.max(1.0)));
                    } else {
                        part[i][j] = part[i][j] + c * weight;
                    }
                }
            }
        }
        if rest <= 1e-14 {
            for (row, part) in sum.iter_mut().zip(part) {
                for (s, p) in row.iter_mut().zip(part) {
                    *s = *s + p;
                }
            }
        } else {
            stack.push((middle, b));
            stack.push((a, middle));
        }
    }
    Ok(sum)
}
