//! Where a face is measured from: the reference point of the integrals and
//! the chart of its carrier, both kept near the boundary.
//!
//! The boundary integrals are sums of products of up to five lengths.
//! Measured from a point far away for the size of the form those products
//! are large and cancel, and the result keeps the rounding of their size.
//! The integrals of a closed shell do not depend on the reference point,
//! and the integrals of a face do not depend on where along its axis (or in
//! its plane) the carrier's frame stands, so both are moved near the
//! boundary first and the totals are carried to the world origin in closed
//! form ([`super::mass_properties`]).

use super::revolved::Meridian;
use super::{Path, Use};
use crate::brep::{Brep, BrepSurface, EdgeSpan, FaceIx};
use crate::geom::Fr;
use kcore::math::sincos;
use kgeom::frame::Frame;
use kgeom::surface::Cone;
use kgeom::vec::Vec3;

/// A reference this many times nearer than the form's (or boundary's) size
/// costs a few digits at most; it is then left where it is.
const NEAR: f64 = 16.0;

/// Parameter intervals of the samples that size a curved edge.
const SPREAD: u32 = 4;

/// The reference point for the integrals over `faces`: the world origin, or
/// the middle of the faces' boundary when that lies far from the origin for
/// its size.
pub(super) fn reference(b: &Brep, faces: impl Iterator<Item = FaceIx>) -> Vec3 {
    let mut bounds: Option<(Vec3, Vec3)> = None;
    let mut cover = |p: Vec3| {
        let (lo, hi) = bounds.unwrap_or((p, p));
        bounds = Some((
            Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        ));
    };
    for face in faces.filter_map(|face| b.faces.get(face.0)) {
        if face.loops.is_empty() {
            let (centre, r) = match b.surfaces.get(face.surface.0) {
                Some(BrepSurface::Sphere(s)) => (s.frame().origin(), s.radius()),
                Some(BrepSurface::Torus(t)) => {
                    (t.frame().origin(), t.major_radius() + t.minor_radius())
                }
                Some(BrepSurface::Spline(handle)) => {
                    let poles = b.splines.surface(*handle);
                    for point in poles.iter().flat_map(|s| s.nurbs().points()) {
                        cover(*point);
                    }
                    continue;
                }
                _ => continue,
            };
            cover(centre - Vec3::new(r, r, r));
            cover(centre + Vec3::new(r, r, r));
        }
        for use_ in face.loops.iter().flat_map(|l| &l.uses) {
            let Some(edge) = b.edges.get(use_.edge.0) else {
                continue;
            };
            match edge.span {
                EdgeSpan::Bounded { vertices, .. } => {
                    for vertex in vertices.iter().filter_map(|v| b.vertices.get(v.0)) {
                        cover(vertex.point);
                    }
                }
                EdgeSpan::Ring => {
                    let Some(curve) = b.curves.get(edge.curve.0) else {
                        continue;
                    };
                    let period = curve.period().unwrap_or(0.0);
                    for k in 0..SPREAD {
                        cover(b.curve_point(edge.curve, period * f64::from(k) / f64::from(SPREAD)));
                    }
                }
            }
        }
    }
    let Some((lo, hi)) = bounds else {
        return Vec3::default();
    };
    let middle = (lo + hi) * 0.5;
    if middle.norm() > NEAR * (hi - lo).norm() && crate::geom::finite3(middle) {
        middle
    } else {
        Vec3::default()
    }
}

/// The chart of a carrier: its frame, and its meridian unless it is a
/// plane. Coordinates are relative to `about`, as those of `loops` are.
/// `None` for a spline, which [`super::freeform`] measures.
pub(super) fn chart(
    surface: &BrepSurface,
    about: Vec3,
    loops: &[Vec<Use>],
) -> Option<(Fr, Option<Meridian>)> {
    let local = |frame: &Frame| {
        let mut fr = Fr::of(frame);
        fr.o -= about;
        fr
    };
    let (mut fr, meridian) = match surface {
        BrepSurface::Plane(plane) => (local(plane.frame()), None),
        BrepSurface::Cylinder(cylinder) => (
            local(cylinder.frame()),
            Some(Meridian::Cylinder {
                radius: cylinder.radius(),
            }),
        ),
        BrepSurface::Cone(cone) => {
            let (sin, cos) = sincos(cone.half_angle());
            let radius = cone.radius();
            (
                near_nappe(cone, local(cone.frame()), about, loops),
                Some(Meridian::Cone { radius, sin, cos }),
            )
        }
        BrepSurface::Sphere(sphere) => (
            local(sphere.frame()),
            Some(Meridian::Sphere {
                radius: sphere.radius(),
            }),
        ),
        BrepSurface::Torus(torus) => (
            local(torus.frame()),
            Some(Meridian::Torus {
                major: torus.major_radius(),
                minor: torus.minor_radius(),
            }),
        ),
        BrepSurface::Spline(_) => return None,
    };
    // Slide the frame along its plane or axis to the boundary.
    let Some((first, size)) = spread(loops) else {
        return Some((fr, meridian));
    };
    let at = fr.local(first);
    match meridian {
        None if (at.x * at.x + at.y * at.y).sqrt() > NEAR * size => {
            fr.o += fr.x * at.x + fr.y * at.y
        }
        Some(Meridian::Cylinder { .. }) if at.z.abs() > NEAR * size => fr.o += fr.z * at.z,
        Some(Meridian::Cone { radius, sin, cos }) if at.z.abs() > NEAR * size => {
            let moved = radius + at.z / cos * sin;
            if moved > 0.0 {
                fr.o += fr.z * at.z;
                let radius = moved;
                return Some((fr, Some(Meridian::Cone { radius, sin, cos })));
            }
        }
        _ => {}
    }
    Some((fr, meridian))
}

/// A boundary point and the largest distance of a sampled one from it.
fn spread(loops: &[Vec<Use>]) -> Option<(Vec3, f64)> {
    let (path, start, _) = loops.iter().flatten().next()?;
    let first = path.eval(*start);
    let mut size = 0.0_f64;
    for (path, ts, te) in loops.iter().flatten() {
        let steps = if matches!(path, Path::Line { .. }) {
            1
        } else {
            SPREAD
        };
        for k in 0..=steps {
            let t = ts + (te - ts) * f64::from(k) / f64::from(steps);
            size = size.max((path.eval(t) - first).norm());
        }
    }
    Some((first, size))
}

/// The cone's frame `fr`, turned so that the face bounded by `loops` lies on
/// the nappe its chart covers. A cone carrier is the whole double cone and a
/// face may lie on either nappe; the natural normal points away from the
/// axis on both, so the mirrored frame (origin reflected through the apex,
/// axis reversed) keeps the face's sense.
fn near_nappe(cone: &Cone, fr: Fr, about: Vec3, loops: &[Vec<Use>]) -> Fr {
    let apex = cone.apex() - about;
    // The edge ends tell the nappe; one at the apex itself does not.
    let heights = loops
        .iter()
        .flatten()
        .flat_map(|(path, ts, te)| [*ts, 0.5 * (ts + te)].map(|t| (path.eval(t) - apex).dot(fr.z)));
    let farthest = heights.fold(0.0_f64, |far, h| if h.abs() > far.abs() { h } else { far });
    if farthest >= 0.0 {
        return fr;
    }
    Fr {
        o: apex + (apex - fr.o),
        x: fr.x,
        y: -fr.y,
        z: -fr.z,
    }
}
