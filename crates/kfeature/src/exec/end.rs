//! Where an extrusion ends when a body or a face says so.

use kernel::{Frame, PlanarRegion, Point3, RegionSegment, Vec3};

use super::split::half_space;
use super::{BuiltBody, Context, combine};
use crate::failure::{FeatureFailure, InputError};
use crate::feature::{BooleanOp, FaceRef, FeatureId, Placement, PlacementBase};
use crate::geom::tolerance;
use crate::naming::FaceRole;

/// Directions within this of each other are parallel.
const PARALLEL: f64 = 1e-9;
/// Fraction of its height by which a prism is built past the plane that
/// cuts it off.
const MARGIN: f64 = 0.25;

/// An end plane at an angle to the profile plane.
#[derive(Clone, Copy)]
pub(super) struct Slant {
    point: Point3,
    normal: Vec3,
    /// Distance past the face.
    past: f64,
}

/// The end of an extrusion up to a face.
pub(super) enum End {
    /// At this height over the profile plane.
    Height(f64),
    Slanted(Slant),
}

/// Where the plane of `face` ends an extrusion off `plane`, `past` beyond
/// it.
pub(super) fn up_to_face(
    ctx: &Context<'_>,
    plane: Frame,
    face: &FaceRef,
    past: f64,
) -> Result<End, FeatureFailure> {
    let face = ctx.frame(&Placement::on(PlacementBase::OnFace(face.clone())))?;
    let (point, normal) = (face.origin(), face.z());
    if plane.z().dot(normal).abs() <= PARALLEL {
        return Err(InputError::EndFaceAlongExtrusion.into());
    }
    if plane.z().cross(normal).norm() > PARALLEL {
        return Ok(End::Slanted(Slant {
            point,
            normal,
            past,
        }));
    }
    let height = (point - plane.origin()).dot(plane.z());
    let end = height + past * height.signum();
    if height.abs() <= tolerance(point.norm().max(plane.origin().norm())) || end * height <= 0.0 {
        return Err(InputError::EndFaceMeetsProfile.into());
    }
    Ok(End::Height(end))
}

impl Slant {
    /// Signed height past which a prism over `regions` (in the coordinates
    /// of `plane`) has to be built for the end to go all the way across it,
    /// and the end plane, its normal away from the profile.
    pub(super) fn over(
        &self,
        plane: Frame,
        regions: &[PlanarRegion],
    ) -> Result<(f64, Frame), FeatureFailure> {
        let meets = || FeatureFailure::from(InputError::EndFaceMeetsProfile);
        let steep = plane.z().dot(self.normal);
        let slope = [
            -plane.x().dot(self.normal) / steep,
            -plane.y().dot(self.normal) / steep,
        ];
        let middle = (self.point - plane.origin()).dot(self.normal) / steep;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for region in regions {
            let (from, to) = extremes(region.outer(), slope);
            (lo, hi) = (lo.min(middle + from), hi.max(middle + to));
        }
        let tol = tolerance(self.point.norm().max(plane.origin().norm()));
        let up = if lo > tol {
            1.0
        } else if hi < -tol {
            -1.0
        } else {
            return Err(meets());
        };
        let away = self.normal * (up * steep.signum());
        let shift = self.past * up / steep.abs();
        let (near, far) = if up > 0.0 { (lo, hi) } else { (hi, lo) };
        if (near + shift) * up <= tol {
            return Err(meets());
        }
        let end = Frame::new(self.point + away * self.past, away, plane.z().cross(away))
            .map_err(|_| FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
        // Near the profile, where the numbers are small.
        let at = end.origin() - plane.origin();
        let end = end.with_origin(plane.origin() + away * at.dot(away));
        Ok(((far + shift) * (1.0 + MARGIN), end))
    }
}

/// Cut `prism` off at the end plane; the cut is its far cap.
pub(super) fn cut_off(
    ctx: &mut Context<'_>,
    prism: &BuiltBody,
    end: Frame,
    (feature, instance): (FeatureId, u32),
) -> Result<BuiltBody, FeatureFailure> {
    let source = (feature, instance);
    let beyond = half_space(ctx, &prism.body, end, FaceRole::CapEnd, source)?.ok_or(
        FeatureFailure::InvalidInput(InputError::EndFaceMeetsProfile),
    )?;
    let consumed = [&prism.body, &beyond.body];
    let op = BooleanOp::Subtract;
    let mut left = combine(ctx, op, prism, &beyond, instance, &consumed)?;
    match (left.pop(), left.len()) {
        (Some(body), 0) => Ok(body),
        _ => Err(FeatureFailure::UnrecognizedOutcome("boolean_bodies")),
    }
}

/// Least and greatest value of `slope · p` on a closed outline.
fn extremes(outline: &[RegionSegment], slope: [f64; 2]) -> (f64, f64) {
    let steepness = (slope[0] * slope[0] + slope[1] * slope[1]).sqrt();
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    let mut include = |x: f64, y: f64| {
        let value = slope[0] * x + slope[1] * y;
        range = (range.0.min(value), range.1.max(value));
    };
    let end = |segment: &RegionSegment| match *segment {
        RegionSegment::Line { to } | RegionSegment::Arc { to, .. } => Some(to),
        _ => None,
    };
    let mut from = outline.last().and_then(end);
    for segment in outline {
        let to = end(segment);
        if let Some(to) = to {
            include(to.x, to.y);
        }
        let (center, radius, sweep) = match *segment {
            RegionSegment::Circle { center, radius } => (center, radius, None),
            RegionSegment::Arc { to, center, ccw } => {
                let a = from.unwrap_or(to) - center;
                (center, a.norm(), Some((a, to - center, ccw)))
            }
            _ => {
                from = to;
                continue;
            }
        };
        for side in [1.0, -1.0] {
            let way = [
                side * radius * slope[0] / steepness,
                side * radius * slope[1] / steepness,
            ];
            // Whether going round from the start meets `way` before the end.
            let on = sweep.is_none_or(|(a, b, ccw)| {
                let turn = |x: f64, y: f64| {
                    let angle = kcore::math::atan2(a.x * y - a.y * x, a.x * x + a.y * y);
                    let angle = if ccw { angle } else { -angle };
                    angle.rem_euclid(2.0 * core::f64::consts::PI)
                };
                turn(way[0], way[1]) <= turn(b.x, b.y)
            });
            if on {
                include(center.x + way[0], center.y + way[1]);
            }
        }
        from = to;
    }
    range
}
