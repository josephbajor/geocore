//! Where an extrusion ends when a body or a face says so.

use kernel::{Frame, PlanarRegion, Point2, Point3, RegionSegment, Vec3};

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

/// Bounds of `slope · p` on a closed outline, tight but on splines: those
/// lie in the hull of their control points.
fn extremes(outline: &[RegionSegment], slope: [f64; 2]) -> (f64, f64) {
    let along = |v: Point2| slope[0] * v.x + slope[1] * v.y;
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    let mut include = |value: f64| range = (range.0.min(value), range.1.max(value));
    let mut from = outline.last().and_then(RegionSegment::end);
    for segment in outline {
        let to = segment.end();
        to.map(along).into_iter().for_each(&mut include);
        let across = |axis: Point2, other: f64| {
            let length = axis.norm();
            [axis, Point2::new(-axis.y, axis.x) * (other / length)]
        };
        // The centre, two perpendicular semi-axes, and the part gone round.
        let (center, axes, sweep) = match *segment {
            RegionSegment::Circle { center, radius } => {
                (center, across(Point2::new(radius, 0.0), radius), None)
            }
            RegionSegment::Arc { to, center, ccw } => {
                let a = from.unwrap_or(to) - center;
                (center, across(a, a.norm()), Some((to, ccw)))
            }
            RegionSegment::Ellipse {
                center,
                axis,
                other,
            } => (center, across(axis, other), None),
            RegionSegment::EllipticArc {
                to,
                center,
                axis,
                other,
                ccw,
            } => (center, across(axis, other), Some((to, ccw))),
            RegionSegment::Spline { ref points, .. }
            | RegionSegment::ClosedSpline { ref points, .. } => {
                points.iter().copied().map(along).for_each(&mut include);
                from = to;
                continue;
            }
            _ => {
                from = to;
                continue;
            }
        };
        // `center + x cos t + y sin t` is extreme at the angle of
        // `(slope · x, slope · y)` and opposite it.
        let [x, y] = axes;
        let angle = |c: f64, s: f64| kcore::math::atan2(s, c);
        let at = |p: Point2| {
            let d = p - center;
            angle(d.dot(x) / x.dot(x), d.dot(y) / y.dot(y))
        };
        let (c, s) = (along(x), along(y));
        let reach = (c * c + s * s).sqrt();
        for side in [1.0, -1.0] {
            // Whether going round from the start meets it before the end.
            let on = sweep.is_none_or(|(to, ccw)| {
                let start = at(from.unwrap_or(to));
                let turn = |t: f64| {
                    let turn = if ccw { t - start } else { start - t };
                    turn.rem_euclid(2.0 * core::f64::consts::PI)
                };
                turn(angle(side * c, side * s)) <= turn(at(to))
            });
            if on {
                include(along(center) + side * reach);
            }
        }
        from = to;
    }
    range
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reach(outline: &[RegionSegment], slope: [f64; 2]) -> [f64; 2] {
        let (lo, hi) = extremes(outline, slope);
        [lo, hi]
    }

    fn near(found: [f64; 2], expected: [f64; 2]) {
        for (a, b) in found.into_iter().zip(expected) {
            assert!((a - b).abs() < 1e-14, "{found:?} {expected:?}");
        }
    }

    #[test]
    fn extremes_of_conic_and_spline_outlines() {
        let center = Point2::new(1.0, 0.0);
        let axis = Point2::new(3.0, 0.0);
        let whole = [RegionSegment::Ellipse {
            center,
            axis,
            other: 2.0,
        }];
        near(reach(&whole, [0.0, 1.0]), [-2.0, 2.0]);
        let root = 13.0_f64.sqrt();
        near(reach(&whole, [1.0, 1.0]), [1.0 - root, 1.0 + root]);
        // From the right end to the left one, over the top or underneath.
        for (ccw, expected) in [(true, [0.0, 2.0]), (false, [-2.0, 0.0])] {
            let half = [
                RegionSegment::EllipticArc {
                    to: Point2::new(-2.0, 0.0),
                    center,
                    axis,
                    other: 2.0,
                    ccw,
                },
                RegionSegment::Line {
                    to: Point2::new(4.0, 0.0),
                },
            ];
            near(reach(&half, [0.0, 1.0]), expected);
        }
        let arc = [
            RegionSegment::Arc {
                to: Point2::new(0.0, 1.0),
                center: Point2::new(0.0, 0.0),
                ccw: true,
            },
            RegionSegment::Line {
                to: Point2::new(1.0, 0.0),
            },
        ];
        near(reach(&arc, [1.0, 1.0]), [1.0, 2.0_f64.sqrt()]);
        // The hull of the control points bounds the spline.
        let spline = [
            RegionSegment::Line {
                to: Point2::new(0.0, 0.0),
            },
            RegionSegment::Spline {
                degree: 2,
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                points: vec![Point2::new(1.0, 5.0), Point2::new(2.0, 0.0)],
                weights: None,
            },
        ];
        near(reach(&spline, [0.0, 1.0]), [0.0, 5.0]);
    }
}
