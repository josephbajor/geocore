//! Bands along open sketch paths, as regions whose boundary segments know
//! what of the path they follow.

use kernel::{PlanarRegion, Point2, RegionSegment};
use ksketch::{PROFILE_TOLERANCE, ProfileSource, Sketch};

use super::Context;
use super::layout::sketch_points;
use super::region::solved_sketch;
use crate::failure::{FeatureFailure, InputError};
use crate::feature::PathProfile;
use crate::geom::tolerance;
use crate::naming::FaceRole;
use crate::naming::classify::ClassifyError;
use crate::naming::generated::SegmentRoles;

/// One segment of a path in the direction it is run through.
#[derive(Clone, Copy)]
struct Leg {
    source: ProfileSource,
    from: Point2,
    to: Point2,
    /// Centre and sense of an arc.
    arc: Option<(Point2, bool)>,
}

impl Leg {
    fn reversed(self) -> Leg {
        Leg {
            from: self.to,
            to: self.from,
            arc: self.arc.map(|(centre, ccw)| (centre, !ccw)),
            ..self
        }
    }

    fn segment(&self) -> RegionSegment {
        let to = self.to;
        match self.arc {
            None => RegionSegment::Line { to },
            Some((center, ccw)) => RegionSegment::Arc { to, center, ccw },
        }
    }

    /// The side of the leg on which the boundary stretch from `a` to `b`
    /// runs `half` away from it, if it does: `Some(true)` on the right.
    fn side(&self, a: Point2, b: Point2, round: Option<Point2>, half: f64) -> Option<bool> {
        let tol = tolerance(size([self.from, self.to, a, b]) + half);
        match (self.arc, round) {
            (None, None) => {
                let way = self.to - self.from;
                let length = way.norm();
                let middle = Point2::new((a.x + b.x) / 2.0, (a.y + b.y) / 2.0) - self.from;
                let off = |p: Point2| {
                    let v = p - self.from;
                    (way.x * v.y - way.y * v.x) / length
                };
                let along = way.dot(middle) / length;
                let (off_a, off_b) = (off(a), off(b));
                ((off_a - off_b).abs() <= tol
                    && (off_a.abs() - half).abs() <= tol
                    && along >= -tol
                    && along <= length + tol)
                    .then_some(off_a < 0.0)
            }
            (Some((centre, ccw)), Some(round)) if (round - centre).norm() <= tol => {
                let radius = (self.from - centre).norm();
                let grown = (a - centre).norm() - radius;
                // Outside a counter-clockwise arc is its right.
                ((grown.abs() - half).abs() <= tol).then_some((grown > 0.0) == ccw)
            }
            _ => None,
        }
    }
}

/// Largest coordinate.
fn size(points: [Point2; 4]) -> f64 {
    (points.iter()).fold(0.0, |m, p| p.x.abs().max(p.y.abs()).max(m))
}

fn near(a: Point2, b: Point2) -> bool {
    let scale = size([a, a, b, b]).max(1.0);
    (a - b).norm() <= PROFILE_TOLERANCE * scale
}

/// The segments of the path, each turned to continue the one before.
fn legs(ctx: &Context<'_>, profile: &PathProfile) -> Result<Vec<Leg>, FeatureFailure> {
    let sketch: &Sketch = &solved_sketch(ctx, profile.sketch)?.sketch;
    let mut legs = Vec::with_capacity(profile.path.len());
    for &source in &profile.path {
        let missing = |_| FeatureFailure::from(InputError::NotAPathSegment(Some(source)));
        let (points, ccw) = match source {
            ProfileSource::Line(id) => {
                let line = sketch.line(id).map_err(missing)?;
                (vec![line.start, line.end], None)
            }
            ProfileSource::Arc(id) => {
                let arc = sketch.arc(id).map_err(missing)?;
                (vec![arc.start, arc.end, arc.center], Some(true))
            }
            _ => return Err(InputError::NotAPathSegment(Some(source)).into()),
        };
        let at: Vec<Point2> = (sketch_points(ctx, profile.sketch, &points)?.into_iter())
            .map(|(_, [x, y])| Point2::new(x, y))
            .collect();
        let [from, to, ref centre @ ..] = at[..] else {
            return Err(InputError::NotAPathSegment(Some(source)).into());
        };
        let arc = centre.first().copied().zip(ccw);
        legs.push(Leg {
            source,
            from,
            to,
            arc,
        });
    }
    if let [first, second, ..] = legs.as_mut_slice()
        && !near(first.to, second.from)
        && !near(first.to, second.to)
    {
        *first = first.reversed();
    }
    let mut end = legs.first().map(|leg| leg.to);
    for leg in legs.iter_mut().skip(1) {
        let last = end.unwrap_or(leg.from);
        if !near(last, leg.from) {
            *leg = leg.reversed();
        }
        if !near(last, leg.from) {
            return Err(InputError::PathNotConnected(leg.source).into());
        }
        end = Some(leg.to);
    }
    Ok(legs)
}

/// The band along the path: one region, with the roles of its boundary.
pub(super) fn band(
    ctx: &Context<'_>,
    profile: &PathProfile,
) -> Result<Vec<(PlanarRegion, SegmentRoles)>, FeatureFailure> {
    let legs = legs(ctx, profile)?;
    let half = ctx.positive(&profile.thickness, "path thickness")? / 2.0;
    let Some(first) = legs.first() else {
        return Err(InputError::NotAPathSegment(None).into());
    };
    let path: Vec<RegionSegment> = legs.iter().map(Leg::segment).collect();
    let regions = PlanarRegion::stroke(first.from, &path, half).map_err(|fault| {
        FeatureFailure::SweepRefused {
            profile: 0,
            refusal: kernel::SolidRefusal::InvalidRegion(fault),
        }
    })?;
    (regions.into_iter())
        .map(|region| {
            let roles = std::iter::once(region.outer())
                .chain(region.holes().iter().map(Vec::as_slice))
                .map(|boundary| roles(&legs, boundary, half))
                .collect::<Result<_, _>>()?;
            Ok((region, roles))
        })
        .collect()
}

/// What every segment of a boundary loop follows.
fn roles(
    legs: &[Leg],
    boundary: &[RegionSegment],
    half: f64,
) -> Result<Vec<FaceRole>, ClassifyError> {
    let end = |segment: &RegionSegment| match *segment {
        RegionSegment::Line { to } | RegionSegment::Arc { to, .. } => to,
        RegionSegment::Circle { center, radius } => Point2::new(center.x + radius, center.y),
        _ => Point2::new(f64::NAN, f64::NAN),
    };
    let mut from = boundary.last().map(end).unwrap_or_default();
    let mut out = Vec::with_capacity(boundary.len());
    for (index, segment) in boundary.iter().enumerate() {
        let to = end(segment);
        let round = match *segment {
            RegionSegment::Arc { center, .. } | RegionSegment::Circle { center, .. } => {
                Some(center)
            }
            _ => None,
        };
        let along = legs.iter().find_map(|leg| {
            let right = leg.side(from, to, round, half)?;
            let along = leg.source;
            Some(FaceRole::PathSide { along, right })
        });
        let tol = tolerance(size([from, to, to, to]) + half);
        // Round an end or a corner of the path.
        let about = |p: Point2| {
            round.is_some_and(|c| (c - p).norm() <= tol) && ((to - p).norm() - half).abs() <= tol
        };
        let turned = || match (legs.first(), legs.last()) {
            (Some(first), _) if about(first.from) => Some(FaceRole::PathEnd { last: false }),
            (_, Some(last)) if about(last.to) => Some(FaceRole::PathEnd { last: true }),
            _ => (legs.iter())
                .find(|leg| about(leg.to))
                .map(|leg| FaceRole::PathCorner(leg.source)),
        };
        let role = along.or_else(turned);
        out.push(role.ok_or(ClassifyError::Unmatched { face: index })?);
        from = to;
    }
    Ok(out)
}
