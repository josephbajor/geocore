//! Evaluated pattern layouts and sketch points.

use std::collections::{BTreeMap, BTreeSet};

use kernel::{Frame, Point3, Vec3};
use ksketch::PointId;

use super::Context;
use super::region::solved_sketch;
use crate::MAX_PATTERN_COUNT;
use crate::failure::{FeatureFailure, InputError};
use crate::feature::{FeatureId, FeatureKind, PatternLayout};
use crate::geom::Rigid;
use crate::sketch::{ConstraintRule, position};

/// Where one instance is, relative to the seed.
#[derive(Clone, Copy)]
pub(super) enum Shift {
    /// Translated along a unit direction.
    Along { direction: Vec3, distance: f64 },
    /// Rotated about a unit axis.
    About {
        origin: Point3,
        axis: Vec3,
        angle: f64,
    },
}

impl Shift {
    pub(super) fn motion(self) -> Rigid {
        match self {
            Shift::Along {
                direction,
                distance,
            } => Rigid::translation(direction * distance),
            Shift::About {
                origin,
                axis,
                angle,
            } => Rigid::rotation(origin, axis, angle),
        }
    }
}

/// The instances of a layout other than the seed.
pub(super) struct Instances {
    /// Number and place of each, in ascending order of the numbers for the
    /// layouts that count, and in the order of the points for the others.
    pub all: Vec<(u32, Shift)>,
    /// Whether the seed and they follow each other at equal steps.
    pub even: bool,
}

/// Evaluate a layout.
pub(super) fn instances(
    ctx: &Context<'_>,
    layout: &PatternLayout,
) -> Result<Instances, FeatureFailure> {
    let mut all: Vec<(u32, Shift)> = Vec::new();
    let mut even = true;
    match layout.full() {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => {
            let direction = ctx.direction(direction, "pattern direction")?;
            let spacing = ctx.eval(spacing)?;
            all.extend((1..ctx.count(count)?).map(|i| {
                let distance = f64::from(i) * spacing;
                (
                    i,
                    Shift::Along {
                        direction,
                        distance,
                    },
                )
            }));
        }
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => {
            let origin = ctx.vec3(axis_origin)?;
            let axis = ctx.direction(axis_direction, "pattern axis")?;
            let step = ctx.eval(angle_step)?;
            all.extend((1..ctx.count(count)?).map(|i| {
                let angle = f64::from(i) * step;
                (
                    i,
                    Shift::About {
                        origin,
                        axis,
                        angle,
                    },
                )
            }));
        }
        PatternLayout::Grid {
            directions: [u, v],
            spacings: [du, dv],
            counts: [nu, nv],
        } => {
            let u = ctx.direction(u, "pattern direction")? * ctx.eval(du)?;
            let v = ctx.direction(v, "pattern direction")? * ctx.eval(dv)?;
            let (nu, nv) = (ctx.count(nu)?, ctx.count(nv)?);
            let total = u64::from(nu) * u64::from(nv);
            if total > u64::from(MAX_PATTERN_COUNT) {
                return Err(InputError::TooManyInstances(total).into());
            }
            even = false;
            for (i, j) in (0..nv).flat_map(|j| (0..nu).map(move |i| (i, j))).skip(1) {
                let by = u * f64::from(i) + v * f64::from(j);
                all.push((i + MAX_PATTERN_COUNT * j, along(by)?));
            }
        }
        PatternLayout::SketchPoints {
            sketch,
            points,
            count,
        } => {
            let count = match count {
                Some(count) => ctx.count(count)?,
                None => u32::try_from(points.len()).unwrap_or(u32::MAX),
            };
            let used = usize::try_from(count).ok().and_then(|n| points.get(..n));
            let Some(used) = used.filter(|used| !used.is_empty()) else {
                let points = points.len();
                return Err(InputError::TooFewPoints { count, points }.into());
            };
            if count > MAX_PATTERN_COUNT {
                return Err(InputError::TooManyInstances(count.into()).into());
            }
            even = false;
            let frame = solved_sketch(ctx, *sketch)?.frame;
            let mut places = sketch_points(ctx, *sketch, used)?.into_iter();
            let (_, first) = places.next().unwrap_or((used[0], [0.0; 2]));
            for (point, at) in places {
                let by = frame.x() * (at[0] - first[0]) + frame.y() * (at[1] - first[1]);
                all.push((point.raw() + 1, along(by)?));
            }
        }
        // `full` looks through these.
        PatternLayout::Skipping { .. } => {}
    }
    let skipped: BTreeSet<u32> = layout.skipped().into_iter().collect();
    if skipped.contains(&0) {
        return Err(InputError::SeedSkipped.into());
    }
    let before = all.len();
    all.retain(|(number, _)| !skipped.contains(number));
    even &= all.len() == before;
    Ok(Instances { all, even })
}

/// The translation `by`, which may not be nothing: the instance would lie
/// on the seed.
fn along(by: Vec3) -> Result<Shift, FeatureFailure> {
    let direction = by
        .normalized()
        .ok_or(InputError::DegenerateDirection("way to a pattern instance"))?;
    Ok(Shift::Along {
        direction,
        distance: by.norm(),
    })
}

/// Places of the points of a solved sketch, in its own coordinates.
pub(super) fn sketch_points(
    ctx: &Context<'_>,
    sketch: FeatureId,
    points: &[PointId],
) -> Result<Vec<(PointId, [f64; 2])>, FeatureFailure> {
    let solved = solved_sketch(ctx, sketch)?;
    let rule = match ctx.document.feature(sketch).map(|feature| &feature.kind) {
        Some(FeatureKind::Sketch(def)) => def.rule,
        _ => ConstraintRule::default(),
    };
    let mut seen = BTreeMap::new();
    let mut out = Vec::with_capacity(points.len());
    for &point in points {
        if seen.insert(point, ()).is_some() {
            return Err(InputError::RepeatedPoint(point).into());
        }
        out.push((point, position(solved, rule, point)?));
    }
    Ok(out)
}

/// The plane of a sketch, with a placement read in its coordinates.
pub(super) fn on_sketch(
    ctx: &Context<'_>,
    sketch: FeatureId,
    placement: &crate::feature::Placement,
) -> Result<Frame, FeatureFailure> {
    if matches!(placement.base, crate::feature::PlacementBase::OnFace(_)) {
        return Err(InputError::OnFaceRelativeToSketch.into());
    }
    let local = ctx.frame(placement)?;
    crate::geom::compose_frames(&solved_sketch(ctx, sketch)?.frame, &local)
        .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame))
}
