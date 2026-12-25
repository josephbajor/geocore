//! Tools of holes with shaped entries and bottoms: one meridian turned
//! about the axis of every hole.

use kernel::{Frame, PlanarRegion, Point2};

use super::layout::{on_sketch, sketch_points};
use super::revolve::turn_one;
use super::tools::{HOLE_TOP_MARGIN, moved, through_depth};
use super::{BuiltBody, Context};
use crate::failure::{FeatureFailure, InputError};
use crate::feature::{DrillDef, FeatureId, HoleDepth, HoleEntry, HolePositions};
use crate::geom::Rigid;
use crate::naming::FaceRole;

/// Fraction of a countersink's radius by which its tool is wider at the top.
const CONE_MARGIN: f64 = 0.02;

/// The meridian of a tool as `(radius, depth)` corners, the axis first and
/// last, and the role of the face each stretch between two of them makes.
struct Meridian {
    corners: Vec<[f64; 2]>,
    roles: Vec<FaceRole>,
}

impl Meridian {
    fn to(&mut self, radius: f64, depth: f64, role: FaceRole) {
        self.corners.push([radius, depth]);
        self.roles.push(role);
    }
}

/// Tangent of half an included angle.
fn half_tangent(ctx: &Context<'_>, angle: &crate::Expr) -> Result<f64, FeatureFailure> {
    let angle = ctx.eval(angle)?;
    if !(angle > 0.0 && angle < core::f64::consts::PI) {
        return Err(InputError::InvalidConeAngle(angle).into());
    }
    let (sin, cos) = kcore::math::sincos(angle / 2.0);
    Ok(sin / cos)
}

/// The entry of a hole: its corners down to the bore, starting over the
/// placement plane so that no face of the tool lies in the drilled one.
fn entry(ctx: &Context<'_>, def: &DrillDef, bore: f64) -> Result<(Meridian, f64), FeatureFailure> {
    let mut out = Meridian {
        corners: Vec::new(),
        roles: Vec::new(),
    };
    let wider = |entry: f64| {
        if entry > bore {
            Ok(entry / 2.0)
        } else {
            Err(FeatureFailure::from(InputError::EntryNotWider {
                entry,
                bore,
            }))
        }
    };
    let radius = bore / 2.0;
    let depth = match &def.entry {
        HoleEntry::Plain => {
            let top = -HOLE_TOP_MARGIN * bore;
            out.corners.push([0.0, top]);
            out.to(radius, top, FaceRole::CapStart);
            0.0
        }
        HoleEntry::Counterbore { diameter, depth } => {
            let wide = wider(ctx.positive(diameter, "counterbore diameter")?)?;
            let depth = ctx.positive(depth, "counterbore depth")?;
            let top = -HOLE_TOP_MARGIN * bore;
            out.corners.push([0.0, top]);
            out.to(wide, top, FaceRole::CapStart);
            out.to(wide, depth, FaceRole::EntryWall);
            out.to(radius, depth, FaceRole::EntryFloor);
            depth
        }
        HoleEntry::Countersink { diameter, angle } => {
            let wide = wider(ctx.positive(diameter, "countersink diameter")?)?;
            let slope = half_tangent(ctx, angle)?;
            // The cone goes on past the plane, but hardly widens there: the
            // kernel refuses a cone beside a wall it would reach.
            let depth = (wide - radius) / slope;
            let top = -(HOLE_TOP_MARGIN * depth).min(CONE_MARGIN * wide / slope);
            out.corners.push([0.0, top]);
            out.to(wide - top * slope, top, FaceRole::CapStart);
            out.to(radius, depth, FaceRole::EntryWall);
            depth
        }
    };
    Ok((out, depth))
}

/// One tool for every position. The instance in the names of its faces is
/// the number of the hole.
pub(super) fn tools(
    ctx: &mut Context<'_>,
    def: &DrillDef,
    feature: FeatureId,
    motion: Option<Rigid>,
    target: &BuiltBody,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let (plane, centres) = match &def.positions {
        HolePositions::At(positions) => {
            let centres = (0..)
                .zip(positions)
                .map(|(i, p)| Ok((i, [ctx.eval(&p[0])?, ctx.eval(&p[1])?])))
                .collect::<Result<Vec<_>, FeatureFailure>>()?;
            (ctx.frame(&def.placement)?, centres)
        }
        HolePositions::SketchPoints { sketch, points } => {
            let plane = on_sketch(ctx, *sketch, &def.placement)?;
            let centres = sketch_points(ctx, *sketch, points)?.into_iter();
            (plane, centres.map(|(p, at)| (p.raw(), at)).collect())
        }
    };
    if centres.is_empty() {
        return Err(InputError::NoHoles.into());
    }
    let plane = moved(plane, motion)?;
    let bore = ctx.positive(&def.diameter, "hole diameter")?;
    let blind = match &def.depth {
        HoleDepth::Blind(depth) => Some(ctx.positive(depth, "hole depth")?),
        HoleDepth::ThroughAll => None,
    };
    let tip = match (&def.tip, blind) {
        (Some(angle), Some(_)) => Some(half_tangent(ctx, angle)?),
        _ => None,
    };
    let (entry, reach) = entry(ctx, def, bore)?;
    if let Some(hole) = blind.filter(|hole| *hole <= reach) {
        return Err(InputError::EntryTooDeep { entry: reach, hole }.into());
    }
    let drill = -plane.z();
    let mut out = Vec::with_capacity(centres.len());
    for (number, [x, y]) in centres {
        let centre = plane.point_at(x, y, 0.0);
        let depth = match blind {
            Some(depth) => depth,
            None => through_depth(ctx, target, centre, drill)?.max(reach) + HOLE_TOP_MARGIN * bore,
        };
        let mut meridian = Meridian {
            corners: entry.corners.clone(),
            roles: entry.roles.clone(),
        };
        let radius = bore / 2.0;
        meridian.to(radius, depth, FaceRole::CylinderSide);
        match tip {
            None => meridian.to(0.0, depth, FaceRole::CapEnd),
            Some(slope) => meridian.to(0.0, depth + radius / slope, FaceRole::DrillTip),
        }
        // The stretch along the axis makes no face.
        meridian.roles.push(FaceRole::CapEnd);
        let corners = meridian.corners.iter().map(|c| Point2::new(c[0], c[1]));
        let region = PlanarRegion::polygon(&corners.collect::<Vec<_>>());
        // Local `y` runs down the hole.
        let frame = Frame::new(centre, plane.x().cross(drill), plane.x())
            .map_err(|_| FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
        let tool = turn_one(
            ctx,
            frame,
            (region, vec![meridian.roles]),
            [[0.0, 0.0], [0.0, 1.0]],
            None,
            (feature, number, 0),
        )?;
        out.push(tool);
    }
    Ok(out)
}
