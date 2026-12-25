//! What an extrusion or a chamfer can be besides the plain one.

use super::FaceRef;
use crate::expr::Expr;
use crate::naming::FaceName;

/// How far an extrusion reaches on either side of the profile plane.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum ExtrudeExtent {
    /// By the signed distance, along local `z` or against it.
    #[default]
    OneSided,
    /// Half the distance to each side; it must be positive.
    Symmetric,
    /// The distance along local `z` and this one against it; neither may be
    /// negative, nor both zero.
    TwoSided {
        /// Distance against local `z`.
        backward: Expr,
    },
    /// Through the whole target, and past it by the distance, whose sign
    /// says to which side of the profile plane; it may not be zero.
    ThroughAll {
        /// Past the target by as much on the other side too.
        both: bool,
    },
    /// From the profile plane to the plane of a planar face, and past it by
    /// the distance (measured square to the face; short of it when
    /// negative). The side is the one the face is on. A face at an angle to
    /// the profile plane cuts the end off at that angle; it may not run
    /// through the profile, nor along the extrusion.
    UpToFace(FaceRef),
}

/// Lean of the sides of an extrusion.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtrudeDraft {
    /// Angle between the sides and local `z`, in radians (write `deg` for
    /// degrees). The profile is the section at the profile plane; when the
    /// angle is positive the section shrinks away from it (for
    /// [`ExtrudeExtent::OneSided`], whatever the sign of the distance) or,
    /// on two sides, along local `z`.
    pub angle: Expr,
    /// On two sides, let the section shrink away from the profile plane on
    /// both, the sides meeting in edges there, instead of leaning one way
    /// through it.
    pub folded: bool,
}

/// A wall along the outline of the profile, extruded in place of its inside.
/// Corners that open are rounded.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtrudeWall {
    /// Thickness away from the profile's material.
    pub outward: Expr,
    /// Thickness into it.
    pub inward: Expr,
}

/// Options of an extrusion.
///
/// They apply in this order: the profile is offset, its outline made a wall,
/// and the result extruded with the draft over the extent.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ExtrudeOptions {
    /// Reach on either side of the profile plane.
    pub extent: ExtrudeExtent,
    /// Lean of the sides.
    pub draft: Option<ExtrudeDraft>,
    /// Shift every segment of the profile outward by this distance (inward
    /// when negative), corners staying sharp.
    pub offset: Option<Expr>,
    /// Extrude a wall along the outline: one body around the outside and
    /// one around each hole.
    pub wall: Option<ExtrudeWall>,
}

impl ExtrudeOptions {
    pub(super) fn exprs<'a>(&'a self, out: &mut Vec<&'a Expr>) {
        if let ExtrudeExtent::TwoSided { backward } = &self.extent {
            out.push(backward);
        }
        out.extend(self.draft.iter().map(|draft| &draft.angle));
        out.extend(&self.offset);
        if let Some(wall) = &self.wall {
            out.extend([&wall.outward, &wall.inward]);
        }
    }

    pub(super) fn exprs_mut(&mut self, f: &mut dyn FnMut(&mut Expr)) {
        if let ExtrudeExtent::TwoSided { backward } = &mut self.extent {
            f(backward);
        }
        if let Some(draft) = &mut self.draft {
            f(&mut draft.angle);
        }
        self.offset.iter_mut().for_each(&mut *f);
        if let Some(wall) = &mut self.wall {
            f(&mut wall.outward);
            f(&mut wall.inward);
        }
    }
}

/// How the face of a chamfer lies between the neighbours of its edge.
///
/// The unequal ones measure the chamfer's distance along a reference face,
/// a single face that every chamfered edge bounds.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum ChamferShape {
    /// At the distance from the edge on both.
    #[default]
    Equal,
    /// At another distance on the face that is not the reference.
    Distances {
        /// The other distance.
        other: Expr,
        /// The reference face.
        reference: FaceName,
    },
    /// At an angle to the reference face.
    Angle {
        /// Angle in radians (write `deg` for degrees) between the chamfer
        /// and the reference face, inside the corner that is cut off.
        angle: Expr,
        /// The reference face.
        reference: FaceName,
    },
}

impl ChamferShape {
    /// The reference face of an unequal chamfer.
    pub const fn reference(&self) -> Option<&FaceName> {
        match self {
            ChamferShape::Equal => None,
            ChamferShape::Distances { reference, .. } | ChamferShape::Angle { reference, .. } => {
                Some(reference)
            }
        }
    }
}
