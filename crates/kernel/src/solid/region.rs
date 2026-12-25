//! Planar regions: the boundaries that sweeps start from.

use kgeom::vec::Vec2;
use kmodel::build::{
    self, BuildError, CurveProfile, CurveSegment, OffsetRegion, Profile, ProfileSegment,
};
use kmodel::freeform::FreeformError;

use crate::Point2;

/// One segment of a closed planar boundary loop.
///
/// A segment starts where the previous segment of its loop ends; the first
/// segment starts where the last one ends.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RegionSegment {
    /// Straight segment to `to`.
    Line {
        /// End point in region coordinates.
        to: Point2,
    },
    /// Circular arc about `center` to `to`.
    Arc {
        /// End point, at the start point's distance from `center`.
        to: Point2,
        /// Arc center.
        center: Point2,
        /// Whether the arc runs counter-clockwise in region coordinates.
        ccw: bool,
    },
    /// A whole circle, which must be the only segment of its loop.
    Circle {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
    },
    /// Arc of an ellipse to `to`.
    EllipticArc {
        /// End point, on the ellipse like the start point.
        to: Point2,
        /// Center.
        center: Point2,
        /// One semi-axis, the longer or the shorter, from the center.
        axis: Vec2,
        /// Length of the semi-axis perpendicular to it.
        other: f64,
        /// Whether the arc runs counter-clockwise in region coordinates.
        ccw: bool,
    },
    /// A whole ellipse, which must be the only segment of its loop.
    Ellipse {
        /// Center.
        center: Point2,
        /// One semi-axis, the longer or the shorter, from the center.
        axis: Vec2,
        /// Length of the semi-axis perpendicular to it.
        other: f64,
    },
    /// The cubic spline with continuous curvature from the previous point
    /// through every listed one to the last, its parameter the length of the
    /// chords.
    Through {
        /// Points after the start.
        points: Vec<Point2>,
        /// Derivatives by the parameter at the start and at the end, along
        /// the direction of travel and of length one for an even pace. The
        /// curvature is zero at an end without one.
        tangents: [Option<Vec2>; 2],
    },
    /// Spline in control-point form from the previous point.
    Spline {
        /// Degree.
        degree: usize,
        /// Clamped knots of all control points, the start included.
        knots: Vec<f64>,
        /// Control points after the start; the last one is the end.
        points: Vec<Point2>,
        /// Positive weights of all control points, the start included;
        /// `None` for a polynomial spline.
        weights: Option<Vec<f64>>,
    },
    /// The closed cubic spline with continuous curvature through the points
    /// and back to the first, which is not repeated. It must be the only
    /// segment of its loop.
    ClosedThrough {
        /// At least three points.
        points: Vec<Point2>,
    },
    /// Closed spline in control-point form, which must be the only segment
    /// of its loop. It has one tangent where it closes.
    ClosedSpline {
        /// Degree.
        degree: usize,
        /// Clamped knots.
        knots: Vec<f64>,
        /// Control points; the last one is the first again.
        points: Vec<Point2>,
        /// Positive weights; `None` for a polynomial spline.
        weights: Option<Vec<f64>>,
    },
}

impl RegionSegment {
    /// Where the segment ends; `None` for a whole closed curve and for a
    /// spline without points.
    pub fn end(&self) -> Option<Point2> {
        match self {
            Self::Line { to } | Self::Arc { to, .. } | Self::EllipticArc { to, .. } => Some(*to),
            Self::Through { points, .. } | Self::Spline { points, .. } => points.last().copied(),
            _ => None,
        }
    }

    /// Whether the segment is neither a line nor on a circle.
    pub const fn is_free_form(&self) -> bool {
        !matches!(
            self,
            Self::Line { .. } | Self::Arc { .. } | Self::Circle { .. }
        )
    }

    /// The generator's segment, starting at `from`.
    fn curve(&self, from: Option<Point2>) -> CurveSegment {
        match self {
            Self::Line { to } => CurveSegment::Line { to: *to },
            Self::Arc { to, center, ccw } => CurveSegment::Arc {
                to: *to,
                center: *center,
                ccw: *ccw,
            },
            Self::Circle { center, radius } => CurveSegment::Circle {
                center: *center,
                radius: *radius,
            },
            Self::EllipticArc {
                to,
                center,
                axis,
                other,
                ccw,
            } => {
                let (major, ratio) = major(*axis, *other);
                CurveSegment::EllipticArc {
                    to: *to,
                    center: *center,
                    major,
                    ratio,
                    ccw: *ccw,
                }
            }
            Self::Ellipse {
                center,
                axis,
                other,
            } => {
                let (major, ratio) = major(*axis, *other);
                CurveSegment::Ellipse {
                    center: *center,
                    major,
                    ratio,
                }
            }
            Self::Through { points, tangents } => match from {
                Some(from) => super::through::spline(from, points, *tangents),
                // The generator refuses the loop for its number of segments.
                None => CurveSegment::Through {
                    points: points.clone(),
                    degree: 1,
                },
            },
            Self::Spline {
                degree,
                knots,
                points,
                weights,
            } => CurveSegment::Control {
                degree: *degree,
                knots: knots.clone(),
                points: points.clone(),
                weights: weights.clone(),
            },
            Self::ClosedThrough { points } => CurveSegment::ClosedThrough {
                points: points.clone(),
            },
            Self::ClosedSpline {
                degree,
                knots,
                points,
                weights,
            } => CurveSegment::ClosedControl {
                degree: *degree,
                knots: knots.clone(),
                points: points.clone(),
                weights: weights.clone(),
            },
        }
    }
}

/// Longer semi-axis and the ratio of the shorter one to it.
fn major(axis: Vec2, other: f64) -> (Vec2, f64) {
    let length = axis.norm();
    if other > length {
        (
            Vec2::new(-axis.y, axis.x) * (other / length),
            length / other,
        )
    } else {
        (axis, other / length)
    }
}

/// A planar region bounded by lines, arcs of circles and ellipses, splines,
/// and whole circles, ellipses and closed splines: one outer loop and any
/// number of holes, in the `(x, y)` coordinates of a placement frame. Loop
/// direction does not matter.
///
/// Offsets, walls, strokes and drafts take lines, circular arcs and circles
/// only, and refuse the other segments as
/// [`RegionFaultKind::FreeFormSegment`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PlanarRegion {
    outer: Vec<RegionSegment>,
    holes: Vec<Vec<RegionSegment>>,
}

impl PlanarRegion {
    /// Region with the given outer loop and no holes.
    pub fn new(outer: Vec<RegionSegment>) -> Self {
        Self {
            outer,
            holes: Vec::new(),
        }
    }

    /// Polygonal region through `points`, without a repeated closing point.
    pub fn polygon(points: &[Point2]) -> Self {
        Self::new(polygon_loop(points))
    }

    /// Circular region.
    pub fn circle(center: Point2, radius: f64) -> Self {
        Self::new(vec![RegionSegment::Circle { center, radius }])
    }

    /// Add one hole loop.
    pub fn with_hole(mut self, hole: Vec<RegionSegment>) -> Self {
        self.holes.push(hole);
        self
    }

    /// Add one polygonal hole through `points`.
    pub fn with_polygon_hole(self, points: &[Point2]) -> Self {
        self.with_hole(polygon_loop(points))
    }

    /// Add one circular hole.
    pub fn with_circle_hole(self, center: Point2, radius: f64) -> Self {
        self.with_hole(vec![RegionSegment::Circle { center, radius }])
    }

    /// Outer boundary segments.
    pub fn outer(&self) -> &[RegionSegment] {
        &self.outer
    }

    /// Hole boundaries.
    pub fn holes(&self) -> &[Vec<RegionSegment>] {
        &self.holes
    }

    /// Grow the region by `distance`, or erode it when negative, into the
    /// connected regions of the result.
    ///
    /// The new boundary lies at exactly that distance: corners that open
    /// are rounded about the corner, corners that close are trimmed, and
    /// features too small to survive disappear. An offset at which features
    /// just touch or vanish is refused.
    pub fn offset(&self, distance: f64) -> core::result::Result<Vec<Self>, RegionFault> {
        build::offset_profile(&self.lines_and_arcs()?, distance)
            .map(Self::all_of)
            .map_err(RegionFault::from_build)
    }

    /// Shift every segment outward by `distance` (inward when negative),
    /// keeping sharp corners sharp and every segment in its place.
    ///
    /// Refused when an arc meets its neighbour at an angle, and when a
    /// segment would vanish or meet another one on the way.
    pub fn offset_mitred(&self, distance: f64) -> core::result::Result<Self, RegionFault> {
        build::mitre_profile(&self.lines_and_arcs()?, distance)
            .map(Self::of)
            .map_err(RegionFault::from_build)
    }

    /// Everything within `half_width` of the open path of lines and arcs
    /// from `start`: a slot or a rib with round ends.
    pub fn stroke(
        start: Point2,
        path: &[RegionSegment],
        half_width: f64,
    ) -> core::result::Result<Vec<Self>, RegionFault> {
        build::stroke_profile(start, &lines_and_arcs(path, 0)?, half_width)
            .map(Self::all_of)
            .map_err(RegionFault::from_build)
    }

    /// The walls along the region's outline, reaching `outward` from it away
    /// from the region and `inward` into it: one around the outside and one
    /// around each hole, unless they merge.
    pub fn walls(&self, outward: f64, inward: f64) -> core::result::Result<Vec<Self>, RegionFault> {
        build::wall_profiles(&self.lines_and_arcs()?, outward, inward)
            .map(Self::all_of)
            .map_err(RegionFault::from_build)
    }

    fn all_of(regions: Vec<OffsetRegion>) -> Vec<Self> {
        regions
            .into_iter()
            .map(|region| Self::of(region.profile))
            .collect()
    }

    fn of(profile: Profile) -> Self {
        let lift = |segments: Vec<ProfileSegment>| {
            segments
                .into_iter()
                .map(|segment| match segment {
                    ProfileSegment::Line { to } => RegionSegment::Line { to },
                    ProfileSegment::Arc { to, center, ccw } => {
                        RegionSegment::Arc { to, center, ccw }
                    }
                    ProfileSegment::Circle { center, radius } => {
                        RegionSegment::Circle { center, radius }
                    }
                })
                .collect()
        };
        Self {
            outer: lift(profile.outer),
            holes: profile.holes.into_iter().map(lift).collect(),
        }
    }

    /// The region for generators of lines, arcs and circles; refused with
    /// the first other segment.
    pub(crate) fn lines_and_arcs(&self) -> core::result::Result<Profile, RegionFault> {
        let holes = self.holes.iter().enumerate();
        Ok(Profile {
            outer: lines_and_arcs(&self.outer, 0)?,
            holes: holes
                .map(|(index, hole)| lines_and_arcs(hole, 1 + index))
                .collect::<core::result::Result<_, _>>()?,
        })
    }

    /// The region for generators of every kind of segment.
    pub(super) fn curves(&self) -> CurveProfile {
        let convert = |segments: &Vec<RegionSegment>| {
            let before = segments.iter().cycle().skip(segments.len().max(1) - 1);
            (segments.iter().zip(before))
                .map(|(segment, before)| segment.curve(before.end().filter(|_| segments.len() > 1)))
                .collect()
        };
        CurveProfile {
            outer: convert(&self.outer),
            holes: self.holes.iter().map(convert).collect(),
        }
    }
}

fn lines_and_arcs(
    segments: &[RegionSegment],
    loop_index: usize,
) -> core::result::Result<Vec<ProfileSegment>, RegionFault> {
    segments
        .iter()
        .enumerate()
        .map(|(segment, item)| match *item {
            RegionSegment::Line { to } => Ok(ProfileSegment::Line { to }),
            RegionSegment::Arc { to, center, ccw } => Ok(ProfileSegment::Arc { to, center, ccw }),
            RegionSegment::Circle { center, radius } => {
                Ok(ProfileSegment::Circle { center, radius })
            }
            _ => Err(RegionFault {
                kind: RegionFaultKind::FreeFormSegment,
                loops: [Some(loop_index), None],
                segments: [Some(segment), None],
            }),
        })
        .collect()
}

fn polygon_loop(points: &[Point2]) -> Vec<RegionSegment> {
    // Each segment ends at the next point, so the loop starts at the first.
    points
        .iter()
        .cycle()
        .skip(1)
        .take(points.len())
        .map(|&to| RegionSegment::Line { to })
        .collect()
}

/// Rule a region or sweep violated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RegionFaultKind {
    /// A sweep dimension is not finite and positive.
    InvalidDimension,
    /// The placement frame is not finite.
    InvalidFrame,
    /// A loop has no segment.
    EmptyLoop,
    /// A loop of bounded segments has fewer than two segments.
    TooFewSegments,
    /// A coordinate or radius is not finite.
    NonFinite,
    /// A whole circle shares its loop with other segments.
    CircleNotAlone,
    /// A segment has no length or radius.
    DegenerateSegment,
    /// An arc's end point is not at its start point's radius.
    ArcRadiusMismatch,
    /// Two consecutive segments lie on one line or one circle.
    CollinearJoin,
    /// A loop encloses no area.
    DegenerateLoop,
    /// Two segments of one loop cross, touch, or overlap.
    SelfIntersection,
    /// Two loops cross or touch.
    LoopsIntersect,
    /// A hole is not inside the outer loop.
    HoleOutsideOuter,
    /// One hole lies inside another.
    NestedHoles,
    /// Whether one loop lies inside another could not be certified.
    UndecidedNesting,
    /// An arc meets its neighbour at an angle where a draft or a mitred
    /// offset needs a straight or tangent corner; the named segment starts
    /// at the corner.
    CornerNotMitred,
    /// Along a draft or a mitred offset, a segment vanishes or meets
    /// another part of the outline.
    SectionCollapses,
    /// The trim of an offset outline could not be certified: features
    /// touch, coincide, or have only just vanished.
    OffsetUndecided,
    /// Nothing is left of the eroded region.
    OffsetVanishes,
    /// Placing the region in model space produced invalid geometry.
    Placement,
    /// The two points of a revolve axis coincide or are not finite.
    InvalidAxis,
    /// A revolved region has points on both sides of its axis.
    CrossesAxis,
    /// A revolved region touches its axis at an isolated point, where the
    /// solid would pinch to a point.
    AxisContact,
    /// A slanted line of a revolved region ends on the axis, so its cone
    /// face would reach the apex.
    ConeApex,
    /// An arc or circle of a revolved region, not centred on the axis, lies
    /// on a circle that reaches or crosses the axis.
    SpindleTorus,
    /// An ellipse, elliptical arc or spline where the operation takes lines,
    /// circular arcs and circles only: a draft, a wall, an offset, a stroke,
    /// a sweep along a path.
    FreeFormSegment,
    /// A spline has a corner: between two of its pieces, or where a closed
    /// one returns to its start. Split it there.
    SplineCorner,
    /// The knots, weights or points of a spline are no regular curve, or the
    /// surface it sweeps is not regular.
    InvalidSpline,
}

/// A violated region rule with the loops and segments it names.
///
/// Loop index `0` is the outer loop and `1 + k` is hole `k`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RegionFault {
    kind: RegionFaultKind,
    loops: [Option<usize>; 2],
    segments: [Option<usize>; 2],
}

impl RegionFault {
    /// Violated rule.
    pub const fn kind(&self) -> RegionFaultKind {
        self.kind
    }

    /// Offending loops, when the rule names any.
    pub const fn loops(&self) -> [Option<usize>; 2] {
        self.loops
    }

    /// Offending segments within the first named loop, when the rule names
    /// any.
    pub const fn segments(&self) -> [Option<usize>; 2] {
        self.segments
    }

    pub(crate) fn from_build(error: BuildError) -> Self {
        use RegionFaultKind as Kind;
        let fault = |kind, loops: [Option<usize>; 2], segments: [Option<usize>; 2]| Self {
            kind,
            loops,
            segments,
        };
        let one = |kind, loop_index: usize, segment: usize| {
            fault(kind, [Some(loop_index), None], [Some(segment), None])
        };
        match error {
            BuildError::InvalidDimension(_) => fault(Kind::InvalidDimension, [None; 2], [None; 2]),
            BuildError::InvalidFrame => fault(Kind::InvalidFrame, [None; 2], [None; 2]),
            BuildError::EmptyLoop { loop_index } => {
                fault(Kind::EmptyLoop, [Some(loop_index), None], [None; 2])
            }
            BuildError::TooFewSegments { loop_index } => {
                fault(Kind::TooFewSegments, [Some(loop_index), None], [None; 2])
            }
            BuildError::NonFinite {
                loop_index,
                segment,
            } => one(Kind::NonFinite, loop_index, segment),
            BuildError::CircleNotAlone {
                loop_index,
                segment,
            } => one(Kind::CircleNotAlone, loop_index, segment),
            BuildError::DegenerateSegment {
                loop_index,
                segment,
            } => one(Kind::DegenerateSegment, loop_index, segment),
            BuildError::ArcRadiusMismatch {
                loop_index,
                segment,
            } => one(Kind::ArcRadiusMismatch, loop_index, segment),
            BuildError::CollinearJoin {
                loop_index,
                segment,
            } => one(Kind::CollinearJoin, loop_index, segment),
            BuildError::DegenerateLoop { loop_index } => {
                fault(Kind::DegenerateLoop, [Some(loop_index), None], [None; 2])
            }
            BuildError::SelfIntersection {
                loop_index,
                first,
                second,
            } => fault(
                Kind::SelfIntersection,
                [Some(loop_index), None],
                [Some(first), Some(second)],
            ),
            BuildError::LoopsIntersect {
                first_loop,
                second_loop,
            } => fault(
                Kind::LoopsIntersect,
                [Some(first_loop), Some(second_loop)],
                [None; 2],
            ),
            BuildError::HoleOutsideOuter { hole } => {
                fault(Kind::HoleOutsideOuter, [Some(1 + hole), None], [None; 2])
            }
            BuildError::NestedHoles { first, second } => fault(
                Kind::NestedHoles,
                [Some(1 + first), Some(1 + second)],
                [None; 2],
            ),
            BuildError::UndecidedNesting {
                first_loop,
                second_loop,
            } => fault(
                Kind::UndecidedNesting,
                [Some(first_loop), Some(second_loop)],
                [None; 2],
            ),
            BuildError::CornerNotMitred { loop_index, vertex } => {
                one(Kind::CornerNotMitred, loop_index, vertex)
            }
            BuildError::SectionCollapses {
                loop_index,
                segment,
            } => one(Kind::SectionCollapses, loop_index, segment),
            BuildError::OffsetUndecided => fault(Kind::OffsetUndecided, [None; 2], [None; 2]),
            BuildError::OffsetVanishes => fault(Kind::OffsetVanishes, [None; 2], [None; 2]),
            BuildError::InvalidAxis => fault(Kind::InvalidAxis, [None; 2], [None; 2]),
            BuildError::CrossesAxis => fault(Kind::CrossesAxis, [None; 2], [None; 2]),
            BuildError::AxisContact { loop_index } => {
                fault(Kind::AxisContact, [Some(loop_index), None], [None; 2])
            }
            BuildError::ConeApex { loop_index } => {
                fault(Kind::ConeApex, [Some(loop_index), None], [None; 2])
            }
            BuildError::SpindleTorus { loop_index } => {
                fault(Kind::SpindleTorus, [Some(loop_index), None], [None; 2])
            }
            BuildError::OpenSpline {
                loop_index,
                segment,
            } => one(Kind::SplineCorner, loop_index, segment),
            BuildError::Spline {
                loop_index,
                segment,
                reason,
            } => match reason {
                FreeformError::Crease { .. } => one(Kind::SplineCorner, loop_index, segment),
                _ => one(Kind::InvalidSpline, loop_index, segment),
            },
            _ => fault(Kind::Placement, [None; 2], [None; 2]),
        }
    }
}
