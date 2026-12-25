//! General solid construction through the neutral modeling layer.
//!
//! These constructors build a plain-value boundary description, lower it
//! into topology, and Fast-check the candidate before it becomes visible.
//! A request that is well formed but cannot be built is a typed refusal
//! value; nothing is committed in that case.

use kcore::operation::OperationScope;
use kgeom::vec::Vec2;
use kgraph::{EvalBudgetProfile, EvalLimits};
use kmodel::build::{
    self, BuildError, Draft, EdgeSource, ExtrudeExtent, Extrusion, FaceSource, Generated,
    OffsetRegion, Profile, ProfileSegment, RevolveAxis, RevolveSweep,
};

use crate::operation::{BodyCreated, ChangeJournal, OperationOutcome, OperationSettings};
use crate::{BodyId, EdgeId, Error, FaceId, Frame, PartEdit, Point2, Result};

/// One segment of a closed planar boundary loop.
///
/// A segment starts where the previous segment of its loop ends; the first
/// segment starts where the last one ends.
#[derive(Debug, Clone, Copy, PartialEq)]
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
}

/// A planar region bounded by lines, circular arcs, and whole circles: one
/// outer loop and any number of holes, in the `(x, y)` coordinates of a
/// placement frame. Loop direction does not matter.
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
        build::offset_profile(&self.lower(), distance)
            .map(Self::all_of)
            .map_err(RegionFault::from_build)
    }

    /// Shift every segment outward by `distance` (inward when negative),
    /// keeping sharp corners sharp and every segment in its place.
    ///
    /// Refused when an arc meets its neighbour at an angle, and when a
    /// segment would vanish or meet another one on the way.
    pub fn offset_mitred(&self, distance: f64) -> core::result::Result<Self, RegionFault> {
        build::mitre_profile(&self.lower(), distance)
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
        build::stroke_profile(start, &lower_loop(path), half_width)
            .map(Self::all_of)
            .map_err(RegionFault::from_build)
    }

    /// The walls along the region's outline, reaching `outward` from it away
    /// from the region and `inward` into it: one around the outside and one
    /// around each hole, unless they merge.
    pub fn walls(&self, outward: f64, inward: f64) -> core::result::Result<Vec<Self>, RegionFault> {
        build::wall_profiles(&self.lower(), outward, inward)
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

    pub(crate) fn lower(&self) -> Profile {
        Profile {
            outer: lower_loop(&self.outer),
            holes: self.holes.iter().map(|hole| lower_loop(hole)).collect(),
        }
    }
}

fn lower_loop(segments: &[RegionSegment]) -> Vec<ProfileSegment> {
    segments
        .iter()
        .map(|segment| match *segment {
            RegionSegment::Line { to } => ProfileSegment::Line { to },
            RegionSegment::Arc { to, center, ccw } => ProfileSegment::Arc { to, center, ccw },
            RegionSegment::Circle { center, radius } => ProfileSegment::Circle { center, radius },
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
            _ => fault(Kind::Placement, [None; 2], [None; 2]),
        }
    }
}

/// Why a well-formed solid construction request built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SolidRefusal {
    /// The region or sweep violates a construction rule.
    InvalidRegion(RegionFault),
    /// The wall along a region with holes is this many separate solids: one
    /// around the outside and one around each hole. Extrude the
    /// [`PlanarRegion::walls`] one by one instead.
    SeveralSolids {
        /// Number of solids.
        count: usize,
    },
    /// The boundary could not be lowered into checked topology.
    AssemblyRejected,
    /// The assembled candidate failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
}

/// Complete value outcome of a general solid construction.
#[derive(Debug)]
#[non_exhaustive]
pub enum SolidOutcome {
    /// One solid was committed.
    Created(BodyCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(SolidRefusal),
}

impl SolidOutcome {
    /// Created body, when the construction succeeded.
    pub fn body(&self) -> Option<BodyId> {
        match self {
            Self::Created(created) => Some(created.body()),
            Self::Refused(_) => None,
        }
    }

    /// Committed result, absent after a refusal.
    pub fn into_created(self) -> Option<BodyCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&SolidRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// The region feature each face and edge of a generated solid comes from.
///
/// Loop `0` is the region's outer loop and `1 + k` its hole `k`; segments
/// and path pieces have the indices of the request, whatever orientation or
/// merging the generator applied. Vertex `i` of a loop is the start of its
/// segment `i`. A face joined from several segments or pieces has a source
/// for each.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeneratedLineage {
    faces: Vec<(FaceId, Vec<FaceSource>)>,
    edges: Vec<(EdgeId, Vec<EdgeSource>)>,
}

impl GeneratedLineage {
    /// Every face of the solid with its sources, in the generator's order.
    pub fn faces(&self) -> &[(FaceId, Vec<FaceSource>)] {
        &self.faces
    }

    /// Every edge of the solid with its sources, in the generator's order.
    /// The edges of a wall have none.
    pub fn edges(&self) -> &[(EdgeId, Vec<EdgeSource>)] {
        &self.edges
    }

    /// The face made from `source`; `None` for a source that makes no face,
    /// such as a segment on a revolve's axis.
    pub fn face(&self, source: FaceSource) -> Option<FaceId> {
        self.faces
            .iter()
            .find(|(_, sources)| sources.contains(&source))
            .map(|(face, _)| face.clone())
    }

    /// The edge made from `source`; `None` for a source that leaves no
    /// edge, such as a junction inside a joined face.
    pub fn edge(&self, source: EdgeSource) -> Option<EdgeId> {
        self.edges
            .iter()
            .find(|(_, sources)| sources.contains(&source))
            .map(|(edge, _)| edge.clone())
    }

    /// Sources of a face; empty for a face of another body.
    pub fn sources_of_face(&self, face: &FaceId) -> &[FaceSource] {
        self.faces
            .iter()
            .find(|(candidate, _)| candidate == face)
            .map_or(&[], |(_, sources)| sources)
    }

    /// Sources of an edge; empty for an edge of another body.
    pub fn sources_of_edge(&self, edge: &EdgeId) -> &[EdgeSource] {
        self.edges
            .iter()
            .find(|(candidate, _)| candidate == edge)
            .map_or(&[], |(_, sources)| sources)
    }
}

/// Typed request to sweep a planar line/arc/circle region into a solid.
///
/// The region lies in the frame's `(x, y)` plane and is swept by `height`
/// along the frame's positive `z` axis, or over another
/// [`extent`](Self::with_extent). Lines become planar side faces, arcs
/// partial cylindrical faces, and whole circles complete cylindrical faces;
/// under a [`draft`](Self::with_draft) lines become leaning planes and arcs
/// and circles cones.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtrudeRegionRequest {
    frame: Frame,
    region: PlanarRegion,
    extrusion: Extrusion,
    wall: Option<[f64; 2]>,
    settings: OperationSettings,
}

impl ExtrudeRegionRequest {
    /// Construct a request using default operation settings.
    pub fn new(frame: Frame, region: PlanarRegion, height: f64) -> Self {
        Self {
            frame,
            region,
            extrusion: Extrusion {
                extent: ExtrudeExtent::Forward(height),
                draft: None,
            },
            wall: None,
            settings: OperationSettings::default(),
        }
    }

    /// Replace the height by an extent on either side of the region's
    /// plane.
    pub const fn with_extent(mut self, extent: ExtrudeExtent) -> Self {
        self.extrusion.extent = extent;
        self
    }

    /// Lean the sides by a draft angle.
    pub const fn with_draft(mut self, draft: Draft) -> Self {
        self.extrusion.draft = Some(draft);
        self
    }

    /// Extrude only a wall along the region's outline, reaching `outward`
    /// from it away from the region and `inward` into it; its corners are
    /// those of [`PlanarRegion::offset`]. A region with holes is refused as
    /// [`SolidRefusal::SeveralSolids`] unless its walls merge.
    pub const fn with_wall(mut self, outward: f64, inward: f64) -> Self {
        self.wall = Some([outward, inward]);
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Swept region.
    pub const fn region(&self) -> &PlanarRegion {
        &self.region
    }

    /// Total sweep distance along the frame's `z` axis.
    pub const fn height(&self) -> f64 {
        match self.extrusion.extent {
            ExtrudeExtent::Forward(height) | ExtrudeExtent::Symmetric(height) => height,
            ExtrudeExtent::TwoSided { forward, backward } => forward + backward,
        }
    }

    /// Reach on either side of the region's plane.
    pub const fn extent(&self) -> ExtrudeExtent {
        self.extrusion.extent
    }

    /// Lean of the sides, if any.
    pub const fn draft(&self) -> Option<Draft> {
        self.extrusion.draft
    }

    /// Outward and inward reach of a wall, if only a wall is extruded.
    pub const fn wall(&self) -> Option<[f64; 2]> {
        self.wall
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// How far a region is revolved.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RevolveExtent {
    /// A complete turn.
    Full,
    /// A partial turn starting in the region's plane, in radians. A positive
    /// angle turns right-handed about the axis direction. Its magnitude
    /// must lie strictly between zero and a full turn.
    Angle(f64),
}

/// Typed request to revolve a planar line/arc/circle region about an axis
/// in its plane.
///
/// The region lies in the frame's `(x, y)` plane, on one side of the axis
/// through `axis[0]` toward `axis[1]` (region coordinates). It may run
/// along the axis but not cross it or touch it at an isolated point. Lines
/// sweep planes, cylinders and cones; arcs sweep spheres (centred on the
/// axis) and tori.
#[derive(Debug, Clone, PartialEq)]
pub struct RevolveRegionRequest {
    frame: Frame,
    region: PlanarRegion,
    axis: [Point2; 2],
    extent: RevolveExtent,
    settings: OperationSettings,
}

impl RevolveRegionRequest {
    /// Construct a request using default operation settings.
    pub fn new(
        frame: Frame,
        region: PlanarRegion,
        axis: [Point2; 2],
        extent: RevolveExtent,
    ) -> Self {
        Self {
            frame,
            region,
            axis,
            extent,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Revolved region.
    pub const fn region(&self) -> &PlanarRegion {
        &self.region
    }

    /// Two points of the axis; it is directed from the first to the second.
    pub const fn axis(&self) -> [Point2; 2] {
        self.axis
    }

    /// How far the region is turned.
    pub const fn extent(&self) -> RevolveExtent {
        self.extent
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

impl PartEdit<'_> {
    /// Revolve a planar line/arc/circle region into one checked solid.
    ///
    /// The candidate is Fast-checked and committed atomically; an invalid
    /// region or axis, an assembly rejection, or a Fast fault is returned
    /// as a refusal value and leaves the part unchanged. The journal
    /// records the created topology and [`BodyCreated::lineage`] the region
    /// feature each face and edge comes from.
    pub fn revolve_region(
        &mut self,
        request: RevolveRegionRequest,
    ) -> Result<OperationOutcome<SolidOutcome>> {
        let RevolveRegionRequest {
            frame,
            region,
            axis: [from, to],
            extent,
            settings,
        } = request;
        let axis = RevolveAxis {
            origin: from,
            direction: Vec2::new(to.x - from.x, to.y - from.y),
        };
        let sweep = match extent {
            RevolveExtent::Full => RevolveSweep::Full,
            RevolveExtent::Angle(angle) => RevolveSweep::Angle(angle),
        };
        self.commit_solid(settings, || {
            build::revolve_traced(&frame, &region.lower(), axis, sweep).map_err(invalid_region)
        })
    }

    /// Sweep a planar line/arc/circle region into one checked solid.
    ///
    /// The candidate is Fast-checked and committed atomically; an invalid
    /// region, an assembly rejection, or a Fast fault is returned as a
    /// refusal value and leaves the part unchanged. The journal records the
    /// created topology and [`BodyCreated::lineage`] the region feature each
    /// face and edge comes from.
    pub fn extrude_region(
        &mut self,
        request: ExtrudeRegionRequest,
    ) -> Result<OperationOutcome<SolidOutcome>> {
        let ExtrudeRegionRequest {
            frame,
            region,
            extrusion,
            wall,
            settings,
        } = request;
        self.commit_solid(settings, || {
            let profile = region.lower();
            let Some([outward, inward]) = wall else {
                return build::extrude_traced(&frame, &profile, &extrusion).map_err(invalid_region);
            };
            let mut walls =
                build::extrude_wall_traced(&frame, &profile, outward, inward, &extrusion)
                    .map_err(invalid_region)?;
            match (walls.pop(), walls.len()) {
                (Some(solid), 0) => Ok(solid),
                (_, others) => Err(SolidRefusal::SeveralSolids { count: others + 1 }),
            }
        })
    }

    fn commit_solid(
        &mut self,
        settings: OperationSettings,
        generate: impl FnOnce() -> core::result::Result<Generated, SolidRefusal>,
    ) -> Result<OperationOutcome<SolidOutcome>> {
        let outcome = self.commit_generated(settings, generate)?;
        Ok(outcome.map(|built| match built {
            Ok(created) => SolidOutcome::Created(created),
            Err(NotBuilt::Refused(refusal)) => SolidOutcome::Refused(refusal),
            Err(NotBuilt::Assembly) => SolidOutcome::Refused(SolidRefusal::AssemblyRejected),
            Err(NotBuilt::Faults(fault_count)) => {
                SolidOutcome::Refused(SolidRefusal::CandidateTopologyInvalid { fault_count })
            }
        }))
    }

    /// Lower a generated boundary into topology, Fast-check it, and commit
    /// it as one solid with its lineage, or return the reason nothing was
    /// built.
    pub(crate) fn commit_generated<R>(
        &mut self,
        settings: OperationSettings,
        generate: impl FnOnce() -> core::result::Result<Generated, R>,
    ) -> Result<OperationOutcome<core::result::Result<BodyCreated, NotBuilt<R>>>> {
        let tolerances = settings.tolerances();
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&EvalBudgetProfile::v1_defaults()),
        );
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> kcore::error::Result<_> {
            let Generated { brep, lineage } = match generate() {
                Ok(generated) => generated,
                Err(refusal) => return Ok(Err(NotBuilt::Refused(refusal))),
            };
            self.state.lowering_failure = None;
            let mut transaction = self.state.store.transaction()?;
            let bodies = match kmodel::materialize::materialize(&mut transaction, &brep, tolerances)
            {
                Ok(bodies) => bodies,
                Err(error) => {
                    transaction.rollback()?;
                    let failure = crate::LoweringFailure::of_form(0, &brep, &error);
                    self.state.lowering_failure = Some(failure);
                    return Ok(Err(NotBuilt::Assembly));
                }
            };
            let [body] = bodies[..] else {
                transaction.rollback()?;
                return Ok(Err(NotBuilt::Assembly));
            };
            let journal = match transaction.commit_checked_in_scope(&[body], &mut scope, 0) {
                Ok(journal) => journal,
                Err(kcore::error::Error::TopologyCheckFailed { fault_count }) => {
                    return Ok(Err(NotBuilt::Faults(fault_count)));
                }
                Err(error) => return Err(error),
            };
            let lineage = build::lowered_entities(&brep, &self.state.store, body).map(|lowered| {
                GeneratedLineage {
                    faces: lowered
                        .faces
                        .into_iter()
                        .map(|face| FaceId::new(part.clone(), face))
                        .zip(lineage.faces)
                        .collect(),
                    edges: lowered
                        .edges
                        .into_iter()
                        .map(|edge| EdgeId::new(part.clone(), edge))
                        .zip(lineage.edges)
                        .collect(),
                }
            });
            debug_assert!(lineage.is_some(), "a generated solid lost its lineage");
            Ok(Ok(BodyCreated::new(
                BodyId::new(part.clone(), body),
                ChangeJournal::from_raw(part.clone(), journal),
            )
            .with_lineage(lineage)))
        })()
        .map_err(Error::from);
        Ok(scope.finish_typed(result))
    }
}

/// Why [`PartEdit::commit_generated`] committed nothing.
pub(crate) enum NotBuilt<R> {
    /// The generator refused its input.
    Refused(R),
    /// The boundary could not be lowered.
    Assembly,
    /// The candidate had this many Fast faults and was rolled back.
    Faults(usize),
}

fn invalid_region(error: BuildError) -> SolidRefusal {
    SolidRefusal::InvalidRegion(RegionFault::from_build(error))
}

#[cfg(test)]
mod tests_generators;
#[cfg(test)]
pub(crate) mod tests_large;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BodyPropertiesRequest, Kernel, MeasureBodyRequest, PartId, Session, TessOptions,
        TessellateBodyRequest,
    };

    const PI: f64 = core::f64::consts::PI;

    fn point(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// Stadium of half-length `half` and radius `radius` centred at `(cx, 0)`.
    fn slot(cx: f64, half: f64, radius: f64) -> Vec<RegionSegment> {
        vec![
            RegionSegment::Line {
                to: point(cx + half, -radius),
            },
            RegionSegment::Arc {
                to: point(cx + half, radius),
                center: point(cx + half, 0.0),
                ccw: true,
            },
            RegionSegment::Line {
                to: point(cx - half, radius),
            },
            RegionSegment::Arc {
                to: point(cx - half, -radius),
                center: point(cx - half, 0.0),
                ccw: true,
            },
        ]
    }

    fn extrude(
        session: &mut Session,
        part: &PartId,
        region: PlanarRegion,
        height: f64,
    ) -> SolidOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .extrude_region(ExtrudeRegionRequest::new(Frame::world(), region, height))
            .unwrap()
            .into_result()
            .unwrap()
    }

    #[test]
    fn line_arc_regions_extrude_to_solids_with_closed_form_volume() {
        let rectangle = [
            point(-5.0, -3.0),
            point(5.0, -3.0),
            point(5.0, 3.0),
            point(-5.0, 3.0),
        ];
        let cases: [(&str, PlanarRegion, f64, usize); 4] = [
            ("slot", PlanarRegion::new(slot(0.0, 2.0, 1.0)), 8.0 + PI, 6),
            (
                "plate with circular holes",
                PlanarRegion::polygon(&rectangle)
                    .with_circle_hole(point(-2.5, 0.0), 1.0)
                    .with_circle_hole(point(2.5, 0.5), 0.75),
                60.0 - PI * (1.0 + 0.5625),
                8,
            ),
            (
                "plate with slot hole",
                PlanarRegion::polygon(&rectangle).with_hole(slot(0.5, 1.5, 0.5)),
                60.0 - (3.0 + PI * 0.25),
                10,
            ),
            (
                "disk",
                PlanarRegion::circle(point(1.0, 2.0), 1.5),
                PI * 2.25,
                3,
            ),
        ];
        for (name, region, area, faces) in cases {
            let mut session = Kernel::new().create_session();
            let part_id = session.create_part();
            let height = 2.5;
            let body = extrude(&mut session, &part_id, region, height)
                .body()
                .unwrap_or_else(|| panic!("{name} was refused"));
            let part = session.part(part_id).unwrap();
            assert_eq!(
                part.body(body.clone()).unwrap().faces().unwrap().count(),
                faces
            );

            let expected = area * height;
            let outcome = part
                .body_properties(BodyPropertiesRequest::new(body.clone()))
                .unwrap()
                .into_result()
                .unwrap();
            let volume = outcome
                .properties()
                .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()))
                .volume();
            assert!(
                (volume.value() - expected).abs() <= volume.error_bound() + 1e-12,
                "{name}: {} vs {expected}",
                volume.value()
            );

            // The faceted volume is an independent lower estimate.
            let mesh = part
                .tessellate_body(TessellateBodyRequest::new(
                    body,
                    TessOptions {
                        chord_tol: 5e-3,
                        max_edge_len: None,
                    },
                ))
                .unwrap()
                .into_result()
                .unwrap();
            assert!(
                (mesh.enclosed_volume() - expected).abs() < 2e-2 * expected,
                "{name}: mesh {} vs {expected}",
                mesh.enclosed_volume()
            );
        }
    }

    fn revolve(
        session: &mut Session,
        part: &PartId,
        frame: Frame,
        region: PlanarRegion,
        axis: [Point2; 2],
        extent: RevolveExtent,
    ) -> SolidOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .revolve_region(RevolveRegionRequest::new(frame, region, axis, extent))
            .unwrap()
            .into_result()
            .unwrap()
    }

    #[test]
    fn regions_revolve_to_solids_with_pappus_volume() {
        let tilted = Frame::new(
            crate::Point3::new(3.0, -1.2, 2.5),
            crate::Vec3::new(0.36, 0.48, 0.8),
            crate::Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        // Rectangles given by distance from the axis and height along it;
        // the axis is the region's y axis, or a slanted line through (1, 2).
        let ring = [(1.0, 0.0), (2.5, 0.0), (2.5, 1.2), (1.0, 1.2)];
        let rod = [(0.0, 0.0), (1.5, 0.0), (1.5, 2.0), (0.0, 2.0)];
        let quarter = 0.5 * PI;
        // Name, rectangle, extent, turned angle, faces.
        type Case = (&'static str, [(f64, f64); 4], RevolveExtent, f64, usize);
        let cases: [Case; 5] = [
            ("ring", ring, RevolveExtent::Full, 2.0 * PI, 4),
            (
                "quarter ring",
                ring,
                RevolveExtent::Angle(quarter),
                quarter,
                6,
            ),
            ("back-turned ring", ring, RevolveExtent::Angle(-2.0), 2.0, 6),
            ("rod", rod, RevolveExtent::Full, 2.0 * PI, 3),
            ("rod sector", rod, RevolveExtent::Angle(4.0), 4.0, 5),
        ];
        let axes: [([Point2; 2], [f64; 2], [f64; 2]); 2] = [
            ([point(0.0, 0.0), point(0.0, 3.0)], [0.0, 1.0], [1.0, 0.0]),
            ([point(1.0, 2.0), point(1.6, 2.8)], [0.6, 0.8], [0.8, -0.6]),
        ];
        for frame in [Frame::world(), tilted] {
            for (axis, along, toward) in axes {
                for (name, rectangle, extent, angle, faces) in cases {
                    let corners: Vec<Point2> = rectangle
                        .iter()
                        .map(|&(rho, h)| {
                            point(
                                axis[0].x + toward[0] * rho + along[0] * h,
                                axis[0].y + toward[1] * rho + along[1] * h,
                            )
                        })
                        .collect();
                    let mut session = Kernel::new().create_session();
                    let part_id = session.create_part();
                    let outcome = revolve(
                        &mut session,
                        &part_id,
                        frame,
                        PlanarRegion::polygon(&corners),
                        axis,
                        extent,
                    );
                    let body = outcome
                        .body()
                        .unwrap_or_else(|| panic!("{name} was refused: {:?}", outcome.refusal()));
                    let part = session.part(part_id).unwrap();
                    assert_eq!(
                        part.body(body.clone()).unwrap().faces().unwrap().count(),
                        faces,
                        "{name}"
                    );
                    let [(inner, low), _, (outer, high), _] = rectangle;
                    let expected = 0.5 * angle * (outer * outer - inner * inner) * (high - low);
                    // A complete ring has no Full proof yet (coaxial bands),
                    // so measure through the general boundary integrals.
                    let outcome = part
                        .measure_body(MeasureBodyRequest::new(body.clone()))
                        .unwrap()
                        .into_result()
                        .unwrap();
                    let measure = outcome
                        .measure()
                        .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
                    assert!(
                        (measure.volume() - expected).abs() <= 1e-11 * expected,
                        "{name}: {} vs {expected}",
                        measure.volume()
                    );
                    // Pappus: each side sweeps its length times its mean
                    // distance; a partial turn adds the two end faces.
                    let swept = (outer * outer - inner * inner) + (high - low) * (outer + inner);
                    let ends = match extent {
                        RevolveExtent::Full => 0.0,
                        _ => 2.0 * (outer - inner) * (high - low),
                    };
                    let area = angle * swept + ends;
                    assert!(
                        (measure.surface_area() - area).abs() <= 1e-11 * area,
                        "{name}: area {} vs {area}",
                        measure.surface_area()
                    );
                    // The faceted volume is an independent estimate; one
                    // placement is enough for it.
                    if frame != Frame::world() || along != [0.0, 1.0] {
                        continue;
                    }
                    let mesh = part
                        .tessellate_body(TessellateBodyRequest::new(
                            body,
                            TessOptions {
                                chord_tol: 2e-3,
                                max_edge_len: None,
                            },
                        ))
                        .unwrap()
                        .into_result()
                        .unwrap();
                    assert!(
                        (mesh.enclosed_volume() - expected).abs() < 2e-2 * expected,
                        "{name}: mesh {} vs {expected}",
                        mesh.enclosed_volume()
                    );
                }
            }
        }
    }

    /// Slanted lines and arcs sweep cones, spheres and tori.
    #[test]
    fn curved_regions_revolve_to_solids_with_pappus_measures() {
        let tilted = Frame::new(
            crate::Point3::new(3.0, -1.2, 2.5),
            crate::Vec3::new(0.36, 0.48, 0.8),
            crate::Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        let y_axis = [point(0.0, -1.0), point(0.0, 1.0)];
        let (r, big, small) = (1.3, 2.4, 0.7);
        // Region, first moment about the axis, swept length times mean
        // distance, area, faces after a whole and after a partial turn.
        type Case = (&'static str, PlanarRegion, f64, f64, f64, usize, usize);
        let cases: [Case; 4] = [
            (
                "bicone ring",
                PlanarRegion::polygon(&[
                    point(1.0, 0.0),
                    point(2.0, -1.0),
                    point(3.0, 0.0),
                    point(2.0, 1.0),
                ]),
                // A square of side sqrt(2) centred at distance 2.
                2.0 * 2.0,
                4.0 * 2.0_f64.sqrt() * 2.0,
                2.0,
                4,
                6,
            ),
            (
                "ball",
                PlanarRegion::new(vec![
                    RegionSegment::Arc {
                        to: point(0.0, r),
                        center: point(0.0, 0.0),
                        ccw: true,
                    },
                    RegionSegment::Line { to: point(0.0, -r) },
                ]),
                2.0 * r * r * r / 3.0,
                2.0 * r * r,
                0.5 * PI * r * r,
                1,
                3,
            ),
            (
                "torus",
                PlanarRegion::circle(point(big, 0.4), small),
                PI * small * small * big,
                2.0 * PI * small * big,
                PI * small * small,
                1,
                3,
            ),
            (
                "stadium ring",
                PlanarRegion::new(slot(2.0, 0.8, 0.5)),
                (2.0 * 0.8 * 2.0 * 0.5 + PI * 0.25) * 2.0,
                (4.0 * 0.8 + 2.0 * PI * 0.5) * 2.0,
                2.0 * 0.8 * 2.0 * 0.5 + PI * 0.25,
                4,
                6,
            ),
        ];
        for frame in [Frame::world(), tilted] {
            for (name, region, moment, swept, area, whole_faces, part_faces) in cases.clone() {
                for extent in [RevolveExtent::Full, RevolveExtent::Angle(2.2)] {
                    let (angle, ends, faces) = match extent {
                        RevolveExtent::Full => (2.0 * PI, 0.0, whole_faces),
                        _ => (2.2, 2.0 * area, part_faces),
                    };
                    let mut session = Kernel::new().create_session();
                    let part_id = session.create_part();
                    let outcome = revolve(
                        &mut session,
                        &part_id,
                        frame,
                        region.clone(),
                        y_axis,
                        extent,
                    );
                    let body = outcome.body().unwrap_or_else(|| {
                        panic!("{name} {extent:?} was refused: {:?}", outcome.refusal())
                    });
                    let part = session.part(part_id).unwrap();
                    assert_eq!(
                        part.body(body.clone()).unwrap().faces().unwrap().count(),
                        faces,
                        "{name} {extent:?}"
                    );
                    let outcome = part
                        .measure_body(MeasureBodyRequest::new(body))
                        .unwrap()
                        .into_result()
                        .unwrap();
                    let measure = outcome
                        .measure()
                        .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
                    let (volume, surface) = (angle * moment, angle * swept + ends);
                    assert!(
                        (measure.volume() - volume).abs() <= 1e-11 * volume,
                        "{name} {extent:?}: {} vs {volume}",
                        measure.volume()
                    );
                    assert!(
                        (measure.surface_area() - surface).abs() <= 1e-11 * surface,
                        "{name} {extent:?}: area {} vs {surface}",
                        measure.surface_area()
                    );
                }
            }
        }
    }

    #[test]
    fn regions_that_cannot_be_revolved_are_refused_with_the_rule() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let y_axis = [point(0.0, 0.0), point(0.0, 1.0)];
        let square = |low: f64| {
            PlanarRegion::polygon(&[
                point(low, 0.0),
                point(low + 2.0, 0.0),
                point(low + 2.0, 1.0),
                point(low, 1.0),
            ])
        };
        let pointed = PlanarRegion::polygon(&[point(0.0, 0.0), point(1.0, 0.0), point(0.0, 1.0)]);
        let full = RevolveExtent::Full;
        type Case = (
            PlanarRegion,
            [Point2; 2],
            RevolveExtent,
            RegionFaultKind,
            Option<usize>,
        );
        let cases: [Case; 6] = [
            (
                square(-1.0),
                y_axis,
                full,
                RegionFaultKind::CrossesAxis,
                None,
            ),
            (pointed, y_axis, full, RegionFaultKind::ConeApex, Some(0)),
            (
                PlanarRegion::circle(point(1.0, 0.0), 1.0),
                y_axis,
                full,
                RegionFaultKind::SpindleTorus,
                Some(0),
            ),
            (
                square(1.0),
                [point(0.0, 0.0), point(0.0, 0.0)],
                full,
                RegionFaultKind::InvalidAxis,
                None,
            ),
            (
                square(1.0),
                y_axis,
                RevolveExtent::Angle(0.0),
                RegionFaultKind::InvalidDimension,
                None,
            ),
            (
                square(1.0),
                y_axis,
                RevolveExtent::Angle(7.0),
                RegionFaultKind::InvalidDimension,
                None,
            ),
        ];
        for (region, axis, extent, kind, loop_index) in cases {
            let outcome = revolve(&mut session, &part_id, Frame::world(), region, axis, extent);
            let Some(SolidRefusal::InvalidRegion(fault)) = outcome.refusal() else {
                panic!("expected an invalid-region refusal for {kind:?}: {outcome:?}");
            };
            assert_eq!(fault.kind(), kind);
            assert_eq!(fault.loops(), [loop_index, None]);
        }
        assert_eq!(session.part(part_id).unwrap().bodies().count(), 0);
    }

    #[test]
    fn invalid_regions_are_refused_with_the_rule_and_location() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let square = [
            point(0.0, 0.0),
            point(4.0, 0.0),
            point(4.0, 4.0),
            point(0.0, 4.0),
        ];
        // Asymmetric, so the crossing loop still encloses signed area.
        let bow_tie = [
            point(0.0, 0.0),
            point(4.0, 3.0),
            point(4.0, 0.0),
            point(0.0, 2.0),
        ];
        let cases: [(PlanarRegion, f64, RegionFaultKind, [Option<usize>; 2]); 5] = [
            (
                PlanarRegion::polygon(&bow_tie),
                1.0,
                RegionFaultKind::SelfIntersection,
                [Some(0), None],
            ),
            (
                PlanarRegion::polygon(&square).with_circle_hole(point(9.0, 2.0), 1.0),
                1.0,
                RegionFaultKind::HoleOutsideOuter,
                [Some(1), None],
            ),
            (
                PlanarRegion::polygon(&square).with_circle_hole(point(4.0, 2.0), 1.0),
                1.0,
                RegionFaultKind::LoopsIntersect,
                [Some(0), Some(1)],
            ),
            (
                PlanarRegion::polygon(&square),
                0.0,
                RegionFaultKind::InvalidDimension,
                [None, None],
            ),
            (
                PlanarRegion::new(Vec::new()),
                1.0,
                RegionFaultKind::EmptyLoop,
                [Some(0), None],
            ),
        ];
        for (region, height, kind, loops) in cases {
            let outcome = extrude(&mut session, &part_id, region, height);
            let Some(SolidRefusal::InvalidRegion(fault)) = outcome.refusal() else {
                panic!("expected an invalid-region refusal for {kind:?}: {outcome:?}");
            };
            assert_eq!(fault.kind(), kind);
            assert_eq!(fault.loops(), loops);
        }
        assert_eq!(session.part(part_id).unwrap().bodies().count(), 0);
    }
}
