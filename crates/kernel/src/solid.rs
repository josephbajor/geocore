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
    RevolveAxis, RevolveSweep,
};

use crate::operation::{BodyCreated, ChangeJournal, OperationOutcome, OperationSettings};
use crate::{BodyId, EdgeId, Error, FaceId, Frame, PartEdit, Point2, Result};

mod region;
mod through;

pub use region::{PlanarRegion, RegionFault, RegionFaultKind, RegionSegment};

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

/// Typed request to sweep a planar region into a solid.
///
/// The region lies in the frame's `(x, y)` plane and is swept by `height`
/// along the frame's positive `z` axis, or over another
/// [`extent`](Self::with_extent). Lines become planar side faces, arcs
/// partial cylindrical faces, and whole circles complete cylindrical faces;
/// under a [`draft`](Self::with_draft) lines become leaning planes and arcs
/// and circles cones. An ellipse, elliptical arc or spline becomes one face
/// on a spline surface; a region with one takes no draft and no wall.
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

/// Typed request to revolve a planar region about an axis in its plane.
///
/// The region lies in the frame's `(x, y)` plane, on one side of the axis
/// through `axis[0]` toward `axis[1]` (region coordinates). It may run
/// along the axis but not cross it or touch it at an isolated point. Lines
/// sweep planes, cylinders and cones; arcs sweep spheres (centred on the
/// axis) and tori; ellipses, elliptical arcs and splines sweep spline
/// surfaces.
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
    /// Revolve a planar region into one checked solid.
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
            let built = match region.lines_and_arcs() {
                Ok(profile) => build::revolve_traced(&frame, &profile, axis, sweep),
                Err(_) => build::revolve_curves(&frame, &region.curves(), axis, sweep),
            };
            built.map_err(invalid_region)
        })
    }

    /// Sweep a planar region into one checked solid.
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
            let profile = match region.lines_and_arcs() {
                Ok(profile) => profile,
                Err(free) => return extrude_free_form(&frame, &region, &extrusion, wall, free),
            };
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

/// Extrude a region whose segment `free` is an ellipse or a spline.
fn extrude_free_form(
    frame: &Frame,
    region: &PlanarRegion,
    extrusion: &Extrusion,
    wall: Option<[f64; 2]>,
    free: RegionFault,
) -> core::result::Result<Generated, SolidRefusal> {
    if wall.is_some() || extrusion.draft.is_some_and(|draft| draft.angle != 0.0) {
        return Err(SolidRefusal::InvalidRegion(free));
    }
    let (backward, forward) = match extrusion.extent {
        ExtrudeExtent::Forward(height) => (0.0, height),
        ExtrudeExtent::Symmetric(height) => (0.5 * height, 0.5 * height),
        ExtrudeExtent::TwoSided { forward, backward } => (backward, forward),
    };
    // The generator refuses a sum that is not finite and positive.
    if !(backward >= 0.0 && forward >= 0.0) {
        return Err(invalid_region(BuildError::InvalidDimension(
            "extrusion height",
        )));
    }
    let base = if backward > 0.0 {
        frame.with_origin(frame.point_at(0.0, 0.0, -backward))
    } else {
        *frame
    };
    build::extrude_curves(&base, &region.curves(), backward + forward).map_err(invalid_region)
}

fn invalid_region(error: BuildError) -> SolidRefusal {
    SolidRefusal::InvalidRegion(RegionFault::from_build(error))
}

#[cfg(test)]
mod tests_free_form;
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

    /// Topology's own mesher does not take spline walls and says so.
    #[test]
    fn the_topological_mesher_fails_on_an_elliptic_wall_without_a_panic() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let ellipse = RegionSegment::Ellipse {
            center: point(1.0, 0.5),
            axis: Vec2::new(1.5, 0.0),
            other: 0.8,
        };
        let region = PlanarRegion::new(vec![ellipse]);
        let body = extrude(&mut session, &part_id, region, 2.0).body().unwrap();
        let options = TessOptions {
            chord_tol: 0.01,
            max_edge_len: None,
        };
        let part = session.part(part_id).unwrap();
        let outcome = part
            .tessellate_body(TessellateBodyRequest::new(body, options))
            .unwrap();
        assert!(outcome.into_result().is_err());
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
