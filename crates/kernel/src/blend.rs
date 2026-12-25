//! Edge blends through the neutral modeling layer.
//!
//! A chamfer or a constant-radius fillet replaces sharp edges of a solid by
//! blend faces. The body is read into the neutral boundary form, each edge's
//! blend is made there by the general Boolean engine, and the result is
//! lowered and committed as a new body; the source body stays live. The Full
//! report of the result is returned as evidence and may be indeterminate.

use kcore::operation::OperationScope;
use kmodel::blend::{BlendDomain, BlendError, EdgeBlend};
use kmodel::brep::EdgeIx;

use crate::boolean::{BooleanBudgetProfile, GeneralBooleanRefusal, validate_operand};
use crate::lower::Lowered;
use crate::operation::{
    ChangeJournal, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::{BodyCheckReport, BodyId, EdgeId, Error, PartEdit, Result};

/// The shape of an edge blend.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EdgeBlendShape {
    /// A flat face meeting both neighbouring faces at `distance` from the
    /// edge.
    Chamfer {
        /// Distance from the edge along each neighbouring face.
        distance: f64,
    },
    /// A circular face of `radius` tangent to both neighbouring faces.
    Fillet {
        /// Blend radius.
        radius: f64,
    },
}

/// Request to blend edges of one solid body.
///
/// Supported edges are straight edges between planar faces and circles or
/// circular arcs between faces of revolution about the circle's axis
/// (planes normal to it, coaxial cylinders and cones). Edges meeting at a
/// vertex are blended independently, so chamfers mitre there.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendEdgesRequest {
    body: BodyId,
    edges: Vec<EdgeId>,
    shape: EdgeBlendShape,
    settings: OperationSettings,
}

impl BlendEdgesRequest {
    /// Construct a request using default operation settings.
    pub fn new(body: BodyId, edges: Vec<EdgeId>, shape: EdgeBlendShape) -> Self {
        Self {
            body,
            edges,
            shape,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body whose edges are blended.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Edges to blend.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// Blend shape.
    pub const fn shape(&self) -> EdgeBlendShape {
        self.shape
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Why an edge cannot be blended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendEdgeFault {
    /// The edge is neither a straight segment nor a circle or circular arc.
    Carrier,
    /// The neighbouring faces are not two planes (straight edge) or faces
    /// of revolution about the circle's axis (circular edge).
    Faces,
    /// The faces meet smoothly: there is nothing to blend.
    Smooth,
    /// The faces meet at a knife edge.
    Sharp,
    /// The faces at an end of the edge are outside the supported layouts.
    End,
    /// Three fillets meet at a vertex that is not a corner of three planar
    /// faces with all three edges convex or all three concave.
    Corner,
}

/// Why a blend built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BlendRefusal {
    /// No edge was named.
    NoEdges,
    /// The blend size is not finite and positive.
    InvalidSize,
    /// The body has a carrier or boundary form the neutral layer does not
    /// read.
    BodyOutsideDomain,
    /// A named edge is not an edge of the body.
    EdgeNotOnBody {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge is named twice.
    DuplicateEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge is outside the supported configurations.
    EdgeOutsideDomain {
        /// The edge.
        edge: EdgeId,
        /// What rules it out.
        fault: BlendEdgeFault,
    },
    /// The blend's own geometry cannot be generated at this size (for
    /// example it would reach the axis of a circular edge).
    ToolRejected {
        /// The edge.
        edge: EdgeId,
    },
    /// The general Boolean engine refused to apply an edge's blend.
    EngineRefused {
        /// The edge.
        edge: EdgeId,
        /// The engine's reason.
        reason: GeneralBooleanRefusal,
    },
    /// The blend is larger than a neighbouring face or runs into other
    /// geometry.
    Interference {
        /// The edge.
        edge: EdgeId,
    },
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the candidate, which was rolled back.
    FullValidationRejected {
        /// Full evidence; the body identities are stale.
        reports: Vec<BodyCheckReport>,
    },
}

/// A committed blend.
#[derive(Debug)]
pub struct BlendCreated {
    body: BodyId,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

impl BlendCreated {
    /// The blended body. The source body is still live.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Deterministic committed mutation evidence.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }

    /// Full evidence for the blended body; empty when the Full proof
    /// exhausted its work budget and the commit rests on the Fast check.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }
}

/// Complete value outcome of an edge blend.
#[derive(Debug)]
#[non_exhaustive]
pub enum BlendOutcome {
    /// The blended solid was committed as a new body.
    Created(BlendCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(BlendRefusal),
}

impl BlendOutcome {
    /// Blended body, when the operation succeeded.
    pub fn body(&self) -> Option<BodyId> {
        match self {
            Self::Created(created) => Some(created.body()),
            Self::Refused(_) => None,
        }
    }

    /// Committed result, absent after a refusal.
    pub fn into_created(self) -> Option<BlendCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&BlendRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl PartEdit<'_> {
    /// Chamfer or fillet edges of a solid body.
    ///
    /// Wrong-part and stale identities are rejected before operation
    /// settings are validated. The source body remains live; on success the
    /// blended solid is committed atomically as a new body. A blend that
    /// cannot be made is a typed refusal and leaves the part unchanged.
    pub fn blend_edges(
        &mut self,
        request: BlendEdgesRequest,
    ) -> Result<OperationOutcome<BlendOutcome>> {
        let BlendEdgesRequest {
            body,
            edges,
            shape,
            settings,
        } = request;
        validate_operand(self, &body)?;
        for edge in &edges {
            if edge.part() != &self.id {
                return Err(Error::WrongPart {
                    expected: self.id.clone(),
                    actual: edge.part().clone(),
                });
            }
        }
        let tolerances = settings.tolerances();
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&BooleanBudgetProfile::v1_defaults()),
        );
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> Result<BlendOutcome> {
            let refused = |refusal| Ok(BlendOutcome::Refused(refusal));
            if edges.is_empty() {
                return refused(BlendRefusal::NoEdges);
            }
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return refused(BlendRefusal::BodyOutsideDomain);
            };
            // Each store edge names the neutral edge read from it.
            let mut indices: Vec<EdgeIx> = Vec::with_capacity(edges.len());
            let mut named: Vec<&EdgeId> = Vec::with_capacity(edges.len());
            for (position, edge) in edges.iter().enumerate() {
                if edges[..position].contains(edge) {
                    return refused(BlendRefusal::DuplicateEdge { edge: edge.clone() });
                }
                let Some(index) = brep
                    .edges
                    .iter()
                    .position(|candidate| candidate.sources.contains(&edge.raw()))
                else {
                    return refused(BlendRefusal::EdgeNotOnBody { edge: edge.clone() });
                };
                // Pieces of one closed edge name the same neutral edge.
                if !indices.contains(&EdgeIx(index)) {
                    indices.push(EdgeIx(index));
                    named.push(edge);
                }
            }
            let shape = match shape {
                EdgeBlendShape::Chamfer { distance } => EdgeBlend::Chamfer { distance },
                EdgeBlendShape::Fillet { radius } => EdgeBlend::Fillet { radius },
            };
            let blended = match kmodel::blend::blend_edges(&brep, &indices, shape) {
                Ok(blended) => blended,
                Err(error) => {
                    let name = |index: EdgeIx| {
                        indices
                            .iter()
                            .position(|candidate| *candidate == index)
                            .map_or_else(|| edges[0].clone(), |at| named[at].clone())
                    };
                    return refused(match error {
                        BlendError::InvalidSize => BlendRefusal::InvalidSize,
                        BlendError::InvalidIndex => BlendRefusal::BodyOutsideDomain,
                        BlendError::DuplicateEdge { edge } => {
                            BlendRefusal::DuplicateEdge { edge: name(edge) }
                        }
                        BlendError::OutsideDomain { edge, reason } => {
                            BlendRefusal::EdgeOutsideDomain {
                                edge: name(edge),
                                fault: match reason {
                                    BlendDomain::Carrier => BlendEdgeFault::Carrier,
                                    BlendDomain::Faces => BlendEdgeFault::Faces,
                                    BlendDomain::Smooth => BlendEdgeFault::Smooth,
                                    BlendDomain::Sharp => BlendEdgeFault::Sharp,
                                    BlendDomain::End => BlendEdgeFault::End,
                                    BlendDomain::Corner => BlendEdgeFault::Corner,
                                },
                            }
                        }
                        BlendError::Tool { edge, .. } => {
                            BlendRefusal::ToolRejected { edge: name(edge) }
                        }
                        BlendError::Boolean { edge, error } => BlendRefusal::EngineRefused {
                            edge: name(edge),
                            reason: GeneralBooleanRefusal::from_engine(error),
                        },
                        BlendError::Interference { edge } | BlendError::Measure { edge } => {
                            BlendRefusal::Interference { edge: name(edge) }
                        }
                    });
                }
            };
            if blended.solids.len() != 1 {
                return refused(BlendRefusal::LoweringRejected);
            }
            let lowered = crate::lower::commit_lowered(self, &[&blended], tolerances, &mut scope)?;
            match lowered {
                Lowered::Committed {
                    bodies,
                    journal,
                    checks,
                } => {
                    let [raw] = bodies[..] else {
                        return Err(kcore::error::Error::InvalidGeometry {
                            reason: "a one-solid blend lowered to several bodies",
                        }
                        .into());
                    };
                    Ok(BlendOutcome::Created(BlendCreated {
                        body: BodyId::new(part.clone(), raw),
                        journal: ChangeJournal::from_raw(part.clone(), journal),
                        reports: checks
                            .iter()
                            .map(|check| adapt_transaction_check(&part, check))
                            .collect(),
                    }))
                }
                Lowered::LoweringRejected(_) => refused(BlendRefusal::LoweringRejected),
                Lowered::FastFaults(fault_count) => {
                    refused(BlendRefusal::CandidateTopologyInvalid { fault_count })
                }
                Lowered::FullFaults(checks) => refused(BlendRefusal::FullValidationRejected {
                    reports: checks
                        .iter()
                        .map(|check| adapt_transaction_check(&part, check))
                        .collect(),
                }),
            }
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        AnalyticCurve, BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanStrategy,
        CheckBodyRequest, CheckLevel, CheckOutcome, CylinderRequest, DeleteBodyRequest,
        ExportStepRequest, Frame, ImportStepRequest, Kernel, MeasureBodyRequest, PartId, Point3,
        Session, TessOptions, TessellateBodyRequest, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn frames() -> [Frame; 2] {
        [
            Frame::world(),
            Frame::new(
                Point3::new(0.3, -1.2, 2.5),
                Vec3::new(0.36, 0.48, 0.8),
                Vec3::new(0.8, -0.6, 0.0),
            )
            .unwrap(),
        ]
    }

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9
    }

    /// What a test can see of an edge, in the coordinates of `frame`.
    struct Seen {
        /// End points; empty for a closed edge without a vertex.
        ends: Vec<[f64; 3]>,
        /// Centre and radius, for a circular edge.
        circle: Option<([f64; 3], f64)>,
    }

    fn edges_where(
        session: &Session,
        part: &PartId,
        body: &BodyId,
        frame: &Frame,
        wanted: impl Fn(&Seen) -> bool,
    ) -> Vec<EdgeId> {
        let part = session.part(part.clone()).unwrap();
        let local = |point: Point3| {
            let v = frame.to_local(point);
            [v.x, v.y, v.z]
        };
        let body = part.body(body.clone()).unwrap();
        let mut found = Vec::new();
        for edge in body.edges().unwrap() {
            let view = part.edge(edge.clone()).unwrap();
            let ends = view
                .vertices()
                .into_iter()
                .flatten()
                .map(|vertex| local(part.vertex(vertex).unwrap().position().unwrap()))
                .collect();
            let circle = view
                .curve()
                .and_then(|curve| part.curve(curve).unwrap().analytic())
                .and_then(|curve| match curve {
                    AnalyticCurve::Circle { frame, radius } => {
                        Some((local(frame.origin()), radius))
                    }
                    _ => None,
                });
            if wanted(&Seen { ends, circle }) {
                found.push(edge);
            }
        }
        found
    }

    fn block(session: &mut Session, part: &PartId, frame: Frame, extents: [f64; 3]) -> BodyId {
        session
            .edit_part(part.clone())
            .unwrap()
            .create_block(BlockRequest::new(frame, extents))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn blend(
        session: &mut Session,
        part: &PartId,
        body: &BodyId,
        edges: Vec<EdgeId>,
        shape: EdgeBlendShape,
    ) -> BlendOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .blend_edges(BlendEdgesRequest::new(body.clone(), edges, shape))
            .unwrap()
            .into_result()
            .unwrap()
    }

    fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64) {
        let outcome = session
            .part(part.clone())
            .unwrap()
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let measure = outcome.measure().expect("measured");
        (measure.volume(), measure.surface_area())
    }

    fn assert_measures(name: &str, measured: (f64, f64), volume: f64, area: f64) {
        assert!(
            (measured.0 - volume).abs() <= 1e-10 * volume,
            "{name}: volume {} vs {volume}",
            measured.0
        );
        assert!(
            (measured.1 - area).abs() <= 1e-10 * area,
            "{name}: area {} vs {area}",
            measured.1
        );
    }

    /// One upright edge of a block, chamfered and filleted: the section
    /// removed is a right triangle or a square less a quarter disc.
    #[test]
    fn a_block_edge_is_chamfered_and_filleted() {
        let (dx, dy, dz, size) = (4.0, 3.0, 2.0, 0.5);
        let (volume, area) = (dx * dy * dz, 2.0 * (dx * dy + dy * dz + dz * dx));
        let cases = [
            (
                EdgeBlendShape::Chamfer { distance: size },
                0.5 * size * size,
                2.0_f64.sqrt() * size,
            ),
            (
                EdgeBlendShape::Fillet { radius: size },
                (1.0 - 0.25 * PI) * size * size,
                0.5 * PI * size,
            ),
        ];
        for frame in frames() {
            for (shape, section, across) in cases {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let solid = block(&mut session, &part, frame, [dx, dy, dz]);
                let upright = edges_where(&session, &part, &solid, &frame, |edge| {
                    edge.ends
                        .iter()
                        .all(|end| near(end[0], 2.0) && near(end[1], 1.5))
                });
                assert_eq!(upright.len(), 1);
                let outcome = blend(&mut session, &part, &solid, upright, shape);
                let blended = outcome
                    .body()
                    .unwrap_or_else(|| panic!("{shape:?}: {:?}", outcome.refusal()));
                assert_measures(
                    &format!("{shape:?}"),
                    measure(&session, &part, &blended),
                    volume - section * dz,
                    area - 2.0 * size * dz + across * dz - 2.0 * section,
                );
                let view = session.part(part.clone()).unwrap();
                assert_eq!(
                    view.body(blended.clone()).unwrap().faces().unwrap().count(),
                    7
                );
                let fast = view
                    .check_body(CheckBodyRequest::new(blended.clone(), CheckLevel::Fast))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert_eq!(fast.outcome(), CheckOutcome::Valid);
                // The faceted volume approaches the closed form.
                let mesh = view
                    .tessellate_body(TessellateBodyRequest::new(
                        blended.clone(),
                        TessOptions {
                            chord_tol: 1e-3,
                            max_edge_len: None,
                        },
                    ))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let exact = volume - section * dz;
                assert!((mesh.enclosed_volume() - exact).abs() <= 2e-3 * exact);
                // The source body is still there and can be deleted.
                assert_eq!(view.bodies().count(), 2);
                session
                    .edit_part(part.clone())
                    .unwrap()
                    .delete_body(DeleteBodyRequest::new(solid))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert_measures(
                    "after deleting the source",
                    measure(&session, &part, &blended),
                    volume - section * dz,
                    area - 2.0 * size * dz + across * dz - 2.0 * section,
                );
            }
        }
    }

    /// A drilled plate: both rims of the hole chamfered, then the four
    /// upright edges of the plate filleted, then written and read as STEP.
    #[test]
    fn a_drilled_plate_is_blended_in_two_steps_and_exchanged() {
        let (dx, dy, dz, bore, d, r) = (6.0, 5.0, 1.0, 1.5, 0.2, 0.75);
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let plate = block(&mut session, &part, frame, [dx, dy, dz]);
            let drill = session
                .edit_part(part.clone())
                .unwrap()
                .create_cylinder(CylinderRequest::new(
                    frame.with_origin(frame.point_at(0.0, 0.0, -2.0)),
                    bore,
                    4.0,
                ))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let drilled = session
                .edit_part(part.clone())
                .unwrap()
                .boolean_bodies(
                    BooleanBodiesRequest::new(BooleanOperation::Subtract, plate, drill)
                        .with_strategy(BooleanStrategy::General),
                )
                .unwrap()
                .into_result()
                .unwrap();
            let crate::BooleanOutcome::Success(crate::BooleanResult::Created(drilled)) = drilled
            else {
                panic!("drilling was refused");
            };
            let drilled = drilled.bodies()[0].clone();

            let rims = edges_where(&session, &part, &drilled, &frame, |edge| {
                edge.circle.is_some_and(|(_, radius)| near(radius, bore))
            });
            assert!(!rims.is_empty());
            let outcome = blend(
                &mut session,
                &part,
                &drilled,
                rims,
                EdgeBlendShape::Chamfer { distance: d },
            );
            let chamfered = outcome
                .body()
                .unwrap_or_else(|| panic!("rims: {:?}", outcome.refusal()));
            // Pappus: each rim loses a triangle of area d²/2 whose centroid
            // is d/3 outside the bore; a cone band replaces two strips.
            let ring = 2.0 * PI * 0.5 * d * d * (bore + d / 3.0);
            let volume = dx * dy * dz - PI * bore * bore * dz - 2.0 * ring;
            let area = 2.0 * (dx * dy - PI * bore * bore)
                + 2.0 * (dx + dy) * dz
                + 2.0 * PI * bore * dz
                + 2.0
                    * (PI * (2.0 * bore + d) * 2.0_f64.sqrt() * d
                        - PI * ((bore + d).powi(2) - bore * bore)
                        - 2.0 * PI * bore * d);
            assert_measures(
                "chamfered rims",
                measure(&session, &part, &chamfered),
                volume,
                area,
            );

            let upright = edges_where(&session, &part, &chamfered, &frame, |edge| {
                edge.ends.len() == 2
                    && near(edge.ends[0][0], edge.ends[1][0])
                    && near(edge.ends[0][1], edge.ends[1][1])
                    && near(edge.ends[0][0].abs(), 3.0)
                    && near(edge.ends[0][1].abs(), 2.5)
            });
            assert_eq!(upright.len(), 4);
            let outcome = blend(
                &mut session,
                &part,
                &chamfered,
                upright,
                EdgeBlendShape::Fillet { radius: r },
            );
            let rounded = outcome
                .body()
                .unwrap_or_else(|| panic!("corners: {:?}", outcome.refusal()));
            let corners = (4.0 - PI) * r * r;
            let volume = volume - corners * dz;
            let area = area - 2.0 * corners + (2.0 * PI * r - 8.0 * r) * dz;
            assert_measures(
                "rounded corners",
                measure(&session, &part, &rounded),
                volume,
                area,
            );

            // Through STEP and back.
            let text = session
                .part(part.clone())
                .unwrap()
                .export_step(ExportStepRequest::new(vec![rounded.clone()]))
                .unwrap()
                .into_result()
                .unwrap()
                .written()
                .expect("exported")
                .text()
                .to_owned();
            let copy = session.create_part();
            let imported = session
                .edit_part(copy.clone())
                .unwrap()
                .import_step(ImportStepRequest::new(text.as_bytes()))
                .unwrap()
                .into_result()
                .unwrap();
            let bodies = imported.imported().expect("imported").bodies().to_vec();
            assert_eq!(bodies.len(), 1);
            assert_measures(
                "re-imported",
                measure(&session, &copy, &bodies[0]),
                volume,
                area,
            );
        }
    }

    #[test]
    fn blends_that_cannot_be_made_are_refused_and_change_nothing() {
        let frame = Frame::world();
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let solid = block(&mut session, &part, frame, [4.0, 3.0, 2.0]);
        let other = block(
            &mut session,
            &part,
            frame.with_origin(Point3::new(10.0, 0.0, 0.0)),
            [1.0, 1.0, 1.0],
        );
        let upright = edges_where(&session, &part, &solid, &frame, |edge| {
            edge.ends
                .iter()
                .all(|end| near(end[0], 2.0) && near(end[1], 1.5))
        });
        let foreign = edges_where(&session, &part, &other, &frame, |_| true);
        let chamfer = |distance: f64| EdgeBlendShape::Chamfer { distance };
        let edge = upright[0].clone();

        let cases: [(Vec<EdgeId>, EdgeBlendShape, BlendRefusal); 6] = [
            (Vec::new(), chamfer(0.2), BlendRefusal::NoEdges),
            (upright.clone(), chamfer(0.0), BlendRefusal::InvalidSize),
            (
                upright.clone(),
                EdgeBlendShape::Fillet { radius: f64::NAN },
                BlendRefusal::InvalidSize,
            ),
            (
                vec![foreign[0].clone()],
                chamfer(0.2),
                BlendRefusal::EdgeNotOnBody {
                    edge: foreign[0].clone(),
                },
            ),
            (
                vec![edge.clone(), edge.clone()],
                chamfer(0.2),
                BlendRefusal::DuplicateEdge { edge: edge.clone() },
            ),
            // Wider than the face beside the edge.
            (
                upright.clone(),
                chamfer(3.5),
                BlendRefusal::Interference { edge: edge.clone() },
            ),
        ];
        for (edges, shape, expected) in cases {
            let outcome = blend(&mut session, &part, &solid, edges, shape);
            assert_eq!(outcome.refusal(), Some(&expected));
            assert_eq!(session.part(part.clone()).unwrap().bodies().count(), 2);
        }

        // An edge of another part is an identity error, not a refusal.
        let elsewhere = session.create_part();
        let stray = block(&mut session, &elsewhere, frame, [1.0, 1.0, 1.0]);
        let stray_edges = edges_where(&session, &elsewhere, &stray, &frame, |_| true);
        let result = session
            .edit_part(part.clone())
            .unwrap()
            .blend_edges(BlendEdgesRequest::new(
                solid,
                vec![stray_edges[0].clone()],
                chamfer(0.2),
            ));
        assert!(matches!(result, Err(Error::WrongPart { .. })));
    }
}
