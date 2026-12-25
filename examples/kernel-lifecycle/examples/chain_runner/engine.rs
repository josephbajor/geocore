//! Executes recipe steps through the public facade and measures each result.

use std::panic::{AssertUnwindSafe, catch_unwind};

use kernel::{
    AnalyticCurve, AnalyticSurface, BlendEdgesRequest, BlockRequest, BodyEmbeddingOutcome,
    BodyEmbeddingRequest, BodyId, BodyInquiry, BodyInquiryRequest, BooleanBodiesRequest,
    BooleanOperation, BooleanOutcome, BooleanResult, BooleanStrategy, BooleanToolsOutcome,
    BooleanToolsRequest, BoundaryEntity, CheckBodyRequest, CheckLevel, CheckOutcome,
    CircularPatternRequest, ConeRequest, CylinderRequest, DeleteFacesRequest, DraftFacesRequest,
    EdgeBlendShape, EdgeId, EvalBudgetProfile, ExportStepRequest, ExtrudeExtent,
    ExtrudeRegionRequest, FaceId, Frame, ImportStepRequest, Kernel, LinearPatternRequest,
    MeasureBodyRequest, MeshBodyRequest, MeshOptions, MirrorBodyRequest, MoveFacesRequest,
    OffsetFacesRequest, OperationSettings, Part, PartEdit, PartId, PlanarRegion, Point3,
    RevolveRegionRequest, ScaleBodyRequest, Sense, Session, ShellBodyRequest, ShellSide,
    SphereRequest, SweepRegionRequest, TorusRequest, Transform, TransformBodyRequest, Vec3,
};

use super::recipe::{Operation, Selector, Solid};

/// What happened to one step.
#[derive(Debug, Clone, PartialEq)]
pub enum Verdict {
    /// The step was committed and is now the current state.
    Committed,
    /// The kernel refused: short typed label and the full refusal.
    Refused(String, String),
    /// The recipe's own selection failed; the kernel was not asked.
    Unselected(&'static str),
    /// The kernel panicked.
    Panicked(String),
}

/// Measures of the solid a step produced.
#[derive(Debug, Clone, Default)]
pub struct Measures {
    /// Volume, area and centroid from the boundary integrals.
    pub volume: f64,
    /// Total surface area.
    pub area: f64,
    /// Volume centroid.
    pub centroid: [f64; 3],
    /// Bodies, faces, edges and vertices.
    pub counts: [usize; 4],
    /// `ok`, or how the Fast check or measurement failed.
    pub fast: String,
}

/// Optional cross-checks of a committed solid against its own exports.
#[derive(Debug, Clone, Default)]
pub struct CrossChecks {
    /// `ok`, `refused:..` or `WRONG:..`.
    pub mesh: String,
    /// `ok`, `refused:..` or `WRONG:..` for the kernel's own re-read.
    pub step: String,
    /// `ok`, `violated:..`, `undecided:..` or `outside`: the kernel's
    /// certified self-intersection check.
    pub embedding: String,
    /// The STEP text, when it was written.
    pub text: Option<String>,
}

/// One session building one part, with every earlier state kept for undo.
pub struct Engine {
    session: Session,
    part: PartId,
    states: Vec<Vec<BodyId>>,
    /// Entities the last step selected.
    pub selected: usize,
    /// How the last pattern came out with all its tools in one operation:
    /// `same`, `WRONG:..` or a refusal; empty when that does not apply.
    pub at_once: String,
}

type AnyError = Box<dyn std::error::Error>;
/// A step's bodies, or its verdict when it made none.
type Built = Result<Vec<BodyId>, Verdict>;

/// The leading identifier of a debug form.
fn ident(text: &str) -> &str {
    let end = text
        .find(|c: char| !(c.is_alphanumeric() || c == '_'))
        .unwrap_or(text.len());
    &text[..end]
}

/// Short label of a typed refusal: its variant and any nested reason.
pub fn label(refusal: &impl std::fmt::Debug) -> String {
    let text = format!("{refusal:?}");
    let text = text.strip_prefix("Some(").unwrap_or(&text);
    let mut label = ident(text).to_owned();
    if let Some(rest) = text.get(label.len()..) {
        if let Some(inner) = rest.strip_prefix('(') {
            label = format!("{label}:{}", ident(inner));
        }
        for key in ["reason: ", "fault: ", "kind: "] {
            if let Some(at) = rest.find(key) {
                label = format!("{label}:{}", ident(&rest[at + key.len()..]));
                break;
            }
        }
    }
    label
}

fn refused(refusal: &impl std::fmt::Debug) -> Verdict {
    let mut full = format!("{refusal:?}").replace(['\t', '\n'], " ");
    if let Some((cut, _)) = full.char_indices().nth(240) {
        full.truncate(cut);
    }
    Verdict::Refused(label(refusal), full)
}

fn failed(stage: &str, error: impl std::fmt::Display) -> Verdict {
    let text = error.to_string().replace(['\t', '\n'], " ");
    Verdict::Refused(format!("Error:{stage}"), text)
}

/// Settings whose graph budget does not depend on the size of the solid.
fn generous() -> OperationSettings {
    OperationSettings::new().with_budget_overrides(EvalBudgetProfile::for_limits(64, 1_usize << 30))
}

/// Unwrap both error layers of a facade call into a refusal verdict.
macro_rules! outcome {
    ($stage:literal, $call:expr) => {
        match $call {
            Ok(outcome) => match outcome.into_result() {
                Ok(value) => value,
                Err(error) => return Err(failed($stage, error)),
            },
            Err(error) => return Err(failed($stage, error)),
        }
    };
}

impl Engine {
    /// A fresh session with one empty part.
    pub fn new() -> Self {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        Self {
            session,
            part,
            states: Vec::new(),
            selected: 0,
            at_once: String::new(),
        }
    }

    /// An engine that goes on from the bodies of another client's part.
    #[allow(dead_code)] // used by the feature-layer runner outside the tree
    pub fn adopt(session: Session, part: PartId, bodies: Vec<BodyId>) -> Self {
        Self {
            session,
            part,
            states: vec![bodies],
            selected: 0,
            at_once: String::new(),
        }
    }

    fn current(&self) -> Vec<BodyId> {
        self.states.last().cloned().unwrap_or_default()
    }

    /// A `LoweringRejected` refusal with the reason the kernel kept for it.
    fn with_reason(&mut self, verdict: Verdict) -> Verdict {
        match verdict {
            Verdict::Refused(label, detail) if label.ends_with("LoweringRejected") => {
                let reason = self
                    .edit()
                    .ok()
                    .and_then(|edit| edit.lowering_failure().map(|f| format!("{f:?}")));
                match reason {
                    Some(text) => {
                        let what = text.split_once("reason: ").map_or("", |(_, rest)| rest);
                        let text = text.replace(['\t', '\n'], " ");
                        Verdict::Refused(format!("{label}:{}", ident(what)), text)
                    }
                    None => Verdict::Refused(label, detail),
                }
            }
            other => other,
        }
    }

    fn edit(&mut self) -> Result<PartEdit<'_>, Verdict> {
        let part = self.part.clone();
        self.session
            .edit_part(part)
            .map_err(|error| failed("part", error))
    }

    /// The part the engine works on.
    pub fn view(&self) -> Result<Part<'_>, Verdict> {
        self.session
            .part(self.part.clone())
            .map_err(|error| failed("part", error))
    }

    /// Forget the last committed state.
    pub fn undo(&mut self) {
        self.states.pop();
    }

    /// Run one step; a committed one becomes the current state.
    pub fn step(&mut self, operation: &Operation) -> Verdict {
        self.selected = 0;
        self.at_once.clear();
        let built = catch_unwind(AssertUnwindSafe(|| self.build(operation)));
        match built {
            Ok(Ok(bodies)) => {
                self.states.push(bodies);
                Verdict::Committed
            }
            Ok(Err(verdict)) => self.with_reason(verdict),
            Err(payload) => Verdict::Panicked(
                payload
                    .downcast_ref::<String>()
                    .cloned()
                    .or_else(|| payload.downcast_ref::<&str>().map(|&s| s.to_owned()))
                    .unwrap_or_default()
                    .replace(['\t', '\n'], " "),
            ),
        }
    }

    fn solid(&mut self, solid: &Solid) -> Result<BodyId, Verdict> {
        let mut edit = self.edit()?;
        Ok(match solid {
            Solid::Block(frame, extents) => outcome!(
                "block",
                edit.create_block(BlockRequest::new(*frame, *extents))
            )
            .body(),
            Solid::Cylinder(frame, radius, height) => outcome!(
                "cylinder",
                edit.create_cylinder(CylinderRequest::new(*frame, *radius, *height))
            )
            .body(),
            Solid::Cone(frame, base, top, height) => outcome!(
                "cone",
                edit.create_cone(ConeRequest::new(*frame, *base, *top, *height))
            )
            .body(),
            Solid::Sphere(frame, radius) => outcome!(
                "sphere",
                edit.create_sphere(SphereRequest::new(*frame, *radius))
            )
            .body(),
            Solid::Torus(frame, major, minor) => outcome!(
                "torus",
                edit.create_torus(TorusRequest::new(*frame, *major, *minor))
            )
            .body(),
            Solid::Extrude(frame, region, height) => {
                extrude(edit, extrusion(*frame, region, *height))?
            }
            Solid::ExtrudeBoth(frame, region, [forward, backward], draft) => {
                let extent = ExtrudeExtent::TwoSided {
                    forward: *forward,
                    backward: *backward,
                };
                let request = extrusion(*frame, region, *forward).with_extent(extent);
                extrude(
                    edit,
                    match draft {
                        Some(draft) => request.with_draft(*draft),
                        None => request,
                    },
                )?
            }
            Solid::Wall(frame, region, height, [outward, inward]) => extrude(
                edit,
                extrusion(*frame, region, *height).with_wall(*outward, *inward),
            )?,
            Solid::Grown(frame, region, height, distance) => {
                let grown = region.offset(*distance).map_err(|fault| refused(&fault))?;
                let [region] = grown.as_slice() else {
                    return Err(Verdict::Unselected("several-regions"));
                };
                extrude(edit, extrusion(*frame, region, *height))?
            }
            Solid::Revolve(frame, region, axis, extent) => {
                let request = RevolveRegionRequest::new(*frame, region.clone(), *axis, *extent);
                let outcome = outcome!("revolve", edit.revolve_region(request));
                match outcome.refusal() {
                    Some(refusal) => return Err(refused(refusal)),
                    None => outcome.body().ok_or(Verdict::Unselected("no-body"))?,
                }
            }
            Solid::Sweep(frame, region, path) => {
                let request = SweepRegionRequest::new(*frame, region.clone(), path.clone());
                let outcome = outcome!("sweep", edit.sweep_region(request));
                match outcome.refusal() {
                    Some(refusal) => return Err(refused(refusal)),
                    None => outcome.body().ok_or(Verdict::Unselected("no-body"))?,
                }
            }
        })
    }

    fn boolean(&mut self, operation: BooleanOperation, left: &BodyId, right: &BodyId) -> Built {
        let request = BooleanBodiesRequest::new(operation, left.clone(), right.clone())
            .with_strategy(BooleanStrategy::General);
        match outcome!("boolean", self.edit()?.boolean_bodies(request)) {
            BooleanOutcome::Success(BooleanResult::Created(created)) => {
                Ok(created.bodies().to_vec())
            }
            BooleanOutcome::Success(_) => Ok(Vec::new()),
            BooleanOutcome::Refused(refusal) => Err(refused(&refusal)),
            other => Err(refused(&other)),
        }
    }

    /// One target and many tools in one operation.
    fn boolean_tools(
        &mut self,
        operation: BooleanOperation,
        target: &BodyId,
        tools: &[BodyId],
    ) -> Built {
        let (target, tools) = (target.clone(), tools.to_vec());
        let request = match operation {
            BooleanOperation::Subtract => BooleanToolsRequest::subtract(target, tools),
            BooleanOperation::Unite => BooleanToolsRequest::unite(target, tools),
            _ => return Err(Verdict::Unselected("tools-operation")),
        };
        match outcome!("tools", self.edit()?.boolean_tools(request)) {
            BooleanToolsOutcome::Success(BooleanResult::Created(created)) => {
                Ok(created.bodies().to_vec())
            }
            BooleanToolsOutcome::Success(_) => Ok(Vec::new()),
            BooleanToolsOutcome::Refused { refusal, .. } => Err(refused(&refusal)),
            other => Err(refused(&other)),
        }
    }

    /// A pattern's Boolean, tool by tool; the same with all tools at once is
    /// compared with it.
    fn pattern(
        &mut self,
        operation: BooleanOperation,
        current: Vec<BodyId>,
        tools: &[BodyId],
    ) -> Built {
        let at_once = match current.as_slice() {
            [target] => Some(self.boolean_tools(operation, target, tools)),
            _ => None,
        };
        let one_by_one = self.combine_all(operation, current, tools);
        self.at_once = match (&at_once, &one_by_one) {
            (None, _) => String::new(),
            (Some(Err(Verdict::Refused(..))), Err(_)) => "same".into(),
            (Some(Err(Verdict::Refused(label, _))), Ok(_)) => format!("refused:{label}"),
            (Some(Err(other)), _) => format!("WRONG:{other:?}"),
            (Some(Ok(bodies)), Err(_)) => format!("committed:{}", bodies.len()),
            (Some(Ok(bodies)), Ok(expected)) => {
                let (own, right) = (self.measure_bodies(bodies), self.measure_bodies(expected));
                let same = own.fast == right.fast
                    && own.counts == right.counts
                    && close(own.volume, right.volume, 1.0e-9)
                    && close(own.area, right.area, 1.0e-9);
                if same {
                    "same".into()
                } else {
                    format!(
                        "WRONG:V={:?} A={:?} {:?} {} for {:?} {:?} {:?}",
                        own.volume,
                        own.area,
                        own.counts,
                        own.fast,
                        right.volume,
                        right.area,
                        right.counts
                    )
                }
            }
        };
        one_by_one
    }

    /// Combine pairwise disjoint lumps with one tool.
    fn combine(&mut self, operation: BooleanOperation, lumps: Vec<BodyId>, tool: &BodyId) -> Built {
        if operation != BooleanOperation::Unite {
            let mut rest = Vec::new();
            for lump in &lumps {
                rest.extend(self.boolean(operation, lump, tool)?);
            }
            return Ok(rest);
        }
        // Absorb every lump the tool touches; the others stay.
        let mut grown = tool.clone();
        let mut apart = Vec::new();
        for lump in lumps {
            let mut result = self.boolean(operation, &lump, &grown)?;
            if result.len() == 1 {
                grown = result.remove(0);
            } else {
                apart.push(lump);
            }
        }
        apart.push(grown);
        Ok(apart)
    }

    fn build(&mut self, operation: &Operation) -> Built {
        let current = self.current();
        if current.is_empty() && !matches!(operation, Operation::Base(_)) {
            return Err(Verdict::Unselected("no-solid"));
        }
        let built = match operation {
            Operation::Base(solid) => vec![self.solid(solid)?],
            Operation::Boolean(operation, solid) => {
                let tool = self.solid(solid)?;
                self.combine(*operation, current, &tool)?
            }
            Operation::Tools(operation, solids) => {
                let [target] = current.as_slice() else {
                    return Err(Verdict::Unselected("several-lumps"));
                };
                let mut tools = Vec::new();
                for solid in solids {
                    tools.push(self.solid(solid)?);
                }
                self.boolean_tools(*operation, target, &tools)?
            }
            Operation::Linear(operation, direction, spacing, count, solid) => {
                let seed = self.solid(solid)?;
                let request = LinearPatternRequest::new(seed.clone(), *direction, *spacing, *count);
                let row = outcome!("pattern", self.edit()?.pattern_body_linear(request));
                if let Some(refusal) = row.refusal() {
                    return Err(refused(refusal));
                }
                // The source is instance 0 and is not among the created bodies.
                let tools: Vec<BodyId> = std::iter::once(seed)
                    .chain(row.bodies().iter().cloned())
                    .collect();
                self.pattern(*operation, current, &tools)?
            }
            Operation::Circular(operation, point, axis, step, count, solid) => {
                let seed = self.solid(solid)?;
                let request =
                    CircularPatternRequest::new(seed.clone(), *point, *axis, *step, *count);
                let ring = outcome!("pattern", self.edit()?.pattern_body_circular(request));
                if let Some(refusal) = ring.refusal() {
                    return Err(refused(refusal));
                }
                let tools: Vec<BodyId> = std::iter::once(seed)
                    .chain(ring.bodies().iter().cloned())
                    .collect();
                self.pattern(*operation, current, &tools)?
            }
            Operation::Fillet(radius, edges) => {
                let shape = EdgeBlendShape::Fillet { radius: *radius };
                self.blend(current, shape, None, edges)?
            }
            Operation::ChamferDistances([on_reference, on_other], face, edges) => {
                let shape = EdgeBlendShape::ChamferDistances {
                    on_reference: *on_reference,
                    on_other: *on_other,
                };
                self.blend(current, shape, Some(*face), edges)?
            }
            Operation::ChamferAngle(distance, angle, face, edges) => {
                let shape = EdgeBlendShape::ChamferAngle {
                    distance: *distance,
                    angle: *angle,
                };
                self.blend(current, shape, Some(*face), edges)?
            }
            Operation::Chamfer(distance, edges) => {
                let shape = EdgeBlendShape::Chamfer {
                    distance: *distance,
                };
                self.blend(current, shape, None, edges)?
            }
            Operation::Shell(outward, thickness, faces) => {
                let (at, open) = if faces.is_empty() {
                    (0, Vec::new())
                } else {
                    self.select_faces(&current, faces)?
                };
                let side = if *outward {
                    ShellSide::Outward
                } else {
                    ShellSide::Inward
                };
                let request =
                    ShellBodyRequest::new(current[at].clone(), open, *thickness).with_side(side);
                let outcome = outcome!("shell", self.edit()?.shell_body(request));
                match outcome.created() {
                    Some(created) => replaced(current, at, created.bodies()),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Offset(distance, faces) => {
                let (at, faces) = self.select_faces(&current, faces)?;
                let offsets = faces.into_iter().map(|face| (face, *distance)).collect();
                let request = OffsetFacesRequest::new(current[at].clone(), offsets);
                let outcome = outcome!("offset", self.edit()?.offset_faces(request));
                match outcome.created() {
                    Some(created) => replaced(current, at, created.bodies()),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Draft(angle, pull, point, faces) => {
                let (at, faces) = self.select_faces(&current, faces)?;
                let neutral =
                    Frame::from_z(*point, *pull).map_err(|error| failed("frame", error))?;
                let request =
                    DraftFacesRequest::new(current[at].clone(), faces, *pull, neutral, *angle);
                let outcome = outcome!("draft", self.edit()?.draft_faces(request));
                match outcome.created() {
                    Some(created) => replaced(current, at, created.bodies()),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Move(offset, faces) => {
                let (at, faces) = self.select_faces(&current, faces)?;
                let motion =
                    Transform::translation(*offset).map_err(|error| failed("motion", error))?;
                let request = MoveFacesRequest::new(current[at].clone(), faces, motion);
                let outcome = outcome!("move", self.edit()?.move_faces(request));
                match outcome.created() {
                    Some(created) => replaced(current, at, created.bodies()),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Delete(faces) => {
                let (at, faces) = self.select_faces(&current, faces)?;
                let request = DeleteFacesRequest::new(current[at].clone(), faces);
                let outcome = outcome!("delete", self.edit()?.delete_faces(request));
                match outcome.created() {
                    Some(created) => replaced(current, at, created.bodies()),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Reimport => {
                let text = match self.step_text() {
                    Ok(Ok(text)) => text,
                    Ok(Err(why)) => return Err(Verdict::Refused(why.clone(), why)),
                    Err(error) => return Err(failed("export", error)),
                };
                let request = ImportStepRequest::new(text.as_bytes());
                let outcome = outcome!("import", self.edit()?.import_step(request));
                match outcome.imported() {
                    Some(imported) => imported.bodies().to_vec(),
                    None => return Err(refused(&outcome.refusal())),
                }
            }
            Operation::Mirror(point, normal, unite) => {
                let mut images = Vec::new();
                for body in &current {
                    let request = MirrorBodyRequest::new(body.clone(), *point, *normal);
                    images.push(self.image(|edit| edit.mirror_body(request))?);
                }
                if *unite {
                    self.combine_all(BooleanOperation::Unite, current, &images)?
                } else {
                    images
                }
            }
            Operation::Scale(center, factor) => {
                let mut images = Vec::new();
                for body in &current {
                    let request = ScaleBodyRequest::new(body.clone(), *center, *factor);
                    images.push(self.image(|edit| edit.scale_body(request))?);
                }
                images
            }
            Operation::Copy(offset, point, axis, angle) => {
                let motion = Transform::rotation(*point, *axis, *angle)
                    .and_then(|turn| turn.then(&Transform::translation(*offset)?))
                    .map_err(|error| failed("motion", error))?;
                let mut images = Vec::new();
                for body in &current {
                    let request = TransformBodyRequest::new(body.clone(), motion);
                    images.push(self.image(|edit| edit.transform_body(request))?);
                }
                images
            }
        };
        if built.is_empty() {
            return Err(Verdict::Unselected("empty-result"));
        }
        Ok(built)
    }

    fn combine_all(
        &mut self,
        operation: BooleanOperation,
        mut lumps: Vec<BodyId>,
        tools: &[BodyId],
    ) -> Built {
        for tool in tools {
            lumps = self.combine(operation, lumps, tool)?;
        }
        Ok(lumps)
    }

    fn image(
        &mut self,
        apply: impl FnOnce(
            &mut PartEdit<'_>,
        )
            -> kernel::Result<kernel::OperationOutcome<kernel::TransformOutcome>>,
    ) -> Result<BodyId, Verdict> {
        let outcome = outcome!("transform", apply(&mut self.edit()?));
        match outcome.refusal() {
            Some(refusal) => Err(refused(refusal)),
            None => outcome.body().ok_or(Verdict::Unselected("no-body")),
        }
    }

    fn blend(
        &mut self,
        current: Vec<BodyId>,
        shape: EdgeBlendShape,
        reference: Option<Point3>,
        edges: &[Selector],
    ) -> Built {
        let (at, edges) = self.select_edges(&current, edges)?;
        let mut request = BlendEdgesRequest::new(current[at].clone(), edges, shape);
        if let Some(point) = reference {
            let selected = self.selected;
            let (_, faces) = self.select_faces(&current[at..=at], &[Selector::At(point)])?;
            self.selected = selected;
            request = request.with_reference_face(faces[0].clone());
        }
        let outcome = outcome!("blend", self.edit()?.blend_edges(request));
        match outcome.refusal() {
            Some(refusal) => Err(refused(refusal)),
            None => {
                let body = outcome.body().ok_or(Verdict::Unselected("no-body"))?;
                Ok(replaced(current, at, &[body]))
            }
        }
    }

    // Selection ------------------------------------------------------------

    /// The edges the selectors choose, and the index of their body.
    pub fn select_edges(
        &mut self,
        bodies: &[BodyId],
        selectors: &[Selector],
    ) -> Result<(usize, Vec<EdgeId>), Verdict> {
        let part = self.view()?;
        let mut found = Vec::new();
        for (index, body) in bodies.iter().enumerate() {
            let tolerance = selection_tolerance(&part, body);
            let mut inquiry = None;
            for edge in edges_of(&part, body).map_err(|error| failed("select", error))? {
                let geometry =
                    EdgeGeometry::read(&part, &edge).map_err(|error| failed("select", error))?;
                let chosen = match geometry {
                    Some(geometry) => selectors.iter().any(|s| geometry.matches(s, tolerance)),
                    // An edge on an intersection curve.
                    None => {
                        let prepared = inquiry.get_or_insert_with(|| inquire(&part, body));
                        let prepared = prepared.as_ref();
                        let prepared = prepared.ok_or(Verdict::Unselected("edge-geometry"))?;
                        selectors
                            .iter()
                            .any(|s| free_edge_matches(prepared, &edge, s, tolerance))
                    }
                };
                if chosen {
                    found.push((index, edge));
                }
            }
        }
        let chosen = single_body(found)?;
        self.selected = chosen.1.len();
        Ok(chosen)
    }

    /// The faces the selectors choose, and the index of their body.
    pub fn select_faces(
        &mut self,
        bodies: &[BodyId],
        selectors: &[Selector],
    ) -> Result<(usize, Vec<FaceId>), Verdict> {
        let part = self.view()?;
        let mut found: Vec<(usize, FaceId)> = Vec::new();
        for selector in selectors {
            // Per body: faces whose carrier passes through the point.
            let mut through = Vec::new();
            for (index, body) in bodies.iter().enumerate() {
                let tolerance = selection_tolerance(&part, body);
                let faces = faces_of(&part, body).map_err(|error| failed("select", error))?;
                for (face, surface, sense) in faces {
                    let matches = match selector {
                        Selector::Plane(normal) => {
                            let AnalyticSurface::Plane { frame } = surface else {
                                continue;
                            };
                            let outward = match sense {
                                Sense::Forward => frame.z(),
                                Sense::Reversed => frame.z() * -1.0,
                            };
                            let unit = normal.normalized().unwrap_or(*normal);
                            (outward - unit).norm() < 1.0e-6
                        }
                        Selector::At(point) => {
                            if carrier_distance(&surface, *point) <= tolerance {
                                through.push((index, face.clone()));
                            }
                            false
                        }
                        Selector::Box(..) | Selector::Direction(_) => false,
                    };
                    if matches && !found.contains(&(index, face.clone())) {
                        found.push((index, face));
                    }
                }
            }
            if let Selector::At(point) = selector {
                let chosen = nearest_face(&part, bodies, through, *point)?;
                if !found.contains(&chosen) {
                    found.push(chosen);
                }
            }
        }
        let chosen = single_body(found)?;
        self.selected = chosen.1.len();
        Ok(chosen)
    }

    // Measurement ----------------------------------------------------------

    /// Measure and Fast-check the current solid.
    pub fn measure(&self) -> Measures {
        self.measure_bodies(&self.current())
    }

    fn measure_bodies(&self, bodies: &[BodyId]) -> Measures {
        let mut total = Measures {
            fast: "ok".into(),
            ..Measures::default()
        };
        total.counts[0] = bodies.len();
        let measured = catch_unwind(AssertUnwindSafe(|| -> Result<(), AnyError> {
            let part = self.session.part(self.part.clone())?;
            for body in bodies {
                let request = MeasureBodyRequest::new(body.clone());
                let outcome = part.measure_body(request)?.into_result()?;
                let measure = outcome
                    .measure()
                    .ok_or_else(|| format!("unmeasured:{}", label(&outcome.refusal())))?;
                total.volume += measure.volume();
                total.area += measure.surface_area();
                if let Some(c) = measure.centroid() {
                    let weighted = c.to_array().map(|x| x * measure.volume());
                    for (sum, value) in total.centroid.iter_mut().zip(weighted) {
                        *sum += value;
                    }
                }
                let view = part.body(body.clone())?;
                total.counts[1] += view.faces()?.count();
                total.counts[2] += view.edges()?.count();
                total.counts[3] += view.vertices()?.count();
                let request =
                    CheckBodyRequest::new(body.clone(), CheckLevel::Fast).with_settings(generous());
                let report = part.check_body(request)?.into_result()?;
                if report.outcome() != CheckOutcome::Valid {
                    return Err(format!("{:?}:{:?}", report.outcome(), report.faults()).into());
                }
            }
            Ok(())
        }));
        for sum in &mut total.centroid {
            *sum /= total.volume;
        }
        match measured {
            Ok(Ok(())) => {}
            Ok(Err(error)) => total.fast = short(&error.to_string()),
            Err(_) => total.fast = "panic".into(),
        }
        total
    }

    /// The certified self-intersection check over every body.
    fn check_embedding(&self) -> Result<String, AnyError> {
        let part = self.session.part(self.part.clone())?;
        let mut verdict = "ok".to_owned();
        for body in self.current() {
            let request = BodyEmbeddingRequest::new(body);
            match part.check_body_embedding(request)?.into_result()? {
                BodyEmbeddingOutcome::Embedded => {}
                BodyEmbeddingOutcome::Violated(violation) => {
                    return Ok(format!("violated:{:?}", violation.fault()));
                }
                BodyEmbeddingOutcome::Undecided(gap) => {
                    verdict = format!("undecided:{}", short(gap.reason()).replace(' ', "-"));
                }
                other => verdict = ident(&format!("{other:?}")).to_owned(),
            }
        }
        Ok(verdict)
    }

    /// Compare the current solid's mesh and STEP round trip with `own`, and
    /// check that it does not cross itself.
    pub fn cross_check(&mut self, own: &Measures) -> CrossChecks {
        let mesh = catch_unwind(AssertUnwindSafe(|| self.check_mesh(own)));
        let step = catch_unwind(AssertUnwindSafe(|| self.check_step(own)));
        let mut checks = CrossChecks {
            mesh: match mesh {
                Ok(Ok(())) => "ok".into(),
                Ok(Err(text)) => text,
                Err(_) => "WRONG:panic".into(),
            },
            embedding: match catch_unwind(AssertUnwindSafe(|| self.check_embedding())) {
                Ok(Ok(verdict)) => verdict,
                Ok(Err(error)) => format!("refused:Error:{}", short(&error.to_string())),
                Err(_) => "panic".into(),
            },
            ..CrossChecks::default()
        };
        match step {
            Ok((verdict, text)) => {
                checks.step = verdict;
                checks.text = text;
            }
            Err(_) => checks.step = "WRONG:panic".into(),
        }
        checks
    }

    /// Every facet lies within the chord tolerance of the boundary, so the
    /// volumes differ by at most about area times tolerance.
    fn check_mesh(&self, own: &Measures) -> Result<(), String> {
        let part = self.session.part(self.part.clone());
        let part = part.map_err(|error| format!("WRONG:{}", short(&error.to_string())))?;
        let size = own.volume / own.area;
        let chord = 2.0e-3 * size;
        let mut volume = 0.0;
        for body in self.current() {
            let request = MeshBodyRequest::new(body, MeshOptions::new(chord));
            let outcome = part
                .mesh_body(request)
                .and_then(kernel::OperationOutcome::into_result)
                .map_err(|error| format!("refused:Error:{}", short(&error.to_string())))?;
            let Some(meshed) = outcome.meshed() else {
                return Err(match outcome.refusal() {
                    Some(refusal) => format!("refused:{}", label(refusal)),
                    None => "refused:unknown".into(),
                });
            };
            let mesh = meshed.mesh();
            open_edges(mesh.triangles())?;
            volume += mesh.enclosed_volume();
        }
        let bound = 1.05 * chord * own.area + 1.0e-9 * own.volume;
        if (volume - own.volume).abs() > bound {
            return Err(format!("WRONG:mesh-volume={volume:?}"));
        }
        Ok(())
    }

    /// The current solid as a STEP file, or how that was refused.
    fn step_text(&self) -> Result<Result<String, String>, AnyError> {
        let part = self.session.part(self.part.clone())?;
        let request = ExportStepRequest::new(self.current()).with_product_name("chain");
        let outcome = part.export_step(request)?.into_result()?;
        Ok(match outcome.written() {
            Some(written) => Ok(written.text().to_owned()),
            None => Err(format!("refused:export:{}", label(&outcome.refusal()))),
        })
    }

    fn check_step(&mut self, own: &Measures) -> (String, Option<String>) {
        let text = match self.step_text() {
            Ok(Ok(text)) => text,
            Ok(Err(verdict)) => return (verdict, None),
            Err(error) => return (format!("refused:Error:{}", short(&error.to_string())), None),
        };
        let mut reader = Engine::new();
        let read = (|| -> Result<Result<Vec<BodyId>, String>, AnyError> {
            let mut edit = reader.session.edit_part(reader.part.clone())?;
            let request = ImportStepRequest::new(text.as_bytes());
            let outcome = edit.import_step(request)?.into_result()?;
            Ok(match outcome.imported() {
                Some(imported) => Ok(imported.bodies().to_vec()),
                None => Err(format!("refused:import:{:?}", outcome.refusal())),
            })
        })();
        let verdict = match read {
            Ok(Ok(bodies)) => {
                reader.states.push(bodies);
                let back = reader.measure();
                let same = back.fast == "ok"
                    && close(back.volume, own.volume, 1.0e-9)
                    && close(back.area, own.area, 1.0e-9)
                    && back.counts == own.counts;
                if same {
                    "ok".into()
                } else {
                    format!(
                        "WRONG:reread V={:?} A={:?} counts={:?} {}",
                        back.volume, back.area, back.counts, back.fast
                    )
                }
            }
            Ok(Err(verdict)) => short(&verdict),
            Err(error) => format!("refused:Error:{}", short(&error.to_string())),
        };
        (verdict, Some(text))
    }

    /// The current solid's mesh as Wavefront OBJ, one object per body.
    #[allow(dead_code)] // used by the runner, not by the ratchet
    pub fn mesh_obj(&self) -> Result<String, AnyError> {
        let own = self.measure();
        let part = self.session.part(self.part.clone())?;
        let mut text = String::new();
        for body in self.current() {
            let options = MeshOptions::new(2.0e-3 * own.volume / own.area);
            let outcome = part
                .mesh_body(MeshBodyRequest::new(body, options))?
                .into_result()?;
            let meshed = outcome.meshed().ok_or("mesh refused")?;
            text.push_str(&meshed.mesh().to_obj());
        }
        Ok(text)
    }
}

fn extrusion(frame: Frame, region: &PlanarRegion, height: f64) -> ExtrudeRegionRequest {
    ExtrudeRegionRequest::new(frame, region.clone(), height)
}

fn extrude(mut edit: PartEdit<'_>, request: ExtrudeRegionRequest) -> Result<BodyId, Verdict> {
    let outcome = outcome!("extrude", edit.extrude_region(request));
    match outcome.refusal() {
        Some(refusal) => Err(refused(refusal)),
        None => outcome.body().ok_or(Verdict::Unselected("no-body")),
    }
}

/// Relative comparison with no absolute allowance.
pub fn close(actual: f64, expected: f64, relative: f64) -> bool {
    (actual - expected).abs() <= relative * expected.abs()
}

fn short(text: &str) -> String {
    text.replace(['\t', '\n'], " ").chars().take(200).collect()
}

fn replaced(mut bodies: Vec<BodyId>, at: usize, by: &[BodyId]) -> Vec<BodyId> {
    bodies.splice(at..=at, by.iter().cloned());
    bodies
}

/// The one body all chosen entities belong to.
fn single_body<T>(found: Vec<(usize, T)>) -> Result<(usize, Vec<T>), Verdict> {
    let Some(first) = found.first().map(|(index, _)| *index) else {
        return Err(Verdict::Unselected("select-none"));
    };
    if found.iter().any(|(index, _)| *index != first) {
        return Err(Verdict::Unselected("select-many-bodies"));
    }
    Ok((first, found.into_iter().map(|(_, entity)| entity).collect()))
}

/// Every directed mesh edge must be matched by exactly one opposite.
fn open_edges(triangles: &[[u32; 3]]) -> Result<(), String> {
    let mut edges: Vec<(u32, u32, bool)> = triangles
        .iter()
        .flat_map(|&[a, b, c]| [(a, b), (b, c), (c, a)])
        .map(|(a, b)| (a.min(b), a.max(b), a < b))
        .collect();
    edges.sort_unstable();
    let paired = edges
        .chunks(2)
        .all(|pair| matches!(pair, [p, q] if (p.0, p.1) == (q.0, q.1) && p.2 != q.2));
    if paired {
        Ok(())
    } else {
        Err("WRONG:mesh-open".into())
    }
}

// Entity geometry ----------------------------------------------------------

fn selection_tolerance(part: &Part<'_>, body: &BodyId) -> f64 {
    // A millionth of the solid's size, from its vertices and circles.
    let mut reach: f64 = 0.0;
    let mut anchor: Option<Point3> = None;
    let mut visit = |p: Point3, r: f64| {
        let a = *anchor.get_or_insert(p);
        reach = reach.max(p.dist(a) + r);
    };
    for edge in edges_of(part, body).unwrap_or_default() {
        if let Ok(Some(geometry)) = EdgeGeometry::read(part, &edge) {
            match geometry.curve {
                AnalyticCurve::Circle { frame, radius } => visit(frame.origin(), radius),
                _ => geometry.ends.iter().flatten().for_each(|&p| visit(p, 0.0)),
            }
        }
    }
    if reach > 0.0 { 1.0e-6 * reach } else { 1.0e-6 }
}

fn edges_of(part: &Part<'_>, body: &BodyId) -> Result<Vec<EdgeId>, AnyError> {
    Ok(part.body(body.clone())?.edges()?.collect())
}

fn faces_of(
    part: &Part<'_>,
    body: &BodyId,
) -> Result<Vec<(FaceId, AnalyticSurface, Sense)>, AnyError> {
    let mut faces = Vec::new();
    for face in part.body(body.clone())?.faces()? {
        let view = part.face(face.clone())?;
        if let Some(surface) = part.surface(view.surface())?.analytic() {
            faces.push((face, surface, view.sense()));
        }
    }
    Ok(faces)
}

/// Carrier and end points of an edge, in increasing parameter order.
struct EdgeGeometry {
    curve: AnalyticCurve,
    ends: Option<[Point3; 2]>,
}

impl EdgeGeometry {
    fn read(part: &Part<'_>, edge: &EdgeId) -> Result<Option<Self>, AnyError> {
        let view = part.edge(edge.clone())?;
        let Some(curve) = view.curve() else {
            return Ok(None);
        };
        let Some(curve) = part.curve(curve)?.analytic() else {
            return Ok(None);
        };
        let ends = match view.vertices() {
            [Some(a), Some(b)] if a != b => {
                Some([part.vertex(a)?.position()?, part.vertex(b)?.position()?])
            }
            _ => None,
        };
        Ok(Some(Self { curve, ends }))
    }

    /// Centre, and the conic's axes scaled to its radii.
    fn conic(&self) -> Option<(Frame, f64, f64)> {
        match self.curve {
            AnalyticCurve::Circle { frame, radius } => Some((frame, radius, radius)),
            AnalyticCurve::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => Some((frame, major_radius, minor_radius)),
            _ => None,
        }
    }

    fn middle(&self) -> Point3 {
        let Some([a, b]) = self.ends else {
            return match self.curve {
                AnalyticCurve::Line { origin, .. } => origin,
                AnalyticCurve::Circle { frame, .. } | AnalyticCurve::Ellipse { frame, .. } => {
                    frame.origin()
                }
                _ => Point3::new(f64::NAN, f64::NAN, f64::NAN),
            };
        };
        let Some((frame, major, minor)) = self.conic() else {
            return a + (b - a) * 0.5;
        };
        // The bisector of the two unit directions, on the arc's side.
        let unit = |p: Point3| {
            let local = frame.to_local(p);
            (local.x / major, local.y / minor)
        };
        let ((ax, ay), (bx, by)) = (unit(a), unit(b));
        let turn = ax * by - ay * bx;
        let (mut mx, mut my) = (ax + bx, ay + by);
        if turn < 0.0 {
            (mx, my) = (-mx, -my);
        }
        let length = (mx * mx + my * my).sqrt();
        if length < 1.0e-9 {
            // A half turn: a quarter turn past the start.
            (mx, my) = (-ay, ax);
        } else {
            (mx, my) = (mx / length, my / length);
        }
        frame.point_at(major * mx, minor * my, 0.0)
    }

    fn matches(&self, selector: &Selector, tolerance: f64) -> bool {
        match selector {
            Selector::At(point) => self.passes(*point, tolerance),
            Selector::Box(low, high) => {
                let m = self.middle().to_array();
                let inside = |i: usize| low.to_array()[i] <= m[i] && m[i] <= high.to_array()[i];
                (0..3).all(inside)
            }
            Selector::Direction(direction) => match self.curve {
                AnalyticCurve::Line { direction: own, .. } => {
                    let unit = direction.normalized().unwrap_or(*direction);
                    own.cross(unit).norm() < 1.0e-6
                }
                _ => false,
            },
            Selector::Plane(_) => false,
        }
    }

    fn passes(&self, p: Point3, tolerance: f64) -> bool {
        let Some((frame, major, minor)) = self.conic() else {
            let Some([a, b]) = self.ends else {
                return false;
            };
            let along = b - a;
            let t = ((p - a).dot(along) / along.norm_sq()).clamp(0.0, 1.0);
            return p.dist(a + along * t) <= tolerance;
        };
        let local = frame.to_local(p);
        let (x, y) = (local.x / major, local.y / minor);
        let radial = ((x * x + y * y).sqrt() - 1.0) * minor.min(major);
        if local.z.abs() > tolerance || radial.abs() > tolerance {
            return false;
        }
        let Some([a, b]) = self.ends else {
            return true;
        };
        let unit = |q: Point3| {
            let local = frame.to_local(q);
            (local.x / major, local.y / minor)
        };
        let cross = |u: (f64, f64), v: (f64, f64)| u.0 * v.1 - u.1 * v.0;
        let (a, b, q) = (unit(a), unit(b), (x, y));
        if cross(a, b) >= 0.0 {
            cross(a, q) >= 0.0 && cross(q, b) >= 0.0
        } else {
            !(cross(b, q) > 0.0 && cross(q, a) > 0.0)
        }
    }
}

fn inquire(part: &Part<'_>, body: &BodyId) -> Option<BodyInquiry> {
    let request = BodyInquiryRequest::new(body.clone());
    let outcome = part.inquire_body(request).ok()?.into_result().ok()?;
    outcome.inquiry().cloned()
}

/// `EdgeGeometry::matches` for an edge known only by evaluation.
fn free_edge_matches(
    inquiry: &BodyInquiry,
    edge: &EdgeId,
    selector: &Selector,
    tolerance: f64,
) -> bool {
    let at = |fraction: f64| inquiry.edge_at_fraction(edge, fraction).ok();
    match selector {
        Selector::At(point) => {
            const SAMPLES: usize = 64;
            let distance = |f: f64| at(f).map_or(f64::INFINITY, |e| e.point.dist(*point));
            let step = 1.0 / SAMPLES as f64;
            let nearest = (0..=SAMPLES)
                .map(|i| i as f64 * step)
                .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))
                .unwrap_or(0.0);
            // Ternary search around the nearest sample.
            let (mut low, mut high) = ((nearest - step).max(0.0), (nearest + step).min(1.0));
            for _ in 0..60 {
                let third = (high - low) / 3.0;
                if distance(low + third) < distance(high - third) {
                    high -= third;
                } else {
                    low += third;
                }
            }
            distance(0.5 * (low + high)) <= tolerance
        }
        Selector::Box(low, high) => at(0.5).is_some_and(|middle| {
            let m = middle.point.to_array();
            (0..3).all(|i| low.to_array()[i] <= m[i] && m[i] <= high.to_array()[i])
        }),
        Selector::Direction(_) | Selector::Plane(_) => false,
    }
}

/// Distance from a point to an unbounded carrier (a cone's in its axial
/// plane, on the nappe through its reference circle).
fn carrier_distance(surface: &AnalyticSurface, p: Point3) -> f64 {
    let polar = |frame: &Frame| {
        let local = frame.to_local(p);
        ((local.x * local.x + local.y * local.y).sqrt(), local.z)
    };
    match surface {
        AnalyticSurface::Plane { frame } => frame.to_local(p).z.abs(),
        AnalyticSurface::Cylinder { frame, radius } => (polar(frame).0 - radius).abs(),
        AnalyticSurface::Sphere { frame, radius } => (p.dist(frame.origin()) - radius).abs(),
        AnalyticSurface::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let (rho, z) = polar(frame);
            let tube = rho - major_radius;
            ((tube * tube + z * z).sqrt() - minor_radius).abs()
        }
        AnalyticSurface::Cone {
            frame,
            radius,
            half_angle,
        } => {
            let (rho, z) = polar(frame);
            // The ruling direction from a rotation, whose trigonometry is
            // the kernel's own.
            let turned = Transform::rotation(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                *half_angle,
            )
            .map(|turn| turn.vector(Vec3::new(1.0, 0.0, 0.0)));
            match turned {
                Ok(v) => ((rho - radius) * v.x - z * v.y).abs(),
                Err(_) => f64::INFINITY,
            }
        }
        _ => f64::INFINITY,
    }
}

/// Among faces whose carriers pass through a point, the one it lies on, or
/// else the one whose mesh is nearest to it.
fn nearest_face(
    part: &Part<'_>,
    bodies: &[BodyId],
    through: Vec<(usize, FaceId)>,
    point: Point3,
) -> Result<(usize, FaceId), Verdict> {
    if through.len() < 2 {
        let only = through.into_iter().next();
        return only.ok_or(Verdict::Unselected("select-none"));
    }
    let mut best: Option<(f64, (usize, FaceId))> = None;
    for (index, body) in bodies.iter().enumerate() {
        if !through.iter().any(|(at, _)| *at == index) {
            continue;
        }
        let tolerance = selection_tolerance(part, body);
        if let Some(near) = inquire(part, body).and_then(|i| i.closest_point(point).ok())
            && let BoundaryEntity::Face(face) = near.entity
            && near.distance <= tolerance
            && through.contains(&(index, face.clone()))
        {
            return Ok((index, face));
        }
        let chord = 2.0e3 * tolerance;
        let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(chord));
        let outcome = outcome!("mesh", part.mesh_body(request));
        let Some(meshed) = outcome.meshed() else {
            return Err(Verdict::Unselected("select-mesh-refused"));
        };
        let mesh = meshed.mesh();
        for range in mesh.face_triangle_ranges() {
            let candidate = (index, range.face());
            if !through.contains(&candidate) {
                continue;
            }
            for triangle in &mesh.triangles()[range.range()] {
                let corners = triangle.map(|i| mesh.positions()[i as usize]);
                let distance = triangle_distance(point, corners);
                if best.as_ref().is_none_or(|(least, _)| distance < *least) {
                    best = Some((distance, candidate.clone()));
                }
            }
        }
    }
    best.map(|(_, face)| face)
        .ok_or(Verdict::Unselected("select-none"))
}

fn triangle_distance(p: Point3, [a, b, c]: [Point3; 3]) -> f64 {
    let normal = (b - a).cross(c - a);
    let inside = [(a, b), (b, c), (c, a)]
        .iter()
        .all(|&(u, v)| (v - u).cross(p - u).dot(normal) >= 0.0);
    if inside && normal.norm() > 0.0 {
        return (p - a).dot(normal).abs() / normal.norm();
    }
    [(a, b), (b, c), (c, a)]
        .iter()
        .map(|&(u, v)| {
            let along = v - u;
            let t = ((p - u).dot(along) / along.norm_sq().max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
            p.dist(u + along * t)
        })
        .fold(f64::INFINITY, f64::min)
}
