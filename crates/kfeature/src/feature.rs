//! Feature definitions: every numeric input is an [`Expr`].

use crate::expr::Expr;
use crate::naming::FaceName;
use crate::naming::edges::EdgeRef;
use crate::sketch::{SketchDef, SketchProfile};

/// Stable feature identity: allocated once per document, never reused, and
/// independent of the feature's position in history.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FeatureId(u64);

impl FeatureId {
    /// Identity with a raw value (used by document parsing and tests).
    pub const fn new(raw: u64) -> FeatureId {
        FeatureId(raw)
    }

    /// Raw value.
    pub const fn get(self) -> u64 {
        self.0
    }
}

/// "Output `output` of feature `feature`".
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BodyRef {
    /// Producing feature.
    pub feature: FeatureId,
    /// Output index in the feature's deterministic output order.
    pub output: u32,
}

impl BodyRef {
    /// First output of `feature`.
    pub const fn first(feature: FeatureId) -> BodyRef {
        BodyRef { feature, output: 0 }
    }
}

/// Persistent reference to one face of one body.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct FaceRef {
    /// Body in which the name is resolved (not consumed).
    pub body: BodyRef,
    /// Persistent face name.
    pub face: FaceName,
}

/// Base frame of a [`Placement`].
// Placements are few per document; boxing the explicit frame would only
// complicate construction and pattern matching.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PlacementBase {
    /// World origin, `z = +Z`, `x = +X`.
    WorldXY,
    /// World origin, `z = +X`, `x = +Y`.
    WorldYZ,
    /// World origin, `z = +Y`, `x = +Z`.
    WorldZX,
    /// Explicit origin, normal (`z`), and x direction (projected
    /// perpendicular to the normal).
    Explicit {
        /// Frame origin.
        origin: [Expr; 3],
        /// Frame `z` direction.
        normal: [Expr; 3],
        /// Hint for the frame `x` direction.
        x_dir: [Expr; 3],
    },
    /// The plane of a planar face, `z` along the face's outward normal.
    ///
    /// The origin is the orthogonal projection of the world origin onto the
    /// plane and `x` is the projection of world `+X` (or world `+Y` when
    /// `+X` is within 60 degrees of the normal), so the frame depends only
    /// on the plane, not on kernel parameterizations.
    OnFace(FaceRef),
}

/// A frame: base frame, then a translation in base-local coordinates, then
/// a rotation about the resulting local `z` axis.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Placement {
    /// Base frame.
    pub base: PlacementBase,
    /// Translation in base-local coordinates.
    pub offset: [Expr; 3],
    /// Rotation about local `z`, radians.
    pub rotation: Expr,
}

impl Placement {
    /// Placement on `base` without offset or rotation.
    pub fn on(base: PlacementBase) -> Placement {
        Placement {
            base,
            offset: zero3(),
            rotation: Expr::number(0.0),
        }
    }

    /// World XY placement.
    pub fn world() -> Placement {
        Placement::on(PlacementBase::WorldXY)
    }

    /// Replace the offset.
    pub fn with_offset(mut self, offset: [Expr; 3]) -> Placement {
        self.offset = offset;
        self
    }

    /// Replace the rotation.
    pub fn with_rotation(mut self, rotation: Expr) -> Placement {
        self.rotation = rotation;
        self
    }
}

pub(crate) fn zero3() -> [Expr; 3] {
    [Expr::number(0.0), Expr::number(0.0), Expr::number(0.0)]
}

/// Planar polygon profile: outer boundary and holes, each without a
/// repeated closing point, in placement-local `(x, y)` coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolygonProfile {
    /// Outer boundary.
    pub outer: Vec<[Expr; 2]>,
    /// Hole boundaries.
    pub holes: Vec<Vec<[Expr; 2]>>,
}

/// Source of a closed planar profile.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Profile {
    /// Parametric polygon with polygon holes, in the extrude placement's
    /// `(x, y)`.
    Polygon(PolygonProfile),
    /// Closed profiles (lines, arcs, whole circles, with holes) of an
    /// earlier sketch feature, swept with `extrude_region`.
    ///
    /// The extrude's placement is then read relative to the sketch frame:
    /// `Placement::world()` is the sketch plane itself, an offset moves
    /// along the sketch's axes, and an explicit or world-plane base is
    /// expressed in sketch coordinates. An `OnFace` base is refused
    /// ([`crate::InputError::OnFaceRelativeToSketch`]).
    Sketch(SketchProfile),
}

impl Profile {
    /// Sketch feature this profile comes from, if any.
    pub const fn sketch(&self) -> Option<FeatureId> {
        match self {
            Profile::Polygon(_) => None,
            Profile::Sketch(profile) => Some(profile.sketch),
        }
    }
}

/// How a tool-producing feature's body is combined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CombineMode {
    /// The tool is a new, independent body.
    NewBody,
    /// Unite the tool into the target (target consumed).
    Add(BodyRef),
    /// Subtract the tool from the target (target consumed).
    Cut(BodyRef),
    /// Intersect the target with the tool (target consumed).
    Intersect(BodyRef),
}

impl CombineMode {
    /// Target body, if any.
    pub const fn target(self) -> Option<BodyRef> {
        match self {
            CombineMode::NewBody => None,
            CombineMode::Add(target)
            | CombineMode::Cut(target)
            | CombineMode::Intersect(target) => Some(target),
        }
    }

    /// Boolean operation applied with the target, if any.
    pub const fn op(self) -> Option<BooleanOp> {
        match self {
            CombineMode::NewBody => None,
            CombineMode::Add(_) => Some(BooleanOp::Unite),
            CombineMode::Cut(_) => Some(BooleanOp::Subtract),
            CombineMode::Intersect(_) => Some(BooleanOp::Intersect),
        }
    }
}

/// Body/body Boolean operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BooleanOp {
    /// Union.
    Unite,
    /// Target minus tool.
    Subtract,
    /// Intersection.
    Intersect,
}

/// Depth of a [`FeatureKind::Hole`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HoleDepth {
    /// Fixed depth below the placement plane.
    Blind(Expr),
    /// Through the whole target along the drilling direction; the tool
    /// length is computed from the target's extent with a margin.
    ThroughAll,
}

/// Instance layout of a [`FeatureKind::Pattern`]. `count` includes the
/// seed instance, so `count - 1` additional instances are created.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PatternLayout {
    /// Instance `i` is translated by `i * spacing` along `direction`.
    Linear {
        /// Translation direction (normalized during regeneration).
        direction: [Expr; 3],
        /// Distance between neighboring instances.
        spacing: Expr,
        /// Total instance count including the seed.
        count: Expr,
    },
    /// Instance `i` is rotated by `i * angle_step` about an axis.
    Circular {
        /// Point on the rotation axis.
        axis_origin: [Expr; 3],
        /// Axis direction (normalized during regeneration).
        axis_direction: [Expr; 3],
        /// Rotation between neighboring instances, radians.
        angle_step: Expr,
        /// Total instance count including the seed.
        count: Expr,
    },
}

/// Rigid motion: rotation by `angle` about `axis` through the world origin,
/// then translation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RigidMotion {
    /// Translation applied after the rotation.
    pub translation: [Expr; 3],
    /// Rotation axis direction.
    pub axis: [Expr; 3],
    /// Rotation angle, radians.
    pub angle: Expr,
}

impl RigidMotion {
    /// Pure translation.
    pub fn translation(translation: [Expr; 3]) -> RigidMotion {
        RigidMotion {
            translation,
            axis: [Expr::number(0.0), Expr::number(0.0), Expr::number(1.0)],
            angle: Expr::number(0.0),
        }
    }
}

/// Axis of a [`FeatureKind::Revolve`], in the coordinates of the revolve's
/// profile plane (the placement's `(x, y)`; for a sketch profile, the
/// sketch's own coordinates).
// One axis per revolve; boxing the points would only complicate
// construction and pattern matching.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RevolveAxis {
    /// The line through two points, directed from the first to the second.
    Points([[Expr; 2]; 2]),
    /// A line of the profile's sketch (usually construction geometry),
    /// directed from its start point to its end point, read at the solved
    /// sketch. Referenced by its stable sketch id, so it survives sketch
    /// edits that keep the line; only valid with a [`Profile::Sketch`].
    SketchLine(ksketch::LineId),
}

/// How far a [`FeatureKind::Revolve`] turns its profile.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RevolveExtent {
    /// A whole turn.
    Full,
    /// A signed angle in radians (write `deg` for degrees), right-handed
    /// about the axis direction when positive. A magnitude within
    /// [`REVOLVE_FULL_TURN_TOLERANCE`] of a whole turn regenerates as
    /// [`RevolveExtent::Full`]; zero and magnitudes beyond a whole turn are
    /// invalid inputs.
    Angle(Expr),
}

/// Distance in radians from a whole turn within which a revolve angle is
/// treated as a whole turn, so a parameter sweep through 360 degrees is
/// seamless.
pub const REVOLVE_FULL_TURN_TOLERANCE: f64 = 1e-8;

/// One feature kind and its inputs.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum FeatureKind {
    /// Box centered on the placement origin with side lengths along the
    /// placement axes.
    Block {
        /// Center frame.
        placement: Placement,
        /// Side lengths along local x, y, z.
        size: [Expr; 3],
    },
    /// Solid cylinder with its base center at the placement origin,
    /// extending along local `+z`.
    Cylinder {
        /// Base frame.
        placement: Placement,
        /// Radius.
        radius: Expr,
        /// Height.
        height: Expr,
    },
    /// Solid sphere centered on the placement origin, poles on local `z`.
    Sphere {
        /// Center frame.
        placement: Placement,
        /// Radius.
        radius: Expr,
    },
    /// Solid cone frustum with its base center at the placement origin,
    /// extending along local `+z`; the radii must differ and both be
    /// positive.
    Cone {
        /// Base frame.
        placement: Placement,
        /// Radius of the base disc (local `z = 0`).
        base_radius: Expr,
        /// Radius of the top disc (local `z = height`).
        top_radius: Expr,
        /// Height.
        height: Expr,
    },
    /// Solid ring torus centered on the placement origin about local `z`.
    Torus {
        /// Center frame; the spine circle lies in its `(x, y)` plane.
        placement: Placement,
        /// Spine radius.
        major_radius: Expr,
        /// Tube radius, below the spine radius.
        minor_radius: Expr,
    },
    /// Profile extruded along local `z` by a signed distance.
    Extrude {
        /// Profile plane.
        placement: Placement,
        /// Closed profile.
        profile: Profile,
        /// Signed extrusion distance along local `z`.
        distance: Expr,
        /// Combination with an earlier body.
        mode: CombineMode,
    },
    /// Profile turned about an axis in its plane, through
    /// `revolve_region`. Placement and profile follow [`FeatureKind::Extrude`]
    /// (a sketch profile's placement is relative to the sketch frame).
    Revolve {
        /// Profile plane.
        placement: Placement,
        /// Closed profile on one side of the axis.
        profile: Profile,
        /// Axis in the profile plane.
        axis: RevolveAxis,
        /// Whole or partial turn.
        extent: RevolveExtent,
        /// Combination with an earlier body.
        mode: CombineMode,
    },
    /// Cylindrical hole drilled along local `-z` of the placement.
    Hole {
        /// Body to drill (consumed).
        target: BodyRef,
        /// Plane the hole starts on.
        placement: Placement,
        /// Hole center in placement-local `(x, y)`.
        position: [Expr; 2],
        /// Hole diameter.
        diameter: Expr,
        /// Depth.
        depth: HoleDepth,
    },
    /// Boolean between two earlier bodies (both consumed).
    Boolean {
        /// Operation.
        op: BooleanOp,
        /// Left operand.
        target: BodyRef,
        /// Right operand.
        tool: BodyRef,
    },
    /// Repeats the tool of a seed feature (a hole or a combining extrude)
    /// and combines each instance into `target` with the seed's operation.
    Pattern {
        /// Tool-producing feature whose definition is repeated.
        seed: FeatureId,
        /// Body receiving the instances (consumed), usually the seed's output.
        target: BodyRef,
        /// Instance layout.
        layout: PatternLayout,
    },
    /// A constrained 2D sketch on a plane; produces no body. Its solved
    /// profiles feed [`Profile::Sketch`] extrusions later in history.
    Sketch(Box<SketchDef>),
    /// Rigid copy of a body. With `keep_original` the source stays
    /// available (copy); otherwise it is consumed (move).
    Transform {
        /// Source body.
        source: BodyRef,
        /// Applied motion.
        motion: RigidMotion,
        /// Whether the source remains a separate body.
        keep_original: bool,
    },
    /// Flat chamfer of edges of an earlier body: each edge is replaced by
    /// a face meeting both neighbouring faces at `distance` from it.
    Chamfer {
        /// Body whose edges are chamfered (consumed).
        target: BodyRef,
        /// Edges, by the persistent names of the faces they separate; the
        /// blend face of `edges[i]` gets the role
        /// [`crate::naming::FaceRole::Blend`]`(i)`.
        edges: Vec<EdgeRef>,
        /// Distance from each edge along both neighbouring faces.
        distance: Expr,
    },
    /// Constant-radius fillet of edges of an earlier body: each edge is
    /// replaced by a circular face tangent to both neighbouring faces.
    Fillet {
        /// Body whose edges are filleted (consumed).
        target: BodyRef,
        /// Edges, as for [`FeatureKind::Chamfer`].
        edges: Vec<EdgeRef>,
        /// Blend radius.
        radius: Expr,
    },
}

/// How a feature uses a referenced body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BodyUse {
    /// The body is replaced by the feature's result.
    Consume,
    /// The body is only read (e.g. a placement face).
    Read,
}

impl FeatureKind {
    /// Short stable kind label.
    pub const fn label(&self) -> &'static str {
        match self {
            FeatureKind::Block { .. } => "block",
            FeatureKind::Cylinder { .. } => "cylinder",
            FeatureKind::Sphere { .. } => "sphere",
            FeatureKind::Cone { .. } => "cone",
            FeatureKind::Torus { .. } => "torus",
            FeatureKind::Extrude { .. } => "extrude",
            FeatureKind::Revolve { .. } => "revolve",
            FeatureKind::Hole { .. } => "hole",
            FeatureKind::Boolean { .. } => "boolean",
            FeatureKind::Pattern { .. } => "pattern",
            FeatureKind::Transform { .. } => "transform",
            FeatureKind::Sketch(_) => "sketch",
            FeatureKind::Chamfer { .. } => "chamfer",
            FeatureKind::Fillet { .. } => "fillet",
        }
    }

    /// Placement of this feature, if it has one.
    pub fn placement(&self) -> Option<&Placement> {
        match self {
            FeatureKind::Block { placement, .. }
            | FeatureKind::Cylinder { placement, .. }
            | FeatureKind::Sphere { placement, .. }
            | FeatureKind::Cone { placement, .. }
            | FeatureKind::Torus { placement, .. }
            | FeatureKind::Extrude { placement, .. }
            | FeatureKind::Revolve { placement, .. }
            | FeatureKind::Hole { placement, .. } => Some(placement),
            FeatureKind::Sketch(def) => Some(&def.placement),
            _ => None,
        }
    }

    /// The body this feature replaces, passed through unchanged when the
    /// feature is suppressed.
    pub const fn primary_target(&self) -> Option<BodyRef> {
        match self {
            FeatureKind::Extrude { mode, .. } | FeatureKind::Revolve { mode, .. } => mode.target(),
            FeatureKind::Hole { target, .. }
            | FeatureKind::Boolean { target, .. }
            | FeatureKind::Pattern { target, .. }
            | FeatureKind::Chamfer { target, .. }
            | FeatureKind::Fillet { target, .. } => Some(*target),
            FeatureKind::Transform {
                source,
                keep_original: false,
                ..
            } => Some(*source),
            _ => None,
        }
    }

    /// Whether this feature can seed a pattern (it builds a tool body that
    /// is combined into a target).
    pub const fn is_tool_feature(&self) -> bool {
        match self {
            FeatureKind::Hole { .. } => true,
            FeatureKind::Extrude { mode, .. } | FeatureKind::Revolve { mode, .. } => {
                mode.target().is_some()
            }
            _ => false,
        }
    }

    /// Pattern seed referenced by this feature, if any.
    pub const fn seed(&self) -> Option<FeatureId> {
        match self {
            FeatureKind::Pattern { seed, .. } => Some(*seed),
            _ => None,
        }
    }

    /// Sketch feature whose profiles this feature sweeps, if any.
    pub const fn sketch_ref(&self) -> Option<FeatureId> {
        match self {
            FeatureKind::Extrude { profile, .. } | FeatureKind::Revolve { profile, .. } => {
                profile.sketch()
            }
            _ => None,
        }
    }

    /// Feature references other than body references (pattern seed and
    /// profile sketch), in that order.
    pub fn feature_refs(&self) -> Vec<FeatureId> {
        self.seed().into_iter().chain(self.sketch_ref()).collect()
    }

    /// Bodies referenced directly by this feature's own inputs, in input
    /// order. Pattern seeds' placement references are added by the document.
    pub fn body_refs(&self) -> Vec<(BodyRef, BodyUse)> {
        let mut refs = Vec::new();
        if let Some(Placement {
            base: PlacementBase::OnFace(face),
            ..
        }) = self.placement()
        {
            refs.push((face.body, BodyUse::Read));
        }
        match self {
            FeatureKind::Extrude { mode, .. } | FeatureKind::Revolve { mode, .. } => {
                if let Some(target) = mode.target() {
                    refs.push((target, BodyUse::Consume));
                }
            }
            FeatureKind::Hole { target, .. }
            | FeatureKind::Pattern { target, .. }
            | FeatureKind::Chamfer { target, .. }
            | FeatureKind::Fillet { target, .. } => {
                refs.push((*target, BodyUse::Consume));
            }
            FeatureKind::Boolean { target, tool, .. } => {
                refs.push((*target, BodyUse::Consume));
                refs.push((*tool, BodyUse::Consume));
            }
            FeatureKind::Transform {
                source,
                keep_original,
                ..
            } => refs.push((
                *source,
                if *keep_original {
                    BodyUse::Read
                } else {
                    BodyUse::Consume
                },
            )),
            FeatureKind::Block { .. }
            | FeatureKind::Cylinder { .. }
            | FeatureKind::Sphere { .. }
            | FeatureKind::Cone { .. }
            | FeatureKind::Torus { .. }
            | FeatureKind::Sketch(_) => {}
        }
        refs
    }

    /// Every expression input, in a fixed order.
    pub fn exprs(&self) -> Vec<&Expr> {
        let mut out = Vec::new();
        if let Some(placement) = self.placement() {
            placement_exprs(placement, &mut out);
        }
        match self {
            FeatureKind::Block { size, .. } => out.extend(size.iter()),
            FeatureKind::Cylinder { radius, height, .. } => out.extend([radius, height]),
            FeatureKind::Sphere { radius, .. } => out.push(radius),
            FeatureKind::Cone {
                base_radius,
                top_radius,
                height,
                ..
            } => out.extend([base_radius, top_radius, height]),
            FeatureKind::Torus {
                major_radius,
                minor_radius,
                ..
            } => out.extend([major_radius, minor_radius]),
            FeatureKind::Extrude {
                profile, distance, ..
            } => {
                profile_exprs(profile, &mut out);
                out.push(distance);
            }
            FeatureKind::Revolve {
                profile,
                axis,
                extent,
                ..
            } => {
                profile_exprs(profile, &mut out);
                if let RevolveAxis::Points(points) = axis {
                    out.extend(points.iter().flatten());
                }
                if let RevolveExtent::Angle(angle) = extent {
                    out.push(angle);
                }
            }
            FeatureKind::Sketch(def) => out.extend(def.bindings.iter().map(|b| &b.value)),
            FeatureKind::Hole {
                position,
                diameter,
                depth,
                ..
            } => {
                out.extend(position.iter());
                out.push(diameter);
                if let HoleDepth::Blind(depth) = depth {
                    out.push(depth);
                }
            }
            FeatureKind::Boolean { .. } => {}
            FeatureKind::Pattern { layout, .. } => match layout {
                PatternLayout::Linear {
                    direction,
                    spacing,
                    count,
                } => {
                    out.extend(direction.iter());
                    out.extend([spacing, count]);
                }
                PatternLayout::Circular {
                    axis_origin,
                    axis_direction,
                    angle_step,
                    count,
                } => {
                    out.extend(axis_origin.iter().chain(axis_direction.iter()));
                    out.extend([angle_step, count]);
                }
            },
            FeatureKind::Transform { motion, .. } => {
                out.extend(motion.translation.iter().chain(motion.axis.iter()));
                out.push(&motion.angle);
            }
            FeatureKind::Chamfer { distance: size, .. }
            | FeatureKind::Fillet { radius: size, .. } => out.push(size),
        }
        out
    }

    /// Apply `f` to every expression input, in the order of [`Self::exprs`].
    pub fn exprs_mut(&mut self, f: &mut dyn FnMut(&mut Expr)) {
        if let Some(placement) = self.placement_mut() {
            placement_exprs_mut(placement, f);
        }
        match self {
            FeatureKind::Block { size, .. } => size.iter_mut().for_each(&mut *f),
            FeatureKind::Cylinder { radius, height, .. } => {
                f(radius);
                f(height);
            }
            FeatureKind::Sphere { radius, .. } => f(radius),
            FeatureKind::Cone {
                base_radius,
                top_radius,
                height,
                ..
            } => {
                f(base_radius);
                f(top_radius);
                f(height);
            }
            FeatureKind::Torus {
                major_radius,
                minor_radius,
                ..
            } => {
                f(major_radius);
                f(minor_radius);
            }
            FeatureKind::Extrude {
                profile, distance, ..
            } => {
                profile_exprs_mut(profile, f);
                f(distance);
            }
            FeatureKind::Revolve {
                profile,
                axis,
                extent,
                ..
            } => {
                profile_exprs_mut(profile, f);
                if let RevolveAxis::Points(points) = axis {
                    points.iter_mut().flatten().for_each(&mut *f);
                }
                if let RevolveExtent::Angle(angle) = extent {
                    f(angle);
                }
            }
            FeatureKind::Sketch(def) => def.bindings.iter_mut().for_each(|b| f(&mut b.value)),
            FeatureKind::Hole {
                position,
                diameter,
                depth,
                ..
            } => {
                position.iter_mut().for_each(&mut *f);
                f(diameter);
                if let HoleDepth::Blind(depth) = depth {
                    f(depth);
                }
            }
            FeatureKind::Boolean { .. } => {}
            FeatureKind::Pattern { layout, .. } => match layout {
                PatternLayout::Linear {
                    direction,
                    spacing,
                    count,
                } => {
                    direction.iter_mut().for_each(&mut *f);
                    f(spacing);
                    f(count);
                }
                PatternLayout::Circular {
                    axis_origin,
                    axis_direction,
                    angle_step,
                    count,
                } => {
                    axis_origin
                        .iter_mut()
                        .chain(axis_direction.iter_mut())
                        .for_each(&mut *f);
                    f(angle_step);
                    f(count);
                }
            },
            FeatureKind::Transform { motion, .. } => {
                motion
                    .translation
                    .iter_mut()
                    .chain(motion.axis.iter_mut())
                    .for_each(&mut *f);
                f(&mut motion.angle);
            }
            FeatureKind::Chamfer { distance: size, .. }
            | FeatureKind::Fillet { radius: size, .. } => f(size),
        }
    }

    fn placement_mut(&mut self) -> Option<&mut Placement> {
        match self {
            FeatureKind::Block { placement, .. }
            | FeatureKind::Cylinder { placement, .. }
            | FeatureKind::Sphere { placement, .. }
            | FeatureKind::Cone { placement, .. }
            | FeatureKind::Torus { placement, .. }
            | FeatureKind::Extrude { placement, .. }
            | FeatureKind::Revolve { placement, .. }
            | FeatureKind::Hole { placement, .. } => Some(placement),
            FeatureKind::Sketch(def) => Some(&mut def.placement),
            _ => None,
        }
    }
}

fn profile_exprs<'a>(profile: &'a Profile, out: &mut Vec<&'a Expr>) {
    if let Profile::Polygon(polygon) = profile {
        for point in polygon.outer.iter().chain(polygon.holes.iter().flatten()) {
            out.extend(point.iter());
        }
    }
}

fn profile_exprs_mut(profile: &mut Profile, f: &mut dyn FnMut(&mut Expr)) {
    if let Profile::Polygon(polygon) = profile {
        for point in polygon
            .outer
            .iter_mut()
            .chain(polygon.holes.iter_mut().flatten())
        {
            point.iter_mut().for_each(&mut *f);
        }
    }
}

fn placement_exprs<'a>(placement: &'a Placement, out: &mut Vec<&'a Expr>) {
    if let PlacementBase::Explicit {
        origin,
        normal,
        x_dir,
    } = &placement.base
    {
        out.extend(origin.iter().chain(normal.iter()).chain(x_dir.iter()));
    }
    out.extend(placement.offset.iter());
    out.push(&placement.rotation);
}

fn placement_exprs_mut(placement: &mut Placement, f: &mut dyn FnMut(&mut Expr)) {
    if let PlacementBase::Explicit {
        origin,
        normal,
        x_dir,
    } = &mut placement.base
    {
        origin
            .iter_mut()
            .chain(normal.iter_mut())
            .chain(x_dir.iter_mut())
            .for_each(&mut *f);
    }
    placement.offset.iter_mut().for_each(&mut *f);
    f(&mut placement.rotation);
}

/// One entry of the feature history.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    pub(crate) id: FeatureId,
    /// User-visible name (not required to be unique).
    pub name: String,
    /// Whether regeneration skips this feature.
    pub suppressed: bool,
    /// Kind and inputs.
    pub kind: FeatureKind,
}

impl Feature {
    /// Stable identity.
    pub const fn id(&self) -> FeatureId {
        self.id
    }
}
