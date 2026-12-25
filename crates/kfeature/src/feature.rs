//! Feature definitions: every numeric input is an [`Expr`].

mod drill;
mod layout;
mod options;
mod walk;

pub use drill::{DrillDef, HoleEntry, HolePositions};
pub use layout::PatternLayout;
pub use options::{ChamferShape, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall};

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
    /// A band along an open path of an earlier sketch feature: a rib, a web
    /// or a slot. Its placement is relative to the sketch frame, as for
    /// [`Profile::Sketch`].
    Path(PathProfile),
}

/// Everything within half a thickness of an open path of sketch lines and
/// arcs, so with round ends and round outer corners.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PathProfile {
    /// Sketch feature (earlier in history); it needs no closed profile
    /// ([`crate::SketchPurpose::Layout`]).
    pub sketch: FeatureId,
    /// Lines and arcs in the order the path runs through them, each meeting
    /// the next.
    pub path: Vec<ksketch::ProfileSource>,
    /// Thickness of the band.
    pub thickness: Expr,
}

impl Profile {
    /// Sketch feature this profile comes from, if any.
    pub const fn sketch(&self) -> Option<FeatureId> {
        match self {
            Profile::Polygon(_) => None,
            Profile::Sketch(profile) => Some(profile.sketch),
            Profile::Path(profile) => Some(profile.sketch),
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

/// Side of the boundary a [`FeatureKind::Shell`] adds its walls on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum ShellSide {
    /// Walls inside the boundary: the solid is hollowed.
    #[default]
    Inward,
    /// Walls outside the boundary: the solid becomes the cavity.
    Outward,
}

/// What a [`FeatureKind::Mirror`] keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MirrorMode {
    /// The image replaces the target (consumed); faces keep their names.
    Image,
    /// The target stays a separate body (read); the image is a new body
    /// whose faces carry [`crate::naming::NameStep::Mirror`].
    Copy,
    /// The target (consumed) and its image are united; image faces carry
    /// [`crate::naming::NameStep::Mirror`], a face merged across the plane
    /// keeps the target's name.
    Unite,
}

/// One piece of a [`FeatureKind::Sweep`] path, continuing tangentially
/// from the previous piece (the first starts at the placement origin
/// heading along its local `z`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PathSegment {
    /// Straight run along the current heading.
    Line {
        /// Positive length.
        length: Expr,
    },
    /// Circular arc turning the heading toward a direction of the
    /// profile's current plane.
    Arc {
        /// Positive path radius.
        radius: Expr,
        /// Positive turned angle in radians (write `deg` for degrees).
        angle: Expr,
        /// Direction from the path to the arc's centre, in the profile's
        /// current `(x, y)` coordinates (any non-zero length).
        toward: [Expr; 2],
    },
}

/// New carrier of a [`FeatureKind::ReplaceFace`], positioned by the
/// feature's placement.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FaceSurface {
    /// The placement's `x, y` plane, whichever way its `z` points.
    Plane,
    /// The cylinder about the placement's `z`.
    Cylinder {
        /// Radius.
        radius: Expr,
    },
    /// The sphere about the placement's origin.
    Sphere {
        /// Radius.
        radius: Expr,
    },
}

/// What a [`FeatureKind::Split`] keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SplitKeep {
    /// Both sides: first the bodies below the plane, then those above it,
    /// each side in the order of [`crate::PieceNames`].
    Both,
    /// The side local `z` points to.
    Above,
    /// The side local `z` points away from.
    Below,
}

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
    /// Profile extruded along local `z`.
    Extrude {
        /// Profile plane.
        placement: Placement,
        /// Closed profile.
        profile: Profile,
        /// Signed extrusion distance along local `z`; what it measures under
        /// another extent is said there ([`ExtrudeExtent`]).
        distance: Expr,
        /// Extent, draft, offset and wall; by default none of them.
        options: Box<ExtrudeOptions>,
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
    /// Equal holes with a counterbore, a countersink, or a drill tip, at
    /// one or many positions. [`FeatureKind::Hole`] is the single plain one.
    Drill(Box<DrillDef>),
    /// Cut a body in two along a plane and keep one side or both. The cut
    /// face is [`crate::FaceRole::CapEnd`] below the plane and
    /// [`crate::FaceRole::CapStart`] above it; every other face keeps its
    /// name on the side it is on, and on both if the plane goes through it.
    Split {
        /// Body to cut (consumed).
        target: BodyRef,
        /// The plane: the placement's local `x, y`; an `OnFace` base cuts in
        /// the plane of a planar face.
        plane: Placement,
        /// What is kept.
        keep: SplitKeep,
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
    /// a face meeting both neighbouring faces at `distance` from it, or as
    /// `shape` says.
    Chamfer {
        /// Body whose edges are chamfered (consumed).
        target: BodyRef,
        /// Edges, by the persistent names of the faces they separate; the
        /// blend face of `edges[i]` gets the role
        /// [`crate::naming::FaceRole::Blend`]`(i)`.
        edges: Vec<EdgeRef>,
        /// Distance from each edge along both neighbouring faces, or along
        /// the reference face of `shape`.
        distance: Expr,
        /// How the face lies.
        shape: ChamferShape,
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
    /// Hollow a body into walls of constant thickness through
    /// `shell_body`; the open faces are removed (none: a closed cavity).
    Shell {
        /// Body to hollow (consumed).
        target: BodyRef,
        /// Faces of the target to open, by persistent name (each name
        /// covers its split pieces).
        open: Vec<FaceName>,
        /// Wall thickness.
        thickness: Expr,
        /// Side of the boundary the walls are added on.
        side: ShellSide,
    },
    /// Press-pull: move faces of a body along their outward normals by
    /// signed distances through `offset_faces`.
    OffsetFaces {
        /// Body whose faces move (consumed).
        target: BodyRef,
        /// Faces by persistent name (each covers its split pieces) and
        /// their signed outward distances.
        faces: Vec<(FaceName, Expr)>,
    },
    /// Reflection of a body in the plane of a placement (its local `x, y`
    /// plane; an `OnFace` base mirrors in a planar face).
    Mirror {
        /// Body to mirror.
        target: BodyRef,
        /// Mirror plane.
        plane: Placement,
        /// What is kept.
        mode: MirrorMode,
    },
    /// Uniform scale of a body about a point.
    Scale {
        /// Body to scale (consumed).
        target: BodyRef,
        /// Fixed point.
        center: [Expr; 3],
        /// Positive factor.
        factor: Expr,
    },
    /// Profile swept along a path of line and arc pieces through
    /// `sweep_region`. Placement and profile follow [`FeatureKind::Extrude`]
    /// (a sketch profile's placement is relative to the sketch frame); the
    /// profile must select exactly one region.
    Sweep {
        /// Profile plane; the path starts at its origin along local `z`.
        placement: Placement,
        /// Closed profile.
        profile: Profile,
        /// Path pieces.
        path: Vec<PathSegment>,
        /// Combination with an earlier body.
        mode: CombineMode,
    },
    /// Copies of a whole body in a linear or circular layout through the
    /// facade's body patterns (rigid copies). Unlike [`FeatureKind::Pattern`],
    /// which repeats a seed feature's tool and combines it into a target,
    /// this repeats the body itself.
    BodyPattern {
        /// Body to repeat.
        target: BodyRef,
        /// Instance layout (`count` includes the target).
        layout: PatternLayout,
        /// Unite the instances with the target into one body (target
        /// consumed); otherwise the target is read and the copies are
        /// outputs `0..count-1` in instance order.
        unite: bool,
    },
    /// Tilt walls of a body about their lines on a neutral plane through
    /// `draft_faces`; the pull direction is the plane's local `z`.
    Draft {
        /// Body whose faces are drafted (consumed).
        target: BodyRef,
        /// Planar or cylindrical faces parallel to the pull, by persistent
        /// name (each covers its split pieces).
        faces: Vec<FaceName>,
        /// Neutral plane (its local `x, y` plane; an `OnFace` base pulls out
        /// of a planar face).
        neutral: Placement,
        /// Draft angle in radians (write `deg` for degrees). A positive
        /// angle removes material above the neutral plane: a boss narrows
        /// and a hole widens along the pull.
        angle: Expr,
    },
    /// Move faces of a body by one rigid motion through `move_faces`; the
    /// neighbouring faces extend or shrink to meet them.
    MoveFaces {
        /// Body whose faces move (consumed).
        target: BodyRef,
        /// Faces by persistent name (each covers its split pieces).
        faces: Vec<FaceName>,
        /// The motion.
        motion: RigidMotion,
    },
    /// Put one face of a body on another surface through `replace_face`.
    ReplaceFace {
        /// Body whose face is replaced (consumed).
        target: BodyRef,
        /// The face; it must be a single face, not split pieces.
        face: FaceName,
        /// Frame of the new surface.
        placement: Placement,
        /// The new surface.
        surface: FaceSurface,
    },
    /// Take faces off a body through `delete_faces`; the faces around the gap
    /// grow until they meet. All faces of a hole, a pocket or a boss go
    /// together, a chamfer or a fillet by itself. The other faces keep their
    /// names; those that become one again have the name they had before they
    /// were split.
    DeleteFaces {
        /// Body the faces are taken off (consumed).
        target: BodyRef,
        /// Faces by persistent name (each covers its split pieces).
        faces: Vec<FaceName>,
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
            FeatureKind::Drill(_) => "drill",
            FeatureKind::Split { .. } => "split",
            FeatureKind::Boolean { .. } => "boolean",
            FeatureKind::Pattern { .. } => "pattern",
            FeatureKind::Transform { .. } => "transform",
            FeatureKind::Sketch(_) => "sketch",
            FeatureKind::Chamfer { .. } => "chamfer",
            FeatureKind::Fillet { .. } => "fillet",
            FeatureKind::Shell { .. } => "shell",
            FeatureKind::OffsetFaces { .. } => "offset-faces",
            FeatureKind::Mirror { .. } => "mirror",
            FeatureKind::Scale { .. } => "scale",
            FeatureKind::Sweep { .. } => "sweep",
            FeatureKind::BodyPattern { .. } => "body-pattern",
            FeatureKind::Draft { .. } => "draft",
            FeatureKind::MoveFaces { .. } => "move-faces",
            FeatureKind::ReplaceFace { .. } => "replace-face",
            FeatureKind::DeleteFaces { .. } => "delete-faces",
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
            | FeatureKind::Sweep { placement, .. }
            | FeatureKind::Mirror {
                plane: placement, ..
            }
            | FeatureKind::Split {
                plane: placement, ..
            }
            | FeatureKind::Draft {
                neutral: placement, ..
            }
            | FeatureKind::ReplaceFace { placement, .. }
            | FeatureKind::Hole { placement, .. } => Some(placement),
            FeatureKind::Sketch(def) => Some(&def.placement),
            FeatureKind::Drill(def) => Some(&def.placement),
            _ => None,
        }
    }

    /// The body this feature replaces, passed through unchanged when the
    /// feature is suppressed.
    pub const fn primary_target(&self) -> Option<BodyRef> {
        match self {
            FeatureKind::Extrude { mode, .. }
            | FeatureKind::Revolve { mode, .. }
            | FeatureKind::Sweep { mode, .. } => mode.target(),
            FeatureKind::Drill(def) => Some(def.target),
            FeatureKind::Hole { target, .. }
            | FeatureKind::Split { target, .. }
            | FeatureKind::Boolean { target, .. }
            | FeatureKind::Pattern { target, .. }
            | FeatureKind::Chamfer { target, .. }
            | FeatureKind::Fillet { target, .. }
            | FeatureKind::Shell { target, .. }
            | FeatureKind::OffsetFaces { target, .. }
            | FeatureKind::Scale { target, .. }
            | FeatureKind::Draft { target, .. }
            | FeatureKind::MoveFaces { target, .. }
            | FeatureKind::ReplaceFace { target, .. }
            | FeatureKind::DeleteFaces { target, .. }
            | FeatureKind::Mirror {
                target,
                mode: MirrorMode::Image | MirrorMode::Unite,
                ..
            }
            | FeatureKind::BodyPattern {
                target,
                unite: true,
                ..
            } => Some(*target),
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
            FeatureKind::Hole { .. } | FeatureKind::Drill(_) => true,
            FeatureKind::Extrude { mode, .. }
            | FeatureKind::Revolve { mode, .. }
            | FeatureKind::Sweep { mode, .. } => mode.target().is_some(),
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

    /// Sketch feature whose profiles, path or points this feature uses, if
    /// any (a pattern's own layout, not its seed's sketch).
    pub fn sketch_ref(&self) -> Option<FeatureId> {
        match self {
            FeatureKind::Extrude { profile, .. }
            | FeatureKind::Revolve { profile, .. }
            | FeatureKind::Sweep { profile, .. } => profile.sketch(),
            FeatureKind::Drill(def) => def.sketch(),
            FeatureKind::Pattern { layout, .. } | FeatureKind::BodyPattern { layout, .. } => {
                layout.sketch()
            }
            _ => None,
        }
    }

    /// Feature references other than body references (pattern seed and
    /// sketch), in that order.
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
        if let FeatureKind::Extrude { options, .. } = self
            && let ExtrudeExtent::UpToFace(face) = &options.extent
        {
            refs.push((face.body, BodyUse::Read));
        }
        match self {
            FeatureKind::Drill(def) => refs.push((def.target, BodyUse::Consume)),
            FeatureKind::Extrude { mode, .. }
            | FeatureKind::Revolve { mode, .. }
            | FeatureKind::Sweep { mode, .. } => {
                if let Some(target) = mode.target() {
                    refs.push((target, BodyUse::Consume));
                }
            }
            FeatureKind::Hole { target, .. }
            | FeatureKind::Split { target, .. }
            | FeatureKind::Pattern { target, .. }
            | FeatureKind::Chamfer { target, .. }
            | FeatureKind::Fillet { target, .. }
            | FeatureKind::Shell { target, .. }
            | FeatureKind::OffsetFaces { target, .. }
            | FeatureKind::Scale { target, .. }
            | FeatureKind::Draft { target, .. }
            | FeatureKind::MoveFaces { target, .. }
            | FeatureKind::ReplaceFace { target, .. }
            | FeatureKind::DeleteFaces { target, .. } => {
                refs.push((*target, BodyUse::Consume));
            }
            FeatureKind::Mirror { target, mode, .. } => refs.push((
                *target,
                if *mode == MirrorMode::Copy {
                    BodyUse::Read
                } else {
                    BodyUse::Consume
                },
            )),
            FeatureKind::BodyPattern { target, unite, .. } => refs.push((
                *target,
                if *unite {
                    BodyUse::Consume
                } else {
                    BodyUse::Read
                },
            )),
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

    /// Apply `f` to every body reference of [`Self::body_refs`], in the same
    /// order.
    pub(crate) fn body_refs_mut(&mut self, f: &mut dyn FnMut(&mut BodyRef, BodyUse)) {
        use BodyUse::{Consume, Read};
        if let Some(Placement {
            base: PlacementBase::OnFace(face),
            ..
        }) = self.placement_mut()
        {
            f(&mut face.body, Read);
        }
        if let FeatureKind::Extrude { options, .. } = self
            && let ExtrudeExtent::UpToFace(face) = &mut options.extent
        {
            f(&mut face.body, Read);
        }
        match self {
            FeatureKind::Drill(def) => f(&mut def.target, Consume),
            FeatureKind::Extrude { mode, .. }
            | FeatureKind::Revolve { mode, .. }
            | FeatureKind::Sweep { mode, .. } => {
                if let CombineMode::Add(target)
                | CombineMode::Cut(target)
                | CombineMode::Intersect(target) = mode
                {
                    f(target, Consume);
                }
            }
            FeatureKind::Hole { target, .. }
            | FeatureKind::Split { target, .. }
            | FeatureKind::Pattern { target, .. }
            | FeatureKind::Chamfer { target, .. }
            | FeatureKind::Fillet { target, .. }
            | FeatureKind::Shell { target, .. }
            | FeatureKind::OffsetFaces { target, .. }
            | FeatureKind::Scale { target, .. }
            | FeatureKind::Draft { target, .. }
            | FeatureKind::MoveFaces { target, .. }
            | FeatureKind::ReplaceFace { target, .. }
            | FeatureKind::DeleteFaces { target, .. } => f(target, Consume),
            FeatureKind::Mirror { target, mode, .. } => {
                let read = *mode == MirrorMode::Copy;
                f(target, if read { Read } else { Consume });
            }
            FeatureKind::BodyPattern { target, unite, .. } => {
                f(target, if *unite { Consume } else { Read });
            }
            FeatureKind::Boolean { target, tool, .. } => {
                f(target, Consume);
                f(tool, Consume);
            }
            FeatureKind::Transform {
                source,
                keep_original,
                ..
            } => f(source, if *keep_original { Read } else { Consume }),
            FeatureKind::Block { .. }
            | FeatureKind::Cylinder { .. }
            | FeatureKind::Sphere { .. }
            | FeatureKind::Cone { .. }
            | FeatureKind::Torus { .. }
            | FeatureKind::Sketch(_) => {}
        }
    }

    /// Persistent face names this feature's inputs mention (placement
    /// faces, edge references, shell and offset faces), in input order.
    pub fn face_names(&self) -> Vec<&FaceName> {
        let mut out = Vec::new();
        if let Some(Placement {
            base: PlacementBase::OnFace(face),
            ..
        }) = self.placement()
        {
            out.push(&face.face);
        }
        match self {
            FeatureKind::Extrude { options, .. } => {
                if let ExtrudeExtent::UpToFace(face) = &options.extent {
                    out.push(&face.face);
                }
            }
            FeatureKind::Chamfer { edges, shape, .. } => {
                out.extend(edges.iter().flat_map(|edge| edge.faces.iter()));
                out.extend(shape.reference());
            }
            FeatureKind::Fillet { edges, .. } => {
                out.extend(edges.iter().flat_map(|edge| edge.faces.iter()));
            }
            FeatureKind::Shell { open: faces, .. }
            | FeatureKind::Draft { faces, .. }
            | FeatureKind::MoveFaces { faces, .. }
            | FeatureKind::DeleteFaces { faces, .. } => out.extend(faces.iter()),
            FeatureKind::ReplaceFace { face, .. } => out.push(face),
            FeatureKind::OffsetFaces { faces, .. } => out.extend(faces.iter().map(|(f, _)| f)),
            _ => {}
        }
        out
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
            | FeatureKind::Sweep { placement, .. }
            | FeatureKind::Mirror {
                plane: placement, ..
            }
            | FeatureKind::Split {
                plane: placement, ..
            }
            | FeatureKind::Draft {
                neutral: placement, ..
            }
            | FeatureKind::ReplaceFace { placement, .. }
            | FeatureKind::Hole { placement, .. } => Some(placement),
            FeatureKind::Sketch(def) => Some(&mut def.placement),
            FeatureKind::Drill(def) => Some(&mut def.placement),
            _ => None,
        }
    }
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
