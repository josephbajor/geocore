//! Persistent topological naming.
//!
//! Names are semantic and independent of kernel entity identities and of
//! regeneration order:
//!
//! - A face created by a feature is named by the creating feature, the
//!   pattern instance, and a geometric [`FaceRole`] assigned by
//!   [`classify`] from the feature's own construction geometry (the facade's
//!   primitive constructors journal creations but no lineage). Faces of
//!   extruded, revolved and swept profiles are named by the segment, cap and
//!   path piece the facade says it made them from (`generated`): the
//!   sketch entity ([`FaceRole::SketchSide`]) or polygon edge, plus the two
//!   caps.
//! - Through a Boolean, each result face inherits the name of the operand
//!   face it derives from, using the facade journal's `DerivedFrom`,
//!   `Split`, `Merge`, and `Replaced` face lineage. Several result faces
//!   deriving from one source face are told apart by what they border on
//!   ([`NameStep::Beside`]) or by a deterministic geometric order
//!   ([`NameStep::Split`]); see [`PieceNames`]. A face without face lineage falls
//!   back to geometric matching against the operand faces (same supporting
//!   surface); see [`propagate`].
//! - Through a rigid copy, faces follow the copy's exact `DerivedFrom`
//!   lineage; a copy that keeps its original appends [`NameStep::Copy`].
//! - A chamfer or fillet keeps the names of the faces it trims (lineage,
//!   else the geometric fallback) and names each blend face
//!   [`FaceRole::Blend`]`(i)` after the edge reference the facade made it
//!   from ([`blend`]).
//! - A shell keeps the names of the faces it keeps (exact `Split`
//!   lineage) and names each wall face offset from a source face by that
//!   face's name plus [`NameStep::Shell`] ([`shell`]); offsets, mirrors,
//!   scales and body patterns follow exact `DerivedFrom` lineage, images
//!   and copies adding [`NameStep::Mirror`] or [`NameStep::Instance`].
//! - Edges and vertices are named by the sorted names of their adjacent
//!   faces plus a deterministic ordinal ([`topology`]); blend features
//!   reference edges by the two faces they separate ([`edges::EdgeRef`]).

pub mod blend;
pub mod classify;
pub mod edges;
pub(crate) mod generated;
pub(crate) mod pieces;
pub mod propagate;
pub mod shell;
pub mod topology;

use std::collections::HashMap;
use std::fmt;
use std::sync::Arc;

pub use pieces::PieceNames;

use kernel::FaceId;

use crate::feature::FeatureId;

/// Side of a block, by outward normal in the block's frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BlockSide {
    /// Outward normal `-x`.
    NegX,
    /// Outward normal `+x`.
    PosX,
    /// Outward normal `-y`.
    NegY,
    /// Outward normal `+y`.
    PosY,
    /// Outward normal `-z`.
    NegZ,
    /// Outward normal `+z`.
    PosZ,
}

impl BlockSide {
    /// All sides in a fixed order.
    pub const ALL: [BlockSide; 6] = [
        BlockSide::NegX,
        BlockSide::PosX,
        BlockSide::NegY,
        BlockSide::PosY,
        BlockSide::NegZ,
        BlockSide::PosZ,
    ];

    /// Stable spelling.
    pub const fn name(self) -> &'static str {
        match self {
            BlockSide::NegX => "-x",
            BlockSide::PosX => "+x",
            BlockSide::NegY => "-y",
            BlockSide::PosY => "+y",
            BlockSide::NegZ => "-z",
            BlockSide::PosZ => "+z",
        }
    }

    /// Parse the stable spelling.
    pub fn from_name(name: &str) -> Option<BlockSide> {
        BlockSide::ALL.into_iter().find(|side| side.name() == name)
    }
}

/// Construction role of a face within its creating feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FaceRole {
    /// Cap at the start of a sweep (profile plane, cylinder or cone base,
    /// the end of a hole tool at its placement plane, the profile-plane
    /// face of a partial revolve).
    CapStart,
    /// Cap at the end of a sweep (extrusion end, cylinder or cone top, hole
    /// floor, the turned face of a partial revolve).
    CapEnd,
    /// Side swept (extruded or revolved) by outer profile edge `i` (from
    /// point `i` to `i + 1`).
    Side(u32),
    /// Side swept by edge `edge` of profile hole `hole`.
    HoleSide {
        /// Hole index in the profile.
        hole: u32,
        /// Edge index within the hole.
        edge: u32,
    },
    /// Cylindrical side of a cylinder or hole.
    CylinderSide,
    /// Lateral face of a cone frustum.
    ConeSide,
    /// The single face of a sphere.
    SphereFace,
    /// The single face of a torus.
    TorusFace,
    /// Block face.
    BlockFace(BlockSide),
    /// Side swept by one sketch entity (a line's planar side, an arc's
    /// partial cylinder, a whole circle's band), named by the entity's
    /// stable sketch id so it survives edits that keep the entity.
    SketchSide(ksketch::ProfileSource),
    /// Face of a chamfer or fillet that replaced the feature's edge
    /// reference `i` (index in the feature's edge list).
    Blend(u32),
    /// Wall of a hole's counterbore, or the cone of its countersink.
    EntryWall,
    /// Floor of a hole's counterbore.
    EntryFloor,
    /// Cone a drill leaves at the bottom of a hole.
    DrillTip,
    /// Side of a band along a path ([`crate::Profile::Path`]), parallel to
    /// one of its segments.
    PathSide {
        /// The path segment.
        along: ksketch::ProfileSource,
        /// Whether it is on the right, looking along the path.
        right: bool,
    },
    /// Round end of such a band.
    PathEnd {
        /// The end the path runs to, not the one it starts at.
        last: bool,
    },
    /// Round corner of such a band where this segment ends.
    PathCorner(ksketch::ProfileSource),
}

/// One provenance step appended to a face name after its creation.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum NameStep {
    /// The face is one of several pieces of a split source face, numbered in
    /// deterministic geometric order: all of them, or only those that
    /// [`NameStep::Beside`] cannot tell apart ([`PieceNames`]).
    Split(u32),
    /// The face belongs to a copy made by this feature while the original
    /// was kept.
    Copy(FeatureId),
    /// The face is the mirror image, made by this feature, of the face the
    /// rest of the name designates (the original was kept or united).
    Mirror(FeatureId),
    /// The face is the wall face that shell feature `0` offset from the
    /// face the rest of the name designates (the inner wall of an inward
    /// shell, the outer wall of an outward one).
    Shell(FeatureId),
    /// The face was swept along path piece `j` (the first piece of a run of
    /// pieces whose faces merged) of a sweep feature.
    Piece(u32),
    /// The face belongs to instance `instance` (from 1) of a body pattern
    /// feature, or, in a pattern of a [`crate::FeatureKind::Drill`], to its
    /// hole of that number.
    Instance {
        /// Body pattern or drill feature.
        feature: FeatureId,
        /// Instance number; instance 0 of a body pattern is the patterned
        /// body itself.
        instance: u32,
    },
    /// The face is a side of a thin-wall extrusion, parallel to the outline
    /// feature the rest of the name designates.
    Wall {
        /// On the side reached inward from the outline.
        inner: bool,
    },
    /// The face goes round a corner: of a wall, at the start of the segment
    /// the rest of the name designates; of a blend, at an end of the edge.
    Corner,
    /// The piece of a split source face that borders on all of these faces.
    /// They are sorted and have no piece steps of their own.
    Beside(Vec<FaceName>),
}

impl NameStep {
    /// Whether the step tells apart the pieces of one face.
    pub const fn is_piece(&self) -> bool {
        matches!(self, NameStep::Split(_) | NameStep::Beside(_))
    }
}

/// Persistent face name.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FaceName {
    /// Feature that created the face.
    pub feature: FeatureId,
    /// Pattern instance (0 for non-pattern features).
    pub instance: u32,
    /// Construction role.
    pub role: FaceRole,
    /// Later provenance steps, oldest first.
    pub path: Vec<NameStep>,
}

impl FaceName {
    /// Name of a face created directly by `feature` with `role`.
    pub const fn new(feature: FeatureId, role: FaceRole) -> FaceName {
        FaceName {
            feature,
            instance: 0,
            role,
            path: Vec::new(),
        }
    }

    /// Copy with one more provenance step.
    pub fn with_step(&self, step: NameStep) -> FaceName {
        let mut name = self.clone();
        name.path.push(step);
        name
    }

    /// Features the name mentions: the one that made the face, those whose
    /// copies of it the path goes through, and those of the faces that tell
    /// a piece from the others.
    pub fn features(&self) -> impl Iterator<Item = FeatureId> {
        let mut out = vec![self.feature];
        // Neighbours have none themselves, so this ends after one more round.
        let mut names = vec![self];
        while let Some(name) = names.pop() {
            for step in &name.path {
                match step {
                    NameStep::Split(_)
                    | NameStep::Piece(_)
                    | NameStep::Wall { .. }
                    | NameStep::Corner => {}
                    NameStep::Copy(id) | NameStep::Mirror(id) | NameStep::Shell(id) => {
                        out.push(*id);
                    }
                    NameStep::Instance { feature, .. } => out.push(*feature),
                    NameStep::Beside(faces) => {
                        out.extend(faces.iter().map(|face| face.feature));
                        names.extend(faces);
                    }
                }
            }
        }
        out.into_iter()
    }

    /// The path up to the piece steps at its end.
    fn whole_path(&self) -> &[NameStep] {
        let pieces = (self.path.iter().rev())
            .take_while(|step| step.is_piece())
            .count();
        self.path
            .get(..self.path.len() - pieces)
            .unwrap_or_default()
    }

    /// Name of the face this one is a piece of; its own if it is not one.
    pub fn whole(&self) -> FaceName {
        FaceName {
            path: self.whole_path().to_vec(),
            ..*self
        }
    }

    /// Whether this is `face` or a piece of it.
    pub fn is_piece_of(&self, face: &FaceName) -> bool {
        self.feature == face.feature
            && self.instance == face.instance
            && self.role == face.role
            && self.path.starts_with(&face.path)
            && (self.path.get(face.path.len()..).unwrap_or_default())
                .iter()
                .all(NameStep::is_piece)
    }

    /// The name without any piece step.
    pub(crate) fn coarse(&self) -> FaceName {
        let steps = self.path.iter().filter(|step| !step.is_piece());
        FaceName {
            path: steps.cloned().collect(),
            ..*self
        }
    }

    /// Apply `f` to the name and to those of the neighbours in it.
    fn each_name(&mut self, f: &mut impl FnMut(&mut FaceName)) {
        f(self);
        for step in &mut self.path {
            if let NameStep::Beside(faces) = step {
                faces.iter_mut().for_each(&mut *f);
                faces.sort();
            }
        }
    }
}

fn write_source(f: &mut fmt::Formatter<'_>, source: ksketch::ProfileSource) -> fmt::Result {
    use ksketch::ProfileSource as Source;
    match source {
        Source::Line(id) => write!(f, "line{}", id.raw()),
        Source::Arc(id) => write!(f, "arc{}", id.raw()),
        Source::Circle(id) => write!(f, "circle{}", id.raw()),
        Source::Ellipse(id) => write!(f, "ellipse{}", id.raw()),
        Source::EllipticArc(id) => write!(f, "elliptic-arc{}", id.raw()),
        Source::Spline(id) => write!(f, "spline{}", id.raw()),
    }
}

impl fmt::Display for FaceName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "f{}", self.feature.get())?;
        if self.instance != 0 {
            write!(f, "#{}", self.instance)?;
        }
        match self.role {
            FaceRole::CapStart => f.write_str(":cap-start")?,
            FaceRole::CapEnd => f.write_str(":cap-end")?,
            FaceRole::Side(i) => write!(f, ":side{i}")?,
            FaceRole::HoleSide { hole, edge } => write!(f, ":hole{hole}-side{edge}")?,
            FaceRole::CylinderSide => f.write_str(":cylinder")?,
            FaceRole::ConeSide => f.write_str(":cone")?,
            FaceRole::SphereFace => f.write_str(":sphere")?,
            FaceRole::TorusFace => f.write_str(":torus")?,
            FaceRole::Blend(i) => write!(f, ":blend{i}")?,
            FaceRole::BlockFace(side) => write!(f, ":block{}", side.name())?,
            FaceRole::SketchSide(source) => {
                f.write_str(":sketch-")?;
                write_source(f, source)?;
            }
            FaceRole::EntryWall => f.write_str(":entry-wall")?,
            FaceRole::EntryFloor => f.write_str(":entry-floor")?,
            FaceRole::DrillTip => f.write_str(":drill-tip")?,
            FaceRole::PathSide { along, right } => {
                let side = if right { "right" } else { "left" };
                write!(f, ":path-{side}-")?;
                write_source(f, along)?;
            }
            FaceRole::PathEnd { last: false } => f.write_str(":path-start")?,
            FaceRole::PathEnd { last: true } => f.write_str(":path-end")?,
            FaceRole::PathCorner(source) => {
                f.write_str(":path-corner-")?;
                write_source(f, source)?;
            }
        }
        for step in &self.path {
            match step {
                NameStep::Split(i) => write!(f, "/split{i}")?,
                NameStep::Copy(id) => write!(f, "/copy{}", id.get())?,
                NameStep::Mirror(id) => write!(f, "/mirror{}", id.get())?,
                NameStep::Shell(id) => write!(f, "/shell{}", id.get())?,
                NameStep::Piece(j) => write!(f, "/piece{j}")?,
                NameStep::Instance { feature, instance } => {
                    write!(f, "/instance{}.{instance}", feature.get())?;
                }
                NameStep::Wall { inner: false } => f.write_str("/wall-out")?,
                NameStep::Wall { inner: true } => f.write_str("/wall-in")?,
                NameStep::Corner => f.write_str("/corner")?,
                NameStep::Beside(faces) => {
                    f.write_str("/beside[")?;
                    topology::join(faces, f)?;
                    f.write_str("]")?;
                }
            }
        }
        Ok(())
    }
}

/// Persistent edge name: sorted adjacent face names plus an ordinal among
/// edges sharing exactly that face set.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeName {
    /// Sorted, deduplicated adjacent face names.
    pub faces: Vec<FaceName>,
    /// Ordinal among edges with the same face set.
    pub ordinal: u32,
}

/// Persistent vertex name: sorted incident face names plus an ordinal.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VertexName {
    /// Sorted, deduplicated incident face names.
    pub faces: Vec<FaceName>,
    /// Ordinal among vertices with the same face set.
    pub ordinal: u32,
}

/// Typed name-resolution failure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NameError {
    /// No entity currently carries the name.
    Dangling(String),
    /// Several entities carry the name.
    Ambiguous {
        /// Displayed name.
        name: String,
        /// Number of carriers.
        count: usize,
    },
}

impl fmt::Display for NameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for NameError {}

/// Face names of one body: every face of the body, named or not, in the
/// body's face order.
#[derive(Debug, Clone, Default)]
pub struct FaceNames {
    /// Shared, so that a named body is cheap to hand on.
    inner: Arc<Entries>,
}

#[derive(Debug, Default)]
struct Entries {
    entries: Vec<(FaceId, Option<FaceName>)>,
    /// Position of every face. Lookup only.
    index: HashMap<FaceId, usize>,
}

impl FaceNames {
    /// Build from entries in body face order.
    pub fn new(entries: Vec<(FaceId, Option<FaceName>)>) -> FaceNames {
        let index = (entries.iter().enumerate().rev())
            .map(|(at, (face, _))| (face.clone(), at))
            .collect();
        FaceNames {
            inner: Arc::new(Entries { entries, index }),
        }
    }

    /// Entries in body face order.
    pub fn entries(&self) -> &[(FaceId, Option<FaceName>)] {
        &self.inner.entries
    }

    /// Name of one face.
    pub fn name_of(&self, face: &FaceId) -> Option<&FaceName> {
        let at = *self.inner.index.get(face)?;
        self.entries().get(at)?.1.as_ref()
    }

    /// The same names with the sides of every wall exchanged.
    pub(crate) fn with_wall_sides_exchanged(&self) -> FaceNames {
        let exchanged = self.entries().iter().map(|(face, name)| {
            let mut name = name.clone();
            if let Some(name) = &mut name {
                name.each_name(&mut |name| {
                    for step in &mut name.path {
                        if let NameStep::Wall { inner } = step {
                            *inner = !*inner;
                        }
                    }
                });
            }
            (face.clone(), name)
        });
        FaceNames::new(exchanged.collect())
    }

    /// The same names with the role `from` replaced.
    pub(crate) fn with_role(&self, from: FaceRole, to: FaceRole) -> FaceNames {
        let replaced = self.entries().iter().map(|(face, name)| {
            let mut name = name.clone();
            if let Some(name) = name.as_mut().filter(|name| name.role == from) {
                name.role = to;
            }
            (face.clone(), name)
        });
        FaceNames::new(replaced.collect())
    }

    /// The names of a tool of `seed` as that of a pattern's `instance`: what
    /// tells the tools of the seed apart becomes a step.
    pub(crate) fn of_instance(&self, seed: FeatureId, instance: u32) -> FaceNames {
        let moved = self.entries().iter().map(|(face, name)| {
            let mut name = name.clone();
            if let Some(name) = &mut name {
                name.each_name(&mut |name| {
                    let tool = std::mem::replace(&mut name.instance, instance);
                    let step = NameStep::Instance {
                        feature: seed,
                        instance: tool,
                    };
                    name.path.insert(0, step);
                });
            }
            (face.clone(), name)
        });
        FaceNames::new(moved.collect())
    }

    /// Number of faces without a name.
    pub fn unnamed_count(&self) -> usize {
        self.entries()
            .iter()
            .filter(|(_, name)| name.is_none())
            .count()
    }

    /// Resolve a name to the unique face carrying it.
    pub fn resolve(&self, name: &FaceName) -> Result<FaceId, NameError> {
        let mut found = self
            .entries()
            .iter()
            .filter(|(_, carried)| carried.as_ref() == Some(name));
        match (found.next(), found.count()) {
            (Some((id, _)), 0) => Ok(id.clone()),
            (None, _) => Err(NameError::Dangling(name.to_string())),
            (Some(_), extra) => Err(NameError::Ambiguous {
                name: name.to_string(),
                count: extra + 1,
            }),
        }
    }

    /// Every face carrying `name` itself or `name` followed only by piece
    /// steps, in body face order: the pieces a face was split into.
    pub fn resolve_pieces(&self, name: &FaceName) -> Vec<FaceId> {
        self.entries()
            .iter()
            .filter(|(_, carried)| {
                (carried.as_ref()).is_some_and(|carried| carried.is_piece_of(name))
            })
            .map(|(id, _)| id.clone())
            .collect()
    }

    /// Sorted names carried by more than one face.
    pub fn duplicated(&self) -> Vec<FaceName> {
        let mut names: Vec<&FaceName> = self
            .entries()
            .iter()
            .filter_map(|(_, n)| n.as_ref())
            .collect();
        names.sort();
        let mut out: Vec<FaceName> = names
            .windows(2)
            .filter(|pair| pair.first() == pair.get(1))
            .filter_map(|pair| pair.first().map(|name| (*name).clone()))
            .collect();
        out.dedup();
        out
    }
}
