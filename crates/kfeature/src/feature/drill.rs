//! Definition of drilled holes with shaped entries and bottoms.

use super::{BodyRef, FeatureId, HoleDepth, Placement};
use crate::expr::Expr;

/// Where the holes of a [`super::FeatureKind::Drill`] are.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HolePositions {
    /// At these placement-local `(x, y)`; the faces of hole `i` have
    /// instance `i` in their names.
    At(Vec<[Expr; 2]>),
    /// At points of a sketch. The placement is then relative to the sketch
    /// frame, as for a [`super::Profile::Sketch`], and the faces of a hole
    /// have the raw id of its point as instance, so that they keep their
    /// names while other points come and go.
    SketchPoints {
        /// Sketch feature (earlier in history); it needs no closed profile
        /// ([`crate::SketchPurpose::Layout`]).
        sketch: FeatureId,
        /// The points, each once.
        points: Vec<ksketch::PointId>,
    },
}

/// What a hole looks like where it enters.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum HoleEntry {
    /// The bare bore.
    #[default]
    Plain,
    /// A wider flat-bottomed cylinder.
    Counterbore {
        /// Its diameter, above the hole's.
        diameter: Expr,
        /// Its depth below the placement plane, less than the hole's.
        depth: Expr,
    },
    /// A cone narrowing to the bore.
    Countersink {
        /// Its diameter in the placement plane, above the hole's.
        diameter: Expr,
        /// Included angle in radians (write `deg` for degrees), between
        /// zero and half a turn.
        angle: Expr,
    },
}

/// Input of a [`super::FeatureKind::Drill`]: equal holes along local `-z`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrillDef {
    /// Body to drill (consumed).
    pub target: BodyRef,
    /// Plane the holes start on.
    pub placement: Placement,
    /// Hole centres.
    pub positions: HolePositions,
    /// Bore diameter.
    pub diameter: Expr,
    /// Depth of the full diameter.
    pub depth: HoleDepth,
    /// Shape at the placement plane.
    pub entry: HoleEntry,
    /// Included angle, in radians, of the cone a drill leaves below the full
    /// depth of a blind hole; `None` is a flat bottom. A through hole has no
    /// bottom.
    pub tip: Option<Expr>,
}

impl DrillDef {
    /// Plain through holes of `diameter` at `positions`.
    pub fn through(
        target: BodyRef,
        placement: Placement,
        positions: HolePositions,
        diameter: Expr,
    ) -> DrillDef {
        DrillDef {
            target,
            placement,
            positions,
            diameter,
            depth: HoleDepth::ThroughAll,
            entry: HoleEntry::Plain,
            tip: None,
        }
    }

    pub(super) const fn sketch(&self) -> Option<FeatureId> {
        match &self.positions {
            HolePositions::At(_) => None,
            HolePositions::SketchPoints { sketch, .. } => Some(*sketch),
        }
    }

    pub(super) fn exprs<'a>(&'a self, out: &mut Vec<&'a Expr>) {
        if let HolePositions::At(positions) = &self.positions {
            out.extend(positions.iter().flatten());
        }
        out.push(&self.diameter);
        if let HoleDepth::Blind(depth) = &self.depth {
            out.push(depth);
        }
        match &self.entry {
            HoleEntry::Plain => {}
            HoleEntry::Counterbore {
                diameter,
                depth: second,
            }
            | HoleEntry::Countersink {
                diameter,
                angle: second,
            } => out.extend([diameter, second]),
        }
        out.extend(&self.tip);
    }

    pub(super) fn exprs_mut(&mut self, f: &mut dyn FnMut(&mut Expr)) {
        if let HolePositions::At(positions) = &mut self.positions {
            positions.iter_mut().flatten().for_each(&mut *f);
        }
        f(&mut self.diameter);
        if let HoleDepth::Blind(depth) = &mut self.depth {
            f(depth);
        }
        match &mut self.entry {
            HoleEntry::Plain => {}
            HoleEntry::Counterbore {
                diameter,
                depth: second,
            }
            | HoleEntry::Countersink {
                diameter,
                angle: second,
            } => {
                f(diameter);
                f(second);
            }
        }
        self.tip.iter_mut().for_each(f);
    }
}
