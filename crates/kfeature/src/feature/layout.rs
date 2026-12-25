//! Where the instances of a pattern are.

use super::FeatureId;
use crate::expr::Expr;

/// Instance layout of a [`super::FeatureKind::Pattern`] or
/// [`super::FeatureKind::BodyPattern`]. Counts include the seed, which is
/// instance 0 and stays where it is.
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
    /// Rows of rows. The instance `i` steps along the first direction and
    /// `j` along the second has the number `i + 1000 j`
    /// ([`crate::MAX_PATTERN_COUNT`]), whatever the counts, so that it keeps
    /// its names when they change.
    Grid {
        /// The two translation directions (normalized during regeneration);
        /// they need not be at right angles.
        directions: [[Expr; 3]; 2],
        /// Distance between neighbours along each.
        spacings: [Expr; 2],
        /// Instances along each.
        counts: [Expr; 2],
    },
    /// One instance per point of a sketch: the seed belongs to the first
    /// point, and the others are translated by the way from there to
    /// theirs. The instance at the point with raw id `p` has the number
    /// `p + 1`.
    SketchPoints {
        /// Sketch feature (earlier in history); it needs no closed profile
        /// ([`crate::SketchPurpose::Layout`]).
        sketch: FeatureId,
        /// The points, each once.
        points: Vec<ksketch::PointId>,
        /// Use only so many of them, counted from the first.
        count: Option<Expr>,
    },
    /// Another layout without some of its instances.
    Skipping {
        /// The full layout.
        layout: Box<PatternLayout>,
        /// Numbers of the instances left out. One the layout does not have
        /// (any more) is ignored; the seed cannot be left out.
        skip: Vec<u32>,
    },
}

impl PatternLayout {
    /// The layout without `instances`, in addition to those it already
    /// leaves out.
    pub fn skipping(mut self, instances: Vec<u32>) -> PatternLayout {
        if let PatternLayout::Skipping { skip, .. } = &mut self {
            skip.extend(instances);
            return self;
        }
        PatternLayout::Skipping {
            layout: Box::new(self),
            skip: instances,
        }
    }

    /// The layout under every [`PatternLayout::Skipping`].
    pub fn full(&self) -> &PatternLayout {
        let mut at = self;
        while let PatternLayout::Skipping { layout, .. } = at {
            at = layout;
        }
        at
    }

    /// Every instance number left out.
    pub(crate) fn skipped(&self) -> Vec<u32> {
        let mut out = Vec::new();
        let mut at = self;
        while let PatternLayout::Skipping { layout, skip } = at {
            out.extend(skip);
            at = layout;
        }
        out
    }

    pub(super) fn sketch(&self) -> Option<FeatureId> {
        match self.full() {
            PatternLayout::SketchPoints { sketch, .. } => Some(*sketch),
            _ => None,
        }
    }

    pub(super) fn exprs<'a>(&'a self, out: &mut Vec<&'a Expr>) {
        match self.full() {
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
            PatternLayout::Grid {
                directions,
                spacings,
                counts,
            } => {
                out.extend(directions.iter().flatten());
                out.extend(spacings.iter().chain(counts));
            }
            PatternLayout::SketchPoints { count, .. } => out.extend(count),
            PatternLayout::Skipping { .. } => {}
        }
    }

    pub(super) fn exprs_mut(&mut self, f: &mut dyn FnMut(&mut Expr)) {
        let mut at = self;
        while let PatternLayout::Skipping { layout, .. } = at {
            at = layout;
        }
        match at {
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
            PatternLayout::Grid {
                directions,
                spacings,
                counts,
            } => {
                directions.iter_mut().flatten().for_each(&mut *f);
                spacings.iter_mut().chain(counts).for_each(&mut *f);
            }
            PatternLayout::SketchPoints { count, .. } => count.iter_mut().for_each(f),
            PatternLayout::Skipping { .. } => {}
        }
    }
}
