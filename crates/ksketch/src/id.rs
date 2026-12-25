//! Stable typed identifiers and the tombstoned arena that issues them.
//!
//! Every entity kind and constraints have their own id space. An id is the
//! slot index in that kind's arena; slots are never reused, so removing one
//! entity never changes or recycles another entity's id.

use core::fmt;

macro_rules! sketch_id {
    ($(#[$meta:meta])* $name:ident, $prefix:literal) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(u32);

        impl $name {
            /// Builds an id from its raw slot index (used when rebuilding a
            /// serialized sketch through [`crate::Sketch::from_snapshot`]).
            pub const fn from_raw(raw: u32) -> Self {
                Self(raw)
            }

            /// Returns the raw slot index.
            pub const fn raw(self) -> u32 {
                self.0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(f, concat!($prefix, "{}"), self.0)
            }
        }

        impl ArenaId for $name {
            fn from_index(raw: u32) -> Self {
                Self(raw)
            }
            fn index(self) -> usize {
                self.0 as usize
            }
        }
    };
}

sketch_id!(
    /// Identifies a sketch point.
    PointId,
    "p"
);
sketch_id!(
    /// Identifies a line segment.
    LineId,
    "l"
);
sketch_id!(
    /// Identifies a full circle.
    CircleId,
    "c"
);
sketch_id!(
    /// Identifies a circular arc.
    ArcId,
    "a"
);
sketch_id!(
    /// Identifies a full ellipse.
    EllipseId,
    "e"
);
sketch_id!(
    /// Identifies an elliptical arc.
    EllipticArcId,
    "ea"
);
sketch_id!(
    /// Identifies a spline.
    SplineId,
    "s"
);
sketch_id!(
    /// Identifies a driven (reference) dimension.
    DrivenId,
    "d"
);
sketch_id!(
    /// Identifies a constraint.
    ConstraintId,
    "k"
);

/// Maximum number of ids one arena may issue (per entity kind). Bounds the
/// memory a caller-supplied [`crate::SketchSnapshot`] can request.
pub const ID_LIMIT: u32 = 1 << 20;

/// Conversion between a typed id and an arena slot.
pub(crate) trait ArenaId: Copy {
    fn from_index(raw: u32) -> Self;
    fn index(self) -> usize;
}

/// A tombstoned slot table: removed slots stay as `None` forever.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Arena<T> {
    slots: Vec<Option<T>>,
}

impl<T> Default for Arena<T> {
    fn default() -> Self {
        Self { slots: Vec::new() }
    }
}

impl<T> Arena<T> {
    /// Live values in id order.
    pub(crate) fn values_mut(&mut self) -> impl Iterator<Item = &mut T> {
        self.slots.iter_mut().flatten()
    }

    /// Number of ids ever issued (the next id to be issued).
    pub(crate) fn next_raw(&self) -> u32 {
        // Slots only grow through `insert`/`with_tombstones`, which cap the
        // length at `ID_LIMIT`.
        u32::try_from(self.slots.len()).unwrap_or(ID_LIMIT)
    }

    /// Issues a fresh id, or `None` when the id space is exhausted.
    pub(crate) fn insert<I: ArenaId>(&mut self, value: T) -> Option<I> {
        let raw = u32::try_from(self.slots.len()).ok()?;
        if raw >= ID_LIMIT {
            return None;
        }
        self.slots.push(Some(value));
        Some(I::from_index(raw))
    }

    /// Creates an arena with `next` tombstoned slots, or `None` above
    /// [`ID_LIMIT`].
    pub(crate) fn with_tombstones(next: u32) -> Option<Self> {
        if next > ID_LIMIT {
            return None;
        }
        let mut slots = Vec::new();
        slots.resize_with(next as usize, || None);
        Some(Self { slots })
    }

    /// Fills a tombstoned slot; fails if out of range or already occupied.
    pub(crate) fn fill<I: ArenaId>(&mut self, id: I, value: T) -> bool {
        match self.slots.get_mut(id.index()) {
            Some(slot @ None) => {
                *slot = Some(value);
                true
            }
            _ => false,
        }
    }

    pub(crate) fn get<I: ArenaId>(&self, id: I) -> Option<&T> {
        self.slots.get(id.index()).and_then(Option::as_ref)
    }

    pub(crate) fn get_mut<I: ArenaId>(&mut self, id: I) -> Option<&mut T> {
        self.slots.get_mut(id.index()).and_then(Option::as_mut)
    }

    pub(crate) fn remove<I: ArenaId>(&mut self, id: I) -> Option<T> {
        self.slots.get_mut(id.index()).and_then(Option::take)
    }

    /// Live entries in id order.
    pub(crate) fn iter<I: ArenaId>(&self) -> impl Iterator<Item = (I, &T)> + '_ {
        self.slots.iter().enumerate().filter_map(|(index, slot)| {
            let raw = u32::try_from(index).ok()?;
            slot.as_ref().map(|value| (I::from_index(raw), value))
        })
    }

    pub(crate) fn len_live(&self) -> usize {
        self.slots.iter().filter(|slot| slot.is_some()).count()
    }
}
