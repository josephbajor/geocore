//! Where every face and edge of a generated solid comes from.
//!
//! Sources name the caller's own indices: loop `0` is the profile's outer
//! loop and `1 + k` hole `k`; segment and path piece indices are those of
//! the input, whatever orientation or merging the generator applied. Vertex
//! `i` of a loop is the start of its segment `i`, the end of the previous
//! one.

use std::collections::HashMap;

use kgeom::curve::Curve;
use kgeom::vec::Point3;
use ktopo::entity::{BodyId, EdgeId, FaceId};
use ktopo::store::Store;

use super::OffsetOrigin;
use super::profile::{Outline, caller_index};
use crate::brep::{Brep, BrepCurve, BrepFace, EdgeIx, EdgeSpan};
use crate::numeric::EPS_ON;

/// What a face of a generated solid was made from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum FaceSource {
    /// The planar cap at the start of the motion.
    StartCap,
    /// The planar cap at the end of the motion.
    EndCap,
    /// The face swept by a profile segment along one piece of the motion.
    Side {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
        /// Piece of the path; `0` for an extrusion or a revolution. A
        /// drafted two-sided extrusion has piece `0` behind the profile
        /// plane and piece `1` ahead of it.
        piece: usize,
    },
    /// A face of a loft through a segment of one of its sections; the face
    /// has one such source for every section it passes through.
    Skin {
        /// Section of the loft.
        section: usize,
        /// Profile loop of that section.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
    },
    /// As [`FaceSource::Side`], where one piece of the motion had to be
    /// divided: at a break of the path's curvature, or along a long helix.
    SidePart {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
        /// Piece of the path.
        piece: usize,
        /// Part of that piece, from its start.
        part: usize,
    },
    /// The face of a wall, swept by an offset of the profile's outline.
    Wall {
        /// Whether the face is on the side offset inward, away from the
        /// outside of the profile.
        inner: bool,
        /// Feature of the outline the face is parallel to or goes around.
        origin: OffsetOrigin,
        /// Piece of the extrusion, as for [`FaceSource::Side`].
        piece: usize,
    },
}

/// What an edge of a generated solid was made from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum EdgeSource {
    /// The edge swept by a profile vertex along one piece of the motion.
    Lateral {
        /// Profile loop.
        loop_index: usize,
        /// Vertex of the loop: the start of the segment of that index.
        vertex: usize,
        /// Piece of the path.
        piece: usize,
    },
    /// A profile segment at the start of the motion.
    Start {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
    },
    /// A profile segment at the end of the motion.
    End {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
    },
    /// A profile segment where path piece `piece` begins, between two
    /// pieces.
    Junction {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
        /// Piece beginning there.
        piece: usize,
    },
    /// A longitudinal edge of a loft, at a corner of one of its sections; an
    /// edge has one such source for every section it joins with a corner
    /// there or, when none has one, for every section of the loft that does.
    Rail {
        /// Section of the loft.
        section: usize,
        /// Profile loop of that section.
        loop_index: usize,
        /// Vertex of the loop; `None` where the loop was cut at the start
        /// point the caller gave.
        vertex: Option<usize>,
    },
    /// As [`EdgeSource::Lateral`], along one part of a divided piece.
    LateralPart {
        /// Profile loop.
        loop_index: usize,
        /// Vertex of the loop.
        vertex: usize,
        /// Piece of the path.
        piece: usize,
        /// Part of that piece.
        part: usize,
    },
    /// As [`EdgeSource::Junction`], where a later part of a divided piece
    /// begins.
    JunctionPart {
        /// Profile loop.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
        /// Piece of the path.
        piece: usize,
        /// Part beginning there.
        part: usize,
    },
}

/// Sources of every face and edge of a generated form, by index. A face or
/// edge joined from several has them all, sorted.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Lineage {
    /// Sources of each face of the form.
    pub faces: Vec<Vec<FaceSource>>,
    /// Sources of each edge of the form; none for a wall's edges.
    pub edges: Vec<Vec<EdgeSource>>,
}

/// A generated solid with the sources of its faces and edges.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Generated {
    /// The solid.
    pub brep: Brep,
    /// Its faces' and edges' sources.
    pub lineage: Lineage,
}

/// Indices of one normalized loop in the caller's profile.
#[derive(Debug, Clone, Copy)]
pub(super) struct LoopOrder {
    loop_index: usize,
    count: usize,
    reversed: bool,
}

impl LoopOrder {
    /// Orders of all loops, reversed once more when `flipped`.
    pub(super) fn of(loops: &[Outline], flipped: bool) -> Vec<LoopOrder> {
        loops
            .iter()
            .enumerate()
            .map(|(loop_index, outline)| LoopOrder {
                loop_index,
                count: outline.segs.len(),
                reversed: outline.reversed != flipped,
            })
            .collect()
    }

    /// The order of loop `loop_index` of `count` segments.
    pub(super) const fn new(loop_index: usize, count: usize, reversed: bool) -> LoopOrder {
        LoopOrder {
            loop_index,
            count,
            reversed,
        }
    }

    /// Caller's index of normalized segment `index`.
    pub(super) fn segment(&self, index: usize) -> usize {
        caller_index(index, self.count, self.reversed)
    }

    /// Caller's index of the vertex where normalized segment `index`
    /// starts.
    pub(super) fn vertex(&self, index: usize) -> usize {
        if self.reversed && index > 0 {
            self.count.saturating_sub(index)
        } else {
            index
        }
    }

    /// Origin of the offset of segment `index`.
    pub(super) fn shifted(&self, index: usize) -> OffsetOrigin {
        OffsetOrigin::Segment {
            loop_index: self.loop_index,
            segment: self.segment(index),
        }
    }

    /// Origin of the arc about the start of segment `index`.
    pub(super) fn corner(&self, index: usize) -> OffsetOrigin {
        OffsetOrigin::Vertex {
            loop_index: self.loop_index,
            vertex: self.vertex(index),
        }
    }

    /// Source of the face swept by the loop's segment `index`.
    pub(super) fn side(&self, index: usize, piece: usize) -> FaceSource {
        FaceSource::Side {
            loop_index: self.loop_index,
            segment: self.segment(index),
            piece,
        }
    }

    /// Source of the edge swept by the start of segment `index`.
    pub(super) fn lateral(&self, index: usize, piece: usize) -> EdgeSource {
        EdgeSource::Lateral {
            loop_index: self.loop_index,
            vertex: self.vertex(index),
            piece,
        }
    }

    /// Source of segment `index` in the start section.
    pub(super) fn start(&self, index: usize) -> EdgeSource {
        EdgeSource::Start {
            loop_index: self.loop_index,
            segment: self.segment(index),
        }
    }

    /// Source of segment `index` in the end section.
    pub(super) fn end(&self, index: usize) -> EdgeSource {
        EdgeSource::End {
            loop_index: self.loop_index,
            segment: self.segment(index),
        }
    }

    /// Source of segment `index` in the section where `piece` begins.
    pub(super) fn junction(&self, index: usize, piece: usize) -> EdgeSource {
        EdgeSource::Junction {
            loop_index: self.loop_index,
            segment: self.segment(index),
            piece,
        }
    }
}

/// Store entities of a lowered form, by index.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Lowering {
    /// Store face of each face of the form.
    pub faces: Vec<FaceId>,
    /// Store edge of each edge of the form.
    pub edges: Vec<EdgeId>,
}

/// Find the store entity of every face and edge of `brep`, a single solid
/// lowered as `body`.
///
/// Lowering keeps the order of the shells and of their faces. The
/// correspondence is not taken on trust: the body is read back, and every
/// edge of the form must have exactly one edge of the body between the same
/// two faces, on the same class of carrier, through the same middle point.
/// `None` when it does not.
pub fn lowered_entities(brep: &Brep, store: &Store, body: BodyId) -> Option<Lowering> {
    let read = crate::extract::extract_solid(store, body).ok()?;
    if read.faces.len() != brep.faces.len() || read.edges.len() != brep.edges.len() {
        return None;
    }
    // Position in the store's order of each face of the form.
    let mut place = vec![None; brep.faces.len()];
    for (ours, theirs) in shell_faces(brep)?.into_iter().zip(shell_faces(&read)?) {
        *place.get_mut(ours)? = Some(theirs);
    }
    let place = place.into_iter().collect::<Option<Vec<usize>>>()?;
    let class = |form: &Brep, face: &BrepFace| {
        form.surfaces
            .get(face.surface.0)
            .map(core::mem::discriminant)
    };
    let mut faces = Vec::with_capacity(place.len());
    for (face, &theirs) in brep.faces.iter().zip(&place) {
        let copy = read.faces.get(theirs)?;
        if class(brep, face) != class(&read, copy)
            || face.sense != copy.sense
            || face.loops.len() != copy.loops.len()
        {
            return None;
        }
        let [source] = copy.sources[..] else {
            return None;
        };
        faces.push(source);
    }
    // Lookup only: edges of the body by the faces beside them.
    let mut beside: HashMap<[usize; 2], Vec<usize>> = HashMap::new();
    let sorted = |[a, b]: [usize; 2]| [a.min(b), a.max(b)];
    for (index, pair) in edge_faces(&read)?.into_iter().enumerate() {
        beside.entry(sorted(pair)).or_default().push(index);
    }
    let edges = edge_faces(brep)?
        .into_iter()
        .enumerate()
        .map(|(index, [a, b])| {
            let mut same = beside
                .get(&sorted([place[a], place[b]]))?
                .iter()
                .copied()
                .filter(|&other| same_span(brep, EdgeIx(index), &read, EdgeIx(other)));
            let found = same.next()?;
            match (same.next(), &read.edges[found].sources[..]) {
                (None, &[source]) => Some(source),
                _ => None,
            }
        })
        .collect::<Option<Vec<_>>>()?;
    Some(Lowering { faces, edges })
}

/// Faces of a single solid in the order of its shells.
fn shell_faces(brep: &Brep) -> Option<Vec<usize>> {
    let [solid] = &brep.solids[..] else {
        return None;
    };
    Some(
        core::iter::once(&solid.outer)
            .chain(&solid.cavities)
            .flat_map(|shell| shell.faces.iter().map(|face| face.0))
            .collect(),
    )
}

/// The two faces beside every edge, in order.
fn edge_faces(brep: &Brep) -> Option<Vec<[usize; 2]>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        for edge_use in face.loops.iter().flat_map(|boundary| &boundary.uses) {
            out.get_mut(edge_use.edge.0)?.push(index);
        }
    }
    out.into_iter()
        .map(|faces| <[usize; 2]>::try_from(faces).ok())
        .collect()
}

fn same_span(a: &Brep, ea: EdgeIx, b: &Brep, eb: EdgeIx) -> bool {
    let middle = |form: &Brep, edge: EdgeIx| -> Option<(BrepCurve, Point3, bool)> {
        let record = form.edges.get(edge.0)?;
        let curve = *form.curves.get(record.curve.0)?;
        Some(match record.span {
            EdgeSpan::Bounded { range, .. } => {
                let middle = 0.5 * (range.0 + range.1);
                (curve, form.curve_point(record.curve, middle), false)
            }
            // The centre, since a ring's parameter origin is free.
            EdgeSpan::Ring => {
                let half = core::f64::consts::PI;
                let ends = match &curve {
                    BrepCurve::Circle(c) => c.eval(0.0) + c.eval(half),
                    BrepCurve::Ellipse(c) => c.eval(0.0) + c.eval(half),
                    BrepCurve::Spline(at) => {
                        let spline = form.splines.curve(*at)?;
                        let (lo, hi) = spline.domain();
                        spline.eval(lo) + spline.eval(0.5 * (lo + hi))
                    }
                    _ => return None,
                };
                (curve, ends * 0.5, true)
            }
        })
    };
    let (Some((ca, pa, ra)), Some((cb, pb, rb))) = (middle(a, ea), middle(b, eb)) else {
        return false;
    };
    core::mem::discriminant(&ca) == core::mem::discriminant(&cb)
        && ra == rb
        && (pa - pb).norm() <= EPS_ON
}
