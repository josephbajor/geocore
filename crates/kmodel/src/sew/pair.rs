//! Which edge uses are the same edge.
//!
//! Every use is cut at the vertices in its interior; pieces are then grouped
//! by their two vertices (rings by their centre) and compared within a
//! group. Pieces of one class are one edge.

use std::collections::BTreeMap;

use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::carrier::{Carriers, Derived};
use super::cluster::{Clusters, cluster, root, union};
use super::curve::{self, Curves, inside, may_reach, wrap};
use super::gap;
use super::input::{Table, full_turn};
use super::{SewEdge, SewError};
use crate::boolean::cull::Tree;
use crate::brep::BrepCurve;
use crate::ssi::query::arc_box;

/// An uncut stretch of one edge use.
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    /// Index of the use in the table.
    pub of: usize,
    /// Parameter range on the use's curve (unused for an approximation).
    pub range: (f64, f64),
    /// Vertex clusters at the ends of the range; `None` for a ring.
    pub ends: Option<[usize; 2]>,
}

/// Two pieces that are one edge, with its curve.
pub(super) struct Edge {
    pub pieces: [usize; 2],
    pub derived: Derived,
}

pub(super) struct Matched {
    pub pieces: Vec<Piece>,
    /// Pieces of every loop in traversal order.
    pub loops: Vec<Vec<usize>>,
    pub edges: Vec<Edge>,
}

impl Table<'_> {
    pub(super) fn face_of(&self, piece: &Piece) -> usize {
        self.uses[piece.of].at.face
    }

    /// The exact curve of a piece.
    pub(super) fn exact(&self, piece: &Piece) -> Option<&BrepCurve> {
        match self.uses[piece.of].edge {
            SewEdge::Arc { curve, .. } | SewEdge::Ring { curve } => Some(curve),
            SewEdge::Approximate { .. } => None,
        }
    }

    /// A point in the middle of a piece (of the whole curve, for an
    /// approximation).
    pub(super) fn middle(&self, piece: &Piece) -> Point3 {
        self.along(piece, 0.5)
    }

    /// The point at fraction `s` of a piece.
    pub(super) fn along(&self, piece: &Piece, s: f64) -> Point3 {
        match self.uses[piece.of].edge {
            SewEdge::Arc { curve, .. } | SewEdge::Ring { curve } => {
                let (lo, hi) = piece.range;
                self.curves.eval(curve, lo + (hi - lo) * s)
            }
            SewEdge::Approximate { curve, ends } => {
                let n = curve.pieces() as f64;
                let k = (s * n).floor().min(n - 1.0);
                curve.eval(k as usize, s * n - k).unwrap_or(ends[0])
            }
        }
    }
}

pub(super) fn match_edges(table: &Table<'_>) -> Result<Matched, SewError> {
    let (pieces, loops) = cut(table);
    let mut carriers = Carriers::new(table);
    let classes = classes(table, &pieces, &mut carriers)?;
    let free: Vec<usize> = classes
        .iter()
        .filter(|c| c.len() == 1)
        .map(|c| c[0])
        .collect();
    if !free.is_empty() {
        return Err(SewError::Free(Box::new(gap::report(table, &pieces, &free))));
    }
    let mut edges = Vec::with_capacity(classes.len());
    for pair in pairs(table, &pieces, classes)? {
        let derived = carriers.derive(&pieces, pair)?;
        edges.push(Edge {
            pieces: pair,
            derived,
        });
    }
    Ok(Matched {
        pieces,
        loops,
        edges,
    })
}

/// Cut every use at the vertices inside it.
fn cut(table: &Table<'_>) -> (Vec<Piece>, Vec<Vec<usize>>) {
    let corners = Tree::new(
        table
            .vertices
            .points
            .iter()
            .enumerate()
            .map(|(i, p)| (i, (*p, *p)))
            .collect(),
    );
    let mut pieces = Vec::with_capacity(table.uses.len());
    let mut loops = Vec::with_capacity(table.loops.len());
    for (_, range) in &table.loops {
        let mut own = Vec::new();
        for of in range.clone() {
            let first = pieces.len();
            cut_use(table, &corners, of, &mut pieces);
            let made = first..pieces.len();
            match table.uses[of].sense {
                Sense::Forward => own.extend(made),
                Sense::Reversed => own.extend(made.rev()),
            }
        }
        loops.push(own);
    }
    (pieces, loops)
}

fn cut_use(table: &Table<'_>, corners: &Tree, of: usize, out: &mut Vec<Piece>) {
    let u = &table.uses[of];
    let (curve, range) = match u.edge {
        SewEdge::Arc { curve, range, .. } => (curve, *range),
        SewEdge::Ring { curve } => (curve, (0.0, curve::period(curve))),
        SewEdge::Approximate { .. } => {
            out.push(Piece {
                of,
                range: (0.0, 1.0),
                ends: u.ends,
            });
            return;
        }
    };
    let own = table.curves.boxes(curve, range);
    let near = corners.query(|b| may_reach(curve, range, &own, b, table.tolerance));
    let mut cuts: Vec<(f64, usize)> = Vec::new();
    for v in near {
        if u.ends.is_some_and(|e| e.contains(&v)) {
            continue;
        }
        let Some((t, d)) = table.curves.foot(curve, table.vertices.points[v]) else {
            continue;
        };
        if d > table.tolerance {
            continue;
        }
        let t = curve.period().map_or(t, |p| wrap(t, range.0, p));
        if (range.0 < t && t < range.1) || (u.ends.is_none() && t == range.0) {
            cuts.push((t, v));
        }
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut push = |range, ends| out.push(Piece { of, range, ends });
    let (mut at, stop) = match (u.ends, cuts.first().copied()) {
        (Some([a, b]), _) => ((range.0, a), (range.1, b)),
        (None, None) => return push(range, None),
        (None, Some((t, v))) => {
            cuts.remove(0);
            ((t, v), (t + curve::period(curve), v))
        }
    };
    for next in cuts.into_iter().chain([stop]) {
        push((at.0, next.0), Some([at.1, next.1]));
        at = next;
    }
}

/// Group equal pieces: classes in the order of their first piece.
fn classes(
    table: &Table<'_>,
    pieces: &[Piece],
    carriers: &mut Carriers<'_>,
) -> Result<Vec<Vec<usize>>, SewError> {
    let rings = ring_groups(table, pieces);
    let mut groups: BTreeMap<(usize, usize, bool), Vec<usize>> = BTreeMap::new();
    for (i, p) in pieces.iter().enumerate() {
        let key = match p.ends {
            Some([a, b]) => (a.min(b), a.max(b), false),
            None => (rings.of[i], 0, true),
        };
        groups.entry(key).or_default().push(i);
    }
    let mut all = Vec::new();
    for group in groups.values() {
        let mut found: Vec<Vec<usize>> = Vec::new();
        for &i in group {
            let mut home = None;
            for (k, class) in found.iter().enumerate() {
                if same_edge(table, pieces, carriers, class[0], i, group.len() == 2)? {
                    home = Some(k);
                    break;
                }
            }
            match home {
                Some(k) => found[k].push(i),
                None => found.push(vec![i]),
            }
        }
        all.extend(found);
    }
    all.sort_unstable_by_key(|c| c[0]);
    Ok(all)
}

/// Rings meet when their centres do. (`of` is meaningless for other pieces.)
fn ring_groups(table: &Table<'_>, pieces: &[Piece]) -> Clusters {
    let mut index = vec![0; pieces.len()];
    let mut centers = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        if let (None, Some(curve)) = (p.ends, table.exact(p)) {
            index[i] = centers.len();
            centers.push(center(table.curves, curve));
        }
    }
    // The centre of a box is off by the deviation in each direction.
    let mut groups = cluster(&centers, 4.0 * table.tolerance);
    if !centers.is_empty() {
        groups.of = index.iter().map(|&i| groups.of[i]).collect();
    }
    groups
}

fn center(curves: Curves<'_>, curve: &BrepCurve) -> Vec3 {
    match curve {
        BrepCurve::Circle(c) => c.frame().origin(),
        BrepCurve::Ellipse(e) => e.frame().origin(),
        BrepCurve::Intersection(k) => match arc_box(k, 0.0, curve::period(curve)) {
            Ok(b) => (b.min + b.max) * 0.5,
            Err(_) => Vec3::new(0.0, 0.0, 0.0),
        },
        BrepCurve::Line(l) => l.origin(),
        // The mean over equal steps of length: the same whatever the
        // parametrization and the start.
        BrepCurve::Spline(_) => curves.centre(curve),
    }
}

/// Whether two pieces between the same vertices are one edge.
fn same_edge(
    table: &Table<'_>,
    pieces: &[Piece],
    carriers: &mut Carriers<'_>,
    a: usize,
    b: usize,
    alone: bool,
) -> Result<bool, SewError> {
    let (p, q) = (&pieces[a], &pieces[b]);
    let (Some(ca), Some(cb)) = (table.exact(p), table.exact(q)) else {
        return match carriers.recover(pieces, [a, b]) {
            Ok(_) => Ok(true),
            // Nothing else could be the partner of either, except when both
            // bound one face: then other faces are missing.
            Err(e) if alone && table.face_of(p) != table.face_of(q) => Err(e),
            Err(_) => Ok(false),
        };
    };
    let deviation = |a, b, p: &Piece| table.curves.deviation(a, p.range, b, table.tolerance);
    if deviation(cb, ca, q).is_none() {
        return Ok(false);
    }
    // One carrier: the spans agree when the middle of one is in the other.
    // They end at the same vertices, so they are equal or complementary.
    let whole = |c: &BrepCurve, p: &Piece| c.period().is_some_and(|t| full_turn(p.range, t));
    match (whole(ca, p), whole(cb, q)) {
        (true, true) => Ok(true),
        (false, false) => Ok(table
            .curves
            .foot(ca, table.middle(q))
            .is_some_and(|(t, _)| inside(ca, t, p.range))),
        _ => Ok(false),
    }
}

/// Split every class into pairs (see "Edges with more than two uses").
fn pairs(
    table: &Table<'_>,
    pieces: &[Piece],
    classes: Vec<Vec<usize>>,
) -> Result<Vec<[usize; 2]>, SewError> {
    let mut body: Vec<usize> = (0..table.faces.len()).collect();
    for c in &classes {
        if let [a, b] = c[..] {
            let [f, g] = [a, b].map(|i| table.face_of(&pieces[i]));
            union(&mut body, f, g);
        }
    }
    let mut out = Vec::with_capacity(classes.len());
    for class in classes {
        if let [a, b] = class[..] {
            out.push([a, b]);
            continue;
        }
        let mut by_body: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &i in &class {
            let b = root(&mut body, table.face_of(&pieces[i]));
            by_body.entry(b).or_default().push(i);
        }
        for own in by_body.values() {
            let [a, b] = own[..] else {
                return Err(SewError::Overused {
                    uses: class.iter().map(|&i| table.uses[pieces[i].of].at).collect(),
                    near: table.middle(&pieces[class[0]]),
                });
            };
            out.push([a, b]);
        }
    }
    out.sort_unstable();
    Ok(out)
}
