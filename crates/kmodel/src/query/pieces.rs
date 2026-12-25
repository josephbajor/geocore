//! Edge carriers as explicit parametric pieces, and face loops as their
//! directed uses.

use super::QueryError;
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan};
use crate::geom::finite3;
use kcore::math::sincos;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;

/// One edge carrier as an explicit parametric curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Piece3 {
    /// `o + d·t`.
    Line {
        /// Point at `t = 0`.
        o: Vec3,
        /// Direction.
        d: Vec3,
    },
    /// `o + a cos t + b sin t` (a circle or an ellipse).
    Conic {
        /// Center.
        o: Vec3,
        /// Vector at `t = 0`.
        a: Vec3,
        /// Vector at `t = π/2`.
        b: Vec3,
    },
}

impl Piece3 {
    pub(crate) fn of(c: &BrepCurve) -> Option<Piece3> {
        let piece = match c {
            BrepCurve::Line(l) => Piece3::Line {
                o: l.origin(),
                d: l.dir(),
            },
            BrepCurve::Circle(c) => {
                let f = c.frame();
                Piece3::Conic {
                    o: f.origin(),
                    a: f.x() * c.radius(),
                    b: f.y() * c.radius(),
                }
            }
            BrepCurve::Ellipse(e) => {
                let f = e.frame();
                Piece3::Conic {
                    o: f.origin(),
                    a: f.x() * e.major_radius(),
                    b: f.y() * e.minor_radius(),
                }
            }
            // No explicit piece: the caller refuses the face.
            BrepCurve::Intersection(_) => return None,
        };
        let finite = match piece {
            Piece3::Line { o, d } => finite3(o) && finite3(d),
            Piece3::Conic { o, a, b } => finite3(o) && finite3(a) && finite3(b),
        };
        finite.then_some(piece)
    }

    pub(crate) fn eval(&self, t: f64) -> Vec3 {
        match *self {
            Piece3::Line { o, d } => o + d * t,
            Piece3::Conic { o, a, b } => {
                let (s, c) = sincos(t);
                o + a * c + b * s
            }
        }
    }

    pub(crate) fn deriv(&self, t: f64) -> Vec3 {
        match *self {
            Piece3::Line { d, .. } => d,
            Piece3::Conic { a, b, .. } => {
                let (s, c) = sincos(t);
                b * c - a * s
            }
        }
    }
}

/// One directed use of an edge by a face loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Use {
    /// The edge carrier.
    pub piece: Piece3,
    /// The edge's increasing parameter range (`(0, 2π)` for a ring).
    pub range: (f64, f64),
    /// Whether the edge is a complete closed carrier.
    pub ring: bool,
    /// Whether the loop runs along the edge's own direction.
    pub forward: bool,
}

impl Use {
    /// Tangent of the loop direction at edge parameter `t`.
    pub(crate) fn tangent(&self, t: f64) -> Vec3 {
        let d = self.piece.deriv(t);
        if self.forward { d } else { -d }
    }
}

/// The edge of `b` at `index` as a piece with its range.
pub(crate) fn edge_piece(b: &Brep, index: usize, face: usize) -> Result<Use, QueryError> {
    let invalid = QueryError::InvalidForm { face };
    let edge = b.edges.get(index).ok_or(invalid.clone())?;
    let curve = b.curves.get(edge.curve.0).ok_or(invalid.clone())?;
    let piece = Piece3::of(curve).ok_or(invalid.clone())?;
    let (range, ring) = match edge.span {
        EdgeSpan::Ring => ((0.0, TAU), true),
        EdgeSpan::Bounded { range, .. } => (range, false),
    };
    if !(range.0.is_finite() && range.1.is_finite() && range.0 < range.1) {
        return Err(invalid);
    }
    if ring && matches!(piece, Piece3::Line { .. }) {
        return Err(invalid);
    }
    Ok(Use {
        piece,
        range,
        ring,
        forward: true,
    })
}

/// The loops of face `face` as directed uses.
pub(crate) fn face_loops(b: &Brep, face: usize) -> Result<Vec<Vec<Use>>, QueryError> {
    let f = b.faces.get(face).ok_or(QueryError::InvalidForm { face })?;
    f.loops
        .iter()
        .map(|lp| {
            lp.uses
                .iter()
                .map(|u| {
                    let mut out = edge_piece(b, u.edge.0, face)?;
                    out.forward = u.sense == Sense::Forward;
                    Ok(out)
                })
                .collect()
        })
        .collect()
}

/// The carrier of face `face` and the sign of its outward normal relative
/// to the carrier's natural normal.
pub(crate) fn face_surface(b: &Brep, face: usize) -> Result<(BrepSurface, f64), QueryError> {
    let f = b.faces.get(face).ok_or(QueryError::InvalidForm { face })?;
    let s = b
        .surfaces
        .get(f.surface.0)
        .ok_or(QueryError::InvalidForm { face })?;
    crate::geom::Surface::of(s).ok_or(QueryError::InvalidForm { face })?;
    Ok((*s, if f.sense == Sense::Forward { 1.0 } else { -1.0 }))
}
