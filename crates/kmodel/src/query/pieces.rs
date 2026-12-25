//! Edge carriers as explicit parametric pieces, and face loops as their
//! directed uses.

use super::QueryError;
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan};
use crate::geom::finite3;
use crate::ssi::model::Model;
use kcore::math::sincos;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;
use std::cell::RefCell;
use std::sync::Arc;

/// One edge carrier as an explicit parametric curve.
#[derive(Debug, Clone)]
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
    /// An arc of a general intersection curve.
    Section(Arc<Model>),
}

impl Piece3 {
    /// The piece of a line, circle or ellipse; `None` for non-finite data
    /// for an intersection curve, whose piece depends on the arc, and for a
    /// spline.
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
            BrepCurve::Intersection(_) | BrepCurve::Spline(_) => return None,
        };
        let finite = match piece {
            Piece3::Line { o, d } => finite3(o) && finite3(d),
            Piece3::Conic { o, a, b } => finite3(o) && finite3(a) && finite3(b),
            Piece3::Section(_) => true,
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
            Piece3::Section(ref m) => m.eval(t),
        }
    }

    pub(crate) fn deriv(&self, t: f64) -> Vec3 {
        match *self {
            Piece3::Line { d, .. } => d,
            Piece3::Conic { a, b, .. } => {
                let (s, c) = sincos(t);
                b * c - a * s
            }
            Piece3::Section(ref m) => m.deriv(t),
        }
    }
}

/// One directed use of an edge by a face loop.
#[derive(Debug, Clone)]
pub(crate) struct Use {
    /// The edge carrier.
    pub piece: Piece3,
    /// The edge's increasing parameter range (one period from zero for a ring).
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

/// The edges of a form as pieces. The model of an intersection curve is
/// built once however many faces use it.
pub(crate) struct Pieces<'a> {
    brep: &'a Brep,
    models: RefCell<Vec<Option<Arc<Model>>>>,
}

impl<'a> Pieces<'a> {
    pub(crate) fn of(brep: &'a Brep) -> Pieces<'a> {
        Pieces {
            brep,
            models: RefCell::new(vec![None; brep.edges.len()]),
        }
    }

    /// With the models some of the edges already have.
    pub(crate) fn with(
        brep: &'a Brep,
        models: impl IntoIterator<Item = Option<Arc<Model>>>,
    ) -> Pieces<'a> {
        let mut models: Vec<Option<Arc<Model>>> = models.into_iter().collect();
        models.resize(brep.edges.len(), None);
        Pieces {
            brep,
            models: RefCell::new(models),
        }
    }

    /// The form the edges belong to.
    pub(crate) fn brep(&self) -> &'a Brep {
        self.brep
    }

    /// The edge at `index`, used by `face`, as a piece with its range.
    pub(crate) fn edge(&self, index: usize, face: usize) -> Result<Use, QueryError> {
        let invalid = QueryError::InvalidForm { face };
        let edge = self.brep.edges.get(index).ok_or(invalid.clone())?;
        let curve = self.brep.curves.get(edge.curve.0).ok_or(invalid.clone())?;
        if matches!(curve, BrepCurve::Spline(_)) {
            return Err(QueryError::SplineCarrier { face });
        }
        let (range, ring) = match edge.span {
            EdgeSpan::Ring => ((0.0, curve.period().ok_or(invalid.clone())?), true),
            EdgeSpan::Bounded { range, .. } => (range, false),
        };
        if !(range.0.is_finite() && range.1.is_finite() && range.0 < range.1) {
            return Err(invalid);
        }
        let piece = if let BrepCurve::Intersection(c) = curve {
            let model = &mut self.models.borrow_mut()[index];
            if model.is_none() {
                *model = Model::new(c, range, ring).map(Arc::new);
            }
            model.clone().map(Piece3::Section)
        } else {
            Piece3::of(curve)
        };
        Ok(Use {
            piece: piece.ok_or(invalid)?,
            range,
            ring,
            forward: true,
        })
    }

    /// The loops of face `face` as directed uses.
    pub(crate) fn loops(&self, face: usize) -> Result<Vec<Vec<Use>>, QueryError> {
        let f = self
            .brep
            .faces
            .get(face)
            .ok_or(QueryError::InvalidForm { face })?;
        if let Some(BrepSurface::Spline(_)) = self.brep.surfaces.get(f.surface.0) {
            return Err(QueryError::SplineCarrier { face });
        }
        f.loops
            .iter()
            .map(|lp| {
                lp.uses
                    .iter()
                    .map(|u| {
                        let mut out = self.edge(u.edge.0, face)?;
                        out.forward = u.sense == Sense::Forward;
                        Ok(out)
                    })
                    .collect()
            })
            .collect()
    }
}

/// The carrier of face `face` and the sign of its outward normal relative
/// to the carrier's natural normal.
pub(crate) fn face_surface(b: &Brep, face: usize) -> Result<(BrepSurface, f64), QueryError> {
    let f = b.faces.get(face).ok_or(QueryError::InvalidForm { face })?;
    let s = b
        .surfaces
        .get(f.surface.0)
        .ok_or(QueryError::InvalidForm { face })?;
    if matches!(s, BrepSurface::Spline(_)) {
        return Err(QueryError::SplineCarrier { face });
    }
    crate::geom::Surface::of(s).ok_or(QueryError::InvalidForm { face })?;
    Ok((*s, if f.sense == Sense::Forward { 1.0 } else { -1.0 }))
}
