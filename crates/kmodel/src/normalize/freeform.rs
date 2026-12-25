//! Edges on splines.

use std::sync::Arc as Shared;

use super::curves::wrap_period;
use super::{NormalizeError, Work};
use crate::brep::{BrepCurve, BrepSurface, EdgeIx, EdgeSpan, VertexIx};
use crate::freeform::SplineCurve;
use crate::freeform::arc::Arc;
use crate::freeform::invert::on_curve;

impl Work<'_> {
    /// The spline behind a carrier.
    pub(super) fn spline(&self, curve: &BrepCurve) -> Option<&Shared<SplineCurve>> {
        match curve {
            BrepCurve::Spline(handle) => self.brep.splines.curve(*handle),
            _ => None,
        }
    }

    /// Whether two surfaces are one spline, held under one or two indices.
    pub(super) fn same_spline_surface(&self, a: &BrepSurface, b: &BrepSurface) -> bool {
        match (a, b) {
            (BrepSurface::Spline(x), BrepSurface::Spline(y)) => {
                let table = &self.brep.splines;
                table.surface(*x).is_some() && table.surface(*x) == table.surface(*y)
            }
            _ => false,
        }
    }

    /// Whether the surface has no boundary.
    pub(super) fn is_closed_surface(&self, surface: &BrepSurface) -> bool {
        crate::check::freeform::is_closed(surface, &self.brep.splines)
    }

    /// Arc of a spline: each end is the nearest point of the vertex next to
    /// the stated parameter, which must stay within slack of it. The window
    /// keeps the stated sweep; on a closed spline it starts in `[0, P)`.
    pub(super) fn spline_span(
        &self,
        edge: EdgeIx,
        curve: &Shared<SplineCurve>,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        let inconsistent = NormalizeError::InconsistentRange { edge };
        let reversed = range.1 < range.0;
        let ([start, end], (lo, hi)) = if reversed {
            ([v[1], v[0]], (range.1, range.0))
        } else {
            (v, range)
        };
        if lo == hi {
            return Err(inconsistent);
        }
        if start != end && self.point(start).dist(self.point(end)) <= self.tol {
            return Err(NormalizeError::DegenerateEdge { edge });
        }
        let slack = 4.0 * self.tol;
        let pace = Arc::Spline(curve.clone()).speed(curve.domain());
        let settle = |vertex: VertexIx, stated: f64| {
            let feet =
                on_curve(curve, self.point(vertex), self.tol).map_err(|_| inconsistent.clone())?;
            if feet.is_empty() {
                let distance = curve.eval(stated).dist(self.point(vertex));
                return Err(NormalizeError::VertexOffCurve {
                    edge,
                    vertex,
                    distance,
                });
            }
            feet.iter()
                .map(|foot| match curve.period() {
                    Some(p) => foot.0 + p * ((stated - foot.0) / p).round(),
                    None => foot.0,
                })
                .find(|t| (t - stated).abs() * pace <= slack)
                .ok_or(inconsistent.clone())
        };
        let (t0, mut t1) = (settle(start, lo)?, settle(end, hi)?);
        let mut shift = 0.0;
        match curve.period() {
            Some(period) => {
                if start == end {
                    if (hi - lo - period).abs() * pace > slack {
                        return Err(inconsistent);
                    }
                    t1 = t0 + period;
                } else if t1 - t0 >= period {
                    return Err(NormalizeError::ArcTooLong { edge });
                }
                shift = wrap_period(t0, period) - t0;
            }
            None if start == end => return Err(inconsistent),
            None => {}
        }
        if t1 <= t0 {
            return Err(inconsistent);
        }
        Ok((
            EdgeSpan::Bounded {
                range: (t0 + shift, t1 + shift),
                vertices: [start, end],
            },
            reversed,
        ))
    }

    /// Whether two edges are parts of one spline whose stated parameters
    /// `at` name the same point of it.
    pub(super) fn continues_on_spline(&self, a: &BrepCurve, b: &BrepCurve, at: (f64, f64)) -> bool {
        let (Some(x), Some(y)) = (self.spline(a), self.spline(b)) else {
            return false;
        };
        let mut gap = at.0 - at.1;
        if let Some(period) = x.period() {
            gap -= period * (gap / period).round();
        }
        let pace = Arc::Spline(x.clone()).speed(x.domain());
        x == y && gap.abs() * pace <= 4.0 * self.tol
    }
}
