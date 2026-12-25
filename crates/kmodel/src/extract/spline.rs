//! Spline carriers read back from the store.
//!
//! A B-spline surface becomes a spline carrier with the same poles, weights
//! and knots, and so does the curve of an edge on such a face; the stored
//! declaration of a period is dropped, since the neutral form derives it.
//! The vertices lowering adds where an edge crosses the seam of a closed
//! carrier are removed again: a vertex between two edges only, both on one
//! carrier, on that carrier's own start or on the seam of a closed spline
//! surface both edges bound.

use std::sync::Arc as Shared;

use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::nurbs::{NurbsCurve, NurbsSurface};
use kgeom::surface::Dir;
use kgeom::vec::Point3;
use ktopo::entity::{EdgeId, FaceId, FinId};
use ktopo::geom::SurfaceGeom;

use super::{ExtractError, Reader};
use crate::brep::{
    BrepCurve, BrepEdge, BrepSurface, CurveIx, EdgeIx, EdgeSpan, SurfaceIx, VertexIx,
};
use crate::freeform::invert::on_surface;
use crate::freeform::{SplineCurve, SplineSurface};

/// Largest rounding of a control point that was multiplied by its weight and
/// divided again, relative to its distance from the origin.
const ROUNDING: f64 = 8.0 * f64::EPSILON;

fn equal_but_rounding(a: Point3, b: Point3) -> bool {
    (a - b).norm() <= ROUNDING * a.norm().max(b.norm())
}

/// Exchange files hold weighted control points, and dividing by unequal
/// weights parts the points of a pole or of a closed seam by rounding; the
/// carriers recognize both by equality.
fn mend(points: &mut [Point3], (nu, nv): (usize, usize)) {
    for (count, across, along, step) in [(nu, nv, nv, 1), (nv, nu, 1, nv)] {
        let last = (count - 1) * along;
        for side in [0, last] {
            let pole = points[side];
            if (0..across).all(|j| equal_but_rounding(points[side + j * step], pole)) {
                (0..across).for_each(|j| points[side + j * step] = pole);
            }
        }
        if (0..across).all(|j| equal_but_rounding(points[last + j * step], points[j * step])) {
            (0..across).for_each(|j| points[last + j * step] = points[j * step]);
        }
    }
}

/// The spline carrier with the poles, weights and knots of a store surface.
pub(super) fn carrier(stored: &NurbsSurface) -> Option<SplineSurface> {
    let mut points = stored.points().to_vec();
    mend(&mut points, stored.net_size());
    let plain = NurbsSurface::new(
        stored.degree_u(),
        stored.degree_v(),
        stored.knots(Dir::U).as_slice().to_vec(),
        stored.knots(Dir::V).as_slice().to_vec(),
        points,
        stored.weights().map(<[f64]>::to_vec),
    )
    .ok()?;
    SplineSurface::new(plain).ok()
}

impl Reader<'_> {
    fn face_of(&self, fin: FinId) -> Result<FaceId, ExtractError> {
        Ok(self.store.get(self.store.get(fin)?.parent)?.face)
    }

    /// Whether an edge bounds a face on a B-spline surface.
    pub(super) fn beside_spline(&self, edge: EdgeId) -> Result<bool, ExtractError> {
        for &fin in &self.store.get(edge)?.fins {
            let face = self.store.get(self.face_of(fin)?)?;
            if matches!(self.store.surface(face.surface)?, SurfaceGeom::Nurbs(_)) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Read an edge onto its own spline.
    pub(super) fn spline_edge(
        &mut self,
        handle: EdgeId,
        stored: &NurbsCurve,
    ) -> Result<EdgeIx, ExtractError> {
        let edge = self.store.get(handle)?;
        let (Some(range), [Some(start), Some(end)], Some(key)) =
            (edge.bounds, edge.vertices, edge.curve)
        else {
            return Err(ExtractError::UnsupportedEdgeForm(handle));
        };
        let mended = {
            let mut points = stored.points().to_vec();
            if let [first, .., last] = &mut points[..]
                && equal_but_rounding(*first, *last)
            {
                *last = *first;
            }
            NurbsCurve::new(
                stored.degree(),
                stored.knots().as_slice().to_vec(),
                points,
                stored.weights().map(<[f64]>::to_vec),
            )
            .map_err(|_| ExtractError::UnsupportedCurve(handle))?
        };
        let curve = if let Some(&known) = self.curves.get(&key) {
            known
        } else {
            // Exchange files repeat a curve for every edge on it.
            let same = |c: &Shared<SplineCurve>| *c.nurbs() == mended;
            let known = self.brep.curves.iter().position(|c| match c {
                BrepCurve::Spline(at) => self.brep.splines.curve(*at).is_some_and(same),
                _ => false,
            });
            let index = if let Some(index) = known {
                index
            } else {
                let spline =
                    SplineCurve::new(mended).map_err(|_| ExtractError::UnsupportedCurve(handle))?;
                let carrier = self.brep.splines.add_curve(spline);
                self.brep.curves.push(carrier);
                self.brep.curves.len() - 1
            };
            self.curves.insert(key, CurveIx(index));
            CurveIx(index)
        };
        let vertices = [self.vertex(start)?, self.vertex(end)?];
        if start == end {
            let period = self.brep.curves[curve.0].period();
            let whole = |p: f64| ((range.1 - range.0) - p).abs() <= 1.0e-9 * p;
            if !period.is_some_and(whole) {
                return Err(ExtractError::UnsupportedEdgeForm(handle));
            }
        }
        self.brep.edges.push(BrepEdge {
            curve,
            span: EdgeSpan::Bounded { range, vertices },
            sources: vec![handle],
        });
        let index = EdgeIx(self.brep.edges.len() - 1);
        self.edges.insert(handle, index);
        Ok(index)
    }

    /// Join edges at the vertices that only a seam called for.
    pub(super) fn join_at_seams(&mut self) {
        if !self.brep.has_splines() {
            return;
        }
        let mut meet: Vec<Vec<EdgeIx>> = vec![Vec::new(); self.brep.vertices.len()];
        for (index, edge) in self.brep.edges.iter().enumerate() {
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                for vertex in vertices {
                    meet[vertex.0].push(EdgeIx(index));
                }
            }
        }
        for vertex in 0..meet.len() {
            let [a, b] = meet[vertex][..] else { continue };
            if a == b || !self.is_seam_vertex(VertexIx(vertex), [a, b]) {
                continue;
            }
            let Some((first, second)) = self.join(VertexIx(vertex), a, b) else {
                continue;
            };
            for edges in &mut meet {
                for edge in edges.iter_mut().filter(|edge| **edge == second) {
                    *edge = first;
                }
            }
        }
    }

    fn is_seam_vertex(&self, vertex: VertexIx, [a, b]: [EdgeIx; 2]) -> bool {
        let brep = &self.brep;
        let curve = brep.edges[a.0].curve;
        if brep.curves[curve.0] != brep.curves[brep.edges[b.0].curve.0] {
            return false;
        }
        let point = brep.vertices[vertex.0].point;
        if let BrepCurve::Spline(at) = brep.curves[curve.0]
            && let Some(spline) = brep.splines.curve(at)
            && spline.period().is_some()
            && (spline.eval(spline.domain().0) - point).norm() <= LINEAR_RESOLUTION
        {
            return true;
        }
        let bounds = |surface: SurfaceIx, edge: EdgeIx| {
            brep.faces.iter().any(|face| {
                face.surface == surface
                    && (face.loops.iter().flat_map(|l| &l.uses)).any(|use_| use_.edge == edge)
            })
        };
        brep.surfaces.iter().enumerate().any(|(index, surface)| {
            let BrepSurface::Spline(at) = surface else {
                return false;
            };
            let Some(surface) = brep.splines.surface(*at) else {
                return false;
            };
            (0..2).any(|k| surface.period(k).is_some())
                && bounds(SurfaceIx(index), a)
                && bounds(SurfaceIx(index), b)
                && on_seam(surface, point)
        })
    }

    /// Make one edge of two that follow each other at `vertex`; the edge
    /// kept and the one replaced.
    fn join(&mut self, vertex: VertexIx, a: EdgeIx, b: EdgeIx) -> Option<(EdgeIx, EdgeIx)> {
        let span = |edge: EdgeIx| match self.brep.edges[edge.0].span {
            EdgeSpan::Bounded { range, vertices } => Some((range, vertices)),
            EdgeSpan::Ring => None,
        };
        let ((ra, va), (rb, vb)) = (span(a)?, span(b)?);
        let (first, second, (lo, end), (start, hi), ends) = if va[1] == vertex && vb[0] == vertex {
            (a, b, ra, rb, [va[0], vb[1]])
        } else if vb[1] == vertex && va[0] == vertex {
            (b, a, rb, ra, [vb[0], va[1]])
        } else {
            return None;
        };
        // Ends that already agree keep the stored parameters.
        let last = if end == start { hi } else { end + (hi - start) };
        let further = self.brep.edges[second.0].sources.clone();
        let kept = &mut self.brep.edges[first.0];
        kept.span = EdgeSpan::Bounded {
            range: (lo, last),
            vertices: ends,
        };
        kept.sources.extend(further);
        for loop_ in self.brep.faces.iter_mut().flat_map(|f| &mut f.loops) {
            loop_.uses.retain(|use_| use_.edge != second);
        }
        Some((first, second))
    }
}

/// Whether a point lies on the seam of a closed direction.
fn on_seam(surface: &SplineSurface, point: Point3) -> bool {
    let Ok(feet) = on_surface(surface, point, LINEAR_RESOLUTION) else {
        return false;
    };
    feet.iter().any(|foot| {
        (0..2).any(|k| {
            let (lo, _) = surface.domain()[k];
            let mut there = foot.uv;
            there[k] = lo;
            surface.period(k).is_some() && (surface.eval(there) - point).norm() <= LINEAR_RESOLUTION
        })
    })
}
