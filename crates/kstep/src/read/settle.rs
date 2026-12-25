//! What spline geometry in a set of faces needs once all of them are read.
//!
//! * A swept surface gets its carrier from the faces on it
//!   ([`super::swept`]).
//! * An edge given as a B-spline (or polyline, hyperbola, parabola) with a
//!   spline surface on one of its faces keeps the file's curve as carrier:
//!   the intersection of its surfaces has no class of its own, and the curve
//!   the system computed is what its faces were trimmed to.
//! * Every edge with a spline on it is certified to lie on each of its faces
//!   at every parameter: by a trace on a spline surface
//!   ([`kmodel::freeform::trace`]), by an enclosure of the distance from an
//!   analytic one.

use std::collections::BTreeSet;

use kgeom::vec::Point3;
use kmodel::brep::{
    BrepCurve, BrepEdge, BrepSurface, CurveIx, EdgeIx, EdgeSpan, SurfaceIx, VertexIx,
};
use kmodel::freeform::arc::Arc;
use kmodel::freeform::form::Form;
use kmodel::freeform::trace::trace;
use kmodel::freeform::{FreeformError, SplineCurve, invert, make};
use kmodel::ssi::recover::RecoverError;

use super::section::SectionCurve;
use super::shells::is_point;
use super::spline;
use super::swept::{Carrier, Cover};
use super::topo::{Pending, SolidBuilder};
use crate::error::{At, StepReadError};

/// Share of the tolerance a trace is refined to beyond what the edge itself
/// is off the surface.
const AIM: f64 = 1e-2;

/// Share of a curve's domain within which a parameter is a break.
const ON_BREAK: f64 = 1e-12;

impl SolidBuilder<'_, '_> {
    /// Whether a surface still waits for its faces.
    pub(super) fn is_open(&self, surface: SurfaceIx) -> bool {
        self.swept.iter().any(|(s, _)| *s == surface)
            || matches!(self.brep.surfaces[surface.0], BrepSurface::Spline(_))
    }

    /// Settle swept surfaces and edges on spline surfaces. Edges between
    /// analytic faces are left to [`Self::recover_carriers`].
    pub fn settle(&mut self) -> Result<(), StepReadError> {
        let swept = core::mem::take(&mut self.swept);
        let mut fresh = BTreeSet::new();
        for (ix, surface) in &swept {
            let carrier = surface.carrier(&self.cover(*ix))?;
            let (carrier, turned) = match carrier {
                Carrier::Exact(s, turned) => (s, turned),
                Carrier::Spline(s) => (self.brep.splines.add_surface(*s), false),
            };
            self.brep.surfaces[ix.0] = carrier;
            fresh.insert(*ix);
            if turned {
                for f in self.brep.faces.iter_mut().filter(|f| f.surface == *ix) {
                    f.sense = f.sense.flipped();
                }
            }
        }
        let kinds = self.brep.surfaces.iter();
        let kinds: Vec<bool> = kinds.map(|s| matches!(s, BrepSurface::Spline(_))).collect();
        let on_spline = |s: SurfaceIx| kinds[s.0];
        let mut with_spline = BTreeSet::new();
        for f in self.brep.faces.iter().filter(|f| on_spline(f.surface)) {
            with_spline.extend(f.loops.iter().flat_map(|l| &l.uses).map(|u| u.edge));
        }
        let (own, rest) = core::mem::take(&mut self.pending)
            .into_iter()
            .partition(|p| with_spline.contains(&p.edge));
        self.pending = rest;
        let own: Vec<Pending> = own;
        for p in &own {
            self.keep(p)?;
        }
        // Analytic edges of swept surfaces that turned out analytic.
        for (f, id) in self.brep.faces.iter().zip(&self.face_ids) {
            if fresh.contains(&f.surface) && !on_spline(f.surface) {
                for u in f.loops.iter().flat_map(|l| &l.uses) {
                    self.check_on_surface(u.edge, f.surface, *id)?;
                }
            }
        }
        if !with_spline.is_empty() {
            let users = self.users();
            for e in with_spline {
                self.certify(e, &users[e.0])?;
            }
        }
        Ok(())
    }

    /// The surfaces and instances of the faces using each edge, once per use.
    pub(super) fn users(&self) -> Vec<Vec<(SurfaceIx, u64)>> {
        let mut users = vec![Vec::new(); self.brep.edges.len()];
        for (f, id) in self.brep.faces.iter().zip(&self.face_ids) {
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                users[u.edge.0].push((f.surface, *id));
            }
        }
        users
    }

    /// The faces on a surface.
    fn cover(&self, surface: SurfaceIx) -> Cover {
        let mut cover = Cover {
            vertices: Vec::new(),
            hull: Vec::new(),
            reach: self.tol,
        };
        let on = self.brep.faces.iter().filter(|f| f.surface == surface);
        let edges: BTreeSet<EdgeIx> = on
            .flat_map(|f| f.loops.iter().flat_map(|l| &l.uses))
            .map(|u| u.edge)
            .collect();
        for e in edges {
            let edge = &self.brep.edges[e.0];
            let EdgeSpan::Bounded { range, vertices } = edge.span else {
                continue;
            };
            let ends = vertices.map(|v| self.brep.vertices[v.0].point);
            cover.vertices.extend(ends);
            cover.hull.extend(ends);
            // Edges are appended in order, so the waiting ones are sorted.
            if let Ok(k) = self.pending.binary_search_by_key(&e, |p| p.edge) {
                if let Ok(poles) = self.pending[k].curve.stretch(ends) {
                    cover.hull.extend(poles.points);
                }
                continue;
            }
            let conic = match self.brep.curves.get(edge.curve.0) {
                Some(BrepCurve::Circle(c)) => (c.frame(), c.radius(), c.radius()),
                Some(BrepCurve::Ellipse(c)) => (c.frame(), c.major_radius(), c.minor_radius()),
                _ => continue,
            };
            let (f, a, b) = conic;
            if let Ok(arc) = make::conic(f.origin(), f.x() * a, f.y() * b, range) {
                cover.hull.extend_from_slice(arc.nurbs().points());
            }
        }
        cover
    }

    /// [`Self::keep`] for every pending edge that is a spline; the others
    /// stay pending.
    pub(super) fn keep_all(&mut self) {
        for p in core::mem::take(&mut self.pending) {
            let before = self.brep.edges[p.edge.0].clone();
            if self.keep(&p).is_err() {
                self.brep.edges[p.edge.0] = before;
                self.pending.push(p);
            }
        }
    }

    /// Make the file's own curve the carrier of a pending edge.
    pub(super) fn keep(&mut self, p: &Pending) -> Result<(), StepReadError> {
        let EdgeSpan::Bounded { vertices, .. } = self.brep.edges[p.edge.0].span else {
            return Ok(());
        };
        let ends = vertices.map(|v| self.brep.vertices[v.0].point);
        let refused = |error| StepReadError::Spline {
            at: self.m.at(p.base),
            entity: self.m.type_name(p.base),
            error,
        };
        // The stretch of a hyperbola or parabola belongs to one edge.
        let shared = matches!(*p.curve, SectionCurve::Whole(..));
        let known = self.curves.get(&p.base).copied().filter(|_| shared);
        let curve = match known {
            Some(curve) => curve,
            None => {
                let poles = p.curve.stretch(ends);
                let poles = poles.map_err(|error: RecoverError| self.no_carrier(p, error))?;
                let made = spline::curve(&poles).map_err(refused)?;
                let carrier = self.brep.splines.add_curve(made);
                if shared {
                    self.carrier(p.base, carrier)
                } else {
                    self.brep.curves.push(carrier);
                    CurveIx(self.brep.curves.len() - 1)
                }
            }
        };
        let BrepCurve::Spline(handle) = self.brep.curves[curve.0] else {
            return Err(refused(FreeformError::Invalid("curve of two classes")));
        };
        let Some(spline) = self.brep.splines.curve(handle).cloned() else {
            return Err(refused(FreeformError::Invalid("curve of two classes")));
        };
        let range = self.span(p.at, &spline, vertices)?;
        let edge = &mut self.brep.edges[p.edge.0];
        *edge = BrepEdge {
            curve,
            span: EdgeSpan::Bounded { range, vertices },
            sources: Vec::new(),
        };
        if !spline.is_simple(range) {
            return Err(StepReadError::InconsistentEdge {
                edge: p.at,
                reason: "curve is not proven free of meeting itself",
            });
        }
        Ok(())
    }

    /// The parameters of an edge's ends on its spline.
    fn span(
        &self,
        edge: At,
        curve: &SplineCurve,
        vertices: [VertexIx; 2],
    ) -> Result<(f64, f64), StepReadError> {
        let ring = vertices[0] == vertices[1];
        let bad = |reason| StepReadError::InconsistentEdge { edge, reason };
        let (lo, hi) = curve.domain();
        let mut at = [0.0; 2];
        for k in 0..2 {
            let p = self.brep.vertices[vertices[k].0].point;
            let feet = invert::on_curve(curve, p, self.tol);
            let feet = feet.map_err(|error| StepReadError::Spline {
                at: edge,
                entity: "EDGE_CURVE".into(),
                error,
            })?;
            let nearest = feet
                .iter()
                .min_by(|a, b| a.2.mid().total_cmp(&b.2.mid()).then(a.0.total_cmp(&b.0)));
            at[k] = nearest
                .ok_or_else(|| StepReadError::VertexOffCurve {
                    edge,
                    vertex: self.vertex_id(vertices[k]),
                    distance: apart(curve, p, self.tol),
                })?
                .0;
            // A break within rounding is the break: no sliver of a piece.
            let near = |b: &f64| (b - at[k]).abs() <= ON_BREAK * (hi - lo);
            let mut breaks = curve.pieces().iter().map(|p| p.a).chain([hi]);
            at[k] = breaks.find(near).unwrap_or(at[k]);
        }
        let Some(period) = curve.period() else {
            if ring {
                return Err(bad("closed edge on a curve that does not close smoothly"));
            }
            return if at[0] < at[1] {
                Ok((at[0], at[1]))
            } else {
                Err(bad("vertex order disagrees with same_sense"))
            };
        };
        let start = if at[0] >= hi { lo } else { at[0] };
        if ring {
            return Ok((start, start + period));
        }
        let end = if at[1] > start { at[1] } else { at[1] + period };
        Ok((start, end))
    }

    /// Prove that an edge lies on the surface of each of its faces.
    pub(super) fn certify(
        &self,
        edge: EdgeIx,
        users: &[(SurfaceIx, u64)],
    ) -> Result<(), StepReadError> {
        let e = &self.brep.edges[edge.0];
        let EdgeSpan::Bounded { range, .. } = e.span else {
            return Ok(());
        };
        let Some(carrier) = self.brep.curves.get(e.curve.0) else {
            return Ok(());
        };
        let Some(arc) = Arc::of(carrier, &self.brep.splines) else {
            return Ok(());
        };
        let at = self.m.at(self.edge_ids[edge.0]);
        for (k, &(surface, face)) in users.iter().enumerate() {
            if users[..k].iter().any(|u| u.0 == surface) {
                continue;
            }
            let on = &self.brep.surfaces[surface.0];
            let distance = if let BrepSurface::Spline(handle) = *on {
                let Some(surface) = self.brep.splines.surface(handle) else {
                    continue;
                };
                let found = if is_point(e) {
                    invert::on_surface(surface, arc.eval(range.0), self.tol)
                        .map(|feet| if feet.is_empty() { f64::INFINITY } else { 0.0 })
                } else {
                    trace(surface, &arc, range, self.tol, AIM * self.tol).map(|t| t.deviation)
                };
                match found {
                    Err(FreeformError::Apart { distance }) => distance.max(self.tol),
                    Err(error) => {
                        return Err(StepReadError::SplineEdge {
                            edge: at,
                            face,
                            error,
                        });
                    }
                    Ok(d) if d <= self.tol => continue,
                    Ok(d) => d,
                }
            } else {
                if !matches!(carrier, BrepCurve::Spline(_)) {
                    // Checked with the face.
                    continue;
                }
                let form = Form::of(on);
                let bound = form.and_then(|f| f.deviation(&arc, range, 0.5 * self.tol));
                match bound {
                    Some(d) if d <= self.tol => continue,
                    Some(d) => d,
                    None => {
                        return Err(StepReadError::SplineEdge {
                            edge: at,
                            face,
                            error: FreeformError::Ambiguous {
                                what: "edge on an analytic surface",
                                near: None,
                            },
                        });
                    }
                }
            };
            return Err(StepReadError::CurveOffSurface {
                edge: at,
                face,
                distance,
            });
        }
        Ok(())
    }
}

/// A distance within a factor of the true one, for the report.
fn apart(curve: &SplineCurve, p: Point3, tol: f64) -> f64 {
    let mut reach = tol;
    for _ in 0..40 {
        reach *= 2.0;
        match invert::on_curve(curve, p, reach) {
            Ok(feet) if feet.is_empty() => {}
            Ok(feet) => {
                let distance = feet.iter().map(|f| f.2.mid());
                return distance.fold(f64::INFINITY, f64::min);
            }
            Err(_) => break,
        }
    }
    reach
}
