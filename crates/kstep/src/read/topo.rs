//! Topology of one solid: `MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS` →
//! shells → faces → bounds → `EDGE_LOOP` → `ORIENTED_EDGE` → `EDGE_CURVE` →
//! `VERTEX_POINT`, assembled into the raw neutral form that
//! [`kmodel::normalize`] then brings into the conventions.
//!
//! Orientation mapping (ISO 10303-42 → neutral form):
//!
//! * face outward normal = surface normal × (`same_sense` ? 1 : −1), flipped
//!   once per enclosing `ORIENTED_FACE(.F.)` / `ORIENTED_CLOSED_SHELL(.F.)`;
//!   `Sense::Forward` exactly when it equals the natural normal;
//! * a bound is traversed as listed when `orientation` is `.T.`; the face
//!   lies on the left seen against the face normal, and the oriented-face and
//!   oriented-shell flips reverse it along with the normal;
//! * an edge runs `edge_start → edge_end`, along its curve when `same_sense`
//!   (xor a `TRIMMED_CURVE` with `sense_agreement .F.`); the neutral edge runs
//!   along increasing carrier parameter, so uses flip when the two disagree.

use std::collections::BTreeMap;

use kcore::math;
use kgeom::curve::Curve;
use kgeom::vec::Point3;
use kmodel::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use ktopo::entity::Sense;

use super::geom;
use super::model::{Model, Rec};
use crate::error::{At, StepReadError};

/// What [`crate::ReadOptions::max_topology_reads`] bounds.
pub(crate) const TOPOLOGY_READS: &str = "topological instance reads";

/// Bound on `ORIENTED_*` wrapper chains.
const MAX_ORIENTED: usize = 16;
const TAU: f64 = core::f64::consts::TAU;

/// Builds the raw neutral form of one solid.
pub(crate) struct SolidBuilder<'m, 'a> {
    m: &'m Model<'a>,
    scale: f64,
    angle: Option<f64>,
    tol: f64,
    pub brep: Brep,
    surfaces: BTreeMap<u64, SurfaceIx>,
    curves: BTreeMap<u64, CurveIx>,
    vertices: BTreeMap<u64, VertexIx>,
    edges: BTreeMap<u64, (EdgeIx, bool)>,
    edge_ids: Vec<u64>,
    /// STEP instance of each raw face, in face order.
    pub face_ids: Vec<u64>,
    /// Remaining topological reads (see [`TOPOLOGY_READS`]).
    pub reads_left: usize,
}

fn unexpected(rec: &Rec<'_>, expected: &'static str) -> StepReadError {
    StepReadError::UnexpectedEntity {
        at: rec.at,
        entity: rec.name().to_owned(),
        expected,
    }
}

fn unsupported(rec: &Rec<'_>) -> StepReadError {
    StepReadError::Unsupported {
        at: rec.at,
        entity: rec.name().to_owned(),
    }
}

fn wrap_angle(a: f64) -> f64 {
    let mut a = a % TAU;
    if a < 0.0 {
        a += TAU;
    }
    if a >= TAU { a - TAU } else { a }
}

fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

impl<'m, 'a> SolidBuilder<'m, 'a> {
    pub fn new(m: &'m Model<'a>, scale: f64, angle: Option<f64>, tol: f64) -> Self {
        SolidBuilder {
            m,
            scale,
            angle,
            tol,
            brep: Brep::default(),
            surfaces: BTreeMap::new(),
            curves: BTreeMap::new(),
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            edge_ids: Vec::new(),
            face_ids: Vec::new(),
            reads_left: 0,
        }
    }

    /// Spend one topological read.
    fn spend(&mut self) -> Result<(), StepReadError> {
        self.reads_left = self
            .reads_left
            .checked_sub(1)
            .ok_or(StepReadError::LimitExceeded {
                what: TOPOLOGY_READS,
                limit: 0,
            })?;
        Ok(())
    }

    /// Read the solid `id` (a `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`).
    pub fn solid(&mut self, id: u64, from: At) -> Result<(), StepReadError> {
        let rec = self.m.simple(id, from)?;
        let (outer, voids) = match rec.name() {
            "MANIFOLD_SOLID_BREP" => {
                rec.arity(2)?;
                (rec.reference(1)?, Vec::new())
            }
            "BREP_WITH_VOIDS" => {
                rec.arity(3)?;
                (rec.reference(1)?, rec.refs(2)?)
            }
            _ => return Err(unsupported(&rec)),
        };
        let outer = self.shell(outer, false, rec.at)?;
        let cavities = voids
            .into_iter()
            .map(|v| self.shell(v, false, rec.at))
            .collect::<Result<Vec<_>, _>>()?;
        self.brep.solids.push(BrepSolid { outer, cavities });
        Ok(())
    }

    fn shell(&mut self, id: u64, flip: bool, from: At) -> Result<BrepShell, StepReadError> {
        let (rec, flip) = self.unwrap_oriented(id, flip, from, "ORIENTED_CLOSED_SHELL")?;
        if rec.name() != "CLOSED_SHELL" {
            return Err(if rec.name() == "OPEN_SHELL" {
                unsupported(&rec)
            } else {
                unexpected(&rec, "CLOSED_SHELL")
            });
        }
        rec.arity(2)?;
        let faces = rec
            .refs(1)?
            .into_iter()
            .map(|f| self.face(f, flip, rec.at))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(BrepShell { faces })
    }

    /// Follow `ORIENTED_*(name, *, element, orientation)` wrappers named
    /// `wrapper`, accumulating the flip; returns the wrapped record.
    fn unwrap_oriented(
        &self,
        id: u64,
        mut flip: bool,
        from: At,
        wrapper: &str,
    ) -> Result<(Rec<'a>, bool), StepReadError> {
        let mut rec = self.m.simple(id, from)?;
        let mut chain = vec![id];
        while rec.name() == wrapper {
            rec.arity(4)?;
            if !rec.boolean(3)? {
                flip = !flip;
            }
            let next = rec.reference(2)?;
            if chain.contains(&next) {
                return Err(StepReadError::CyclicReference {
                    at: self.m.at(next),
                });
            }
            if chain.len() >= MAX_ORIENTED {
                return Err(StepReadError::NestingTooDeep {
                    line: rec.at.line,
                    limit: MAX_ORIENTED,
                });
            }
            chain.push(next);
            rec = self.m.simple(next, rec.at)?;
        }
        Ok((rec, flip))
    }

    fn face(&mut self, id: u64, flip: bool, from: At) -> Result<FaceIx, StepReadError> {
        self.spend()?;
        let (rec, flip) = self.unwrap_oriented(id, flip, from, "ORIENTED_FACE")?;
        if !matches!(rec.name(), "ADVANCED_FACE" | "FACE_SURFACE") {
            return Err(unsupported(&rec));
        }
        rec.arity(4)?;
        let surface = self.surface(rec.reference(2)?, rec.at)?;
        let outward_natural = rec.boolean(3)? != flip;
        let mut loops = Vec::new();
        for b in rec.refs(1)? {
            loops.push(self.bound(b, flip, rec.at)?);
        }
        let carrier = self.brep.surfaces[surface.0];
        for l in &loops {
            for u in &l.uses {
                self.check_on_surface(u.edge, &carrier, rec.at.id)?;
            }
        }
        self.face_ids.push(rec.at.id);
        self.brep.faces.push(BrepFace {
            surface,
            sense: sense(outward_natural),
            loops,
            sources: Vec::new(),
        });
        Ok(FaceIx(self.brep.faces.len() - 1))
    }

    fn bound(&mut self, id: u64, flip: bool, from: At) -> Result<BrepLoop, StepReadError> {
        self.spend()?;
        let rec = self.m.simple(id, from)?;
        if !matches!(rec.name(), "FACE_BOUND" | "FACE_OUTER_BOUND") {
            return Err(unexpected(&rec, "FACE_BOUND"));
        }
        rec.arity(3)?;
        let reverse = rec.boolean(2)? == flip;
        let lp = self.m.simple(rec.reference(1)?, rec.at)?;
        if lp.name() == "VERTEX_LOOP" {
            return self.vertex_loop(lp);
        }
        if lp.name() != "EDGE_LOOP" {
            return Err(unsupported(&lp));
        }
        lp.arity(2)?;
        let mut uses = lp
            .refs(1)?
            .into_iter()
            .map(|oe| self.oriented_edge(oe, lp.at))
            .collect::<Result<Vec<_>, _>>()?;
        if reverse {
            uses.reverse();
            for u in &mut uses {
                u.sense = u.sense.flipped();
            }
        }
        Ok(BrepLoop { uses })
    }

    /// A `VERTEX_LOOP` as a loop of one point edge (a zero-length straight
    /// edge on its vertex), which [`kmodel::normalize`] removes after the
    /// apex check.
    fn vertex_loop(&mut self, lp: Rec<'a>) -> Result<BrepLoop, StepReadError> {
        lp.arity(2)?;
        let v = self.vertex(lp.reference(1)?, lp.at)?;
        let p = self.brep.vertices[v.0].point;
        let line =
            kgeom::curve::Line::new(p, kgeom::vec::Vec3::new(1.0, 0.0, 0.0)).map_err(|_| {
                StepReadError::InvalidGeometry {
                    at: lp.at,
                    reason: "vertex loop point overflows",
                }
            })?;
        self.brep.curves.push(BrepCurve::Line(line));
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(self.brep.curves.len() - 1),
            span: EdgeSpan::Bounded {
                range: (0.0, 0.0),
                vertices: [v, v],
            },
            sources: Vec::new(),
        });
        self.edge_ids.push(lp.at.id);
        Ok(BrepLoop {
            uses: vec![EdgeUse {
                edge: EdgeIx(self.brep.edges.len() - 1),
                sense: Sense::Forward,
            }],
        })
    }

    fn oriented_edge(&mut self, id: u64, from: At) -> Result<EdgeUse, StepReadError> {
        self.spend()?;
        let mut rec = self.m.simple(id, from)?;
        if rec.name() != "ORIENTED_EDGE" {
            return Err(unexpected(&rec, "ORIENTED_EDGE"));
        }
        let mut forward = true;
        let mut chain = vec![id];
        while rec.name() == "ORIENTED_EDGE" {
            rec.arity(5)?;
            if !rec.boolean(4)? {
                forward = !forward;
            }
            let next = rec.reference(3)?;
            if chain.contains(&next) {
                return Err(StepReadError::CyclicReference {
                    at: self.m.at(next),
                });
            }
            if chain.len() >= MAX_ORIENTED {
                return Err(StepReadError::NestingTooDeep {
                    line: rec.at.line,
                    limit: MAX_ORIENTED,
                });
            }
            chain.push(next);
            rec = self.m.simple(next, rec.at)?;
        }
        if rec.name() != "EDGE_CURVE" {
            return Err(unsupported(&rec));
        }
        let (edge, against) = self.edge(rec)?;
        Ok(EdgeUse {
            edge,
            sense: sense(forward != against),
        })
    }

    /// The neutral edge of an `EDGE_CURVE` and whether it runs against the
    /// STEP edge direction (`edge_start → edge_end`).
    fn edge(&mut self, rec: Rec<'a>) -> Result<(EdgeIx, bool), StepReadError> {
        if let Some(&e) = self.edges.get(&rec.at.id) {
            return Ok(e);
        }
        rec.arity(5)?;
        let start_id = rec.reference(1)?;
        let end_id = rec.reference(2)?;
        let start = self.vertex(start_id, rec.at)?;
        let end = self.vertex(end_id, rec.at)?;
        let (curve, reversed) = self.curve(rec.reference(3)?, rec.at)?;
        let along = rec.boolean(4)? != reversed;
        let carrier = self.brep.curves[curve.0];
        for (vid, v) in [(start_id, start), (end_id, end)] {
            let distance = geom::curve_distance(&carrier, self.brep.vertices[v.0].point);
            if distance.is_nan() || distance > self.tol {
                return Err(StepReadError::VertexOffCurve {
                    edge: rec.at,
                    vertex: vid,
                    distance,
                });
            }
        }
        let inconsistent = |reason| StepReadError::InconsistentEdge {
            edge: rec.at,
            reason,
        };
        let (first, second) = if along { (start, end) } else { (end, start) };
        let (p0, p1) = (
            self.brep.vertices[first.0].point,
            self.brep.vertices[second.0].point,
        );
        if first != second && p0.dist(p1) <= self.tol {
            return Err(inconsistent("distinct vertices coincide"));
        }
        let range = match &carrier {
            BrepCurve::Line(l) => {
                let (t0, t1) = (
                    (p0 - l.origin()).dot(l.dir()),
                    (p1 - l.origin()).dot(l.dir()),
                );
                if first == second {
                    // A degenerate (point) edge, e.g. at a sphere pole.
                    (t0, t0)
                } else if t1 - t0 <= self.tol {
                    return Err(inconsistent("vertex order disagrees with same_sense"));
                } else {
                    (t0, t1)
                }
            }
            BrepCurve::Circle(c) => {
                let angle = |p: Point3| {
                    let l = c.frame().to_local(p);
                    wrap_angle(math::atan2(l.y, l.x))
                };
                let t0 = angle(p0);
                let sweep = if first == second {
                    TAU
                } else {
                    wrap_angle(angle(p1) - t0)
                };
                (t0, t0 + sweep)
            }
            BrepCurve::Ellipse(e) => {
                let t0 = wrap_angle(geom::ellipse_param(e, p0));
                let sweep = if first == second {
                    TAU
                } else {
                    wrap_angle(geom::ellipse_param(e, p1) - t0)
                };
                (t0, t0 + sweep)
            }
            _ => return Err(unsupported(&rec)),
        };
        self.brep.edges.push(BrepEdge {
            curve,
            span: EdgeSpan::Bounded {
                range,
                vertices: [first, second],
            },
            sources: Vec::new(),
        });
        self.edge_ids.push(rec.at.id);
        let e = (EdgeIx(self.brep.edges.len() - 1), !along);
        self.edges.insert(rec.at.id, e);
        Ok(e)
    }

    fn vertex(&mut self, id: u64, from: At) -> Result<VertexIx, StepReadError> {
        if let Some(&v) = self.vertices.get(&id) {
            return Ok(v);
        }
        let rec = self.m.simple(id, from)?;
        if rec.name() != "VERTEX_POINT" {
            return Err(unsupported(&rec));
        }
        rec.arity(2)?;
        let point = geom::point(self.m, rec.reference(1)?, self.scale, rec.at)?;
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        let v = VertexIx(self.brep.vertices.len() - 1);
        self.vertices.insert(id, v);
        Ok(v)
    }

    fn curve(&mut self, id: u64, from: At) -> Result<(CurveIx, bool), StepReadError> {
        let resolved = geom::curve(self.m, id, self.scale, from)?;
        let ix = match self.curves.get(&resolved.base) {
            Some(&ix) => ix,
            None => {
                self.brep.curves.push(resolved.curve);
                let ix = CurveIx(self.brep.curves.len() - 1);
                self.curves.insert(resolved.base, ix);
                ix
            }
        };
        Ok((ix, resolved.reversed))
    }

    fn surface(&mut self, id: u64, from: At) -> Result<SurfaceIx, StepReadError> {
        if let Some(&s) = self.surfaces.get(&id) {
            return Ok(s);
        }
        let s = geom::surface(self.m, id, self.scale, self.angle, from)?;
        self.brep.surfaces.push(s);
        let ix = SurfaceIx(self.brep.surfaces.len() - 1);
        self.surfaces.insert(id, ix);
        Ok(ix)
    }

    /// Sample the edge and require every sample within tolerance of the
    /// surface. Lines need three samples (distance to a plane is affine and
    /// to a cylinder axis the root of a quadratic); arcs are sampled densely.
    fn check_on_surface(
        &self,
        edge: EdgeIx,
        surface: &BrepSurface,
        face: u64,
    ) -> Result<(), StepReadError> {
        let e = &self.brep.edges[edge.0];
        let EdgeSpan::Bounded { range, .. } = e.span else {
            return Ok(());
        };
        let carrier = &self.brep.curves[e.curve.0];
        let samples = match carrier {
            BrepCurve::Line(_) => 4,
            _ => 16,
        };
        let mut worst = 0.0f64;
        for k in 0..=samples {
            let t = range.0 + (range.1 - range.0) * (f64::from(k) / f64::from(samples));
            let p = match carrier {
                BrepCurve::Line(l) => l.eval(t),
                BrepCurve::Circle(c) => c.eval(t),
                BrepCurve::Ellipse(e) => e.eval(t),
                _ => return Ok(()),
            };
            let d = geom::surface_distance(surface, p);
            if d.is_nan() || d > worst {
                worst = if d.is_nan() { f64::INFINITY } else { d };
            }
        }
        if worst > self.tol {
            return Err(StepReadError::CurveOffSurface {
                edge: self.m.at(self.edge_ids[edge.0]),
                face,
                distance: worst,
            });
        }
        Ok(())
    }
}
