//! Private operand builders: prisms over line/arc profiles (blocks,
//! polygons with holes, slots, cylinders) in any rigid frame.

#![allow(dead_code)]

use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::measure;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

/// One profile edge starting at `from`.
#[derive(Debug, Clone, Copy)]
pub enum Pe {
    /// Straight edge to the next vertex.
    Line,
    /// Arc about `center` to the next vertex (`ccw` in the profile plane).
    Arc { center: [f64; 2], ccw: bool },
}

/// A profile loop: outer loops counter-clockwise, holes clockwise.
#[derive(Debug, Clone)]
pub enum PLoop {
    /// Vertices with the edge leaving each.
    Poly(Vec<([f64; 2], Pe)>),
    /// A full circle.
    Circle { c: [f64; 2], r: f64, ccw: bool },
}

pub fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

pub fn frame(o: Vec3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).expect("fixture frame")
}

pub fn world_at(o: Vec3) -> Frame {
    frame(o, v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0))
}

struct Builder {
    b: Brep,
}

impl Builder {
    fn surface(&mut self, s: BrepSurface) -> SurfaceIx {
        self.b.surfaces.push(s);
        SurfaceIx(self.b.surfaces.len() - 1)
    }
    fn vertex(&mut self, p: Vec3) -> VertexIx {
        self.b.vertices.push(BrepVertex {
            point: p,
            source: None,
        });
        VertexIx(self.b.vertices.len() - 1)
    }
    fn edge(&mut self, c: BrepCurve, span: EdgeSpan) -> EdgeIx {
        self.b.curves.push(c);
        self.b.edges.push(BrepEdge {
            curve: CurveIx(self.b.curves.len() - 1),
            span,
            sources: vec![],
        });
        EdgeIx(self.b.edges.len() - 1)
    }
    fn line(&mut self, a: VertexIx, b: VertexIx) -> EdgeIx {
        let (pa, pb) = (self.b.vertices[a.0].point, self.b.vertices[b.0].point);
        let l = Line::new(pa, pb - pa).expect("fixture line");
        self.edge(
            BrepCurve::Line(l),
            EdgeSpan::Bounded {
                range: (0.0, (pb - pa).norm()),
                vertices: [a, b],
            },
        )
    }
    fn face(&mut self, s: SurfaceIx, sense: Sense, loops: Vec<Vec<(EdgeIx, Sense)>>) {
        self.b.faces.push(BrepFace {
            surface: s,
            sense,
            loops: loops
                .into_iter()
                .map(|l| BrepLoop {
                    uses: l
                        .into_iter()
                        .map(|(edge, sense)| EdgeUse { edge, sense })
                        .collect(),
                })
                .collect(),
            sources: vec![],
        });
    }
}

fn ang(p: [f64; 2], c: [f64; 2]) -> f64 {
    kcore::math::atan2(p[1] - c[1], p[0] - c[0])
}

/// Extrude a profile in frame `f` from `w = 0` to `w = h`.
pub fn prism(f: &Frame, loops: &[PLoop], h: f64) -> Brep {
    use Sense::{Forward as F, Reversed as R};
    let mut bd = Builder { b: Brep::default() };
    let z = f.z();
    let at = |p: [f64; 2], w: f64| f.point_at(p[0], p[1], w);
    let top_s = bd.surface(BrepSurface::Plane(Plane::new(
        f.with_origin(at([0.0, 0.0], h)),
    )));
    let bot_s = bd.surface(BrepSurface::Plane(Plane::new(*f)));
    let mut top_loops = Vec::new();
    let mut bot_loops = Vec::new();
    for lp in loops {
        match lp {
            PLoop::Circle { c, r, ccw } => {
                let cf = |w: f64| frame(at(*c, w), z, f.x());
                let eb = bd.edge(
                    BrepCurve::Circle(Circle::new(cf(0.0), *r).unwrap()),
                    EdgeSpan::Ring,
                );
                let et = bd.edge(
                    BrepCurve::Circle(Circle::new(cf(h), *r).unwrap()),
                    EdgeSpan::Ring,
                );
                let side = bd.surface(BrepSurface::Cylinder(Cylinder::new(cf(0.0), *r).unwrap()));
                let s = if *ccw { F } else { R };
                bd.face(side, s, vec![vec![(eb, s)], vec![(et, s.flipped())]]);
                top_loops.push(vec![(et, s)]);
                bot_loops.push(vec![(eb, s.flipped())]);
            }
            PLoop::Poly(pts) => {
                let n = pts.len();
                let vb: Vec<VertexIx> = pts.iter().map(|p| bd.vertex(at(p.0, 0.0))).collect();
                let vt: Vec<VertexIx> = pts.iter().map(|p| bd.vertex(at(p.0, h))).collect();
                let vert: Vec<EdgeIx> = (0..n).map(|i| bd.line(vb[i], vt[i])).collect();
                let mut tops = Vec::new();
                let mut bots = Vec::new();
                for i in 0..n {
                    let j = (i + 1) % n;
                    let (p, q) = (pts[i].0, pts[j].0);
                    let (eb, et, side, sense) = match pts[i].1 {
                        Pe::Line => {
                            let d = [q[0] - p[0], q[1] - p[1]];
                            let out = f.x() * d[1] - f.y() * d[0];
                            let pl =
                                Plane::new(frame(at(p, 0.0), out, f.x() * d[0] + f.y() * d[1]));
                            let s = bd.surface(BrepSurface::Plane(pl));
                            (bd.line(vb[i], vb[j]), bd.line(vt[i], vt[j]), s, F)
                        }
                        Pe::Arc { center, ccw } => {
                            let (dx, dy) = (p[0] - center[0], p[1] - center[1]);
                            let r = (dx * dx + dy * dy).sqrt();
                            let (a0, a1) = (ang(p, center), ang(q, center));
                            let tau = core::f64::consts::TAU;
                            let sweep = if ccw {
                                (a1 - a0).rem_euclid(tau)
                            } else {
                                (a0 - a1).rem_euclid(tau)
                            };
                            let xdir = at(p, 0.0) - at(center, 0.0);
                            let nz = if ccw { z } else { -z };
                            let mut mk = |w: f64, a: VertexIx, b: VertexIx| {
                                let c = Circle::new(frame(at(center, w), nz, xdir), r).unwrap();
                                bd.edge(
                                    BrepCurve::Circle(c),
                                    EdgeSpan::Bounded {
                                        range: (0.0, sweep),
                                        vertices: [a, b],
                                    },
                                )
                            };
                            let eb = mk(0.0, vb[i], vb[j]);
                            let et = mk(h, vt[i], vt[j]);
                            let cyl = Cylinder::new(frame(at(center, 0.0), z, f.x()), r).unwrap();
                            let s = bd.surface(BrepSurface::Cylinder(cyl));
                            (eb, et, s, if ccw { F } else { R })
                        }
                    };
                    bd.face(
                        side,
                        sense,
                        vec![vec![(eb, F), (vert[j], F), (et, R), (vert[i], R)]],
                    );
                    tops.push((et, F));
                    bots.push((eb, R));
                }
                bots.reverse();
                top_loops.push(tops);
                bot_loops.push(bots);
            }
        }
    }
    bd.face(top_s, F, top_loops);
    bd.face(bot_s, R, bot_loops);
    let faces = (0..bd.b.faces.len()).map(FaceIx).collect();
    bd.b.solids = vec![BrepSolid {
        outer: BrepShell { faces },
        cavities: vec![],
    }];
    bd.b
}

pub fn poly(pts: &[[f64; 2]]) -> PLoop {
    PLoop::Poly(pts.iter().map(|&p| (p, Pe::Line)).collect())
}

pub fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> PLoop {
    poly(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

/// Axis-aligned box `[x0,x1]×[y0,y1]×[z0,z1]`.
pub fn bx(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Brep {
    prism(
        &world_at(v3(0.0, 0.0, z0)),
        &[rect(x0, y0, x1, y1)],
        z1 - z0,
    )
}

/// Box in a general frame, extents from the frame origin.
pub fn block_in(f: &Frame, dx: f64, dy: f64, dz: f64) -> Brep {
    prism(f, &[rect(0.0, 0.0, dx, dy)], dz)
}

/// Vertical cylinder with base center `(x, y, z0)`.
pub fn cyl(x: f64, y: f64, z0: f64, r: f64, h: f64) -> Brep {
    cyl_in(&world_at(v3(x, y, z0)), r, h)
}

/// Cylinder with base disc in the frame's xy plane, extruded along z.
pub fn cyl_in(f: &Frame, r: f64, h: f64) -> Brep {
    prism(
        f,
        &[PLoop::Circle {
            c: [0.0, 0.0],
            r,
            ccw: true,
        }],
        h,
    )
}

/// Standard plate: 10 × 8 × 2 at z ∈ [0, 2].
pub fn plate() -> Brep {
    bx(0.0, 0.0, 0.0, 10.0, 8.0, 2.0)
}

pub fn run(a: &Brep, b: &Brep, op: BoolOp) -> Result<Brep, BooleanError> {
    boolean(a, b, op)
}

pub fn vol(b: &Brep) -> f64 {
    measure::volume(b).expect("volume")
}

pub fn area(b: &Brep) -> f64 {
    measure::area(b).expect("area")
}

/// Euler–Poincaré left side `V + rings − E + F − (L − F)`; equals
/// `2 (shells − genus)` for a valid manifold.
pub fn euler(b: &Brep) -> i64 {
    let rings = b
        .edges
        .iter()
        .filter(|e| matches!(e.span, EdgeSpan::Ring))
        .count() as i64;
    let loops: i64 = b.faces.iter().map(|f| f.loops.len() as i64).sum();
    let f = b.faces.len() as i64;
    b.vertices.len() as i64 + rings - b.edges.len() as i64 + f - (loops - f)
}

pub fn shells(b: &Brep) -> i64 {
    b.solids.iter().map(|s| 1 + s.cavities.len() as i64).sum()
}

/// Deterministic LCG in `[0, 1)`.
pub struct Lcg(pub u64);

impl Lcg {
    pub fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Volume by line quadrature, independent of `measure`: the engine's
/// certified ray crossings along `n × n` lines parallel to z through the
/// solid's box (midpoint rule, offsets chosen off any symmetry), each line
/// contributing its exact inside length. Relative accuracy ~1e-4 for the
/// fixtures here; lines that graze or touch a boundary are nudged.
pub fn qvol(b: &Brep, n: usize) -> f64 {
    use crate::boolean::{events, locate, supports};
    let mut m = supports::build(&[b]).expect("model");
    events::run(&mut m).expect("events");
    let regions: Vec<_> = (0..m.faces.len())
        .map(|f| locate::face_region(&m, f).expect("region"))
        .collect();
    let (lo, hi) = m
        .faces
        .iter()
        .map(|f| f.bbox)
        .reduce(crate::boolean::model::box_union)
        .expect("faces");
    let (dx, dy) = ((hi.x - lo.x) / n as f64, (hi.y - lo.y) / n as f64);
    let z0 = lo.z - 1.0;
    let d = v3(0.0, 0.0, 1.0);
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let mut len = None;
            for k in 0..8 {
                let jit = 0.137 + 0.071 * k as f64;
                let p = v3(
                    lo.x + (i as f64 + 0.5 + 0.01 * jit) * dx,
                    lo.y + (j as f64 + 0.5 - 0.013 * jit) * dy,
                    z0,
                );
                if let Some(ts) = locate::ray_crossings(&m, &regions, p, d)
                    && ts.len() % 2 == 0
                {
                    len = Some(ts.chunks(2).map(|c| c[1] - c[0]).sum::<f64>());
                    break;
                }
            }
            total += len.expect("no clean quadrature line") * dx * dy;
        }
    }
    total
}

/// Measured volume, or the line quadrature when `measure` does not cover
/// the result's carriers; the bool tells which (true = exact).
pub fn vol_any(b: &Brep) -> (f64, bool) {
    match measure::volume(b) {
        Ok(v) => (v, true),
        Err(_) => (qvol(b, 200), false),
    }
}
