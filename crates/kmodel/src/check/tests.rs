//! Each convention violated once yields its specific typed error.

use kcore::tolerance::Tolerances;
use kgeom::curve::Line;
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::entity::Sense;

use super::{BrepCheckError as E, check_brep};
use crate::brep::{
    Brep, BrepCurve, BrepShell, BrepSolid, BrepSurface, CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx,
    SurfaceIx, VertexIx,
};
use crate::build::{Profile, ProfileSegment, block, cylinder, extrude_profile};

/// Concatenate the tables of `b` after those of `a`, keeping both solids.
pub(crate) fn merge(a: &Brep, b: &Brep) -> Brep {
    let mut out = a.clone();
    let (s, c, v, e, f) = (
        a.surfaces.len(),
        a.curves.len(),
        a.vertices.len(),
        a.edges.len(),
        a.faces.len(),
    );
    out.surfaces.extend(b.surfaces.iter().copied());
    out.curves.extend(b.curves.iter().copied());
    out.vertices.extend(b.vertices.iter().cloned());
    for edge in &b.edges {
        let mut edge = edge.clone();
        edge.curve = CurveIx(edge.curve.0 + c);
        if let EdgeSpan::Bounded { vertices, .. } = &mut edge.span {
            *vertices = vertices.map(|vertex| VertexIx(vertex.0 + v));
        }
        out.edges.push(edge);
    }
    for face in &b.faces {
        let mut face = face.clone();
        face.surface = SurfaceIx(face.surface.0 + s);
        for use_ in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            use_.edge = EdgeIx(use_.edge.0 + e);
        }
        out.faces.push(face);
    }
    let shift = |shell: &BrepShell| BrepShell {
        faces: shell.faces.iter().map(|face| FaceIx(face.0 + f)).collect(),
    };
    for solid in &b.solids {
        out.solids.push(BrepSolid {
            outer: shift(&solid.outer),
            cavities: solid.cavities.iter().map(shift).collect(),
        });
    }
    out
}

/// Reverse every face of `brep` (normals and loop directions).
pub(crate) fn reversed(brep: &Brep) -> Brep {
    let mut out = brep.clone();
    for face in &mut out.faces {
        face.sense = face.sense.flipped();
        for loop_ in &mut face.loops {
            loop_.uses.reverse();
            for use_ in &mut loop_.uses {
                use_.sense = use_.sense.flipped();
            }
        }
    }
    out
}

fn world() -> Frame {
    Frame::world()
}

fn slot() -> Brep {
    let p = Point2::new;
    let profile = Profile {
        outer: vec![
            ProfileSegment::Line { to: p(1.0, -0.5) },
            ProfileSegment::Arc {
                to: p(1.0, 0.5),
                center: p(1.0, 0.0),
                ccw: true,
            },
            ProfileSegment::Line { to: p(-1.0, 0.5) },
            ProfileSegment::Arc {
                to: p(-1.0, -0.5),
                center: p(-1.0, 0.0),
                ccw: true,
            },
        ],
        holes: Vec::new(),
    };
    extrude_profile(&world(), &profile, 1.0).unwrap()
}

fn first_arc(brep: &Brep) -> usize {
    brep.edges
        .iter()
        .position(|edge| {
            matches!(brep.curves[edge.curve.0], BrepCurve::Circle(_))
                && matches!(edge.span, EdgeSpan::Bounded { .. })
        })
        .unwrap()
}

fn first_ring(brep: &Brep) -> usize {
    brep.edges
        .iter()
        .position(|edge| edge.span == EdgeSpan::Ring)
        .unwrap()
}

/// Face, loop, and use index of every use of `edge`.
fn uses_of(brep: &Brep, edge: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    for (f, face) in brep.faces.iter().enumerate() {
        for (l, loop_) in face.loops.iter().enumerate() {
            for (u, use_) in loop_.uses.iter().enumerate() {
                if use_.edge.0 == edge {
                    out.push((f, l, u));
                }
            }
        }
    }
    out
}

type Mutation = fn(&mut Brep);

#[test]
fn every_convention_violation_has_its_specific_error() {
    let unit = || block(&world(), [1.0, 1.0, 1.0]).unwrap();
    let disk = || cylinder(&world(), 1.0, 1.0).unwrap();
    let cases: Vec<(&str, Brep, Mutation, E)> = vec![
        (
            "surface index",
            unit(),
            |b| b.faces[0].surface = SurfaceIx(99),
            E::SurfaceIndex {
                face: FaceIx(0),
                surface: SurfaceIx(99),
            },
        ),
        (
            "curve index",
            unit(),
            |b| b.edges[0].curve = CurveIx(99),
            E::CurveIndex {
                edge: EdgeIx(0),
                curve: CurveIx(99),
            },
        ),
        (
            "vertex index",
            unit(),
            |b| {
                if let EdgeSpan::Bounded { vertices, .. } = &mut b.edges[0].span {
                    vertices[1] = VertexIx(99);
                }
            },
            E::VertexIndex {
                edge: EdgeIx(0),
                vertex: VertexIx(99),
            },
        ),
        (
            "edge index",
            unit(),
            |b| b.faces[1].loops[0].uses[0].edge = EdgeIx(99),
            E::EdgeIndex {
                face: FaceIx(1),
                loop_index: 0,
                edge: EdgeIx(99),
            },
        ),
        (
            "face index",
            unit(),
            |b| b.solids[0].outer.faces.push(FaceIx(99)),
            E::FaceIndex {
                solid: 0,
                face: FaceIx(99),
            },
        ),
        (
            "invalid surface",
            unit(),
            |b| {
                let frame = Frame::new(
                    Point3::new(f64::NAN, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                b.surfaces[2] = BrepSurface::Plane(Plane::new(frame));
            },
            E::InvalidSurface(SurfaceIx(2)),
        ),
        (
            "invalid curve",
            unit(),
            |b| {
                let line = Line::new(
                    Point3::new(0.0, f64::INFINITY, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                b.curves[3] = BrepCurve::Line(line);
            },
            E::InvalidCurve(CurveIx(3)),
        ),
        (
            "invalid vertex",
            unit(),
            |b| b.vertices[4].point.z = f64::NAN,
            E::InvalidVertex(VertexIx(4)),
        ),
        (
            "edge range",
            unit(),
            |b| {
                if let EdgeSpan::Bounded { range, .. } = &mut b.edges[0].span {
                    *range = (range.1, range.0);
                }
            },
            E::EdgeRange(EdgeIx(0)),
        ),
        (
            "edge vertices not distinct",
            unit(),
            |b| {
                if let EdgeSpan::Bounded { vertices, .. } = &mut b.edges[0].span {
                    vertices[1] = vertices[0];
                }
            },
            E::EdgeVerticesNotDistinct(EdgeIx(0)),
        ),
        (
            "arc not below a full turn",
            slot(),
            |b| {
                let arc = first_arc(b);
                if let EdgeSpan::Bounded { range, .. } = &mut b.edges[arc].span {
                    range.1 = range.0 + core::f64::consts::TAU;
                }
            },
            E::ArcRangeNotBelowFullTurn(EdgeIx(first_arc(&slot()))),
        ),
        (
            "ring on a line",
            unit(),
            |b| b.edges[0].span = EdgeSpan::Ring,
            E::RingRequiresClosedCarrier(EdgeIx(0)),
        ),
        (
            "vertex off carrier",
            unit(),
            |b| {
                if let EdgeSpan::Bounded { vertices, .. } = b.edges[0].span {
                    b.vertices[vertices[1].0].point.x += 1.0e-3;
                }
            },
            E::VertexOffCarrier {
                edge: EdgeIx(0),
                end: 1,
            },
        ),
        (
            "face without loop",
            unit(),
            |b| b.faces[3].loops.clear(),
            E::FaceWithoutLoop(FaceIx(3)),
        ),
        (
            "empty loop",
            unit(),
            |b| b.faces[3].loops[0].uses.clear(),
            E::EmptyLoop {
                face: FaceIx(3),
                loop_index: 0,
            },
        ),
        (
            "ring not alone",
            disk(),
            |b| {
                let ring = first_ring(b);
                let (f, l, u) = uses_of(b, ring)[0];
                let extra = b.faces[f].loops[l].uses[u];
                b.faces[f].loops[l].uses.push(extra);
            },
            E::RingNotAlone {
                face: FaceIx(uses_of(&disk(), first_ring(&disk()))[0].0),
                loop_index: uses_of(&disk(), first_ring(&disk()))[0].1,
            },
        ),
        (
            "loop not closed",
            unit(),
            |b| b.faces[2].loops[0].uses.swap(0, 1),
            E::LoopNotClosed {
                face: FaceIx(2),
                loop_index: 0,
                use_index: 0,
            },
        ),
        (
            "edge use count",
            disk(),
            |b| {
                let ring = first_ring(b);
                let (f, l, u) = uses_of(b, ring)[0];
                let extra = b.faces[f].loops[l].clone();
                let other = (f + 1) % b.faces.len();
                let _ = u;
                b.faces[other].loops.push(extra);
            },
            E::EdgeUseCount {
                edge: EdgeIx(first_ring(&disk())),
                uses: 3,
            },
        ),
        (
            "edge uses not opposed",
            disk(),
            |b| {
                let ring = first_ring(b);
                let (f, l, u) = uses_of(b, ring)[0];
                let use_ = &mut b.faces[f].loops[l].uses[u];
                use_.sense = use_.sense.flipped();
            },
            E::EdgeUsesNotOpposed(EdgeIx(first_ring(&disk()))),
        ),
        (
            "edge used twice by one face",
            disk(),
            |b| {
                // Rings: 0 bottom, 1 top. The band takes both bottom uses and
                // the bottom cap takes the band's top-ring use.
                let [bottom, top] = [0, 1].map(|ring| uses_of(b, ring));
                let band = bottom
                    .iter()
                    .find(|(f, ..)| b.faces[*f].loops.len() == 2)
                    .unwrap()
                    .0;
                let cap = bottom.iter().find(|(f, ..)| *f != band).unwrap().0;
                let band_top = top.iter().find(|(f, ..)| *f == band).unwrap();
                let band_top_loop = b.faces[band].loops[band_top.1].clone();
                let cap_loop = b.faces[cap].loops[0].clone();
                b.faces[band].loops[band_top.1] = cap_loop;
                b.faces[cap].loops[0] = band_top_loop;
            },
            E::EdgeUsedTwiceByFace {
                edge: EdgeIx(0),
                face: FaceIx(2),
            },
        ),
        (
            "edge across shells",
            unit(),
            |b| {
                let faces = core::mem::take(&mut b.solids[0].outer.faces);
                b.solids[0].outer.faces = faces[..3].to_vec();
                b.solids[0].cavities.push(BrepShell {
                    faces: faces[3..].to_vec(),
                });
            },
            E::EdgeAcrossShells(EdgeIx(0)),
        ),
        (
            "face in two shells",
            unit(),
            |b| {
                let face = b.solids[0].outer.faces[0];
                b.solids[0].cavities.push(BrepShell { faces: vec![face] });
            },
            E::FaceShellMembership {
                face: FaceIx(0),
                shells: 2,
            },
        ),
        (
            "empty shell",
            unit(),
            |b| b.solids[0].cavities.push(BrepShell { faces: Vec::new() }),
            E::EmptyShell { solid: 0, shell: 1 },
        ),
        ("no solid", unit(), |b| b.solids.clear(), E::NoSolid),
        (
            "shell disconnected",
            merge(&unit(), &block(&world(), [3.0, 3.0, 3.0]).unwrap()),
            |b| {
                let second = b.solids.pop().unwrap();
                b.solids[0].outer.faces.extend(second.outer.faces);
            },
            E::ShellDisconnected { solid: 0, shell: 0 },
        ),
        (
            "edge off surface",
            unit(),
            |b| {
                let face = &b.faces[2];
                let BrepSurface::Plane(plane) = b.surfaces[face.surface.0] else {
                    unreachable!("block faces are planar")
                };
                let frame = plane.frame();
                let moved = frame.with_origin(frame.origin() + frame.z() * 1.0e-3);
                let surface = face.surface.0;
                b.surfaces[surface] = BrepSurface::Plane(Plane::new(moved));
            },
            E::EdgeOffSurface {
                edge: EdgeIx(4),
                face: FaceIx(2),
            },
        ),
    ];
    let mut mismatches = Vec::new();
    for (name, original, mutate, expected) in &cases {
        let mut brep = original.clone();
        check_brep(&brep, Tolerances::default())
            .unwrap_or_else(|error| panic!("{name}: unmutated form must be valid: {error:?}"));
        mutate(&mut brep);
        let found = check_brep(&brep, Tolerances::default());
        if found != Err(*expected) {
            mismatches.push((*name, found));
        }
    }
    assert!(mismatches.is_empty(), "{mismatches:#?}");
}

#[test]
fn arbitrary_nonsense_never_panics() {
    let base = merge(&slot(), &cylinder(&world(), 0.5, 2.0).unwrap());
    // Deterministic pseudo-random corruption of indices and senses.
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..400 {
        let mut brep = base.clone();
        for _ in 0..3 {
            let pick = (next() % 6) as usize;
            let value = (next() % 40) as usize;
            match pick {
                0 => {
                    let f = value % brep.faces.len();
                    brep.faces[f].surface = SurfaceIx(value);
                }
                1 => {
                    let e = value % brep.edges.len();
                    brep.edges[e].curve = CurveIx(value);
                }
                2 => {
                    let f = value % brep.faces.len();
                    if let Some(use_) = brep.faces[f]
                        .loops
                        .first_mut()
                        .and_then(|l| l.uses.first_mut())
                    {
                        *use_ = EdgeUse {
                            edge: EdgeIx(value),
                            sense: Sense::Reversed,
                        };
                    }
                }
                3 => {
                    let e = value % brep.edges.len();
                    brep.edges[e].span = EdgeSpan::Bounded {
                        range: (value as f64, -1.0),
                        vertices: [VertexIx(value), VertexIx(0)],
                    };
                }
                4 => brep.solids[0].outer.faces.push(FaceIx(value)),
                _ => {
                    let f = value % brep.faces.len();
                    brep.faces[f].loops.truncate(value % 2);
                }
            }
        }
        let _ = check_brep(&brep, Tolerances::default());
    }
}
