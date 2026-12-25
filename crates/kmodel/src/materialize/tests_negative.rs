//! Refusals: off-carrier vertices, off-surface edges, and a deterministic
//! corruption sweep that must never panic or commit a faulty body.

use kcore::tolerance::Tolerances;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Vec3;
use ktopo::check::{CheckLevel, check_body_report};
use ktopo::entity::Sense;
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::tests::Lcg;
use super::tests_winding::{notched_cylinder, split_cylinder};
use super::{MaterializeError, general, materialize_with_report};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use crate::build::{block, cylinder};
use crate::check::BrepCheckError;

const OFFSET: f64 = 1.0e-6;

fn lower(brep: &Brep) -> Result<(), MaterializeError> {
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    materialize_with_report(&mut transaction, brep, Tolerances::default()).map(|_| ())
}

/// The general tier's own interval certificate, without the neutral check.
fn lower_general(brep: &Brep) -> Result<(), MaterializeError> {
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    general::assemble(&mut transaction, brep, Tolerances::default().linear()).map(|_| ())
}

/// A block whose first vertex sits `OFFSET` off every edge through it.
fn block_with_vertex_off(frame: &Frame) -> (Brep, VertexIx) {
    let mut brep = block(frame, [2.0, 3.0, 4.0]).unwrap();
    let vertex = VertexIx(0);
    let direction = (frame.x() + frame.y() * 2.0 - frame.z() * 0.5)
        .normalized()
        .unwrap();
    brep.vertices[0].point += direction * OFFSET;
    (brep, vertex)
}

fn ends_at(brep: &Brep, edge: EdgeIx, vertex: VertexIx) -> bool {
    matches!(brep.edges[edge.0].span, EdgeSpan::Bounded { vertices, .. } if vertices.contains(&vertex))
}

/// A cylinder whose top cap plane is lifted by `OFFSET` along its normal.
fn cylinder_with_cap_off(frame: &Frame) -> (Brep, FaceIx) {
    let mut brep = cylinder(frame, 1.25, 3.0).unwrap();
    let top = brep
        .faces
        .iter()
        .position(|face| match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(plane) => (plane.frame().origin() - frame.origin()).norm() > 1.0,
            _ => false,
        })
        .unwrap();
    let surface = brep.faces[top].surface.0;
    let BrepSurface::Plane(plane) = brep.surfaces[surface] else {
        unreachable!()
    };
    let lifted = plane
        .frame()
        .with_origin(plane.frame().origin() + plane.frame().z() * OFFSET);
    brep.surfaces[surface] = BrepSurface::Plane(Plane::new(lifted));
    (brep, FaceIx(top))
}

fn frames() -> Vec<Frame> {
    let mut lcg = Lcg(0x0ff5e7);
    let mut frames = vec![Frame::world()];
    frames.extend((0..3).map(|_| lcg.frame()));
    frames
}

#[test]
fn a_vertex_off_its_curve_is_refused_with_the_edge_and_end() {
    for frame in frames() {
        let (brep, vertex) = block_with_vertex_off(&frame);
        match lower(&brep) {
            Err(MaterializeError::Check(BrepCheckError::VertexOffCarrier { edge, end })) => {
                let EdgeSpan::Bounded { vertices, .. } = brep.edges[edge.0].span else {
                    panic!("ring reported off carrier");
                };
                assert_eq!(vertices[end], vertex);
            }
            other => panic!("expected VertexOffCarrier, got {other:?}"),
        }
        // The general tier certifies incidence itself, with interval
        // enclosures, and names the same kind of defect.
        match lower_general(&brep) {
            Err(MaterializeError::VertexOffCurve { edge, end }) => {
                assert!(ends_at(&brep, edge, vertex));
                assert!(end < 2);
            }
            other => panic!("expected VertexOffCurve, got {other:?}"),
        }
    }
}

#[test]
fn an_edge_off_its_face_surface_is_refused_with_the_edge_and_face() {
    for frame in frames() {
        let (brep, top) = cylinder_with_cap_off(&frame);
        match lower(&brep) {
            Err(MaterializeError::Check(BrepCheckError::EdgeOffSurface { face, edge })) => {
                assert_eq!(face, top);
                assert!(matches!(brep.edges[edge.0].span, EdgeSpan::Ring));
            }
            other => panic!("expected EdgeOffSurface, got {other:?}"),
        }
        match lower_general(&brep) {
            Err(MaterializeError::EdgeOffSurface { face, .. }) => assert_eq!(face, top),
            other => panic!("expected the general tier's EdgeOffSurface, got {other:?}"),
        }
    }
}

#[test]
fn offsets_well_inside_tolerance_still_lower() {
    let mut brep = block(&Frame::world(), [2.0, 3.0, 4.0]).unwrap();
    brep.vertices[0].point += Vec3::new(1.0, 1.0, 1.0) * 1.0e-10;
    lower(&brep).unwrap();
    lower_general(&brep).unwrap();
}

fn bases() -> Vec<Brep> {
    let mut lcg = Lcg(0xbad_5eed);
    let mut out = Vec::new();
    for index in 0..3 {
        let frame = if index == 0 {
            Frame::world()
        } else {
            lcg.frame()
        };
        out.push(block(&frame, [2.0, 3.0, 4.0]).unwrap());
        out.push(cylinder(&frame, 1.25, 3.0).unwrap());
        out.push(split_cylinder(
            &frame,
            1.0,
            2.0,
            &[0.3, 2.3],
            &[1.1, 3.6, 5.0],
        ));
        out.push(notched_cylinder(&frame, 1.5, 2.0, (0.4, 1.9, 0.5)));
    }
    out
}

fn pick(lcg: &mut Lcg, len: usize) -> usize {
    ((lcg.next() * len as f64) as usize).min(len.saturating_sub(1))
}

fn flip(sense: Sense) -> Sense {
    match sense {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// Apply one deterministic structural or geometric corruption.
fn corrupt(brep: &mut Brep, lcg: &mut Lcg) {
    const MAGNITUDES: [f64; 10] = [
        1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12,
    ];
    let magnitude = MAGNITUDES[pick(lcg, MAGNITUDES.len())];
    let face = pick(lcg, brep.faces.len());
    let loop_index = pick(lcg, brep.faces[face].loops.len());
    let uses = brep.faces[face].loops[loop_index].uses.len();
    let edge = pick(lcg, brep.edges.len());
    let vertex = pick(lcg, brep.vertices.len().max(1));
    let kind = pick(lcg, 12);
    match kind {
        0 if !brep.vertices.is_empty() => {
            let direction = Vec3::new(
                lcg.range(-1.0, 1.0),
                lcg.range(-1.0, 1.0),
                lcg.range(-1.0, 1.0),
            );
            brep.vertices[vertex].point += direction * magnitude;
        }
        1 => {
            let use_ = pick(lcg, uses);
            let sense = &mut brep.faces[face].loops[loop_index].uses[use_].sense;
            *sense = flip(*sense);
        }
        2 => brep.faces[face].sense = flip(brep.faces[face].sense),
        3 if uses > 1 => {
            let use_ = pick(lcg, uses);
            brep.faces[face].loops[loop_index].uses.remove(use_);
        }
        4 if uses > 1 => {
            let other = pick(lcg, uses);
            brep.faces[face].loops[loop_index].uses.swap(0, other);
        }
        5 => {
            if let EdgeSpan::Bounded { range, .. } = &mut brep.edges[edge].span {
                range.1 += magnitude * 1.0e3;
            }
        }
        6 if brep.vertices.len() > 1 => {
            if let EdgeSpan::Bounded { vertices, .. } = &mut brep.edges[edge].span {
                vertices[pick(lcg, 2)] = VertexIx(vertex);
            }
        }
        7 => {
            let curve = brep.edges[edge].curve.0;
            if let BrepCurve::Circle(circle) = brep.curves[curve] {
                let radius = circle.radius() * (1.0 + magnitude);
                brep.curves[curve] =
                    BrepCurve::Circle(Circle::new(*circle.frame(), radius).unwrap());
            }
        }
        8 => {
            let surface = brep.faces[face].surface.0;
            brep.surfaces[surface] = match brep.surfaces[surface] {
                BrepSurface::Plane(plane) => {
                    let frame = plane.frame();
                    BrepSurface::Plane(Plane::new(
                        frame.with_origin(frame.origin() + frame.z() * magnitude),
                    ))
                }
                BrepSurface::Cylinder(cylinder) => BrepSurface::Cylinder(
                    Cylinder::new(*cylinder.frame(), cylinder.radius() * (1.0 + magnitude))
                        .unwrap(),
                ),
                // The corrupted forms hold planes and cylinders only.
                other => other,
            };
        }
        9 => {
            let other = pick(lcg, brep.faces.len());
            brep.faces[face].surface = brep.faces[other].surface;
        }
        10 if !brep.vertices.is_empty() => {
            brep.vertices[vertex].point = kgeom::vec::Point3::new(f64::NAN, 0.0, 0.0);
        }
        11 => {
            let solid = &mut brep.solids[0];
            let position = pick(lcg, solid.outer.faces.len());
            solid.outer.faces.remove(position);
        }
        _ => {
            let use_ = pick(lcg, uses);
            brep.faces[face].loops[loop_index].uses[use_].edge = EdgeIx(edge);
        }
    }
}

/// Lower a corrupted form; a body that is produced must be Fast-clean, and
/// a committed body must stay Fast-clean.
fn lower_corrupted(brep: &Brep) -> bool {
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let Ok(lowered) = materialize_with_report(&mut transaction, brep, Tolerances::default()) else {
        return false;
    };
    let bodies: Vec<_> = lowered.iter().map(|lowered| lowered.body).collect();
    for &body in &bodies {
        let report = check_body_report(transaction.store(), body, CheckLevel::Fast).unwrap();
        assert!(
            report.faults.is_empty(),
            "lowered a faulty body: {:?} {:?}",
            report.faults,
            lowered
        );
    }
    let decision = transaction
        .commit_full(&bodies, FullCommitRequirement::AllowIndeterminate)
        .unwrap();
    if !decision.is_committed() {
        return false;
    }
    for &body in &bodies {
        let report = check_body_report(&store, body, CheckLevel::Fast).unwrap();
        assert!(
            report.faults.is_empty(),
            "committed a faulty body: {:?}",
            report.faults
        );
    }
    true
}

#[test]
fn a_deterministic_corruption_sweep_never_commits_a_faulty_body() {
    let bases = bases();
    let mut lcg = Lcg(0xc022_u64);
    let mut committed = 0;
    for case in 0..300 {
        let mut brep = bases[case % bases.len()].clone();
        for _ in 0..=pick(&mut lcg, 2) {
            corrupt(&mut brep, &mut lcg);
        }
        if lower_corrupted(&brep) {
            committed += 1;
        }
    }
    // Committed bodies are corruptions below tolerance (or that leave a valid
    // form, such as a full-turn re-ranging); pinned for determinism.
    // Flipped face senses on curved faces committed before the orientation
    // gate (`check_orientation`) and are refused now (64 before it).
    assert_eq!(committed, 49, "committed corrupted forms");
}

/// A face whose sense contradicts its loops passes the structural check;
/// the orientation gate refuses it before tier selection, and the general
/// tier's own Fast rehearsal (entered directly, without the gate) refuses
/// it too, before the caller's transaction is touched.
#[test]
fn a_flipped_face_sense_is_refused_before_allocation() {
    let mut brep = block(&Frame::world(), [2.0, 3.0, 4.0]).unwrap();
    brep.faces[5].sense = flip(brep.faces[5].sense);
    assert!(matches!(
        lower(&brep),
        Err(MaterializeError::Check(
            BrepCheckError::FaceAreaNotPositive(FaceIx(5))
        ))
    ));
    assert!(matches!(
        lower_general(&brep),
        Err(MaterializeError::FastFaults { solid: 0, .. })
    ));
}
