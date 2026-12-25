//! Shell and face offset (press-pull) against box and cylinder closed
//! forms, wall names, and typed refusals.

use kernel::{
    MirrorBodyRequest, OffsetFacesRequest, Point3, ScaleBodyRequest, ShellBodyRequest, Vec3,
};

use super::blends::{all_named, block_face, chamfer, params};
use super::{assert_cylinder, assert_plane, assert_round_trip, assert_volume, e, e3, tilted};
use crate::failure::ShellReason;
use crate::geom::face_support;
use crate::naming::NameStep;
use crate::naming::propagate::{Edge, face_lineage, same_support};
use crate::{
    BlockSide, BodyRef, Document, EdgeRef, Expr, FaceName, FaceRole, FeatureFailure, FeatureId,
    FeatureKind, FeatureStatus, HoleDepth, InputError, Placement, RegenResult, ShellSide,
};

const PI: f64 = core::f64::consts::PI;

const SIDES: [BlockSide; 6] = [
    BlockSide::NegX,
    BlockSide::PosX,
    BlockSide::NegY,
    BlockSide::PosY,
    BlockSide::NegZ,
    BlockSide::PosZ,
];

/// A block `L x W x H` centred on the placement origin.
fn block(doc: &mut Document, placement: Placement) -> FeatureId {
    doc.add_feature(
        "block",
        FeatureKind::Block {
            placement,
            size: e3("L", "W", "H"),
        },
    )
}

fn shell(target: FeatureId, open: Vec<FaceName>, side: ShellSide) -> FeatureKind {
    FeatureKind::Shell {
        target: BodyRef::first(target),
        open,
        thickness: e("t"),
        side,
    }
}

fn offsets(target: FeatureId, faces: Vec<(FaceName, &str)>) -> FeatureKind {
    FeatureKind::OffsetFaces {
        target: BodyRef::first(target),
        faces: faces.into_iter().map(|(f, d)| (f, e(d))).collect(),
    }
}

fn wall(name: &FaceName, shell: FeatureId) -> FaceName {
    name.with_step(NameStep::Shell(shell))
}

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

fn failure(doc: &Document, id: FeatureId) -> FeatureFailure {
    match doc.regenerate().status(id) {
        Some(FeatureStatus::Failed(failure)) => failure.clone(),
        other => panic!("expected a failure, got {other:?}"),
    }
}

fn shell_reason(doc: &Document, id: FeatureId) -> (ShellReason, Option<FaceName>) {
    match failure(doc, id) {
        FeatureFailure::ShellRefused { reason, face, .. } => (reason, face.map(|f| *f)),
        other => panic!("expected a shell refusal, got {other:?}"),
    }
}

/// The lineage the naming relies on: a shell splits every kept face into
/// one piece on its own surface and one wall, and derives the rim from the
/// open face; offset, mirror and scale derive every face exactly once.
#[test]
fn facade_lineage_of_new_operations() {
    let mut doc = Document::new();
    params(&mut doc, &[("L", 4.0), ("W", 3.0), ("H", 2.0)]);
    let id = block(&mut doc, Placement::world());
    let mut model = clean(&doc);
    let top = model
        .resolve_face(BodyRef::first(id), &block_face(id, BlockSide::PosZ))
        .expect("top");
    let body = model.body(BodyRef::first(id)).expect("body");
    let part_id = model.part_id();
    let mut edit = model.session_mut().edit_part(part_id).expect("edit");

    let shelled = edit
        .shell_body(ShellBodyRequest::new(body.clone(), vec![top.clone()], 0.25))
        .expect("call")
        .into_result()
        .expect("result");
    let created = shelled.created().expect("shelled");
    let lineage = face_lineage(created.journal());
    let part = edit.as_part();
    let faces: Vec<_> = part
        .body(created.bodies()[0].clone())
        .expect("body")
        .faces()
        .expect("faces")
        .collect();
    // 5 outer, 5 walls, 1 rim; each with exactly one source.
    assert_eq!(faces.len(), 11);
    for face in &faces {
        let edges: Vec<&Edge> = lineage.iter().filter(|e| e.result == *face).collect();
        let [edge] = edges[..] else {
            panic!("one source per face");
        };
        let own = face_support(&part, face).expect("support");
        let from = face_support(&part, &edge.source).expect("support");
        let same = same_support(own, from, 1e-9);
        if edge.source == top {
            assert!(same && edge.split_index.is_none());
        } else {
            // Observed order: piece 0 stays, piece 1 is the wall.
            assert_eq!(edge.split_index, Some(u32::from(!same)));
        }
    }

    let offset = edit
        .offset_faces(OffsetFacesRequest::new(body.clone(), vec![(top, 0.5)]))
        .expect("call")
        .into_result()
        .expect("result");
    let mirrored = edit
        .mirror_body(MirrorBodyRequest::new(
            body.clone(),
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        ))
        .expect("call")
        .into_result()
        .expect("result");
    let scaled = edit
        .scale_body(ScaleBodyRequest::new(body, Point3::new(0.0, 0.0, 0.0), 2.0))
        .expect("call")
        .into_result()
        .expect("result");
    for journal in [
        offset.created().expect("offset").journal(),
        mirrored.into_created().expect("mirrored").journal(),
        scaled.into_created().expect("scaled").journal(),
    ] {
        let lineage = face_lineage(journal);
        assert_eq!(lineage.len(), 6);
        assert!(lineage.iter().all(|edge| edge.split_index.is_none()));
        for edge in &lineage {
            let twins = lineage.iter().filter(|e| e.source == edge.source).count();
            assert_eq!(twins, 1);
        }
    }
}

/// An open box: `V = LWH - (L - 2t)(W - 2t)(H - t)`, eleven faces named by
/// the block faces they come from. A chamfer on an upright outer edge
/// still resolves after the shell and removes `d^2 H / 2`.
#[test]
fn open_box_names_walls_by_their_outer_face() {
    for placement in [Placement::world(), tilted()] {
        let world = placement == Placement::world();
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", 1.0), ("W", 1.0), ("H", 1.0), ("t", 0.1), ("d", 0.01)],
        );
        let base = block(&mut doc, placement);
        let f = |side| block_face(base, side);
        let shelled = doc.add_feature(
            "shell",
            shell(base, vec![f(BlockSide::PosZ)], ShellSide::Inward),
        );
        let cut = doc.add_feature(
            "chamfer",
            chamfer(
                BodyRef::first(shelled),
                vec![EdgeRef::between(f(BlockSide::NegX), f(BlockSide::NegY))],
                "d",
            ),
        );
        assert_round_trip(&doc);
        let mut names = None;
        for (l, w, h, t, d) in [
            (4.0, 3.0, 2.0, 0.25, 0.1),
            (1.0, 2.5, 0.5, 0.125, 0.05),
            (0.12, 0.08, 0.04, 0.002, 0.0015),
        ] {
            params(
                &mut doc,
                &[("L", l), ("W", w), ("H", h), ("t", t), ("d", d)],
            );
            let v = l * w * h - (l - 2.0 * t) * (w - 2.0 * t) * (h - t);
            doc.set_suppressed(cut, true).expect("suppress");
            let model = clean(&doc);
            let body = BodyRef::first(shelled);
            // The suppressed chamfer passes the shell through.
            assert_volume(&model, BodyRef::first(cut), v);
            let found = all_named(&model, body);
            let mut expected: Vec<FaceName> = SIDES.iter().map(|side| f(*side)).collect();
            expected.extend(
                SIDES
                    .iter()
                    .filter(|side| **side != BlockSide::PosZ)
                    .map(|side| wall(&f(*side), shelled)),
            );
            expected.sort();
            assert_eq!(found, expected);
            if world {
                let face = |name: &FaceName| model.resolve_face(body, name).expect("face");
                let x = Vec3::new(1.0, 0.0, 0.0);
                let z = Vec3::new(0.0, 0.0, 1.0);
                // Outward normals: the wall of +X faces the cavity.
                assert_plane(&model, &face(&f(BlockSide::PosX)), x, l / 2.0);
                let inner = wall(&f(BlockSide::PosX), shelled);
                assert_plane(&model, &face(&inner), -x, t - l / 2.0);
                assert_plane(&model, &face(&f(BlockSide::PosZ)), z, h / 2.0);
                let floor = wall(&f(BlockSide::NegZ), shelled);
                assert_plane(&model, &face(&floor), z, t - h / 2.0);
            }
            doc.set_suppressed(cut, false).expect("unsuppress");
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(cut), v - d * d * h / 2.0);
            let all = all_named(&model, BodyRef::first(cut));
            assert_eq!(names.get_or_insert_with(|| all.clone()), &all);
            // Suppressing the shell leaves the chamfered solid block.
            doc.set_suppressed(shelled, true).expect("suppress");
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(cut), l * w * h - d * d * h / 2.0);
            doc.set_suppressed(shelled, false).expect("unsuppress");
        }
    }
}

/// Outward and closed shells. Outward with no open face:
/// `(L + 2t)(W + 2t)(H + 2t) - LWH`; the original faces bound the cavity
/// and keep their names, the outer walls carry the shell step. Inward and
/// closed: `LWH - (L - 2t)(W - 2t)(H - 2t)`.
#[test]
fn outward_and_closed_shells() {
    for side in [ShellSide::Inward, ShellSide::Outward] {
        let mut doc = Document::new();
        params(&mut doc, &[("L", 1.0), ("W", 1.0), ("H", 1.0), ("t", 0.1)]);
        let base = block(&mut doc, Placement::world());
        let shelled = doc.add_feature("shell", shell(base, vec![], side));
        assert_round_trip(&doc);
        for (l, w, h, t) in [
            (4.0, 3.0, 2.0, 0.25),
            (1.0, 2.5, 0.5, 0.125),
            (0.12, 0.08, 0.04, 0.002),
        ] {
            params(&mut doc, &[("L", l), ("W", w), ("H", h), ("t", t)]);
            let model = clean(&doc);
            let body = BodyRef::first(shelled);
            let grown = |s: f64| (l + s) * (w + s) * (h + s);
            let (volume, offset) = match side {
                ShellSide::Inward => (grown(0.0) - grown(-2.0 * t), l / 2.0 - t),
                ShellSide::Outward => (grown(2.0 * t) - grown(0.0), l / 2.0 + t),
            };
            assert_volume(&model, body, volume);
            assert_eq!(all_named(&model, body).len(), 12);
            let name = block_face(base, BlockSide::PosX);
            let kept = model.resolve_face(body, &name).expect("kept");
            let other = model
                .resolve_face(body, &wall(&name, shelled))
                .expect("wall");
            // The cavity side faces inward.
            let (x, sign) = match side {
                ShellSide::Inward => (Vec3::new(1.0, 0.0, 0.0), 1.0),
                ShellSide::Outward => (Vec3::new(-1.0, 0.0, 0.0), -1.0),
            };
            assert_plane(&model, &kept, x, sign * l / 2.0);
            assert_plane(&model, &other, -x, -sign * offset);
        }
    }
}

/// A drilled block with its top pulled up by `up` and its hole wall moved
/// outward from the material by `grow` (so the radius shrinks):
/// `V = (LW - pi (r - grow)^2)(H + up)`; every name is kept, and the hole
/// rim still chamfers afterwards: `pi d^2 (r' + d/3)` by Pappus.
#[test]
fn offset_faces_keeps_every_name() {
    for placement in [Placement::world(), tilted()] {
        let world = placement == Placement::world();
        let mut doc = Document::new();
        params(
            &mut doc,
            &[
                ("L", 1.0),
                ("W", 1.0),
                ("H", 1.0),
                ("r", 0.2),
                ("up", 0.1),
                ("grow", 0.01),
                ("d", 0.01),
            ],
        );
        let base = block(&mut doc, placement.clone());
        let hole = doc.add_feature(
            "hole",
            FeatureKind::Hole {
                target: BodyRef::first(base),
                placement: Placement::on(crate::PlacementBase::OnFace(crate::FaceRef {
                    body: BodyRef::first(base),
                    face: block_face(base, BlockSide::PosZ),
                })),
                position: [e("0"), e("0")],
                diameter: e("2 * r"),
                depth: HoleDepth::ThroughAll,
            },
        );
        let side = FaceName::new(hole, FaceRole::CylinderSide);
        let top = block_face(base, BlockSide::PosZ);
        let moved = doc.add_feature(
            "offset",
            offsets(hole, vec![(top.clone(), "up"), (side.clone(), "grow")]),
        );
        let rim = doc.add_feature(
            "rim",
            chamfer(
                BodyRef::first(moved),
                vec![EdgeRef::between(top, side.clone())],
                "d",
            ),
        );
        assert_round_trip(&doc);
        // In the tilted frame the hole axis passes through the projection
        // of the world origin, so keep the block large enough to hold it.
        for (l, w, h, r, up, grow, d) in [
            (4.0, 3.0, 2.0, 0.5, 0.5, 0.1, 0.05),
            (5.0, 6.0, 1.0, 0.4, -0.25, -0.1, 0.1),
            (7.0, 4.0, 0.5, 0.25, 0.125, 0.05, 0.02),
        ] {
            params(
                &mut doc,
                &[
                    ("L", l),
                    ("W", w),
                    ("H", h),
                    ("r", r),
                    ("up", up),
                    ("grow", grow),
                    ("d", d),
                ],
            );
            doc.set_suppressed(rim, true).expect("suppress");
            let model = clean(&doc);
            let radius = r - grow;
            let v = (l * w - PI * radius * radius) * (h + up);
            assert_volume(&model, BodyRef::first(moved), v);
            let mut expected: Vec<FaceName> = SIDES.iter().map(|s| block_face(base, *s)).collect();
            expected.push(side.clone());
            expected.sort();
            assert_eq!(all_named(&model, BodyRef::first(moved)), expected);
            if world {
                let face = model
                    .resolve_face(BodyRef::first(moved), &side)
                    .expect("hole wall");
                assert_cylinder(&model, &face, (0.0, 0.0), radius);
            }
            doc.set_suppressed(rim, false).expect("unsuppress");
            let model = clean(&doc);
            let cut = PI * d * d * (radius + d / 3.0);
            assert_volume(&model, BodyRef::first(rim), v - cut);
        }
    }
}

/// Inputs, unresolved faces, and the facade refusals a small part reaches.
#[test]
fn shell_and_offset_failures_are_typed() {
    let mut doc = Document::new();
    params(&mut doc, &[("L", 4.0), ("W", 3.0), ("H", 2.0), ("t", 0.25)]);
    let base = block(&mut doc, Placement::world());
    let f = |side| block_face(base, side);
    let top = f(BlockSide::PosZ);
    let with = |kind: FeatureKind| {
        let mut doc = doc.clone();
        let id = doc.add_feature("probe", kind);
        (doc, id)
    };

    let (mut probe, id) = with(shell(base, vec![top.clone()], ShellSide::Inward));
    probe.set_parameter("t", "-0.25").expect("parameter");
    assert!(matches!(
        failure(&probe, id),
        FeatureFailure::InvalidInput(InputError::NonPositive { .. })
    ));
    // The walls across W = 3 meet at t = 1.5: beyond it the inner edges
    // along y reverse.
    probe.set_parameter("t", "1.6").expect("parameter");
    let (reason, _) = shell_reason(&probe, id);
    assert_eq!(reason, ShellReason::EdgeReverses);
    // The refusal consumed nothing: the block is still the result.
    let model = probe.regenerate();
    assert_eq!(model.final_bodies(), [BodyRef::first(base)]);
    assert_volume(&model, BodyRef::first(base), 24.0);

    let missing = FaceName::new(base, FaceRole::CylinderSide);
    let (probe, id) = with(shell(
        base,
        vec![top.clone(), missing.clone()],
        ShellSide::Inward,
    ));
    let FeatureFailure::FaceUnresolved { index, face, .. } = failure(&probe, id) else {
        panic!("expected an unresolved face");
    };
    assert_eq!((index, *face), (1, missing));

    let (probe, id) = with(shell(
        base,
        SIDES.iter().map(|side| f(*side)).collect(),
        ShellSide::Inward,
    ));
    assert_eq!(shell_reason(&probe, id), (ShellReason::NothingLeft, None));

    let (probe, id) = with(shell(
        base,
        vec![top.clone(), top.clone()],
        ShellSide::Inward,
    ));
    assert_eq!(
        shell_reason(&probe, id),
        (ShellReason::DuplicateFace, Some(top.clone()))
    );

    let (probe, id) = with(offsets(base, vec![]));
    assert_eq!(
        failure(&probe, id),
        FeatureFailure::InvalidInput(InputError::NoFaces)
    );
    // Pushing the top past the bottom reverses the uprights.
    let (probe, id) = with(offsets(base, vec![(top.clone(), "-3")]));
    assert_eq!(shell_reason(&probe, id).0, ShellReason::EdgeReverses);

    // A radius cannot reach zero: the refusal names the cylinder.
    let mut round = Document::new();
    let cylinder = round.add_feature(
        "cylinder",
        FeatureKind::Cylinder {
            placement: Placement::world(),
            radius: Expr::number(1.0),
            height: Expr::number(2.0),
        },
    );
    let side = FaceName::new(cylinder, FaceRole::CylinderSide);
    let id = round.add_feature("offset", offsets(cylinder, vec![(side.clone(), "-1.5")]));
    assert_eq!(
        shell_reason(&round, id),
        (ShellReason::SurfaceCollapses, Some(side))
    );

    // A wall beside a fillet moves and the fillet, of constant radius, rolls
    // along: the corner it leaves out keeps its size.
    let mut smooth = doc.clone();
    let rounded = smooth.add_feature(
        "fillet",
        super::blends::fillet(
            BodyRef::first(base),
            vec![EdgeRef::between(f(BlockSide::NegX), f(BlockSide::NegY))],
            "0.5",
        ),
    );
    let id = smooth.add_feature(
        "offset",
        offsets(rounded, vec![(f(BlockSide::NegX), "0.1")]),
    );
    let model = clean(&smooth);
    let corner = 0.25 * (1.0 - core::f64::consts::FRAC_PI_4) * 2.0;
    assert_volume(&model, BodyRef::first(id), 4.1 * 3.0 * 2.0 - corner);
}

/// Every facade refusal kind that carries plain data maps to its own
/// reason and point; no two kinds share one.
#[test]
fn refusal_kinds_map_one_to_one() {
    use ShellReason as R;
    use kernel::ShellRefusal as F;
    let at = Point3::new(1.0, 2.0, 3.0);
    let plain = [
        (F::OutsideDomain, R::OutsideDomain),
        (F::InvalidDistance, R::InvalidDistance),
        (F::NothingLeft, R::NothingLeft),
        (F::Inverted, R::Inverted),
        (F::InvalidResult, R::InvalidResult),
        (F::BooleanRefused, R::BooleanRefused),
        (F::LoweringRejected, R::LoweringRejected),
        (
            F::CandidateTopologyInvalid { fault_count: 2 },
            R::CandidateTopologyInvalid { fault_count: 2 },
        ),
    ];
    let located = [
        (F::EdgeCollapses { at }, R::EdgeCollapses),
        (F::EdgeReverses { at }, R::EdgeReverses),
        (F::UnequalTangentOffsets { at }, R::UnequalTangentOffsets),
        (
            F::NonRepresentableMeeting { at },
            R::NonRepresentableMeeting,
        ),
        (F::FacesNoLongerMeet { at }, R::FacesNoLongerMeet),
        (F::VertexUnresolved { at }, R::VertexUnresolved),
        (F::AmbiguousGeometry { at }, R::AmbiguousGeometry),
    ];
    for (refusal, reason) in &plain {
        assert_eq!(R::of(refusal), (*reason, None, None));
    }
    for (refusal, reason) in &located {
        assert_eq!(R::of(refusal), (*reason, None, Some(at)));
    }
}
