//! Chamfers by two distances and by distance and angle, against the
//! triangle they cut off: `L a b / 2` along a straight edge with legs `a`
//! and `b`, and by Pappus around the rim of a cylinder; and the names of the
//! patches where fillets meet.

use super::blends::{all_named, block_face, fillet, params};
use super::{assert_round_trip, assert_volume, e, e3, support, tilted};
use crate::geom::Support;
use crate::naming::NameStep;
use crate::{
    BlendReason, BlockSide, BodyRef, ChamferShape, Document, EdgeRef, FaceName, FaceRole,
    FeatureFailure, FeatureId, FeatureKind, FeatureStatus, NameError, Placement, RegenResult,
};

const PI: f64 = core::f64::consts::PI;

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

fn chamfer(target: FeatureId, edges: Vec<EdgeRef>, shape: ChamferShape) -> FeatureKind {
    FeatureKind::Chamfer {
        target: BodyRef::first(target),
        edges,
        distance: e("a"),
        shape,
    }
}

/// The same chamfer said both ways: legs `a` on the reference face and `b`
/// on the other.
fn both_ways(reference: &FaceName) -> [ChamferShape; 2] {
    let reference = || reference.clone();
    [
        ChamferShape::Distances {
            other: e("b"),
            reference: reference(),
        },
        ChamferShape::Angle {
            angle: e("atan(b / a)"),
            reference: reference(),
        },
    ]
}

#[test]
fn unequal_chamfers_cut_their_triangle() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(&mut doc, &[("a", 0.5), ("b", 0.25)]);
        let block = doc.add_feature(
            "block",
            FeatureKind::Block {
                placement: placement.clone(),
                size: e3("4", "3", "2"),
            },
        );
        let bar = doc.add_feature(
            "bar",
            FeatureKind::Cylinder {
                placement: placement.clone(),
                radius: e("2"),
                height: e("3"),
            },
        );
        let top = block_face(block, BlockSide::PosZ);
        let side = block_face(block, BlockSide::PosX);
        let far = block_face(block, BlockSide::NegX);
        let edges = vec![
            EdgeRef::between(top.clone(), side.clone()),
            EdgeRef::between(top.clone(), far),
        ];
        let cap = FaceName::new(bar, FaceRole::CapEnd);
        let round = FaceName::new(bar, FaceRole::CylinderSide);
        let rim = vec![EdgeRef::between(cap.clone(), round.clone())];
        for k in 0..2 {
            let mut doc = doc.clone();
            let on_block = chamfer(block, edges.clone(), both_ways(&top)[k].clone());
            let on_block = doc.add_feature("on block", on_block);
            // Measured on the flat cap here, on the round side below.
            let on_rim = chamfer(bar, rim.clone(), both_ways(&cap)[k].clone());
            let on_rim = doc.add_feature("on rim", on_rim);
            assert_round_trip(&doc);
            let mut names = None;
            for (a, b) in [(0.5, 0.25), (0.25, 0.75), (0.375, 0.375)] {
                params(&mut doc, &[("a", a), ("b", b)]);
                let model = clean(&doc);
                assert_volume(
                    &model,
                    BodyRef::first(on_block),
                    24.0 - 2.0 * 3.0 * a * b / 2.0,
                );
                let ring = |radial: f64, axial: f64| {
                    2.0 * PI * (2.0 - radial / 3.0) * radial * axial / 2.0
                };
                assert_volume(&model, BodyRef::first(on_rim), 12.0 * PI - ring(a, b));
                // The legs are on the faces they are said to be on.
                let frame = model.placement_frame(&placement).expect("frame");
                let blend = FaceName::new(on_block, FaceRole::Blend(0));
                let face = model
                    .resolve_face(BodyRef::first(on_block), &blend)
                    .expect("resolves");
                let Support::Plane { point, normal } = support(&model, &face) else {
                    panic!("a plane");
                };
                for (x, z) in [(2.0 - a, 1.0), (2.0, 1.0 - b)] {
                    let on = frame.point_at(x, 0.0, z);
                    assert!((on - point).dot(normal).abs() < 1e-12, "{a} {b}");
                }
                let found = [on_block, on_rim].map(|id| all_named(&model, BodyRef::first(id)));
                assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
                // The other face as reference: the legs change places.
                let mut turned = doc.clone();
                for (id, edges, reference) in [
                    (on_block, vec![edges[0].clone()], &side),
                    (on_rim, rim.clone(), &round),
                ] {
                    let target = if id == on_block { block } else { bar };
                    let kind = chamfer(target, edges, both_ways(reference)[k].clone());
                    turned.replace_feature_kind(id, kind).expect("replaced");
                }
                let model = clean(&turned);
                assert_volume(&model, BodyRef::first(on_block), 24.0 - 3.0 * a * b / 2.0);
                assert_volume(&model, BodyRef::first(on_rim), 12.0 * PI - ring(b, a));
            }
        }
    }
}

#[test]
fn reference_faces_fail_typed() {
    let mut doc = Document::new();
    params(&mut doc, &[("a", 0.5), ("b", 0.25)]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("4", "3", "2"),
        },
    );
    let face = |side| block_face(block, side);
    let edge = EdgeRef::between(face(BlockSide::PosZ), face(BlockSide::PosX));
    let id = doc.add_feature(
        "chamfer",
        chamfer(
            block,
            vec![edge.clone()],
            both_ways(&face(BlockSide::NegZ))[0].clone(),
        ),
    );
    let failed = |doc: &Document| match doc.regenerate().status(id) {
        Some(FeatureStatus::Failed(failure)) => failure.clone(),
        other => panic!("{other:?}"),
    };
    // A face the edge does not bound.
    match failed(&doc) {
        FeatureFailure::BlendRefused {
            index,
            edge: named,
            reason,
            ..
        } => {
            assert_eq!(reason, BlendReason::EdgeOffReferenceFace);
            assert_eq!((index, named.as_deref()), (Some(0), Some(&edge)));
        }
        other => panic!("{other:?}"),
    }
    // A face the target does not have.
    let gone = FaceName::new(block, FaceRole::Side(7));
    let kind = chamfer(block, vec![edge.clone()], both_ways(&gone)[1].clone());
    doc.replace_feature_kind(id, kind).expect("replaced");
    match failed(&doc) {
        FeatureFailure::ReferenceFaceUnresolved { face, error } => {
            assert_eq!(*face, gone);
            assert_eq!(error, NameError::Dangling(gone.to_string()));
        }
        other => panic!("{other:?}"),
    }
    // Sizes that are none.
    let kind = chamfer(
        block,
        vec![edge],
        both_ways(&face(BlockSide::PosZ))[0].clone(),
    );
    doc.replace_feature_kind(id, kind).expect("replaced");
    params(&mut doc, &[("b", 0.0)]);
    assert!(matches!(failed(&doc), FeatureFailure::InvalidInput(_)));
    // The facade's own reasons, for requests a feature does not make.
    let mut session = kernel::Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part).expect("part");
    let mut solid = |x: f64| {
        let origin = kernel::Point3::new(x, 0.0, 0.0);
        let frame = kernel::Frame::world().with_origin(origin);
        let made = edit.create_block(kernel::BlockRequest::new(frame, [1.0; 3]));
        made.expect("made").into_result().expect("made").body()
    };
    let (body, other) = (solid(0.0), solid(5.0));
    let edge = edit
        .as_part()
        .body(body.clone())
        .expect("body")
        .edges()
        .expect("edges")
        .next();
    let foreign = edit
        .as_part()
        .body(other)
        .expect("body")
        .faces()
        .expect("faces")
        .next();
    let shape = kernel::EdgeBlendShape::ChamferDistances {
        on_reference: 0.1,
        on_other: 0.2,
    };
    let request = kernel::BlendEdgesRequest::new(body, edge.into_iter().collect(), shape);
    let faced = request
        .clone()
        .with_reference_face(foreign.expect("a face"));
    for (request, expected) in [
        (request, BlendReason::NoReferenceFace),
        (faced, BlendReason::FaceNotOnBody),
    ] {
        let outcome = edit
            .blend_edges(request)
            .expect("ran")
            .into_result()
            .expect("ran");
        let refusal = outcome.refusal().expect("refused");
        assert_eq!(BlendReason::of(refusal).0, expected);
    }
}

/// Fillets of all edges of a block meet in a ball at every corner. Each
/// ball is named after the first edge of the list that ends there.
#[test]
fn corner_patches_are_named() {
    use BlockSide::{NegX, NegY, NegZ, PosX, PosY, PosZ};
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(&mut doc, &[("r", 0.25)]);
        let block = doc.add_feature(
            "block",
            FeatureKind::Block {
                placement: placement.clone(),
                size: e3("4", "3", "2"),
            },
        );
        let edge = |a, b| EdgeRef::between(block_face(block, a), block_face(block, b));
        let edges = [(PosX, PosZ), (PosY, PosZ), (PosX, PosY)].map(|(a, b)| edge(a, b));
        let round = doc.add_feature("round", fillet(BodyRef::first(block), edges.to_vec(), "r"));
        let model = clean(&doc);
        let body = BodyRef::first(round);
        assert_eq!(all_named(&model, body).len(), 6 + 3 + 1);
        let name = FaceName::new(round, FaceRole::Blend(0)).with_step(NameStep::Corner);
        for r in [0.25, 0.5] {
            params(&mut doc, &[("r", r)]);
            let model = clean(&doc);
            let face = model.resolve_face(body, &name).expect("the corner");
            let Support::Sphere { center, radius } = support(&model, &face) else {
                panic!("a sphere");
            };
            let frame = model.placement_frame(&placement).expect("frame");
            let expected = frame.point_at(2.0 - r, 1.5 - r, 1.0 - r);
            assert!((center - expected).norm() < 1e-12 && (radius - r).abs() < 1e-12);
            // Bars of the fillet's section, less their overlap at the corner:
            // a cube of side `r` outside the ball's octant.
            let bars = (1.0 - PI / 4.0) * r * r * (4.0 + 3.0 + 2.0 - 3.0 * r);
            let corner = r * r * r * (1.0 - PI / 6.0);
            assert_volume(&model, body, 24.0 - bars - corner);
        }
        // Every edge: eight balls, the two of one edge told apart.
        let mut all = Vec::new();
        for (a, b) in [(NegX, PosX), (NegY, PosY), (NegZ, PosZ)] {
            for (c, d) in [(NegY, PosY), (NegZ, PosZ)] {
                if a < c {
                    all.extend([edge(a, c), edge(a, d), edge(b, c), edge(b, d)]);
                }
            }
        }
        assert_eq!(all.len(), 12);
        let kind = fillet(BodyRef::first(block), all, "r");
        doc.replace_feature_kind(round, kind).expect("replaced");
        let names = all_named(&clean(&doc), body);
        assert_eq!(names.len(), 6 + 12 + 8);
        let corners = names
            .iter()
            .filter(|name| name.path.contains(&NameStep::Corner));
        assert_eq!(corners.count(), 8);
    }
}
