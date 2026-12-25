//! Store round trips: `ktopo` constructors are the independent oracles.

use kcore::operation::{OperationContext, OperationScope, SessionPolicy};
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::tess::TessOptions;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::body_properties::{
    BodyPropertiesBudgetProfile, BodyPropertiesOutcome, certify_body_properties_in_scope,
};
use ktopo::check::{CheckLevel, CheckOutcome, CheckReport, VerificationGapKind, check_body_report};
use ktopo::entity::BodyId;
use ktopo::profile::PlanarProfile;
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::materialize;
use crate::brep::Brep;
use crate::check::check_brep;
use crate::extract::extract_solid;

/// Topology counts `(faces, edges, vertices)` of a committed body.
pub(crate) fn counts(store: &Store, body: BodyId) -> (usize, usize, usize) {
    (
        store.faces_of_body(body).unwrap().len(),
        store.edges_of_body(body).unwrap().len(),
        store.vertices_of_body(body).unwrap().len(),
    )
}

/// Materialize `brep` into `store` and Full-commit at `requirement`; return
/// the new bodies and their Full reports.
pub(crate) fn commit(
    store: &mut Store,
    brep: &Brep,
    requirement: FullCommitRequirement,
) -> (Vec<BodyId>, Vec<CheckReport>) {
    let mut transaction = store.transaction().unwrap();
    let bodies = materialize(&mut transaction, brep, Tolerances::default()).unwrap();
    for body in &bodies {
        let report = check_body_report(transaction.store(), *body, CheckLevel::Fast).unwrap();
        assert!(report.faults.is_empty(), "Fast faults: {:?}", report.faults);
    }
    let decision = transaction.commit_full(&bodies, requirement).unwrap();
    let reports = decision
        .checks()
        .iter()
        .map(|check| check.report().clone())
        .collect();
    assert!(decision.is_committed(), "Full commit rejected: {reports:?}");
    (bodies, reports)
}

/// Fast check must be clean.
pub(crate) fn assert_fast_clean(store: &Store, body: BodyId) {
    let report = check_body_report(store, body, CheckLevel::Fast).unwrap();
    assert_eq!(report.outcome(), CheckOutcome::Valid, "{report:?}");
}

/// Certified `(volume, area)` enclosures, `None` when refused.
pub(crate) fn certified(store: &Store, body: BodyId) -> Option<((f64, f64), (f64, f64))> {
    let session = SessionPolicy::v1();
    let context = OperationContext::new(&session, Tolerances::default())
        .unwrap()
        .with_family_budget_defaults(BodyPropertiesBudgetProfile::v1_defaults());
    let mut scope = OperationScope::new(&context);
    match certify_body_properties_in_scope(store, body, &mut scope).unwrap() {
        BodyPropertiesOutcome::Certified { properties, .. } => Some((
            (properties.volume().lower(), properties.volume().upper()),
            (
                properties.surface_area().lower(),
                properties.surface_area().upper(),
            ),
        )),
        BodyPropertiesOutcome::Refused { .. } => None,
    }
}

/// Signed volume of the body tessellation at chord tolerance `chord`.
pub(crate) fn mesh_volume(store: &Store, body: BodyId, chord: f64) -> f64 {
    let options = TessOptions {
        chord_tol: chord,
        max_edge_len: None,
    };
    let session = SessionPolicy::v1();
    let context = OperationContext::new(&session, Tolerances::default()).unwrap();
    let mesh = ktopo::btess::tessellate_body_with_context(store, body, &options, &context)
        .unwrap()
        .into_result()
        .unwrap();
    ktopo::btess::signed_volume(&mesh)
}

/// Sorted, deduplicated gap kinds of a Full report.
pub(crate) fn gap_kinds(report: &CheckReport) -> Vec<VerificationGapKind> {
    let mut kinds: Vec<VerificationGapKind> = Vec::new();
    for gap in &report.gaps {
        if !kinds.contains(&gap.kind) {
            kinds.push(gap.kind);
        }
    }
    kinds.sort_by_key(|kind| format!("{kind:?}"));
    kinds
}

fn overlaps(a: (f64, f64), b: (f64, f64)) -> bool {
    a.0 <= b.1 && b.0 <= a.1
}

/// Round trip one committed oracle body and compare it with the copy.
pub(crate) fn round_trip(store: &mut Store, original: BodyId) -> BodyId {
    let brep = extract_solid(store, original).unwrap();
    check_brep(&brep, Tolerances::default()).unwrap();
    let original_report = check_body_report(store, original, CheckLevel::Full).unwrap();
    let requirement = if original_report.outcome() == CheckOutcome::Valid {
        FullCommitRequirement::RequireValid
    } else {
        FullCommitRequirement::AllowIndeterminate
    };
    let (bodies, _) = commit(store, &brep, requirement);
    let [copy] = bodies[..] else {
        panic!("one solid must give one body: {bodies:?}")
    };
    assert_eq!(counts(store, copy), counts(store, original));
    assert_fast_clean(store, copy);
    if original_report.outcome() == CheckOutcome::Valid {
        let (Some((v0, a0)), Some((v1, a1))) = (certified(store, original), certified(store, copy))
        else {
            panic!("Full-valid original and copy must both certify properties")
        };
        assert!(overlaps(v0, v1), "volume {v0:?} vs {v1:?}");
        assert!(overlaps(a0, a1), "area {a0:?} vs {a1:?}");
    }
    copy
}

fn world_at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn profile(points: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> PlanarProfile {
    let outer: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let holes: Vec<Vec<Point2>> = holes
        .iter()
        .map(|hole| hole.iter().map(|&(x, y)| Point2::new(x, y)).collect())
        .collect();
    let hole_refs: Vec<&[Point2]> = holes.iter().map(Vec::as_slice).collect();
    PlanarProfile::from_polygon_with_holes(world_at(0.5, -0.25, 1.0), &outer, &hole_refs).unwrap()
}

#[test]
fn ktopo_primitives_round_trip_through_the_neutral_form() {
    let mut store = Store::new();
    let block = ktopo::make::block(&mut store, &world_at(1.0, 2.0, 3.0), [2.0, 3.0, 4.0]).unwrap();
    let cylinder = ktopo::make::cylinder(&mut store, &world_at(-1.0, 0.0, 0.5), 1.5, 2.0).unwrap();
    let convex = ktopo::make::extrude_profile(
        &mut store,
        &profile(
            &[(0.0, 0.0), (3.0, 0.0), (4.0, 2.0), (1.0, 3.0), (-1.0, 1.0)],
            &[],
        ),
        1.25,
    )
    .unwrap();
    let ell = ktopo::make::extrude_profile(
        &mut store,
        &profile(
            &[
                (0.0, 0.0),
                (3.0, 0.0),
                (3.0, 1.0),
                (1.0, 1.0),
                (1.0, 2.0),
                (0.0, 2.0),
            ],
            &[],
        ),
        0.75,
    )
    .unwrap();
    let holed = ktopo::make::extrude_profile(
        &mut store,
        &profile(
            &[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)],
            &[
                &[(1.0, 1.0), (2.0, 1.0), (2.0, 3.0), (1.0, 3.0)],
                &[(3.0, 1.0), (5.0, 1.0), (4.0, 3.0)],
            ],
        ),
        0.5,
    )
    .unwrap();
    for (original, expected) in [
        (block, (6, 12, 8)),
        (cylinder, (3, 2, 0)),
        (convex, (7, 15, 10)),
        (ell, (8, 18, 12)),
        (holed, (13, 33, 22)),
    ] {
        assert_eq!(counts(&store, original), expected);
        round_trip(&mut store, original);
    }
}

#[test]
fn materialized_copies_extract_again_with_the_same_counts() {
    let mut store = Store::new();
    let block = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let copy = round_trip(&mut store, block);
    // Plane/Plane edges of the copy are verified intersection descriptors.
    let again = round_trip(&mut store, copy);
    assert_eq!(counts(&store, again), (6, 12, 8));
}

#[test]
fn cavities_and_multiple_solids_materialize_as_regions_and_bodies() {
    use crate::check::tests::{merge, reversed};
    let frame = Frame::world();
    let outer = crate::build::block(&frame, [4.0, 4.0, 4.0]).unwrap();
    let inner = reversed(&crate::build::block(&frame, [1.0, 2.0, 1.0]).unwrap());
    let mut hollow = merge(&outer, &inner);
    let cavity = hollow.solids.pop().unwrap().outer;
    hollow.solids[0].cavities.push(cavity);
    check_brep(&hollow, Tolerances::default()).unwrap();

    let mut store = Store::new();
    let (bodies, reports) = commit(
        &mut store,
        &hollow,
        FullCommitRequirement::AllowIndeterminate,
    );
    let [body] = bodies[..] else {
        panic!("one solid with a cavity is one body: {bodies:?}")
    };
    assert_fast_clean(&store, body);
    assert_eq!(counts(&store, body), (12, 24, 16));
    assert_eq!(
        (reports[0].outcome(), gap_kinds(&reports[0])),
        (CheckOutcome::Valid, Vec::new())
    );
    let mesh = mesh_volume(&store, body, 1.0e-2);
    assert!((mesh - 62.0).abs() <= 1.0e-9, "{mesh}");
    let again = extract_solid(&store, body).unwrap();
    assert_eq!(again.solids.len(), 1);
    assert_eq!(again.solids[0].cavities.len(), 1);
    assert_eq!(again.solids[0].cavities[0].faces.len(), 6);

    let twins = merge(
        &crate::build::block(&world_at(-3.0, 0.0, 0.0), [1.0, 1.0, 1.0]).unwrap(),
        &crate::build::block(&world_at(3.0, 0.0, 0.0), [1.0, 1.0, 1.0]).unwrap(),
    );
    let (bodies, _) = commit(&mut store, &twins, FullCommitRequirement::RequireValid);
    assert_eq!(bodies.len(), 2);
    for body in bodies {
        assert_eq!(counts(&store, body), (6, 12, 8));
        let ((lo, hi), _) = certified(&store, body).unwrap();
        assert!(lo <= 1.0 && 1.0 <= hi);
    }
}

#[test]
fn lineage_is_recorded_as_derivation_split_and_merge() {
    use ktopo::entity::EntityRef;
    use ktopo::transaction::LineageEvent;
    let mut store = Store::new();
    let source = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let source_faces = store.faces_of_body(source).unwrap();

    // Extracted sources become one derived-from event per face and edge.
    let brep = extract_solid(&store, source).unwrap();
    let mut transaction = store.transaction().unwrap();
    let bodies = materialize(&mut transaction, &brep, Tolerances::default()).unwrap();
    let journal = transaction.commit_checked(&bodies).unwrap();
    let derived = |kind: fn(&EntityRef) -> bool| {
        journal
            .lineage()
            .iter()
            .filter(
                |event| matches!(event, LineageEvent::DerivedFrom { source, .. } if kind(source)),
            )
            .count()
    };
    assert_eq!(derived(|r| matches!(r, EntityRef::Face(_))), 6);
    assert_eq!(derived(|r| matches!(r, EntityRef::Edge(_))), 12);

    // Two faces naming one source are an ordered split; two sources merge.
    let mut brep = crate::build::block(&Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    brep.faces[0].sources = vec![source_faces[0]];
    brep.faces[1].sources = vec![source_faces[0]];
    brep.faces[2].sources = vec![source_faces[1], source_faces[2]];
    let mut transaction = store.transaction().unwrap();
    let bodies = materialize(&mut transaction, &brep, Tolerances::default()).unwrap();
    let journal = transaction.commit_checked(&bodies).unwrap();
    let faces = store.faces_of_body(bodies[0]).unwrap();
    let splits: Vec<_> = journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::Split { source, pieces } => Some((*source, pieces.len())),
            _ => None,
        })
        .collect();
    assert_eq!(splits, vec![(EntityRef::Face(source_faces[0]), 2)]);
    let merges: Vec<_> = journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::Merge { sources, result } => Some((sources.clone(), *result)),
            _ => None,
        })
        .collect();
    assert_eq!(merges.len(), 1);
    assert_eq!(
        merges[0].0,
        vec![
            EntityRef::Face(source_faces[1]),
            EntityRef::Face(source_faces[2])
        ]
    );
    assert!(
        faces
            .iter()
            .any(|face| merges[0].1 == EntityRef::Face(*face))
    );

    brep.faces[2].sources.push(source_faces[3]);
    let mut transaction = store.transaction().unwrap();
    assert!(matches!(
        materialize(&mut transaction, &brep, Tolerances::default()),
        Err(super::MaterializeError::FaceLineage(crate::brep::FaceIx(2)))
    ));
    transaction.rollback().unwrap();
}

/// A full band whose circles are each split into two arcs: valid neutral
/// form, but its bounded loops wind around the axis and need a seam.
#[test]
fn winding_bounded_loops_on_a_band_are_refused() {
    use crate::brep::{
        BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
        CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
    };
    use core::f64::consts::PI;
    use kgeom::curve::Circle;
    use kgeom::surface::{Cylinder, Plane};
    use ktopo::entity::Sense::{Forward, Reversed};
    let bottom = Frame::world();
    let top = bottom.with_origin(Point3::new(0.0, 0.0, 1.0));
    let vertex = |x: f64, z: f64| BrepVertex {
        point: Point3::new(x, 0.0, z),
        source: None,
    };
    let arc = |curve: usize, lo: f64, a: usize, b: usize| BrepEdge {
        curve: CurveIx(curve),
        span: EdgeSpan::Bounded {
            range: (lo, lo + PI),
            vertices: [VertexIx(a), VertexIx(b)],
        },
        sources: Vec::new(),
    };
    let uses = |list: &[(usize, ktopo::entity::Sense)]| BrepLoop {
        uses: list
            .iter()
            .map(|&(edge, sense)| EdgeUse {
                edge: EdgeIx(edge),
                sense,
            })
            .collect(),
    };
    let face = |surface: usize, sense, loops| BrepFace {
        surface: SurfaceIx(surface),
        sense,
        loops,
        sources: Vec::new(),
    };
    let brep = Brep {
        surfaces: vec![
            BrepSurface::Plane(Plane::new(bottom)),
            BrepSurface::Plane(Plane::new(top)),
            BrepSurface::Cylinder(Cylinder::new(bottom, 1.0).unwrap()),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(bottom, 1.0).unwrap()),
            BrepCurve::Circle(Circle::new(top, 1.0).unwrap()),
        ],
        vertices: vec![
            vertex(1.0, 0.0),
            vertex(-1.0, 0.0),
            vertex(1.0, 1.0),
            vertex(-1.0, 1.0),
        ],
        edges: vec![
            arc(0, 0.0, 0, 1),
            arc(0, PI, 1, 0),
            arc(1, 0.0, 2, 3),
            arc(1, PI, 3, 2),
        ],
        faces: vec![
            face(0, Reversed, vec![uses(&[(0, Reversed), (1, Reversed)])]),
            face(1, Forward, vec![uses(&[(2, Forward), (3, Forward)])]),
            face(
                2,
                Forward,
                vec![
                    uses(&[(0, Forward), (1, Forward)]),
                    uses(&[(3, Reversed), (2, Reversed)]),
                ],
            ),
        ],
        solids: vec![BrepSolid {
            outer: BrepShell {
                faces: vec![FaceIx(0), FaceIx(1), FaceIx(2)],
            },
            cavities: Vec::new(),
        }],
    };
    check_brep(&brep, Tolerances::default()).unwrap();
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    assert!(matches!(
        materialize(&mut transaction, &brep, Tolerances::default()),
        Err(super::MaterializeError::WindingLoop {
            face: FaceIx(2),
            loop_index: 0
        })
    ));
    transaction.rollback().unwrap();
}
