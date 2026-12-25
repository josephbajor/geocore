use kcore::error::Error;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3};
use kgraph::OffsetSurfaceDescriptor;

use crate::check::{CheckLevel, CheckOutcome, check_body_report};
use crate::entity::{Body, BodyId, Edge, EntityRef, Face, Fin, Loop, Region, Shell, Vertex};
use crate::make;
use crate::profile::PlanarProfile;
use crate::store::Store;
use crate::transaction::LineageEvent;

/// Live entity counts: topology kinds, then points, curves, surfaces, pcurves.
fn census(store: &Store) -> [usize; 12] {
    [
        store.count::<Body>(),
        store.count::<Region>(),
        store.count::<Shell>(),
        store.count::<Face>(),
        store.count::<Loop>(),
        store.count::<Fin>(),
        store.count::<Edge>(),
        store.count::<Vertex>(),
        store.count::<Point3>(),
        store.geometry().curve_count(),
        store.geometry().surface_count(),
        store.geometry().curve2d_count(),
    ]
}

fn full_valid(store: &Store, body: BodyId) -> bool {
    check_body_report(store, body, CheckLevel::Full)
        .unwrap()
        .outcome()
        == CheckOutcome::Valid
}

fn plate_with_holes(store: &mut Store) -> BodyId {
    let outer = [
        Point2::new(-4.0, -3.0),
        Point2::new(4.0, -3.0),
        Point2::new(4.0, 3.0),
        Point2::new(-4.0, 3.0),
    ];
    let hole = |x: f64| {
        vec![
            Point2::new(x - 1.0, -1.0),
            Point2::new(x + 1.0, -1.0),
            Point2::new(x + 1.0, 1.0),
            Point2::new(x - 1.0, 1.0),
        ]
    };
    let (left, right) = (hole(-2.0), hole(2.0));
    let profile =
        PlanarProfile::from_polygon_with_holes(Frame::world(), &outer, &[&left, &right]).unwrap();
    make::extrude_profile(store, &profile, 1.5).unwrap()
}

#[test]
fn deleting_the_only_body_empties_topology_and_geometry() {
    type Maker = fn(&mut Store) -> BodyId;
    let makers: [Maker; 3] = [
        |store| make::block(store, &Frame::world(), [3.0, 2.0, 1.0]).unwrap(),
        |store| make::cylinder(store, &Frame::world(), 1.25, 3.0).unwrap(),
        plate_with_holes,
    ];
    for make_body in makers {
        let mut store = Store::new();
        let body = make_body(&mut store);
        let before = census(&store);
        // A finite cylinder has ring edges and therefore no vertices.
        assert!(before[..7].iter().all(|count| *count > 0), "{before:?}");
        assert!(before[9..].iter().all(|count| *count > 0), "{before:?}");

        let mut transaction = store.transaction().unwrap();
        let deleted = transaction.delete_body(body).unwrap();
        assert_eq!(
            [
                deleted.faces.len(),
                deleted.edges.len(),
                deleted.vertices.len(),
                deleted.points.len(),
                deleted.curves.len(),
                deleted.surfaces.len(),
                deleted.pcurves.len(),
            ],
            [
                before[3], before[6], before[7], before[8], before[9], before[10], before[11]
            ]
        );
        let journal = transaction.commit_checked(&[]).unwrap();
        assert_eq!(census(&store), [0; 12]);
        assert!(!store.contains(body));
        assert_eq!(
            journal.lineage(),
            &[LineageEvent::Deleted {
                entity: EntityRef::Body(body)
            }]
        );
    }
}

#[test]
fn deleting_one_body_leaves_the_others_bit_identical_and_valid() {
    let mut store = Store::new();
    let keep_a = make::block(&mut store, &Frame::world(), [3.0, 2.0, 1.0]).unwrap();
    let alone = census(&store);
    let doomed = plate_with_holes(&mut store);
    let keep_b = make::cylinder(
        &mut store,
        &Frame::world().with_origin(Point3::new(10.0, 0.0, 0.0)),
        1.0,
        2.0,
    )
    .unwrap();
    let with_all = census(&store);
    let faces_a = store.faces_of_body(keep_a).unwrap();
    let positions_a: Vec<Point3> = store
        .vertices_of_body(keep_a)
        .unwrap()
        .into_iter()
        .map(|vertex| store.vertex_position(vertex).unwrap())
        .collect();

    let mut transaction = store.transaction().unwrap();
    transaction.delete_body(doomed).unwrap();
    transaction.commit_checked(&[]).unwrap();

    let mut solo = Store::new();
    make::cylinder(
        &mut solo,
        &Frame::world().with_origin(Point3::new(10.0, 0.0, 0.0)),
        1.0,
        2.0,
    )
    .unwrap();
    let cylinder_alone = census(&solo);
    let expected: Vec<usize> = alone
        .iter()
        .zip(cylinder_alone)
        .map(|(a, b)| a + b)
        .collect();
    assert_eq!(census(&store).to_vec(), expected);
    assert_ne!(census(&store), with_all);

    assert!(!store.contains(doomed));
    assert!(full_valid(&store, keep_a));
    assert!(full_valid(&store, keep_b));
    assert_eq!(store.faces_of_body(keep_a).unwrap(), faces_a);
    let positions_after: Vec<Point3> = store
        .vertices_of_body(keep_a)
        .unwrap()
        .into_iter()
        .map(|vertex| store.vertex_position(vertex).unwrap())
        .collect();
    assert_eq!(positions_after, positions_a);
}

#[test]
fn rollback_restores_the_deleted_body() {
    let mut store = Store::new();
    let body = plate_with_holes(&mut store);
    let before = census(&store);
    {
        let mut transaction = store.transaction().unwrap();
        transaction.delete_body(body).unwrap();
        assert_eq!(census(transaction.store()), [0; 12]);
        transaction.rollback().unwrap();
    }
    assert_eq!(census(&store), before);
    assert!(full_valid(&store, body));
    {
        // Dropping an unfinished transaction rolls back as well.
        let mut transaction = store.transaction().unwrap();
        transaction.delete_body(body).unwrap();
    }
    assert_eq!(census(&store), before);
    assert!(full_valid(&store, body));
}

#[test]
fn stale_and_repeated_deletions_are_refused_without_mutation() {
    let mut store = Store::new();
    let body = make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let survivor = make::block(
        &mut store,
        &Frame::world().with_origin(Point3::new(5.0, 0.0, 0.0)),
        [1.0, 1.0, 1.0],
    )
    .unwrap();
    let mut transaction = store.transaction().unwrap();
    transaction.delete_body(body).unwrap();
    let after_first = census(transaction.store());
    assert!(matches!(
        transaction.delete_body(body),
        Err(Error::StaleHandle)
    ));
    assert_eq!(census(transaction.store()), after_first);
    let journal = transaction.commit_checked(&[]).unwrap();
    assert_eq!(journal.lineage().len(), 1);
    assert!(full_valid(&store, survivor));
}

#[test]
fn geometry_with_an_outside_dependent_is_retained() {
    let mut store = Store::new();
    let body = make::block(&mut store, &Frame::world(), [2.0, 2.0, 2.0]).unwrap();
    let basis = store
        .get(store.faces_of_body(body).unwrap()[0])
        .unwrap()
        .surface;
    let surfaces_before = store.geometry().surface_count();
    let mut transaction = store.transaction().unwrap();
    let offset = transaction
        .assembly()
        .insert_surface(OffsetSurfaceDescriptor::new(basis, 0.25).into())
        .unwrap();
    let deleted = transaction.delete_body(body).unwrap();
    transaction.commit_checked(&[]).unwrap();

    // Five face surfaces go; the offset basis and its dependent stay.
    assert_eq!(deleted.surfaces.len(), surfaces_before - 1);
    assert!(!deleted.surfaces.contains(&basis));
    assert!(store.surface(basis).is_ok());
    assert!(store.surface(offset).is_ok());
    assert_eq!(store.geometry().surface_count(), 2);
    assert_eq!(store.count::<Face>(), 0);
}

#[test]
fn a_body_created_and_deleted_in_one_transaction_leaves_no_trace() {
    let mut store = Store::new();
    let keep = make::block(&mut store, &Frame::world(), [1.0, 2.0, 3.0]).unwrap();
    let before = census(&store);
    let mut transaction = store.transaction().unwrap();
    let copy = transaction
        .copy_body_rigid(
            keep,
            Frame::world().with_origin(Point3::new(0.0, 0.0, 10.0)),
        )
        .unwrap();
    transaction.delete_body(copy).unwrap();
    transaction.commit_checked(&[]).unwrap();
    assert_eq!(census(&store), before);
    assert!(full_valid(&store, keep));
}

#[test]
fn deletion_order_and_report_are_deterministic() {
    let run = || {
        let mut store = Store::new();
        let body = plate_with_holes(&mut store);
        let mut transaction = store.transaction().unwrap();
        let deleted = transaction.delete_body(body).unwrap();
        let journal = transaction.commit_checked(&[]).unwrap();
        (deleted, journal)
    };
    let (first, first_journal) = run();
    let (second, second_journal) = run();
    assert_eq!(first, second);
    assert_eq!(first_journal, second_journal);
}

/// Two blocks whose bottom faces lie on one shared surface node.
fn sharing_blocks(store: &mut Store) -> [BodyId; 2] {
    let first = make::block(store, &Frame::world(), [2.0, 2.0, 2.0]).unwrap();
    let second = make::block(store, &Frame::world(), [2.0, 2.0, 2.0]).unwrap();
    let faces = |body| store.faces_of_body(body).unwrap()[0];
    let (from, onto) = (faces(first), faces(second));
    let shared = store.get(from).unwrap().surface;
    let mut transaction = store.transaction().unwrap();
    let mut assembly = transaction.assembly();
    let own = core::mem::replace(&mut assembly.get_mut(onto).unwrap().surface, shared);
    assembly.remove_surface(own).unwrap();
    transaction.commit_checked(&[first, second]).unwrap();
    [first, second]
}

#[test]
fn a_batch_deletes_what_one_deletion_after_another_does() {
    let build = || {
        let mut store = Store::new();
        let plate = plate_with_holes(&mut store);
        let keep = make::block(&mut store, &Frame::world(), [1.0, 2.0, 3.0]).unwrap();
        let [first, second] = sharing_blocks(&mut store);
        (store, keep, [second, plate, first])
    };
    let (mut turns, _, doomed) = build();
    let mut one_by_one = Vec::new();
    for body in doomed {
        let mut transaction = turns.transaction().unwrap();
        one_by_one.push(transaction.delete_body(body).unwrap());
        transaction.commit_checked(&[]).unwrap();
    }
    // The shared surface went with the second of its two bodies.
    assert_eq!(one_by_one[0].surfaces.len(), 5);
    assert_eq!(one_by_one[2].surfaces.len(), 6);

    let (mut store, keep, doomed) = build();
    let mut transaction = store.transaction().unwrap();
    let gone = transaction.copy_body_rigid(keep, Frame::world()).unwrap();
    transaction.delete_body(gone).unwrap();
    let before = census(transaction.store());
    for refused in [[doomed[0], doomed[0]], [doomed[0], gone]] {
        assert!(matches!(
            transaction.delete_bodies(&refused),
            Err(Error::StaleHandle)
        ));
        assert_eq!(census(transaction.store()), before);
    }
    assert_eq!(transaction.delete_bodies(&doomed).unwrap(), one_by_one);
    let journal = transaction.commit_checked(&[]).unwrap();
    let gone = doomed.map(|body| LineageEvent::Deleted {
        entity: EntityRef::Body(body),
    });
    assert!(journal.lineage().ends_with(&gone));
    assert_eq!(census(&store), census(&turns));
    assert!(full_valid(&store, keep));
}
