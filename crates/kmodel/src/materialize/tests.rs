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

    // Three sources are beyond the certified tier's binary lineage; the
    // general tier records them as one faithful merge.
    brep.faces[2].sources.push(source_faces[3]);
    let mut transaction = store.transaction().unwrap();
    let lowered =
        super::materialize_with_report(&mut transaction, &brep, Tolerances::default()).unwrap();
    assert_eq!(lowered[0].tier, super::LoweringTier::General);
    let journal = transaction.commit_checked(&[lowered[0].body]).unwrap();
    let merges: Vec<usize> = journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::Merge { sources, .. } => Some(sources.len()),
            _ => None,
        })
        .collect();
    assert_eq!(merges, vec![3]);
}

/// Neutral `(faces, edges, vertices)` of one solid.
pub(crate) fn solid_counts(brep: &Brep, solid: usize) -> (usize, usize, usize) {
    let solid = &brep.solids[solid];
    let mut edges = Vec::new();
    let mut faces = 0;
    for shell in core::iter::once(&solid.outer).chain(&solid.cavities) {
        faces += shell.faces.len();
        for face in &shell.faces {
            for use_ in brep.faces[face.0].loops.iter().flat_map(|l| &l.uses) {
                edges.push(use_.edge);
            }
        }
    }
    edges.sort();
    edges.dedup();
    let mut vertices: Vec<_> = edges
        .iter()
        .filter_map(|edge| match brep.edges[edge.0].span {
            crate::brep::EdgeSpan::Bounded { vertices, .. } => Some(vertices),
            crate::brep::EdgeSpan::Ring => None,
        })
        .flatten()
        .collect();
    vertices.sort();
    vertices.dedup();
    (faces, edges.len(), vertices.len())
}

/// Closed-form expectation for one solid of a form under the oracle.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Expect {
    /// Exact enclosed volume.
    pub(crate) volume: f64,
    /// Total area of curved faces; bounds the inscribed-chord volume loss.
    pub(crate) curved_area: f64,
}

/// What the oracle measured for one body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Measured {
    pub(crate) tier: super::LoweringTier,
    pub(crate) full: CheckOutcome,
}

/// Faces, sorted vertex positions, and `(planes, cylinders)` of one solid.
fn solid_geometry(brep: &Brep, solid: usize) -> (Vec<[f64; 3]>, (usize, usize)) {
    let solid = &brep.solids[solid];
    let faces: Vec<_> = core::iter::once(&solid.outer)
        .chain(&solid.cavities)
        .flat_map(|shell| shell.faces.iter().copied())
        .collect();
    let mut vertices: Vec<_> = faces
        .iter()
        .flat_map(|face| brep.faces[face.0].loops.iter().flat_map(|l| &l.uses))
        .filter_map(|use_| match brep.edges[use_.edge.0].span {
            crate::brep::EdgeSpan::Bounded { vertices, .. } => Some(vertices),
            crate::brep::EdgeSpan::Ring => None,
        })
        .flatten()
        .collect();
    vertices.sort();
    vertices.dedup();
    let mut points: Vec<[f64; 3]> = vertices
        .iter()
        .map(|v| brep.vertices[v.0].point.to_array())
        .collect();
    points.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let planes = faces
        .iter()
        .filter(|f| {
            matches!(
                brep.surfaces[brep.faces[f.0].surface.0],
                crate::brep::BrepSurface::Plane(_)
            )
        })
        .count();
    (points, (planes, faces.len() - planes))
}

/// The independent oracle battery: Fast-clean bodies, an
/// `AllowIndeterminate` Full commit, watertight tessellation converging to
/// the closed-form volume, extraction reproducing counts and geometry, and
/// an X_T round trip to a Fast-valid body with the same counts.
pub(crate) fn oracle(brep: &Brep, expect: &[Expect]) -> Vec<Measured> {
    oracle_with(brep, expect, true)
}

/// [`oracle`] with the tessellation and X_T legs optional (for wide sweeps).
pub(crate) fn oracle_with(brep: &Brep, expect: &[Expect], exchange: bool) -> Vec<Measured> {
    assert_eq!(brep.solids.len(), expect.len());
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let lowered = super::materialize_with_report(&mut transaction, brep, Tolerances::default())
        .unwrap_or_else(|error| panic!("materialize refused: {error:?}"));
    let bodies: Vec<BodyId> = lowered.iter().map(|l| l.body).collect();
    for body in &bodies {
        let report = check_body_report(transaction.store(), *body, CheckLevel::Fast).unwrap();
        assert!(report.faults.is_empty(), "Fast faults: {:?}", report.faults);
    }
    let decision = transaction
        .commit_full(&bodies, FullCommitRequirement::AllowIndeterminate)
        .unwrap();
    assert!(
        decision.is_committed(),
        "Full commit rejected: {decision:?}"
    );
    let outcomes: Vec<CheckOutcome> = bodies
        .iter()
        .map(|body| {
            decision
                .checks()
                .iter()
                .find(|check| check.body() == *body)
                .map_or(CheckOutcome::Valid, |check| check.report().outcome())
        })
        .collect();
    for (index, body) in bodies.iter().enumerate() {
        assert_eq!(counts(&store, *body), solid_counts(brep, index));
        let again = extract_solid(&store, *body).unwrap();
        assert_eq!(solid_counts(&again, 0), solid_counts(brep, index));
        assert_eq!(solid_geometry(&again, 0), solid_geometry(brep, index));
        assert_eq!(
            again.solids[0].cavities.len(),
            brep.solids[index].cavities.len()
        );
        if !exchange {
            continue;
        }
        let Expect {
            volume,
            curved_area,
        } = expect[index];
        let mut errors = Vec::new();
        for chord in [2.0e-2, 5.0e-3] {
            let mesh = mesh(&store, *body, chord);
            let problems = ktopo::btess::check_watertight(&mesh);
            assert!(problems.is_empty(), "mesh not watertight: {problems:?}");
            let error = (ktopo::btess::signed_volume(&mesh) - volume).abs();
            let bound = chord * curved_area + 1.0e-9 * volume.abs().max(1.0);
            assert!(
                error <= bound,
                "mesh volume error {error} > {bound} at {chord}"
            );
            errors.push(error);
        }
        assert!(errors[1] <= errors[0] + 1.0e-9 * volume.abs().max(1.0));
        let text = kxt::export_text(&store, *body).unwrap();
        let mut imported = Store::new();
        let reconstruction = kxt::import(text.as_bytes(), &mut imported)
            .unwrap_or_else(|error| panic!("X_T re-import failed: {error:?}"));
        let [copy] = reconstruction.bodies[..] else {
            panic!("X_T must carry one body")
        };
        assert_fast_clean(&imported, copy);
        assert_eq!(counts(&imported, copy), counts(&store, *body));
    }
    lowered
        .iter()
        .zip(outcomes)
        .map(|(lowered, full)| Measured {
            tier: lowered.tier,
            full,
        })
        .collect()
}

/// Body tessellation at chord tolerance `chord`.
pub(crate) fn mesh(store: &Store, body: BodyId, chord: f64) -> ktopo::btess::BodyMesh {
    let options = TessOptions {
        chord_tol: chord,
        max_edge_len: None,
    };
    let session = SessionPolicy::v1();
    let context = OperationContext::new(&session, Tolerances::default()).unwrap();
    ktopo::btess::tessellate_body_with_context(store, body, &options, &context)
        .unwrap()
        .into_result()
        .unwrap_or_else(|error| panic!("tessellation failed: {error:?}"))
}

/// Deterministic linear congruential generator for seeded sweeps.
pub(crate) struct Lcg(pub(crate) u64);

impl Lcg {
    /// Next value in `[0, 1)`.
    pub(crate) fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Next value in `[lo, hi)`.
    pub(crate) fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }

    /// A generic rigid frame: uniform random rotation (unit quaternion)
    /// and an offset origin; axis-aligned draws are rejected.
    pub(crate) fn frame(&mut self) -> Frame {
        loop {
            let q = [
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
            ];
            let norm = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
            if !(0.2..=1.0).contains(&norm) {
                continue;
            }
            let [w, x, y, z] = q.map(|c| c / norm);
            let axis_x = Vec3::new(
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            );
            let axis_z = Vec3::new(
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            );
            let generic = [axis_x, axis_z]
                .iter()
                .all(|v| v.to_array().iter().all(|c| c.abs() > 0.05));
            if !generic {
                continue;
            }
            let origin = Point3::new(
                self.range(-5.0, 5.0),
                self.range(-5.0, 5.0),
                self.range(-5.0, 5.0),
            );
            return Frame::new(origin, axis_z, axis_x).unwrap();
        }
    }
}
