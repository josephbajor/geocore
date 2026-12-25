//! Lineage of any arity, vertex lineage, and the assembly lineage seam.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use ktopo::entity::EntityRef;
use ktopo::store::Store;
use ktopo::transaction::{Journal, LineageEvent};

use super::{LoweringTier, materialize_with_report};
use crate::brep::{Brep, EdgeSpan};
use crate::build::{block, cylinder};

fn lower(
    store: &mut Store,
    brep: &Brep,
) -> (Journal, Vec<EntityRef>, Vec<EntityRef>, LoweringTier) {
    let mut transaction = store.transaction().unwrap();
    let lowered = materialize_with_report(&mut transaction, brep, Tolerances::default()).unwrap();
    let body = lowered[0].body;
    let tier = lowered[0].tier;
    let journal = transaction.commit_checked(&[body]).unwrap();
    let faces = store.faces_of_body(body).unwrap();
    let edges = store.edges_of_body(body).unwrap();
    (
        journal,
        faces.into_iter().map(EntityRef::Face).collect(),
        edges.into_iter().map(EntityRef::Edge).collect(),
        tier,
    )
}

fn splits(journal: &Journal) -> Vec<(EntityRef, Vec<EntityRef>)> {
    journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::Split { source, pieces } => Some((*source, pieces.clone())),
            _ => None,
        })
        .collect()
}

fn merges(journal: &Journal) -> Vec<(Vec<EntityRef>, EntityRef)> {
    journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::Merge { sources, result } => Some((sources.clone(), *result)),
            _ => None,
        })
        .collect()
}

#[test]
fn a_face_and_an_edge_split_into_three_pieces_and_vertices_derive() {
    let mut store = Store::new();
    let source = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let source_faces = store.faces_of_body(source).unwrap();
    let source_edges = store.edges_of_body(source).unwrap();
    let source_vertices = store.vertices_of_body(source).unwrap();

    let mut brep = block(&Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    for face in &mut brep.faces[..3] {
        face.sources = vec![source_faces[4]];
    }
    for edge in &mut brep.edges[2..5] {
        edge.sources = vec![source_edges[7]];
    }
    for (vertex, source) in brep.vertices.iter_mut().zip(&source_vertices) {
        vertex.source = Some(*source);
    }
    let (journal, faces, edges, tier) = lower(&mut store, &brep);
    assert_eq!(tier, LoweringTier::General);
    let recorded = splits(&journal);
    assert_eq!(recorded.len(), 2);
    assert_eq!(recorded[0].0, EntityRef::Face(source_faces[4]));
    assert_eq!(recorded[1].0, EntityRef::Edge(source_edges[7]));
    for ((_, pieces), owned) in recorded.iter().zip([&faces, &edges]) {
        assert_eq!(pieces.len(), 3);
        assert!(pieces.iter().all(|piece| owned.contains(piece)));
        assert!(pieces[0] != pieces[1] && pieces[1] != pieces[2] && pieces[0] != pieces[2]);
    }
    let vertex_events = journal
        .lineage()
        .iter()
        .filter(|event| {
            matches!(
                event,
                LineageEvent::DerivedFrom {
                    source: EntityRef::Vertex(_),
                    derived: EntityRef::Vertex(_)
                }
            )
        })
        .count();
    assert_eq!(vertex_events, source_vertices.len());
}

#[test]
fn a_face_and_a_ring_edge_merge_three_sources() {
    let mut store = Store::new();
    let source = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let source_faces = store.faces_of_body(source).unwrap();
    let source_edges = store.edges_of_body(source).unwrap();

    let mut brep = cylinder(&Frame::world(), 1.0, 2.0).unwrap();
    brep.faces[1].sources = source_faces[..3].to_vec();
    let ring = brep
        .edges
        .iter()
        .position(|edge| matches!(edge.span, EdgeSpan::Ring))
        .unwrap();
    brep.edges[ring].sources = source_edges[3..6].to_vec();
    let (journal, faces, edges, tier) = lower(&mut store, &brep);
    assert_eq!(tier, LoweringTier::General);
    assert_eq!(
        merges(&journal),
        vec![
            (
                source_faces[..3]
                    .iter()
                    .copied()
                    .map(EntityRef::Face)
                    .collect(),
                faces[1]
            ),
            (
                source_edges[3..6]
                    .iter()
                    .copied()
                    .map(EntityRef::Edge)
                    .collect(),
                edges[ring]
            ),
        ]
    );
}

#[test]
fn bounded_edges_with_several_sources_derive_from_each() {
    let mut store = Store::new();
    let source = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let source_edges = store.edges_of_body(source).unwrap();
    let mut brep = block(&Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    brep.edges[0].sources = source_edges[..3].to_vec();
    let (journal, _, edges, _) = lower(&mut store, &brep);
    let sources: Vec<EntityRef> = source_edges[..3]
        .iter()
        .copied()
        .map(EntityRef::Edge)
        .collect();
    let derived: Vec<(EntityRef, EntityRef)> = journal
        .lineage()
        .iter()
        .filter_map(|event| match event {
            LineageEvent::DerivedFrom { derived, source } if sources.contains(source) => {
                Some((*derived, *source))
            }
            _ => None,
        })
        .collect();
    assert_eq!(derived.len(), 3);
    assert!(
        derived
            .iter()
            .all(|(edge, _)| *edge == derived[0].0 && edges.contains(edge))
    );
    assert_eq!(derived.iter().map(|(_, s)| *s).collect::<Vec<_>>(), sources);
    assert!(merges(&journal).is_empty());
}

#[test]
fn the_assembly_lineage_seam_refuses_dead_or_empty_references() {
    let mut other = Store::new();
    let foreign = ktopo::make::block(&mut other, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let foreign_face = EntityRef::Face(other.faces_of_body(foreign).unwrap()[5]);

    let mut store = Store::new();
    let body = ktopo::make::cylinder(&mut store, &Frame::world(), 1.0, 1.0).unwrap();
    let face = EntityRef::Face(store.faces_of_body(body).unwrap()[0]);
    let mut transaction = store.transaction().unwrap();
    let refused = [
        LineageEvent::DerivedFrom {
            derived: face,
            source: foreign_face,
        },
        LineageEvent::Split {
            source: face,
            pieces: Vec::new(),
        },
        LineageEvent::Merge {
            sources: Vec::new(),
            result: face,
        },
        LineageEvent::Merge {
            sources: vec![face],
            result: foreign_face,
        },
    ];
    for event in refused {
        assert!(transaction.record_assembly_lineage(event).is_err());
    }
    transaction
        .record_assembly_lineage(LineageEvent::DerivedFrom {
            derived: face,
            source: face,
        })
        .unwrap();
    let journal = transaction.commit_checked(&[body]).unwrap();
    assert_eq!(journal.lineage().len(), 1);
}

/// A result face naming many sources (a Boolean merging coplanar facets)
/// lowers with every source recorded in one ordered merge.
#[test]
fn faces_with_up_to_eight_sources_lower_with_every_source_recorded() {
    let mut store = Store::new();
    let mut source_faces = Vec::new();
    for index in 0..2 {
        let frame =
            Frame::world().with_origin(Frame::world().point_at(3.0 * f64::from(index), 0.0, 0.0));
        let body = ktopo::make::block(&mut store, &frame, [1.0, 1.0, 1.0]).unwrap();
        source_faces.extend(store.faces_of_body(body).unwrap());
    }
    for arity in 3..=8 {
        let mut brep = block(&Frame::world(), [1.0, 1.0, 1.0]).unwrap();
        brep.faces[0].sources = source_faces[..arity].to_vec();
        brep.faces[1].sources = source_faces[4..4 + arity].to_vec();
        let (journal, faces, _, tier) = lower(&mut store, &brep);
        assert_eq!(tier, LoweringTier::General);
        let recorded = merges(&journal);
        assert_eq!(recorded.len(), 2, "arity {arity}");
        for ((sources, result), range) in recorded.iter().zip([0..arity, 4..4 + arity]) {
            let expected: Vec<EntityRef> = source_faces[range]
                .iter()
                .copied()
                .map(EntityRef::Face)
                .collect();
            assert_eq!(*sources, expected);
            assert!(faces.contains(result));
        }
    }
}

#[test]
fn the_certified_tier_records_vertex_lineage_through_the_seam() {
    let mut store = Store::new();
    let source = ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let brep = crate::extract::extract_solid(&store, source).unwrap();
    let (journal, _, _, tier) = lower(&mut store, &brep);
    assert_eq!(tier, LoweringTier::Certified);
    let vertices = journal
        .lineage()
        .iter()
        .filter(|event| {
            matches!(
                event,
                LineageEvent::DerivedFrom {
                    derived: EntityRef::Vertex(_),
                    source: EntityRef::Vertex(_)
                }
            )
        })
        .count();
    assert_eq!(vertices, 8);
}
