//! A plan assembled more than once, and against a store that changed.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use ktopo::store::Store;

use super::tests::{counts, solid_counts};
use super::{LoweringTier, materialize_with_report, plan_lowering};
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use crate::build::{block, cylinder};
use crate::extract::extract_solid;

fn drilled(turned: bool) -> Brep {
    let frame = if turned {
        let z = kgeom::vec::Vec3::new(0.3, 0.5, 0.8);
        Frame::from_z(Frame::world().origin(), z).unwrap()
    } else {
        Frame::world()
    };
    let drill = frame.with_origin(frame.point_at(0.0, 0.0, -2.0));
    let plate = block(&frame, [4.0, 3.0, 1.0]).unwrap();
    let rod = cylinder(&drill, 0.5, 4.0).unwrap();
    boolean(&plate, &rod, BoolOp::Subtract).unwrap()
}

/// Rolling back and assembling again gives what one call of
/// [`materialize_with_report`] gives, handles included, in either tier.
#[test]
fn a_plan_assembles_the_same_bodies_every_time() {
    let mut tiers = Vec::new();
    for turned in [false, true] {
        let brep = drilled(turned);
        let mut direct = Store::new();
        let mut transaction = direct.transaction().unwrap();
        let expected =
            materialize_with_report(&mut transaction, &brep, Tolerances::default()).unwrap();
        let body = expected[0].body;
        let journal = transaction.commit_checked(&[body]).unwrap();

        let mut store = Store::new();
        let plan = plan_lowering(&store, &brep, Tolerances::default()).unwrap();
        tiers.push(plan.tier());
        let mut transaction = store.transaction().unwrap();
        plan.assemble(&mut transaction).unwrap();
        transaction.rollback().unwrap();
        let mut transaction = store.transaction().unwrap();
        let again = plan.assemble(&mut transaction).unwrap();
        assert_eq!(again, expected);
        assert_eq!(transaction.commit_checked(&[body]).unwrap(), journal);
        assert_eq!(counts(&store, body), solid_counts(&brep, 0));
        let text = |store: &Store| kxt::export_text(store, body).unwrap();
        assert_eq!(text(&store), text(&direct));
    }
    assert!(tiers.contains(&LoweringTier::Certified), "{tiers:?}");
}

/// Lineage names entities of the store a form was read from. When they are
/// gone by the time the plan is assembled, assembly refuses.
#[test]
fn a_plan_whose_sources_are_gone_is_refused() {
    let mut store = Store::new();
    let brep = drilled(false);
    let mut transaction = store.transaction().unwrap();
    let body =
        materialize_with_report(&mut transaction, &brep, Tolerances::default()).unwrap()[0].body;
    transaction.commit_checked(&[body]).unwrap();

    let read = extract_solid(&store, body).unwrap();
    assert!(read.faces.iter().any(|face| !face.sources.is_empty()));
    let plan = plan_lowering(&store, &read, Tolerances::default()).unwrap();
    let mut transaction = store.transaction().unwrap();
    plan.assemble(&mut transaction).unwrap();
    transaction.rollback().unwrap();

    let mut transaction = store.transaction().unwrap();
    transaction.delete_body(body).unwrap();
    assert!(plan.assemble(&mut transaction).is_err());
}
