//! A kept model equals a fresh one after every edit, and only what the edit
//! reaches is built again.

use super::{assert_volume, drilled_plate, e, e3, plate_volume, tilted};
use crate::{
    BodyRef, BooleanOp, Document, FeatureId, FeatureKind, FeatureStatus, HoleDepth, Placement,
    RegenResult, Regenerator,
};

/// Everything a model shows, with floating-point values and exported
/// geometry bit for bit. Facade refusals print entity handles, which depend
/// on the session's past, so failures are compared by their variant.
pub(super) fn digest(model: &RegenResult) -> String {
    let mut out = format!("{:?}\n{:?}\n", model.scope(), model.parameter_errors());
    for record in model.records() {
        let status = match &record.status {
            FeatureStatus::Failed(failure) => {
                let text = format!("{failure:?}");
                text.split(['{', '(']).next().unwrap_or("").to_owned()
            }
            other => format!("{other:?}"),
        };
        out += &format!("{:?} {status} {:?}\n", record.id, record.outputs);
    }
    assert_eq!(model.final_bodies().len(), model.live_bodies().len());
    for &body in model.final_bodies() {
        let names = model.face_names(body).expect("live");
        for (_, name) in names.entries() {
            out += &name.as_ref().map_or("?".to_owned(), ToString::to_string);
            out += "\n";
        }
        out += &format!("{:?}\n{:?}\n", model.measure(body), model.export_xt(body));
    }
    out
}

/// Regenerate `doc` both ways, compare, and return what was built again.
fn step(regenerator: &mut Regenerator, doc: &Document) -> Vec<FeatureId> {
    let fresh = digest(&doc.regenerate());
    assert_eq!(digest(regenerator.regenerate(doc)), fresh);
    let report = regenerator.report();
    let ran = report.built.len() + report.reused.len();
    let settled = |r: &&crate::FeatureRecord| {
        matches!(
            r.status,
            FeatureStatus::Suppressed | FeatureStatus::RolledBack | FeatureStatus::Skipped { .. }
        )
    };
    let records = regenerator.model().records();
    assert_eq!(ran, records.len() - records.iter().filter(settled).count());
    report.built.clone()
}

#[test]
fn only_affected_features_run_again() {
    let (mut doc, ids) = drilled_plate();
    // An independent block, last in history.
    let aside = doc.add_feature(
        "aside",
        FeatureKind::Block {
            placement: tilted(),
            size: e3("D1", "D1", "T"),
        },
    );
    let mut kept = Regenerator::new();
    let all = vec![ids.plate, ids.hole, ids.row, ids.big, aside];
    assert_eq!(step(&mut kept, &doc), all);
    assert_eq!(step(&mut kept, &doc), []);
    // The volumes are the closed forms, not only equal to each other.
    let check = |kept: &Regenerator, d1: f64, d2: f64| {
        let volume = plate_volume(0.12, 0.06, 0.008, 3.0, d1, d2);
        assert_volume(kept.model(), BodyRef::first(ids.big), volume);
    };
    doc.set_parameter("D2", "12 mm").expect("set");
    assert_eq!(step(&mut kept, &doc), [ids.big]);
    check(&kept, 0.01, 0.012);
    // The row repeats the hole's tool, so it follows the hole's diameter.
    doc.set_parameter("D1", "7 mm").expect("set");
    assert_eq!(step(&mut kept, &doc), all[1..]);
    check(&kept, 0.007, 0.012);
    // Same value, other source: nothing the kernel would see.
    doc.set_parameter("D2", "24 mm / 2").expect("set");
    assert_eq!(step(&mut kept, &doc), []);
    // A name is not an input.
    doc.rename_feature(ids.plate, "base").expect("rename");
    assert_eq!(step(&mut kept, &doc), []);
    // Suppressed and rolled-back features come back without being rebuilt.
    doc.set_suppressed(ids.big, true).expect("suppress");
    assert_eq!(step(&mut kept, &doc), []);
    doc.set_suppressed(ids.big, false).expect("unsuppress");
    assert_eq!(step(&mut kept, &doc), []);
    doc.roll_back(1).expect("roll back");
    assert_eq!(step(&mut kept, &doc), []);
    doc.roll_forward();
    assert_eq!(step(&mut kept, &doc), []);
    // Suppressing in the middle changes the inputs of what follows only.
    doc.set_suppressed(ids.row, true).expect("suppress");
    assert_eq!(step(&mut kept, &doc), [ids.big]);
    doc.set_suppressed(ids.row, false).expect("unsuppress");
    assert_eq!(step(&mut kept, &doc), [ids.big]);
    // Failures are results too.
    doc.set_parameter("D2", "0").expect("set");
    assert_eq!(step(&mut kept, &doc), [ids.big]);
    assert_eq!(step(&mut kept, &doc), []);
    doc.set_parameter("D2", "12 mm").expect("set");
    assert_eq!(step(&mut kept, &doc), [ids.big]);
    // The strategy is an input of everything. The certified pipelines read
    // the session's past, so under them any change rebuilds the history.
    doc.set_combine_strategy(crate::CombineStrategy::CertifiedThenGeneral);
    assert_eq!(step(&mut kept, &doc), all);
    assert_eq!(step(&mut kept, &doc), []);
    doc.set_parameter("D2", "11 mm").expect("set");
    assert_eq!(step(&mut kept, &doc), all);
    doc.set_combine_strategy(crate::CombineStrategy::General);
    assert_eq!(step(&mut kept, &doc), all);

    // Handing the model over leaves exactly the final bodies in its part,
    // as a fresh regeneration does.
    let model = kept.into_model();
    let part = model.session().part(model.part_id()).expect("part");
    let live: Vec<_> = part.bodies().collect();
    assert_eq!(live.len(), model.live_bodies().len());
    assert!(live.iter().all(|body| model.live_bodies().contains(body)));
}

/// `xorshift64*`, so that the edits are the same everywhere.
pub(crate) struct Random(pub(crate) u64);

impl Random {
    pub(crate) fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let high = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 33;
        usize::try_from(high).unwrap_or(0) % n
    }
}

/// Random edits of every kind on a plate: parameters (some of which break
/// features), suppression, rollback, reordering, insertion and removal.
#[test]
fn random_edits_keep_the_model_equal_to_a_fresh_one() {
    let values = [
        ("L", ["120 mm", "150 mm", "90 mm", "T"]),
        ("T", ["8 mm", "5 mm", "12 mm", "-1"]),
        ("n", ["3", "2", "1", "2.5"]),
        ("D1", ["10 mm", "6 mm", "W / 10", "1 / 0"]),
        ("D2", ["16 mm", "10 mm", "0", "missing"]),
        ("X2", ["L / 2", "L / 3", "70 mm", "1"]),
    ];
    use crate::CombineStrategy::{CertifiedThenGeneral, General};
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    let mut kept = Regenerator::new();
    let (mut built, mut present) = (0, 0);
    let (mut doc, _) = drilled_plate();
    for round in 0..75 {
        doc.set_combine_strategy(if round < 60 {
            General
        } else {
            CertifiedThenGeneral
        });
        // A new rule for names makes every result outdated.
        doc.set_piece_names(crate::PieceNames::ALL[usize::from(round % 8 < 5)]);
        let count = doc.features().len();
        let feature = doc.features()[random.below(count)].id();
        match random.below(10) {
            0 => {
                let suppressed = doc.feature(feature).expect("there").suppressed;
                doc.set_suppressed(feature, !suppressed).expect("there");
            }
            1 => doc.roll_back(random.below(count + 1)).expect("in range"),
            2 => doc.roll_forward(),
            3 => drop(doc.move_feature(feature, random.below(count))),
            4 if count < 8 => {
                let hole = FeatureKind::Hole {
                    target: BodyRef::first(feature),
                    placement: Placement::world().with_offset(e3("0", "0", "T")),
                    position: [e("L / 5"), e("W - 12 mm")],
                    diameter: e("D1 / 2"),
                    depth: HoleDepth::ThroughAll,
                };
                let at = doc.position(feature).expect("there") + 1;
                doc.splice_feature(at, "extra", hole).expect("follows");
            }
            5 if count > 5 => drop(doc.bypass_feature(feature)),
            _ => {
                let (name, sources) = values[random.below(values.len())];
                doc.set_parameter(name, sources[random.below(4)])
                    .expect("legal source");
            }
        }
        let ran = step(&mut kept, &doc).len();
        if round < 60 {
            built += ran;
            present += doc.active_len();
        }
    }
    assert!(built * 2 < present, "{built} of {present} features built");
}

/// A regenerator accepts an unrelated document whose identities collide
/// with the last one's.
#[test]
fn an_unrelated_document_shares_nothing() {
    let (doc, ids) = drilled_plate();
    let mut other = Document::new();
    let block = |x: &str| FeatureKind::Block {
        placement: Placement::world().with_offset(e3(x, "0", "0")),
        size: e3("2", "2", "2"),
    };
    let a = other.add_feature("a", block("0"));
    let b = other.add_feature("b", block("1"));
    assert_eq!([a, b], [ids.plate, ids.hole]);
    let union = other.add_feature(
        "union",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(a),
            tool: BodyRef::first(b),
        },
    );
    let mut kept = Regenerator::new();
    step(&mut kept, &doc);
    assert_eq!(step(&mut kept, &other), [a, b, union]);
    assert_volume(kept.model(), BodyRef::first(union), 12.0);
    assert_eq!(step(&mut kept, &doc).len(), 4);
}
