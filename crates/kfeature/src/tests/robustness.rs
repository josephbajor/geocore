//! Random parameter values over the feature kinds that build and place
//! tools.
//!
//! Every regeneration must either build bodies that are sound (embedded
//! boundary, valid Fast check, a name for every face) and have the volume
//! the case states, or fail with a typed refusal of one named feature. A
//! case states its volume wherever its shape is the one in its description
//! ([`Expect::Volume`]), and there it may not fail at all; elsewhere it
//! gives bounds. Names of the described shape never change, and an
//! incremental regeneration equals a fresh one.
//!
//! `KFEATURE_SWEEP=500 cargo test -p kfeature --release robustness` draws
//! 500 values per case and placement instead of a few; `KFEATURE_SEED`
//! starts elsewhere.

use ksketch::{Constraint as C, ProfileSource, Sketch};

use super::blends::{all_named, params};
use super::incremental::{Random, digest};
use super::{assert_round_trip, assert_sound, e, e3, plate_in, poly, rect, tilted};
use crate::{
    BodyRef, CombineMode, Document, DrillDef, ExtrudeExtent, ExtrudeOptions, FaceName, FaceRef,
    FaceRole, FeatureFailure, FeatureKind, FeatureStatus, HoleDepth, HoleEntry, HolePositions,
    PathProfile, PatternLayout, Placement, PlacementBase, Profile, RegenResult, Regenerator,
    SketchDef, SplitKeep,
};

const PI: f64 = core::f64::consts::PI;

/// What a regeneration at some values must give.
enum Expect {
    /// Exactly this total volume.
    Volume(f64),
    /// A total volume in this range, or a typed failure.
    Within(f64, f64),
}

/// Looks a parameter's value up by name.
type Look<'a> = &'a dyn Fn(&str) -> f64;

struct Case {
    name: &'static str,
    document: fn(&Placement) -> Document,
    /// Parameters with the range each is drawn from.
    ranges: &'static [(&'static str, f64, f64)],
    /// Those drawn as whole numbers.
    whole: &'static [&'static str],
    expect: fn(Look<'_>) -> Expect,
    /// Which of several topologies the described shape has besides its
    /// counts; equal ones have equal names. `None` where it is not said.
    variant: fn(Look<'_>) -> Option<u64>,
}

fn top(placement: &Placement) -> Placement {
    placement.clone().with_offset(e3("0", "0", "T"))
}

/// Local axis directions of a placement, and its origin.
fn frame(placement: &Placement) -> kernel::Frame {
    let model = Document::new().regenerate();
    model.placement_frame(placement).expect("frame")
}

fn triple(v: kernel::Vec3) -> [crate::Expr; 3] {
    [v.x, v.y, v.z].map(|v| e(&format!("{v:?}")))
}

/// A plate with a grid of counterbored blind or countersunk through holes,
/// one of them left out.
fn grid(placement: &Placement, entry: HoleEntry, depth: HoleDepth) -> Document {
    let mut doc = Document::new();
    let plate = plate_in(&mut doc, placement);
    let positions = HolePositions::At(vec![[e("x"), e("y")]]);
    let mut def = DrillDef::through(BodyRef::first(plate), top(placement), positions, e("d"));
    (def.entry, def.depth) = (entry, depth);
    let seed = doc.add_feature("hole", FeatureKind::Drill(Box::new(def)));
    let frame = frame(placement);
    let layout = PatternLayout::Grid {
        directions: [triple(frame.x()), triple(frame.y())],
        spacings: [e("du"), e("dv")],
        counts: [e("nu"), e("nv")],
    };
    let pattern = FeatureKind::Pattern {
        seed,
        target: BodyRef::first(seed),
        layout: layout.skipping(vec![1]),
    };
    doc.add_feature("grid", pattern);
    doc
}

fn counterbored(placement: &Placement) -> Document {
    let entry = HoleEntry::Counterbore {
        diameter: e("D"),
        depth: e("H"),
    };
    grid(placement, entry, HoleDepth::Blind(e("B")))
}

fn countersunk(placement: &Placement) -> Document {
    let entry = HoleEntry::Countersink {
        diameter: e("D"),
        angle: e("H * 200"),
    };
    grid(placement, entry, HoleDepth::ThroughAll)
}

/// Volume of the grid's plate with holes of volume `hole` and widest
/// diameter `wide`.
fn grid_volume(v: Look<'_>, hole: f64, wide: f64) -> Expect {
    let plate = v("L") * v("W") * v("T");
    let (nu, nv) = (v("nu"), v("nv"));
    let holes = nu * nv - if nu > 1.0 { 1.0 } else { 0.0 };
    let room = |start: f64, step: f64, n: f64, end: f64| {
        let last = start + step * (n - 1.0);
        start > wide * 0.55 && last < end - wide * 0.55 && (n < 2.0 || step > wide * 1.05)
    };
    let apart = room(v("x"), v("du"), nu, v("L")) && room(v("y"), v("dv"), nv, v("W"));
    if apart && hole > 0.0 {
        Expect::Volume(plate - holes * hole)
    } else {
        Expect::Within(0.0, plate)
    }
}

const GRID: &[(&str, f64, f64)] = &[
    ("L", 0.06, 0.12),
    ("W", 0.05, 0.08),
    ("T", 0.006, 0.02),
    ("d", 0.003, 0.007),
    ("D", 0.005, 0.012),
    ("H", 0.002, 0.008),
    ("B", 0.003, 0.03),
    ("x", 0.004, 0.02),
    ("y", 0.004, 0.02),
    ("du", 0.009, 0.03),
    ("dv", 0.009, 0.03),
    ("nu", 1.0, 5.0),
    ("nv", 1.0, 4.0),
];

fn counterbored_volume(v: Look<'_>) -> Expect {
    let (r, w, h, b, t) = (v("d") / 2.0, v("D") / 2.0, v("H"), v("B"), v("T"));
    if w <= r || h >= b || (h - t).abs() < 1e-4 || (b - t).abs() < 1e-4 {
        return Expect::Within(0.0, v("L") * v("W") * t);
    }
    let hole = PI * (w * w * h.min(t) + r * r * (b.min(t) - h.min(t)));
    grid_volume(v, hole, 2.0 * w)
}

fn countersunk_volume(v: Look<'_>) -> Expect {
    let (r, w, t) = (v("d") / 2.0, v("D") / 2.0, v("T"));
    let (sin, cos) = kcore::math::sincos(v("H") * 100.0);
    let cone = (w - r) * cos / sin;
    if w <= r || cone > t - 1e-4 {
        return Expect::Within(0.0, v("L") * v("W") * t);
    }
    let hole = PI * (r * r * (t - cone) + cone * (w * w + w * r + r * r) / 3.0);
    grid_volume(v, hole, 2.0 * w)
}

/// A bored plate cut by an upright plane at an angle; both sides are kept.
fn halves(placement: &Placement) -> Document {
    let mut doc = Document::new();
    let plate = plate_in(&mut doc, placement);
    let hole = doc.add_feature(
        "bore",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: top(placement),
            position: [e("L / 2"), e("W / 2")],
            diameter: e("d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let f = frame(placement);
    let split = FeatureKind::Split {
        target: BodyRef::first(hole),
        plane: Placement::on(PlacementBase::Explicit {
            origin: triple(f.origin()),
            normal: triple(f.x() * 0.8 + f.y() * 0.36 + f.z() * 0.48),
            x_dir: triple(f.y()),
        })
        .with_offset(e3("0", "0", "s")),
        keep: SplitKeep::Both,
    };
    doc.add_feature("halves", split);
    doc
}

/// Nothing is lost, wherever the cut goes.
fn halves_volume(v: Look<'_>) -> Expect {
    let (l, w, t, s) = (v("L"), v("W"), v("T"), v("s"));
    let whole = (l * w - PI * v("d") * v("d") / 4.0) * t;
    let highest = 0.8 * l + 0.36 * w + 0.48 * t;
    if v("d") < 0.9 * w && s > 1e-3 && s < highest - 1e-3 {
        Expect::Volume(whole)
    } else {
        Expect::Within(0.0, l * w * t)
    }
}

/// A post from beside a wedge to the plane of its sloping top.
fn post(placement: &Placement) -> Document {
    let mut doc = Document::new();
    let f = frame(placement);
    let side = Placement::on(PlacementBase::Explicit {
        origin: triple(f.point_at(0.0, 0.05, 0.0)),
        normal: triple(-f.y()),
        x_dir: triple(f.x()),
    });
    let wedge = doc.add_feature(
        "wedge",
        FeatureKind::Extrude {
            placement: side,
            profile: poly(&[("0", "0"), ("0.1", "0"), ("0.1", "q"), ("0", "p")]),
            distance: e("0.05"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let face = FaceRef {
        body: BodyRef::first(wedge),
        face: FaceName::new(wedge, FaceRole::Side(2)),
    };
    let post = FeatureKind::Extrude {
        placement: placement.clone().with_offset(e3("0", "0", "z")),
        profile: rect("x", "0.06", "x + 0.02", "0.09"),
        distance: e("o"),
        mode: CombineMode::NewBody,
        options: Box::new(ExtrudeOptions {
            extent: ExtrudeExtent::UpToFace(face),
            ..ExtrudeOptions::default()
        }),
    };
    doc.add_feature("post", post);
    doc
}

fn post_volume(v: Look<'_>) -> Expect {
    let (p, q, z, x, o) = (v("p"), v("q"), v("z"), v("x"), v("o"));
    let slope = (q - p) / 0.1;
    let wedge = 0.05 * 0.1 * (p + q) / 2.0;
    let past = o * (1.0 + slope * slope).sqrt();
    let ends = [x, x + 0.02].map(|x| p + slope * x - z);
    let side = ends[0].signum();
    let clear = |h: f64| h * side > 1e-6;
    let good = ends.iter().all(|&h| clear(h) && clear(h + past * side));
    let level = (ends[0] + ends[1]) / 2.0;
    if good {
        Expect::Volume(wedge + 0.02 * 0.03 * (level.abs() + past))
    } else {
        // Refused, always: nothing else may come of it.
        Expect::Within(wedge * (1.0 - 1e-9), wedge * (1.0 + 1e-9))
    }
}

/// A slot through a plate along two legs and a rib on it along an arc.
fn bands(placement: &Placement) -> Document {
    let mut doc = Document::new();
    let plate = plate_in(&mut doc, placement);
    let mut s = Sketch::new();
    let p = [
        (0.02, 0.01),
        (0.05, 0.01),
        (0.05, 0.03),
        (0.02, 0.04),
        (0.07, 0.04),
        (0.045, 0.04),
    ]
    .map(|(x, y)| s.add_point(x, y).expect("point"));
    let a = s.add_line(p[0], p[1], false).expect("line");
    let b = s.add_line(p[1], p[2], false).expect("line");
    let c = s.add_line(p[3], p[4], false).expect("line");
    for point in [p[0], p[3], p[5]] {
        s.fix_point(point).expect("fix");
    }
    for line in [a, c] {
        s.add_constraint(C::Horizontal { line }).expect("level");
    }
    s.add_constraint(C::Vertical { line: b }).expect("upright");
    let mut def = SketchDef::new(top(placement), s).for_layout();
    for (line, value, name) in [(a, 0.03, "a"), (b, 0.02, "b"), (c, 0.05, "c")] {
        let length = def.sketch.add_constraint(C::Length { line, value });
        def = def.bind(length.expect("length"), e(name));
    }
    let sketch = doc.add_feature("paths", FeatureKind::Sketch(Box::new(def)));
    let band = |path: &[_], target, mode: fn(BodyRef) -> CombineMode, distance, extent| {
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Path(PathProfile {
                sketch,
                path: path.iter().copied().map(ProfileSource::Line).collect(),
                thickness: e("t"),
            }),
            distance: e(distance),
            mode: mode(BodyRef::first(target)),
            options: Box::new(ExtrudeOptions {
                extent,
                ..ExtrudeOptions::default()
            }),
        }
    };
    let through = ExtrudeExtent::ThroughAll { both: true };
    let slot = band(&[a, b], plate, CombineMode::Cut, "0.001", through);
    let slot = doc.add_feature("slot", slot);
    let rib = band(&[c], slot, CombineMode::Add, "h", ExtrudeExtent::OneSided);
    doc.add_feature("rib", rib);
    doc
}

fn bands_volume(v: Look<'_>) -> Expect {
    let (a, b, c, t, h) = (v("a"), v("b"), v("c"), v("t"), v("h"));
    let plate = v("L") * v("W") * v("T");
    let r = t / 2.0;
    let slot = (a + b) * t + PI * r * r + PI * r * r / 4.0 - r * r;
    let rib = c * t + PI * r * r;
    let inside = 0.02 + a.max(c) + r < v("L") - 1e-4 && 0.04 + r < v("W") - 1e-4;
    let apart = 0.01 + b + r < 0.04 - r - 1e-4 && r < 0.0099;
    // The kernel refuses the rib when the plane of the slot's side, which is
    // nowhere near it, just misses the start of its round end
    // (`tests/kernel_gaps.rs`).
    let level = (a + r - c).abs() < 5e-5;
    // Shorter legs do not get clear of the round corner.
    if inside && apart && !level && a.min(b) > r + 1e-4 {
        Expect::Volume(plate - slot * v("T") + rib * h)
    } else {
        Expect::Within(0.0, plate + (rib + slot) * h)
    }
}

/// Holes on a circle of sketch points, as many as a parameter says.
fn ring(placement: &Placement) -> Document {
    let mut doc = Document::new();
    let plate = plate_in(&mut doc, placement);
    let mut s = Sketch::new();
    let centre = s.add_point(0.045, 0.045).expect("point");
    s.fix_point(centre).expect("fix");
    let points: Vec<_> = (0..10)
        .map(|i| {
            let (sin, cos) = kcore::math::sincos(2.0 * PI * f64::from(i) / 10.0);
            (s.add_point(0.045 + 0.03 * cos, 0.045 + 0.03 * sin)).expect("point")
        })
        .collect();
    let line = s.add_line(centre, points[0], true).expect("line");
    s.add_constraint(C::Horizontal { line }).expect("level");
    let value = 0.03;
    let radius = s.add_constraint(C::Length { line, value }).expect("length");
    let steps = s.space_on_circle(centre, &points).expect("spaced");
    let mut def = SketchDef::new(top(placement), s).for_layout();
    def = def.bind(radius, e("R"));
    for step in steps {
        def = def.bind(step, e("360 deg / n"));
    }
    let sketch = doc.add_feature("circle", FeatureKind::Sketch(Box::new(def)));
    let positions = HolePositions::SketchPoints {
        sketch,
        points: vec![points[0]],
    };
    let target = BodyRef::first(plate);
    let def = DrillDef::through(target, Placement::world(), positions, e("d"));
    let seed = doc.add_feature("hole", FeatureKind::Drill(Box::new(def)));
    let count = Some(e("n"));
    let layout = PatternLayout::SketchPoints {
        sketch,
        points,
        count,
    };
    let ring = FeatureKind::Pattern {
        seed,
        target: BodyRef::first(seed),
        layout,
    };
    doc.add_feature("ring", ring);
    doc
}

fn ring_volume(v: Look<'_>) -> Expect {
    let (d, n, r) = (v("d"), v("n"), v("R"));
    let plate = v("L") * v("W") * v("T");
    let chord = 2.0 * r * kcore::math::sin(PI / n);
    let inside = r + d / 2.0 < 0.044 && 0.045 + r + d / 2.0 < v("L").min(v("W")) - 1e-4;
    if n <= 10.0 && (n < 2.0 || chord > 1.02 * d) && inside {
        Expect::Volume(plate - n * PI * d * d / 4.0 * v("T"))
    } else {
        Expect::Within(0.0, plate)
    }
}

const CASES: &[Case] = &[
    Case {
        name: "counterbored grid",
        document: counterbored,
        ranges: GRID,
        whole: &["nu", "nv"],
        expect: counterbored_volume,
        variant: |v| Some(u64::from(v("B") < v("T")) + 2 * u64::from(v("H") < v("T"))),
    },
    Case {
        name: "countersunk grid",
        document: countersunk,
        ranges: GRID,
        whole: &["nu", "nv"],
        expect: countersunk_volume,
        variant: |_| Some(0),
    },
    Case {
        name: "halves",
        document: halves,
        ranges: &[
            ("L", 0.05, 0.1),
            ("W", 0.03, 0.06),
            ("T", 0.004, 0.03),
            ("d", 0.01, 0.035),
            ("s", -0.01, 0.12),
        ],
        whole: &[],
        expect: halves_volume,
        variant: |_| None,
    },
    Case {
        name: "post to a slope",
        document: post,
        ranges: &[
            ("p", 0.01, 0.05),
            ("q", 0.01, 0.05),
            ("x", 0.0, 0.08),
            ("z", -0.02, 0.09),
            ("o", -0.01, 0.01),
        ],
        whole: &[],
        expect: post_volume,
        variant: |_| Some(0),
    },
    Case {
        name: "slot and rib",
        document: bands,
        ranges: &[
            ("L", 0.08, 0.12),
            ("W", 0.045, 0.06),
            ("T", 0.004, 0.02),
            ("a", 0.004, 0.05),
            ("b", 0.004, 0.025),
            ("c", 0.01, 0.06),
            ("t", 0.001, 0.012),
            ("h", 0.002, 0.03),
        ],
        whole: &[],
        expect: bands_volume,
        variant: |_| Some(0),
    },
    Case {
        name: "ring",
        document: ring,
        ranges: &[
            ("L", 0.085, 0.12),
            ("W", 0.085, 0.12),
            ("T", 0.004, 0.02),
            ("R", 0.015, 0.045),
            ("d", 0.004, 0.02),
            ("n", 1.0, 11.0),
        ],
        whole: &["n"],
        expect: ring_volume,
        variant: |_| Some(0),
    },
];

fn setting(name: &str) -> Option<u64> {
    std::env::var(name).ok()?.parse().ok()
}

/// One value per parameter, as the text a user would type.
fn draw(case: &Case, random: &mut Random) -> Vec<(&'static str, f64)> {
    (case.ranges.iter())
        .map(|&(name, lo, hi)| {
            let steps = 10_000;
            let part = f64::from(u32::try_from(random.below(steps + 1)).expect("small")) / 1e4;
            let value = lo + (hi - lo) * part;
            let value = if case.whole.contains(&name) {
                value.round()
            } else {
                (value * 1e6).round() / 1e6
            };
            (name, value)
        })
        .collect()
}

/// The one failure of a model, if it is of a kind a user can act on.
fn typed_failure(model: &RegenResult) -> Result<(), String> {
    let failed = model.records().iter().filter_map(|r| match &r.status {
        FeatureStatus::Failed(failure) => Some((r.id, failure)),
        _ => None,
    });
    for (id, failure) in failed {
        let internal = matches!(
            failure,
            FeatureFailure::Kernel { .. }
                | FeatureFailure::UnrecognizedOutcome(_)
                | FeatureFailure::Reference(_)
                | FeatureFailure::DanglingBody(_)
                | FeatureFailure::DanglingFace { .. }
                | FeatureFailure::PlacementFace(_)
                | FeatureFailure::Naming(_)
        );
        if internal {
            return Err(format!("{id:?} fails internally: {failure:?}"));
        }
    }
    Ok(())
}

/// Every draw of a case in one placement; complaints with their values.
fn sweep(case: &Case, placement: &Placement, draws: u64, random: &mut Random) -> Vec<String> {
    let mut doc = (case.document)(placement);
    let mut kept = Regenerator::new();
    let mut names = std::collections::BTreeMap::new();
    let mut complaints = Vec::new();
    for _ in 0..draws {
        let values = draw(case, random);
        params(&mut doc, &values);
        let look = |name: &str| {
            let found = values.iter().find(|(n, _)| *n == name);
            found.expect("a parameter of the case").1
        };
        let model = kept.regenerate(&doc);
        let mut wrong = |what: String| {
            complaints.push(format!("{}: {what}\n  at {values:?}", case.name));
        };
        if let Err(what) = typed_failure(model) {
            wrong(what);
            continue;
        }
        let fresh = doc.regenerate();
        if digest(model) != digest(&fresh) {
            wrong("incremental and fresh regenerations differ".to_owned());
        }
        let expected = (case.expect)(&look);
        if !model.is_clean() {
            if let Expect::Volume(_) = expected {
                wrong(format!("fails: {:?}", model.records()));
            }
            continue;
        }
        let sound = std::panic::AssertUnwindSafe(|| assert_sound(model));
        if std::panic::catch_unwind(sound).is_err() {
            wrong("a body is not sound".to_owned());
        }
        let total = match model.total_volume() {
            Ok(total) => total,
            Err(error) => {
                wrong(format!("not measured: {error:?}"));
                continue;
            }
        };
        match expected {
            Expect::Volume(volume) => {
                if (total - volume).abs() > 1e-9 * volume {
                    wrong(format!("volume {total}, not {volume}"));
                }
                let Some(variant) = (case.variant)(&look) else {
                    continue;
                };
                let counts = case.whole.iter().map(|n| look(n).to_bits());
                let key: Vec<u64> = counts.chain([variant]).collect();
                let found: Vec<_> = (model.final_bodies().iter())
                    .map(|body| all_named(model, *body))
                    .collect();
                if *names.entry(key).or_insert_with(|| found.clone()) != found {
                    wrong(format!("names changed: {found:?}"));
                }
            }
            Expect::Within(lo, hi) => {
                let slack = 1e-9 * hi;
                if total < lo - slack || total > hi + slack {
                    wrong(format!("volume {total} outside [{lo}, {hi}]"));
                }
            }
        }
    }
    complaints
}

/// Random values of the case called `name`.
fn check(name: &str) {
    let draws = setting("KFEATURE_SWEEP").unwrap_or(5);
    let seed = setting("KFEATURE_SEED").unwrap_or(0x9E37_79B9_7F4A_7C15);
    let mut complaints = Vec::new();
    let case = CASES.iter().find(|case| case.name == name).expect("a case");
    for placement in [Placement::world(), tilted()] {
        let mut random = Random(seed | 1);
        assert_round_trip(&(case.document)(&placement));
        complaints.extend(sweep(case, &placement, draws, &mut random));
    }
    let count = complaints.len();
    assert!(count == 0, "{count} wrong:\n{}", complaints.join("\n"));
}

#[test]
fn counterbored_grids_take_random_values() {
    check("counterbored grid");
}

#[test]
fn countersunk_grids_take_random_values() {
    check("countersunk grid");
}

#[test]
fn halves_take_random_values() {
    check("halves");
}

#[test]
fn posts_to_a_slope_take_random_values() {
    check("post to a slope");
}

#[test]
fn slots_and_ribs_take_random_values() {
    check("slot and rib");
}

#[test]
fn rings_take_random_values() {
    check("ring");
}

/// Each case once, at the middle of its ranges, on the caller's stack.
pub(super) fn every_shape_regenerates() {
    for case in CASES {
        let mut doc = (case.document)(&tilted());
        let middle: Vec<_> = (case.ranges.iter())
            .map(|&(name, lo, hi)| {
                let value = (lo + hi) / 2.0;
                (
                    name,
                    if case.whole.contains(&name) {
                        value.round()
                    } else {
                        value
                    },
                )
            })
            .collect();
        params(&mut doc, &middle);
        let text = crate::write_document(&doc);
        let model = crate::parse_document(&text).expect("parses").regenerate();
        typed_failure(&model).expect("built or refused");
    }
}
