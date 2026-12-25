//! Extents, draft, offset and walls of an extrusion against closed forms.
//!
//! A drafted section at height `z` is the profile with every segment moved
//! in by `z tan a`, so a rectangle sweeps a frustum of rectangles and a
//! circle a cone frustum. A wall of thickness `o` outward and `i` inward
//! along a rectangle `a x b` has the area
//! `ab + 2 (a + b) o + pi o^2 - (a - 2 i)(b - 2 i)`.

use kernel::{RegionFaultKind, SolidRefusal, Vec3};

use super::blends::{all_named, params};
use super::sketcher::Sketcher;
use super::{assert_round_trip, assert_volume, e, e3, rect, support, tilted};
use crate::geom::Support;
use crate::naming::NameStep;
use crate::{
    BodyRef, CombineMode, Document, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall,
    FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind, FeatureStatus, InputError,
    PatternLayout, Placement, PolygonProfile, Profile, ProfileSelection, RegenResult,
    SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

fn two_sided(backward: &str) -> ExtrudeOptions {
    ExtrudeOptions {
        extent: ExtrudeExtent::TwoSided {
            backward: e(backward),
        },
        ..ExtrudeOptions::default()
    }
}

fn drafted(extent: ExtrudeExtent, angle: &str, folded: bool) -> ExtrudeOptions {
    ExtrudeOptions {
        extent,
        draft: Some(ExtrudeDraft {
            angle: e(angle),
            folded,
        }),
        ..ExtrudeOptions::default()
    }
}

fn wall(outward: &str, inward: &str) -> ExtrudeOptions {
    ExtrudeOptions {
        wall: Some(ExtrudeWall {
            outward: e(outward),
            inward: e(inward),
        }),
        ..ExtrudeOptions::default()
    }
}

fn offset(distance: &str) -> ExtrudeOptions {
    ExtrudeOptions {
        offset: Some(e(distance)),
        ..ExtrudeOptions::default()
    }
}

fn extrude(
    placement: &Placement,
    profile: Profile,
    distance: &str,
    options: ExtrudeOptions,
) -> FeatureKind {
    FeatureKind::Extrude {
        placement: placement.clone(),
        profile,
        distance: e(distance),
        mode: CombineMode::NewBody,
        options: Box::new(options),
    }
}

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

fn failure(kind: FeatureKind) -> FeatureFailure {
    let mut doc = Document::new();
    let id = doc.add_feature("extrude", kind);
    match doc.regenerate().status(id) {
        Some(FeatureStatus::Failed(failure)) => failure.clone(),
        other => panic!("{other:?}"),
    }
}

/// Volume of the frustum between parallel sections `a0 x b0` and `a1 x b1`
/// with straight edges (Simpson is exact for a quadratic section area).
fn frustum([a0, b0]: [f64; 2], [a1, b1]: [f64; 2], h: f64) -> f64 {
    h / 6.0 * (a0 * b0 + (a0 + a1) * (b0 + b1) + a1 * b1)
}

fn cone(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// Height over the profile plane, and outward normal, of a planar face.
fn level(model: &RegenResult, placement: &Placement, body: FeatureId, name: &FaceName) -> f64 {
    let frame = model.placement_frame(placement).expect("frame");
    let face = model
        .resolve_face(BodyRef::first(body), name)
        .expect("resolves");
    let Support::Plane { point, normal } = support(model, &face) else {
        panic!("a plane");
    };
    assert!(normal.dot(frame.z()).abs() > 1.0 - 1e-12);
    frame.to_local(point).z
}

/// Plate `4 x 3` with a round hole of radius `r`, as a sketch profile.
fn drilled(doc: &mut Document, placement: &Placement) -> Profile {
    let mut sketch = Sketcher::new(doc);
    sketch.rect("0", "0", "4", "3");
    sketch.circle("2", "1.5", "2 * r");
    let def = sketch.finish(placement.clone());
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    Profile::Sketch(SketchProfile {
        sketch,
        selection: ProfileSelection::All,
    })
}

/// The caps lie where the extent says, under the names a plain extrusion
/// gives them, and every name stays when the extent changes.
#[test]
fn extents_reach_to_either_side() {
    for placement in [Placement::world(), tilted()] {
        let mut names = Vec::new();
        for (distance, options, [start, end]) in [
            ("3", ExtrudeOptions::default(), [0.0, 3.0]),
            ("-3", ExtrudeOptions::default(), [0.0, -3.0]),
            ("3", two_sided("0.5"), [-0.5, 3.0]),
            ("0", two_sided("2"), [-2.0, 0.0]),
            (
                "3",
                ExtrudeOptions {
                    extent: ExtrudeExtent::Symmetric,
                    ..ExtrudeOptions::default()
                },
                [-1.5, 1.5],
            ),
        ] {
            let mut doc = Document::new();
            params(&mut doc, &[("r", 0.5)]);
            let profile = drilled(&mut doc, &placement);
            // The placement of a sketch profile is relative to the sketch.
            let kind = extrude(&Placement::world(), profile, distance, options.clone());
            let sketched = doc.add_feature("sketched", kind);
            let kind = extrude(&placement, rect("0", "0", "4", "3"), distance, options);
            let plain = doc.add_feature("plain", kind);
            assert_round_trip(&doc);
            let model = clean(&doc);
            let h = f64::abs(end - start);
            assert_volume(&model, BodyRef::first(plain), 12.0 * h);
            assert_volume(&model, BodyRef::first(sketched), (12.0 - PI * 0.25) * h);
            for body in [plain, sketched] {
                let cap = |role| level(&model, &placement, body, &FaceName::new(body, role));
                assert!((cap(FaceRole::CapStart) - start).abs() < 1e-12);
                assert!((cap(FaceRole::CapEnd) - end).abs() < 1e-12);
            }
            names.push([plain, sketched].map(|body| all_named(&model, BodyRef::first(body))));
        }
        assert!(names.windows(2).all(|pair| pair[0] == pair[1]));
    }
}

#[test]
fn drafts_sweep_frusta() {
    // tan a = 1/8.
    let (angle, t) = ("atan(1 / 8)", 0.125);
    let one = || ExtrudeExtent::OneSided;
    let two = || ExtrudeExtent::TwoSided { backward: e("1") };
    let at = |z: f64| [4.0 - 2.0 * t * z, 3.0 - 2.0 * t * z];
    let hole = |z: f64| 0.5 + t * z;
    let between = |z0: f64, z1: f64, h: f64| {
        let round = cone(hole(z0), hole(z1), h);
        [frustum(at(z0), at(z1), h), round]
    };
    let sum = |a: [f64; 2], b: [f64; 2]| [a[0] + b[0], a[1] + b[1]];
    let steep = format!("-{angle}");
    for placement in [Placement::world(), tilted()] {
        for (distance, options, [outer, bore], sides) in [
            // Away from the profile plane the section shrinks, up or down.
            ("2", drafted(one(), angle, false), between(0.0, 2.0, 2.0), 1),
            (
                "-2",
                drafted(one(), angle, false),
                between(0.0, 2.0, 2.0),
                1,
            ),
            (
                "2",
                drafted(one(), &steep, true),
                between(0.0, -2.0, 2.0),
                1,
            ),
            // Through the plane, and folded at it.
            (
                "2",
                drafted(two(), angle, false),
                between(-1.0, 2.0, 3.0),
                1,
            ),
            (
                "2",
                drafted(two(), angle, true),
                sum(between(0.0, 2.0, 2.0), between(0.0, 1.0, 1.0)),
                2,
            ),
        ] {
            let mut doc = Document::new();
            params(&mut doc, &[("r", 0.5)]);
            let profile = drilled(&mut doc, &placement);
            let kind = extrude(&Placement::world(), profile, distance, options.clone());
            let sketched = doc.add_feature("sketched", kind);
            let kind = extrude(&placement, rect("0", "0", "4", "3"), distance, options);
            let plain = doc.add_feature("plain", kind);
            assert_round_trip(&doc);
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(plain), outer);
            assert_volume(&model, BodyRef::first(sketched), outer - bore);
            let names = all_named(&model, BodyRef::first(plain));
            assert_eq!(names.len(), 2 + 4 * sides);
            for i in 0..4 {
                let side = FaceName::new(plain, FaceRole::Side(i));
                assert!(names.contains(&side));
                let behind = side.with_step(NameStep::Piece(1));
                assert_eq!(names.contains(&behind), sides == 2);
            }
            all_named(&model, BodyRef::first(sketched));
        }
    }
}

/// Walls on both sides of a rectangle's outline and of its hole's.
#[test]
fn walls_follow_every_outline() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(&mut doc, &[("r", 0.5), ("o", 0.125), ("i", 0.25)]);
        let profile = drilled(&mut doc, &placement);
        let walls = doc.add_feature(
            "walls",
            extrude(&Placement::world(), profile, "3", wall("o", "i")),
        );
        let polygon = extrude(&placement, rect("0", "0", "4", "3"), "3", wall("o", "i"));
        let frame = doc.add_feature("frame", polygon);
        assert_round_trip(&doc);
        let mut names: Option<[Vec<FaceName>; 3]> = None;
        for (o, i) in [(0.125, 0.25), (0.25, 0.125)] {
            params(&mut doc, &[("o", o), ("i", i)]);
            let model = clean(&doc);
            let outside = 12.0 + 14.0 * o + PI * o * o - (4.0 - 2.0 * i) * (3.0 - 2.0 * i);
            let around = PI * ((0.5 + i) * (0.5 + i) - (0.5 - o) * (0.5 - o));
            let round = BodyRef {
                feature: walls,
                output: 1,
            };
            let bodies = [BodyRef::first(walls), BodyRef::first(frame), round];
            for (body, area) in bodies.into_iter().zip([outside, outside, around]) {
                assert_volume(&model, body, 3.0 * area);
            }
            // Four flat sides and four corners outside, four inside.
            let found = bodies.map(|body| all_named(&model, body));
            assert_eq!(found[1].len(), 2 + 8 + 4);
            // The face on the material's side of the hole's edge is "in",
            // though it lies outside the circle.
            for (name, radius) in found[2].iter().filter_map(|name| {
                let step = name.path.first()?;
                Some((
                    name,
                    if *step == (NameStep::Wall { inner: true }) {
                        0.5 + i
                    } else {
                        0.5 - o
                    },
                ))
            }) {
                let face = model.resolve_face(round, name).expect("resolves");
                let Support::Cylinder { radius: r, .. } = support(&model, &face) else {
                    panic!("a cylinder");
                };
                assert!((r - radius).abs() < 1e-12, "{name}: {r}");
            }
            if let Some(before) = &names {
                assert_eq!(&found, before);
            }
            names = Some(found);
        }
        // Corner `k` is where side `k` starts: side 0 runs from the origin.
        let model = clean(&doc);
        let corner = FaceName::new(frame, FaceRole::Side(0))
            .with_step(NameStep::Wall { inner: false })
            .with_step(NameStep::Corner);
        let face = model
            .resolve_face(BodyRef::first(frame), &corner)
            .expect("resolves");
        let Support::Cylinder { axis_point, .. } = support(&model, &face) else {
            panic!("a cylinder");
        };
        let at = model
            .placement_frame(&placement)
            .expect("frame")
            .to_local(axis_point);
        assert!(at.x.abs() < 1e-12 && at.y.abs() < 1e-12, "{at:?}");
    }
}

/// An offset profile keeps the names of its segments, whichever way round
/// the profile is drawn.
#[test]
fn offsets_move_the_named_sides() {
    let corners = [("0", "0"), ("4", "0"), ("4", "3"), ("0", "3")];
    let hole = [("1", "1"), ("3", "1"), ("3", "2"), ("1", "2")];
    let points = |ring: &[(&str, &str)], turned: bool| {
        let mut out: Vec<_> = ring.iter().map(|(x, y)| [e(x), e(y)]).collect();
        if turned {
            out.reverse();
        }
        out
    };
    for placement in [Placement::world(), tilted()] {
        for turned in [[false, false], [true, false], [false, true], [true, true]] {
            let profile = Profile::Polygon(PolygonProfile {
                outer: points(&corners, turned[0]),
                holes: vec![points(&hole, turned[1])],
            });
            let mut doc = Document::new();
            params(&mut doc, &[("d", 0.0)]);
            let body = doc.add_feature("body", extrude(&placement, profile, "1", offset("d")));
            assert_round_trip(&doc);
            // Outward normal of every named side, which the offset keeps,
            // and its distance from the origin.
            let sides = |d: f64| -> Vec<(FaceName, Vec3, f64)> {
                let mut doc = doc.clone();
                params(&mut doc, &[("d", d)]);
                let model = clean(&doc);
                let outer = (4.0 + 2.0 * d) * (3.0 + 2.0 * d);
                let inner = (2.0 - 2.0 * d) * (1.0 - 2.0 * d);
                assert_volume(&model, BodyRef::first(body), outer - inner);
                (all_named(&model, BodyRef::first(body)).into_iter())
                    .map(|name| {
                        let face = model
                            .resolve_face(BodyRef::first(body), &name)
                            .expect("resolves");
                        let Support::Plane { point, normal } = support(&model, &face) else {
                            panic!("a plane");
                        };
                        (name, normal, point.dot(normal))
                    })
                    .collect()
            };
            let before = sides(0.0);
            for d in [0.25, -0.25] {
                for (old, new) in before.iter().zip(sides(d)) {
                    let cap = matches!(old.0.role, FaceRole::CapStart | FaceRole::CapEnd);
                    let moved = if cap { 0.0 } else { d };
                    assert_eq!(old.0, new.0);
                    assert!((old.1 - new.1).norm() < 1e-12, "{turned:?} {}", old.0);
                    assert!(
                        (new.2 - old.2 - moved).abs() < 1e-12,
                        "{turned:?} {}",
                        old.0
                    );
                }
            }
        }
    }
}

/// Options shape the tool of a cut, a boss and their patterns alike.
#[test]
fn shaped_tools_cut_add_and_repeat() {
    let t: f64 = 0.125;
    let pocket = frustum([2.0, 1.0], [2.0 - 2.0 * t, 1.0 - 2.0 * t], 1.0);
    for placement in [Placement::world(), tilted()] {
        for (mode, sign) in [
            (CombineMode::Cut as fn(BodyRef) -> CombineMode, -1.0),
            (CombineMode::Add, 1.0),
        ] {
            let mut doc = Document::new();
            let plate = doc.add_feature(
                "plate",
                extrude(
                    &placement,
                    rect("0", "0", "4", "20"),
                    "2",
                    ExtrudeOptions::default(),
                ),
            );
            let seed = doc.add_feature(
                "seed",
                FeatureKind::Extrude {
                    placement: placement.clone().with_offset(e3("0", "0", "2")),
                    profile: rect("1", "1", "3", "2"),
                    distance: e(if sign < 0.0 { "-1" } else { "1" }),
                    mode: mode(BodyRef::first(plate)),
                    options: Box::new(drafted(ExtrudeExtent::OneSided, "atan(1 / 8)", false)),
                },
            );
            let frame = doc.regenerate().placement_frame(&placement).expect("frame");
            let row = doc.add_feature(
                "row",
                FeatureKind::Pattern {
                    seed,
                    target: BodyRef::first(seed),
                    layout: PatternLayout::Linear {
                        direction: [frame.y().x, frame.y().y, frame.y().z].map(crate::Expr::number),
                        spacing: e("2"),
                        count: e("8"),
                    },
                },
            );
            assert_round_trip(&doc);
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(row), 160.0 + sign * 8.0 * pocket);
            assert_eq!(all_named(&model, BodyRef::first(row)).len(), 6 + 8 * 5);
            assert_eq!(model.difference(&doc.regenerate_one_by_one()), None);
        }
    }
}

#[test]
fn impossible_options_fail_typed() {
    let world = Placement::world();
    let plate = || rect("0", "0", "4", "2");
    let of = |distance, options| failure(extrude(&world, plate(), distance, options));
    let symmetric = ExtrudeOptions {
        extent: ExtrudeExtent::Symmetric,
        ..ExtrudeOptions::default()
    };
    let input = |failure| match failure {
        FeatureFailure::InvalidInput(input) => input,
        other => panic!("{other:?}"),
    };
    assert!(matches!(
        input(of("-1", symmetric)),
        InputError::NonPositive { value: -1.0, .. }
    ));
    assert!(matches!(
        input(of("1", two_sided("-1"))),
        InputError::Negative { value: -1.0, .. }
    ));
    assert!(matches!(
        input(of("-1", two_sided("1"))),
        InputError::Negative { value: -1.0, .. }
    ));
    assert_eq!(input(of("0", two_sided("0"))), InputError::ZeroDistance);
    assert!(matches!(
        input(of("1", wall("-1", "1"))),
        InputError::Negative { .. }
    ));
    // The wall inward of the outline meets the one around the hole.
    let rectangle = |x0, y0, x1, y1| match rect(x0, y0, x1, y1) {
        Profile::Polygon(polygon) => polygon.outer,
        Profile::Sketch(_) => Vec::new(),
    };
    let ring = Profile::Polygon(PolygonProfile {
        outer: rectangle("0", "0", "6", "4"),
        holes: vec![rectangle("1", "1", "3", "3")],
    });
    let failed = input(failure(extrude(&world, ring, "1", wall("0", "0.75"))));
    let (outlines, walls) = (2, 1);
    assert_eq!(failed, InputError::WallsMeet { outlines, walls });
    // Regions the generator refuses keep its reason.
    let fault = |failure| match failure {
        FeatureFailure::SweepRefused {
            profile: 0,
            refusal: SolidRefusal::InvalidRegion(fault),
        } => fault.kind(),
        other => panic!("{other:?}"),
    };
    let steep = drafted(ExtrudeExtent::OneSided, "45 deg", false);
    assert_eq!(fault(of("1.5", steep)), RegionFaultKind::SectionCollapses);
    assert_eq!(
        fault(of("1", offset("-1.5"))),
        RegionFaultKind::SectionCollapses
    );
    assert_eq!(
        fault(of("1", wall("0", "0"))),
        RegionFaultKind::InvalidDimension
    );
    let flat = drafted(ExtrudeExtent::OneSided, "90 deg", false);
    assert_eq!(fault(of("1", flat)), RegionFaultKind::InvalidDimension);
}
