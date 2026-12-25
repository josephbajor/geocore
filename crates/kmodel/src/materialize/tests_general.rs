//! General-tier oracles: rotated frames, tangent joins, cavities, multiple
//! solids, and determinism.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Point2;
use ktopo::check::CheckOutcome;
use ktopo::store::Store;

use super::tests::{Expect, Lcg, Measured, oracle, oracle_with};
use super::{LoweringTier, materialize_with_report};
use ktopo::entity::Sense;

use crate::brep::{
    Brep, BrepShell, BrepSolid, CurveIx, EdgeIx, EdgeSpan, FaceIx, SurfaceIx, VertexIx,
};
use crate::build::{Profile, ProfileSegment, block, cylinder, extrude_profile};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line { to: p(x, y) }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64, ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: p(x, y),
        center: p(cx, cy),
        ccw,
    }
}

fn circle(cx: f64, cy: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: p(cx, cy),
        radius,
    }]
}

fn slot(x0: f64, x1: f64, y: f64, r: f64) -> Vec<ProfileSegment> {
    vec![
        line(x1, y - r),
        arc(x1, y + r, x1, y, true),
        line(x0, y + r),
        arc(x0, y - r, x0, y, true),
    ]
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<ProfileSegment> {
    vec![line(x1, y0), line(x1, y1), line(x0, y1), line(x0, y0)]
}

fn outer(segments: Vec<ProfileSegment>) -> Profile {
    Profile {
        outer: segments,
        holes: Vec::new(),
    }
}

/// One swept shape: name, generator, closed-form volume and curved area.
pub(crate) struct Case {
    pub(crate) name: &'static str,
    pub(crate) make: Box<dyn Fn(&Frame) -> Brep>,
    pub(crate) expect: Expect,
}

const HEIGHT: f64 = 0.75;

fn swept(name: &'static str, profile: Profile, area: f64, curved_length: f64) -> Case {
    Case {
        name,
        make: Box::new(move |frame| extrude_profile(frame, &profile, HEIGHT).unwrap()),
        expect: Expect {
            volume: area * HEIGHT,
            curved_area: curved_length * HEIGHT,
        },
    }
}

/// `build::block`, `build::cylinder`, and every pinned extruded profile.
pub(crate) fn cases() -> Vec<Case> {
    let quarter = 0.5 * PI;
    vec![
        Case {
            name: "block",
            make: Box::new(|frame| block(frame, [2.0, 3.0, 4.0]).unwrap()),
            expect: Expect {
                volume: 24.0,
                curved_area: 0.0,
            },
        },
        Case {
            name: "cylinder",
            make: Box::new(|frame| cylinder(frame, 1.25, 3.0).unwrap()),
            expect: Expect {
                volume: PI * 1.25 * 1.25 * 3.0,
                curved_area: 2.0 * PI * 1.25 * 3.0,
            },
        },
        swept(
            "slot",
            outer(slot(-1.0, 1.0, 0.0, 0.5)),
            2.0 + PI * 0.25,
            PI,
        ),
        swept(
            "rounded rectangle",
            outer(vec![
                line(1.5, -1.0),
                arc(2.0, -0.5, 1.5, -0.5, true),
                line(2.0, 0.5),
                arc(1.5, 1.0, 1.5, 0.5, true),
                line(-1.5, 1.0),
                arc(-2.0, 0.5, -1.5, 0.5, true),
                line(-2.0, -0.5),
                arc(-1.5, -1.0, -1.5, -0.5, true),
            ]),
            8.0 - (4.0 - PI) * 0.25,
            4.0 * quarter * 0.5,
        ),
        swept(
            "D-shape",
            outer(vec![line(0.0, 1.0), arc(0.0, -1.0, 0.0, 0.0, true)]),
            0.5 * PI,
            PI,
        ),
        swept(
            "D-shape crossing the angular origin",
            outer(vec![line(0.0, -1.0), arc(0.0, 1.0, 0.0, 0.0, true)]),
            0.5 * PI,
            PI,
        ),
        swept(
            "plate with circular holes",
            Profile {
                outer: rectangle(0.0, 0.0, 6.0, 4.0),
                holes: vec![circle(1.5, 2.0, 0.5), circle(4.5, 2.0, 0.5)],
            },
            24.0 - 2.0 * PI * 0.25,
            2.0 * PI,
        ),
        swept(
            "plate with slot hole",
            Profile {
                outer: rectangle(0.0, 0.0, 6.0, 4.0),
                holes: vec![slot(2.0, 4.0, 2.0, 0.5)],
            },
            24.0 - (2.0 + PI * 0.25),
            PI,
        ),
        swept(
            "annulus",
            Profile {
                outer: circle(0.0, 0.0, 2.0),
                holes: vec![circle(0.0, 0.0, 1.0)],
            },
            3.0 * PI,
            6.0 * PI,
        ),
        swept("disk", outer(circle(0.25, -0.5, 1.5)), PI * 2.25, 3.0 * PI),
    ]
}

/// Frames fully exercised (tessellation and X_T) per shape; the remaining
/// frames run every other oracle.
const EXCHANGED_FRAMES: usize = 3;

/// Full outcomes per tier over the seeded frames:
/// `[certified Valid, certified Indeterminate, general Valid, general
/// Indeterminate]`.
fn tally(measured: &[Measured]) -> [usize; 4] {
    let mut tally = [0; 4];
    for m in measured {
        let tier = match m.tier {
            LoweringTier::Certified => 0,
            LoweringTier::General => 2,
        };
        let outcome = usize::from(m.full != CheckOutcome::Valid);
        tally[tier + outcome] += 1;
    }
    tally
}

/// Run one generator under the 40 seeded generic rigid frames and return
/// its tally; every body passes the oracle battery.
fn sweep(name: &str) -> [usize; 4] {
    let mut lcg = Lcg(0x5eed_f00d);
    let frames: Vec<Frame> = (0..40).map(|_| lcg.frame()).collect();
    let case = cases().into_iter().find(|case| case.name == name).unwrap();
    let mut measured = Vec::new();
    for (index, frame) in frames.iter().enumerate() {
        let brep = (case.make)(frame);
        measured.extend(oracle_with(&brep, &[case.expect], index < EXCHANGED_FRAMES));
    }
    tally(&measured)
}

// Pinned `[certified Valid, certified Indeterminate, general Valid, general
// Indeterminate]` over the same 40 frames, one test per generator.

#[test]
fn rotated_blocks_stay_certified() {
    assert_eq!(sweep("block"), [40, 0, 0, 0]);
}

#[test]
fn rotated_cylinders_stay_certified() {
    assert_eq!(sweep("cylinder"), [40, 0, 0, 0]);
}

#[test]
fn rotated_slots_materialize() {
    assert_eq!(sweep("slot"), [8, 2, 25, 5]);
}

#[test]
fn rotated_rounded_rectangles_materialize() {
    assert_eq!(sweep("rounded rectangle"), [0, 0, 13, 27]);
}

#[test]
fn rotated_d_shapes_materialize() {
    assert_eq!(sweep("D-shape"), [39, 0, 1, 0]);
    assert_eq!(sweep("D-shape crossing the angular origin"), [39, 0, 1, 0]);
}

#[test]
fn rotated_plates_with_holes_materialize() {
    assert_eq!(sweep("plate with circular holes"), [0, 40, 0, 0]);
    assert_eq!(sweep("plate with slot hole"), [2, 1, 18, 19]);
}

#[test]
fn rotated_annuli_and_disks_materialize() {
    // Annuli certify through the revolution-shell theorem.
    assert_eq!(sweep("annulus"), [40, 0, 0, 0]);
    assert_eq!(sweep("disk"), [40, 0, 0, 0]);
}

#[test]
fn world_aligned_generators_keep_the_certified_tier() {
    let frame = Frame::world();
    for case in cases() {
        let measured = oracle(&(case.make)(&frame), &[case.expect]);
        assert_eq!(measured[0].tier, LoweringTier::Certified, "{}", case.name);
    }
}

#[test]
fn materializing_twice_gives_identical_journals_and_exchange_bytes() {
    let mut lcg = Lcg(7);
    let frame = lcg.frame();
    for case in cases() {
        let brep = (case.make)(&frame);
        let run = || {
            let mut store = Store::new();
            let mut transaction = store.transaction().unwrap();
            let lowered =
                materialize_with_report(&mut transaction, &brep, Tolerances::default()).unwrap();
            let body = lowered[0].body;
            let journal = transaction.commit_checked(&[body]).unwrap();
            (journal, kxt::export_text(&store, body).unwrap())
        };
        let (first, second) = (run(), run());
        assert_eq!(first.0, second.0, "{}", case.name);
        assert_eq!(first.1, second.1, "{}", case.name);
    }
}

/// Profiles whose arcs meet tangentially: S-curves (opposite curvature) and
/// a same-sign pair with different radii.
fn tangent_cases() -> Vec<Case> {
    let segment = |r: f64| 0.5 * r * r * (0.5 * PI - 1.0);
    // Half the angle each unit circle at distance 1.2 subtends of the other.
    let half_lens = kcore::math::atan2(0.8, 0.6);
    vec![
        swept(
            "S-curve bump then dip",
            outer(vec![
                line(4.0, 0.0),
                line(4.0, 2.0),
                line(3.0, 2.0),
                arc(2.5, 1.5, 3.0, 1.5, true),
                arc(2.0, 1.0, 2.0, 1.5, false),
                line(0.0, 1.0),
                line(0.0, 0.0),
            ]),
            5.5,
            0.5 * PI,
        ),
        swept(
            "S-curve dip then bump",
            outer(vec![
                line(4.0, 0.0),
                line(4.0, 1.0),
                line(3.0, 1.0),
                arc(2.5, 1.5, 3.0, 1.5, false),
                arc(2.0, 2.0, 2.0, 1.5, true),
                line(0.0, 2.0),
                line(0.0, 0.0),
            ]),
            6.5,
            0.5 * PI,
        ),
        swept(
            "same-sign tangent arcs of radii 1 and 2",
            outer(vec![
                line(4.0, 0.0),
                arc(5.0, 1.0, 4.0, 1.0, true),
                arc(3.0, 3.0, 3.0, 1.0, true),
                line(0.0, 3.0),
                line(0.0, 0.0),
            ]),
            12.5 + segment(1.0) + segment(2.0),
            1.5 * PI,
        ),
        // Shapes of Boolean results: the union of two parallel overlapping
        // cylinders (partial cylinder faces meeting at rulings), and a slot
        // plate with a circular hole (planar faces with arcs and a hole).
        swept(
            "union of two overlapping disks",
            outer(vec![
                arc(0.6, 0.8, 1.2, 0.0, true),
                arc(0.6, -0.8, 0.0, 0.0, true),
            ]),
            2.0 * PI - 2.0 * (half_lens - 0.48),
            2.0 * (2.0 * PI - 2.0 * half_lens),
        ),
        swept(
            "slot plate with a circular hole",
            Profile {
                outer: slot(-2.0, 2.0, 0.0, 1.0),
                holes: vec![circle(1.0, 0.0, 0.5)],
            },
            8.0 + PI - 0.25 * PI,
            2.0 * PI + PI,
        ),
    ]
}

fn tangent_sweep(name: &str, frames: usize) -> [usize; 4] {
    let mut lcg = Lcg(0x5eed_f00d);
    let case = tangent_cases()
        .into_iter()
        .find(|case| case.name == name)
        .unwrap();
    let mut measured = Vec::new();
    for index in 0..frames {
        let frame = if index == 0 {
            Frame::world()
        } else {
            lcg.frame()
        };
        let brep = (case.make)(&frame);
        measured.extend(oracle_with(&brep, &[case.expect], index < EXCHANGED_FRAMES));
    }
    tally(&measured)
}

// Pinned over the world frame plus 15 seeded generic frames.

#[test]
fn s_curve_profiles_materialize() {
    assert_eq!(tangent_sweep("S-curve bump then dip", 16), [0, 0, 13, 3]);
    assert_eq!(tangent_sweep("S-curve dip then bump", 16), [0, 0, 13, 3]);
}

#[test]
fn boolean_shaped_profiles_materialize() {
    assert_eq!(
        tangent_sweep("union of two overlapping disks", 8),
        [7, 0, 1, 0]
    );
    assert_eq!(
        tangent_sweep("slot plate with a circular hole", 8),
        [1, 0, 0, 7]
    );
}

#[test]
fn same_sign_tangent_arcs_of_different_radii_materialize() {
    assert_eq!(
        tangent_sweep("same-sign tangent arcs of radii 1 and 2", 16),
        [0, 0, 9, 7]
    );
}

/// Append `source`'s first solid's outer shell to `target`, optionally
/// inverted (face senses flipped, loops reversed), and return its faces.
fn append_shell(target: &mut Brep, source: &Brep, invert: bool) -> Vec<FaceIx> {
    let (s, c, v, e, f) = (
        target.surfaces.len(),
        target.curves.len(),
        target.vertices.len(),
        target.edges.len(),
        target.faces.len(),
    );
    target.surfaces.extend(source.surfaces.iter().cloned());
    target.curves.extend(source.curves.iter().cloned());
    target.vertices.extend(source.vertices.iter().cloned());
    for edge in &source.edges {
        let mut edge = edge.clone();
        edge.curve = CurveIx(edge.curve.0 + c);
        if let EdgeSpan::Bounded { vertices, .. } = &mut edge.span {
            *vertices = vertices.map(|vertex| VertexIx(vertex.0 + v));
        }
        target.edges.push(edge);
    }
    for face in &source.faces {
        let mut face = face.clone();
        face.surface = SurfaceIx(face.surface.0 + s);
        for loop_ in &mut face.loops {
            for use_ in &mut loop_.uses {
                use_.edge = EdgeIx(use_.edge.0 + e);
                if invert {
                    use_.sense = flip(use_.sense);
                }
            }
            if invert {
                loop_.uses.reverse();
            }
        }
        if invert {
            face.sense = flip(face.sense);
        }
        target.faces.push(face);
    }
    source.solids[0]
        .outer
        .faces
        .iter()
        .map(|face| FaceIx(face.0 + f))
        .collect()
}

fn flip(sense: Sense) -> Sense {
    match sense {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

fn shifted_frame(frame: &Frame, x: f64, y: f64, z: f64) -> Frame {
    frame.with_origin(frame.point_at(x, y, z))
}

#[test]
fn rotated_solids_with_cavities_materialize() {
    let mut lcg = Lcg(0xca71);
    for index in 0..4 {
        let frame = if index == 0 {
            Frame::world()
        } else {
            lcg.frame()
        };
        let (r, h) = (2.0, 3.0);
        // A cylinder with a block cavity, and a block with a cylindrical one.
        let mut brep = cylinder(&frame, r, h).unwrap();
        let hole = block(&shifted_frame(&frame, 0.2, -0.1, 1.5), [1.0, 1.5, 1.0]).unwrap();
        let faces = append_shell(&mut brep, &hole, true);
        brep.solids[0].cavities.push(BrepShell { faces });
        let measured = oracle_with(
            &brep,
            &[Expect {
                volume: PI * r * r * h - 1.5,
                curved_area: 2.0 * PI * r * h,
            }],
            index < 2,
        );
        assert_eq!(measured.len(), 1);

        let mut brep = block(&frame, [4.0, 4.0, 4.0]).unwrap();
        let hole = cylinder(&shifted_frame(&frame, 0.5, 0.0, -1.0), 1.0, 2.0).unwrap();
        let faces = append_shell(&mut brep, &hole, true);
        brep.solids[0].cavities.push(BrepShell { faces });
        oracle_with(
            &brep,
            &[Expect {
                volume: 64.0 - 2.0 * PI,
                curved_area: 4.0 * PI,
            }],
            index < 2,
        );
    }
}

#[test]
fn rotated_two_solid_breps_materialize() {
    let mut lcg = Lcg(0x2501);
    for index in 0..4 {
        let frame = if index == 0 {
            Frame::world()
        } else {
            lcg.frame()
        };
        let mut brep = block(&frame, [2.0, 3.0, 4.0]).unwrap();
        let other = cylinder(&shifted_frame(&frame, 6.0, 0.0, 0.0), 1.25, 3.0).unwrap();
        let faces = append_shell(&mut brep, &other, false);
        brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        let measured = oracle_with(
            &brep,
            &[
                Expect {
                    volume: 24.0,
                    curved_area: 0.0,
                },
                Expect {
                    volume: PI * 1.25 * 1.25 * 3.0,
                    curved_area: 2.0 * PI * 1.25 * 3.0,
                },
            ],
            index < 2,
        );
        assert_eq!(measured.len(), 2);
    }
}
