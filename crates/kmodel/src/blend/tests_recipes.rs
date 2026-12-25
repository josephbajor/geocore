//! Chains of modeling steps ending in a blend, one line of text per step.
//!
//! The language is that of the operation-chain campaign: a current solid,
//! `base`, `unite`, `subtract` and `intersect` with a solid given by its
//! construction, `scale`, `mirror`, `copy`, and `chamfer` or `fillet` with
//! edges chosen by `at x y z` (through the point) or `dir x y z` (parallel).
//! Every recipe can be placed in another frame as a whole.
//!
//! The tests are the campaign's finds about how a blend ends: on a wall
//! narrower than the blend, across or beside an earlier blend, and far from
//! the origin.

use core::f64::consts::PI;

use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

use super::tests::frames;
use super::{BlendError, EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx, EdgeSpan};
use crate::build::{
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, block, cone, cylinder, extrude_profile,
    revolve_profile, sphere,
};
use crate::measure::volume;
use crate::transform::{Transform, transform};

/// Farthest a selected edge may be from its point.
const SELECT: f64 = 1.0e-6;

/// The words of a line, read as numbers placed in a frame.
struct Words<'a> {
    words: std::iter::Peekable<std::str::SplitWhitespace<'a>>,
    place: &'a Frame,
}

impl Words<'_> {
    fn number(&mut self) -> f64 {
        self.words.next().unwrap().parse().unwrap()
    }

    fn pair(&mut self) -> Point2 {
        Point2::new(self.number(), self.number())
    }

    fn point(&mut self) -> Point3 {
        let [x, y, z] = [self.number(), self.number(), self.number()];
        self.place.point_at(x, y, z)
    }

    fn vector(&mut self) -> Vec3 {
        let [x, y, z] = [self.number(), self.number(), self.number()];
        self.place.x() * x + self.place.y() * y + self.place.z() * z
    }

    fn frame(&mut self) -> Frame {
        let (origin, z, x) = (self.point(), self.vector(), self.vector());
        Frame::new(origin, z, x).unwrap()
    }

    fn profile(&mut self) -> Profile {
        let mut loops = vec![Vec::new()];
        while let Some(word) = self.words.next() {
            let segment = match word {
                "|" => {
                    loops.push(Vec::new());
                    continue;
                }
                "L" => ProfileSegment::Line { to: self.pair() },
                "A" => ProfileSegment::Arc {
                    to: self.pair(),
                    center: self.pair(),
                    ccw: self.number() != 0.0,
                },
                "C" => ProfileSegment::Circle {
                    center: self.pair(),
                    radius: self.number(),
                },
                other => panic!("profile segment {other}"),
            };
            loops.last_mut().unwrap().push(segment);
        }
        let outer = loops.remove(0);
        Profile {
            outer,
            holes: loops,
        }
    }

    fn solid(&mut self) -> Brep {
        let kind = self.words.next().unwrap();
        let frame = self.frame();
        match kind {
            "block" => block(&frame, [self.number(), self.number(), self.number()]).unwrap(),
            "cylinder" => cylinder(&frame, self.number(), self.number()).unwrap(),
            "sphere" => sphere(&frame, self.number()).unwrap(),
            "cone" => cone(&frame, self.number(), self.number(), self.number()).unwrap(),
            "extrude" => {
                let height = self.number();
                extrude_profile(&frame, &self.profile(), height).unwrap()
            }
            "revolve" => {
                let (a, b) = (self.pair(), self.pair());
                let axis = RevolveAxis {
                    origin: a,
                    direction: b - a,
                };
                let sweep = match self.number() {
                    0.0 => RevolveSweep::Full,
                    angle => RevolveSweep::Angle(angle),
                };
                revolve_profile(&frame, &self.profile(), axis, sweep).unwrap()
            }
            other => panic!("solid {other}"),
        }
    }

    fn edges(&mut self, brep: &Brep) -> Vec<EdgeIx> {
        let mut out: Vec<EdgeIx> = Vec::new();
        while let Some(word) = self.words.next() {
            let found: Vec<EdgeIx> = match word {
                "at" => {
                    let p = self.point();
                    let through = |edge: &usize| distance(brep, *edge, p) <= SELECT;
                    (0..brep.edges.len()).filter(through).map(EdgeIx).collect()
                }
                "dir" => {
                    let way = self.vector();
                    let along = |edge: &usize| match &brep.curves[brep.edges[*edge].curve.0] {
                        BrepCurve::Line(line) => line.dir().cross(way).norm() <= SELECT,
                        _ => false,
                    };
                    (0..brep.edges.len()).filter(along).map(EdgeIx).collect()
                }
                other => panic!("selector {other}"),
            };
            assert!(!found.is_empty(), "nothing selected");
            for edge in found {
                if !out.contains(&edge) {
                    out.push(edge);
                }
            }
        }
        out
    }
}

/// Distance of `p` from a line or circle edge.
fn distance(brep: &Brep, edge: usize, p: Point3) -> f64 {
    let data = &brep.edges[edge];
    let curve = &brep.curves[data.curve.0];
    match (curve, data.span) {
        (BrepCurve::Line(line), EdgeSpan::Bounded { range, .. }) => {
            let t = (p - line.origin()).dot(line.dir()).clamp(range.0, range.1);
            line.eval(t).dist(p)
        }
        (BrepCurve::Circle(circle), span) => {
            let f = circle.frame();
            let to = p - f.origin();
            let t = kcore::math::atan2(to.dot(f.y()), to.dot(f.x()));
            let turn = core::f64::consts::TAU;
            let near = match span {
                EdgeSpan::Bounded { range, .. } => {
                    let t = range.0 + (t - range.0).rem_euclid(turn);
                    if t > range.1 {
                        return f64::INFINITY;
                    }
                    t
                }
                EdgeSpan::Ring => t,
            };
            circle.eval(near).dist(p)
        }
        _ => f64::INFINITY,
    }
}

/// Run the steps of `text`, placed in `place`. Everything but a blend must
/// succeed; the first blend refused ends the recipe.
pub(super) fn cook(text: &str, place: &Frame) -> Result<Brep, BlendError> {
    let mut current = Brep::default();
    for line in text.lines() {
        let line = line.split('#').next().unwrap().trim();
        let mut words = Words {
            words: line.split_whitespace().peekable(),
            place,
        };
        let Some(head) = words.words.next() else {
            continue;
        };
        let map = |t: Result<Transform, _>, solid: &Brep| transform(solid, &t.unwrap()).unwrap();
        current = match head {
            "base" => words.solid(),
            "unite" => boolean(&current, &words.solid(), BoolOp::Unite).unwrap(),
            "subtract" => boolean(&current, &words.solid(), BoolOp::Subtract).unwrap(),
            "intersect" => boolean(&current, &words.solid(), BoolOp::Intersect).unwrap(),
            "scale" => map(Transform::scaling(words.point(), words.number()), &current),
            "copy" => {
                let way = words.vector();
                let turn = Transform::rotation(words.point(), words.vector(), words.number());
                let turned = map(turn, &current);
                map(Transform::translation(way), &turned)
            }
            "mirror" => {
                let image = map(
                    Transform::reflection(words.point(), words.vector()),
                    &current,
                );
                match words.words.next().unwrap() {
                    "unite" => boolean(&current, &image, BoolOp::Unite).unwrap(),
                    _ => image,
                }
            }
            "chamfer" | "fillet" => {
                let size = words.number();
                let blend = if head == "chamfer" {
                    EdgeBlend::Chamfer { distance: size }
                } else {
                    EdgeBlend::Fillet { radius: size }
                };
                let edges = words.edges(&current);
                blend_edges(&current, &edges, blend)?
            }
            other => panic!("step {other}"),
        };
    }
    Ok(current)
}

/// Placement `k` of a fixed sequence of general positions within 50 of the
/// origin.
fn somewhere(k: u64) -> Frame {
    let r = |i: u64| {
        let mut h = (k * 7919 + i * 104_729 + 12_345).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        h ^= h >> 31;
        h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        h ^= h >> 29;
        (h % 2_000_001) as f64 / 1.0e6 - 1.0
    };
    Frame::new(
        Point3::new(50.0 * r(1), 50.0 * r(2), 50.0 * r(3)),
        Vec3::new(r(4), r(5), r(6)),
        Vec3::new(r(7), r(8), r(9)),
    )
    .unwrap()
}

/// `recipe` gives a sound solid of the volume `right` at every place.
fn assert_volume(recipe: &str, places: &[Frame], right: f64) {
    for place in places {
        let made = cook(recipe, place).unwrap_or_else(|e| panic!("{recipe}: {e:?}"));
        crate::check::check_brep(&made, Default::default()).unwrap();
        let v = volume(&made).unwrap();
        assert!(
            (v - right).abs() < 1.0e-10 * right,
            "{recipe}: {v} vs {right}"
        );
    }
}

/// A body whose front wall `y = 0` turns back by 45 degrees at `x = 20`, and
/// a boss standing in it across that corner.
const CORNER: &str = "base extrude 0 0 0 0 0 1 1 0 0 40 L 20 0 L 40 -20 L 40 -40 L 0 -40 L 0 0
    unite block 21 0 20 0 0 1 1 0 0 6 20 10";

/// The volumes a chamfer and a fillet of 3 take from that boss's lower edge
/// `x = 18`: the section over 10 of edge, and beyond `x = 20` the wedge
/// between the two walls, `∫₀¹ (1 − u) h(u) du` with `h` the height of the
/// section at `u` from its far end.
fn corner_volumes() -> [f64; 2] {
    let asin = |x: f64| kcore::math::atan2(x, (1.0 - x * x).sqrt());
    let root = 0.5 * (8.0_f64.sqrt() + 9.0 * asin(1.0 / 3.0));
    let wedge = 1.5 - root + (27.0 - 8.0 * 8.0_f64.sqrt()) / 3.0;
    [45.0 + 1.0 / 6.0, 90.0 * (1.0 - 0.25 * PI) + wedge]
}

/// The wall the edge ends on turns away within the blend's width: the blend
/// runs on to the next wall, whether it cuts or fills.
#[test]
fn a_blend_runs_on_where_its_end_wall_turns_away() {
    for (kind, moved) in ["chamfer", "fillet"].into_iter().zip(corner_volumes()) {
        let blend = format!("{kind} 3 at 18 5 15");
        assert_volume(&format!("{CORNER}\n{blend}"), &frames(), 56_680.0 - moved);
        // The same solid as a cavity: its edges are concave.
        for place in frames() {
            let solid = cook(CORNER, &place).unwrap();
            let around = block(&place, [200.0; 3]).unwrap();
            let around = boolean(&around, &solid, BoolOp::Subtract).unwrap();
            let edges = Words {
                words: "at 18 5 15".split_whitespace().peekable(),
                place: &place,
            }
            .edges(&around);
            let shape = match kind {
                "chamfer" => EdgeBlend::Chamfer { distance: 3.0 },
                _ => EdgeBlend::Fillet { radius: 3.0 },
            };
            let v = volume(&blend_edges(&around, &edges, shape).unwrap()).unwrap();
            let right = 8.0e6 - 56_680.0 + moved;
            assert!(
                (v - right).abs() < 1.0e-10 * right,
                "{kind}: {v} vs {right}"
            );
        }
    }
}

/// The tool that stops at the plane of the first wall moves its own volume,
/// meets both faces and leaves no strip, but a sliver of the face beside the
/// blend: the certificate on new edges refuses it.
#[test]
fn a_blend_that_stops_before_its_face_does_is_refused() {
    use super::plan::{Job, Traced, lineage, place as apply};
    use super::section::Size;
    use super::trace::Labels;
    for place in frames() {
        let solid = cook(CORNER, &place).unwrap();
        let edges = Words {
            words: "at 18 5 15".split_whitespace().peekable(),
            place: &place,
        }
        .edges(&solid);
        let edge = edges[0];
        for size in [Size::Distances([3.0; 2]), Size::Radius(3.0)] {
            let rail = super::rail::rail(&solid, edge, edge, size, None).unwrap();
            let mut labels = Labels::new().unwrap();
            let labelled = labels.label(&solid);
            let range = rail.span.unwrap().0;
            let tool = super::cell::swept(&labelled, &rail, Some(range), 0, &mut labels).unwrap();
            let made = apply(&labelled, None, &tool.brep, true, edge).unwrap();
            let job = Job {
                edge,
                origin: super::FaceOrigin::Edge(edge),
                report: edge,
                near: Vec::new(),
            };
            let site = Traced::itself(solid.clone());
            let read = lineage(&made, &labels, &site, &[job], &[rail], &[]);
            assert_eq!(read.unwrap_err(), BlendError::Interference { edge });
        }
    }
}

/// The wall in front turns away and back towards the edge: no one way to
/// continue it through the boss.
#[test]
fn an_end_wall_that_zigzags_under_the_blend_is_refused() {
    let recipe = "base extrude 0 0 0 0 0 1 1 0 0 40 L 19 0 L 20 -1 L 40 -1 L 40 -40 L 0 -40 L 0 0
        unite block 21 0 20 0 0 1 1 0 0 6 20 10
        chamfer 3 at 18 5 15";
    for place in frames() {
        let refusal = cook(recipe, &place).unwrap_err();
        assert!(
            matches!(
                refusal,
                BlendError::OutsideDomain {
                    reason: super::BlendDomain::End,
                    ..
                }
            ),
            "{refusal:?}"
        );
    }
}

/// Four fillets around one face of a block, in millimetres and general
/// position: with `w` the width at depth `z`, `∫ 2w(a + b) − 4w² dz` goes.
#[test]
fn a_filleted_rim_is_built_wherever_the_block_is() {
    let recipe = "base block 0 0 0 0 0 1 1 0 0 86.25 31.5 36
        fillet 6.6 at 10 15.75 18 at 10 -15.75 18 at 43.125 3 18 at -43.125 3 18";
    let (a, b, r) = (86.25, 31.5, 6.6_f64);
    let gone = 2.0 * (a + b) * r * r * (1.0 - 0.25 * PI) - 4.0 * r.powi(3) * (5.0 / 3.0 - 0.5 * PI);
    let places: Vec<Frame> = (0..16).map(somewhere).collect();
    assert_volume(recipe, &places, a * b * 36.0 - gone);
}

/// A chamfer around a face whose corners are rounded: the area `P w − π w²`
/// goes at width `w`.
#[test]
fn a_chamfer_crosses_earlier_fillets() {
    let recipe = "base block 0 0 0 0 0 1 1 0 0 35.75 49.25 20.75
        fillet 3.8 dir 0 0 1
        chamfer 2.2 at 0 24.625 10.375 at 0 -24.625 10.375 at 17.875 0 10.375 at -17.875 0 10.375 \
        at 16.762005768503 23.512005768503 10.375 at 16.762005768503 -23.512005768503 10.375 \
        at -16.762005768503 23.512005768503 10.375 at -16.762005768503 -23.512005768503 10.375";
    let (a, b, r, d) = (35.75, 49.25, 3.8_f64, 2.2_f64);
    let whole = (a * b - (4.0 - PI) * r * r) * 20.75;
    let round = 2.0 * (a + b) - 2.0 * (4.0 - PI) * r;
    let gone = 0.5 * round * d * d - PI * d.powi(3) / 3.0;
    assert_volume(
        recipe,
        &[frames()[0], frames()[1], somewhere(3)],
        whole - gone,
    );
}

/// A chamfer around a face one corner of which is chamfered already. The
/// tools of the two edges beside the short one overlap under the short one's
/// own blend, which is no interference until that blend is gone.
#[test]
fn a_chamfer_beside_an_earlier_chamfer() {
    let recipe = |d: f64| {
        format!(
            "base block 0 0 17 0 0 1 1 0 0 78 34 34
            chamfer 3 at -39 17 12
            chamfer {d} at -39 -5 34 at -37.5 15.5 34 at -10 -17 34 at -8 17 34 at 39 -4 34"
        )
    };
    let half = 2.0_f64.sqrt() - 1.0;
    let short = 3.0 * 2.0_f64.sqrt();
    let right = |d: f64| {
        let round = 218.0 + short;
        90_015.0 - 0.5 * round * d * d + (3.0 + 2.0 * half) * d.powi(3) / 3.0
    };
    // The short blend's inner edge is `3√2 − 2 d tan 22.5°` long.
    let limit = 0.5 * short / half;
    for d in [1.0, 2.3, limit - 0.02] {
        assert_volume(&recipe(d), &frames(), right(d));
    }
    for place in frames() {
        for d in [limit + 0.02, 6.0] {
            let refusal = cook(&recipe(d), &place).unwrap_err();
            assert!(
                matches!(refusal, BlendError::Interference { .. }),
                "{refusal:?}"
            );
        }
    }
}

/// Blends the campaign once lost: around a face in general position, across
/// earlier blends and beside them, on bodies of several steps.
#[test]
fn recipes_the_campaign_once_lost() {
    let text = include_str!("../../tests/fixtures/blend/campaign.txt");
    let mut count = 0;
    for part in text.split("recipe ").skip(1) {
        let (head, steps) = part.split_once('\n').unwrap();
        let mut words = head.split_whitespace();
        let name = words.next().unwrap();
        let [v, a] = [(); 2].map(|()| words.next().unwrap().parse::<f64>().unwrap());
        let steps = steps.split("end\n").next().unwrap();
        for place in frames() {
            let made = cook(steps, &place).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            crate::check::check_brep(&made, Default::default()).unwrap();
            let got = [volume(&made).unwrap(), crate::measure::area(&made).unwrap()];
            assert!((got[0] - v).abs() < 1.0e-8 * v, "{name}: {got:?} vs {v}");
            assert!((got[1] - a).abs() < 1.0e-8 * a, "{name}: {got:?} vs {a}");
        }
        count += 1;
    }
    assert_eq!(count, 8);
}

/// A fillet along an arc that ends on a chamfer: the chamfer's plane misses
/// the arc's axis and cuts the fillet's torus in a quartic, an edge of the
/// blended solid that the engine cannot build. Volume from OpenCascade.
#[test]
fn a_fillet_ending_on_a_chamfer_across_an_arc() {
    let recipe = "base revolve 0 0 0 0 -1 0 1 0 0 0 0 0 1 3.141592653589793 \
        L 50 0 L 50 9.5 L 30 9.5 L 30 0
        chamfer 2 dir 0 0 1
        fillet 1 at 18 24 0";
    for place in frames() {
        let result = cook(recipe, &place);
        super::tests_campaign::right_or_no_curve("half ring", result, 23_780.685_320_367_793);
    }
}

/// Development aid: run the recipes of the file `BLEND_RECIPES` in both
/// frames and print what comes out.
#[test]
#[ignore = "needs a file named in the environment"]
fn cook_named_file() {
    let text = std::fs::read_to_string(std::env::var("BLEND_RECIPES").unwrap()).unwrap();
    for recipe in text.split("recipe ").skip(1) {
        let (name, steps) = recipe.split_once('\n').unwrap();
        let steps = steps.split("\nend").next().unwrap();
        for place in frames() {
            let start = std::time::Instant::now();
            let said = match std::panic::catch_unwind(|| cook(steps, &place)) {
                Ok(Ok(solid)) => format!(
                    "V {:.9} A {:.9} faces {}",
                    volume(&solid).unwrap(),
                    crate::measure::area(&solid).unwrap(),
                    solid.faces.len()
                ),
                Ok(Err(error)) => format!("{error:?}"),
                Err(_) => "PANIC".into(),
            };
            println!("{name}: {said} ({:.1?})", start.elapsed());
        }
    }
}

/// Development aid: how often each recipe of `BLEND_RECIPES` is refused over
/// `BLEND_FRAMES` placements.
#[test]
#[ignore = "needs a file named in the environment"]
fn cook_named_file_everywhere() {
    let text = std::fs::read_to_string(std::env::var("BLEND_RECIPES").unwrap()).unwrap();
    let count: u64 = std::env::var("BLEND_FRAMES").unwrap().parse().unwrap();
    for recipe in text.split("recipe ").skip(1) {
        let (name, steps) = recipe.split_once('\n').unwrap();
        let steps = steps.split("\nend").next().unwrap();
        let mut said: std::collections::BTreeMap<String, usize> = Default::default();
        for k in 0..count {
            let place = somewhere(k);
            let what = match cook(steps, &place) {
                Ok(solid) => format!("V {:.6}", volume(&solid).unwrap()),
                Err(BlendError::Boolean { error, .. }) => {
                    let text = format!("{error:?}");
                    text.split(" at:").next().unwrap().to_string()
                }
                Err(error) => format!("{error:?}"),
            };
            *said.entry(what).or_default() += 1;
        }
        println!("{name}");
        for (what, n) in said {
            println!("   {n:4} {what}");
        }
    }
}
