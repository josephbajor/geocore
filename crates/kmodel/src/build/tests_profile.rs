//! Profile validation at special positions, against verdicts known from the
//! construction and against the closed-form distance to the outline.

use core::f64::consts::PI;

use kcore::math::sincos;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use super::{BuildError, Profile, ProfileSegment, extrude_profile};
use crate::measure;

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

/// A similarity of the profile plane.
#[derive(Clone, Copy)]
pub(super) struct Similar {
    pub(super) scale: f64,
    angle: f64,
    shift: Vec2,
}

impl Similar {
    pub(super) fn at(&self, q: Point2) -> Point2 {
        let (sin, cos) = sincos(self.angle);
        self.shift + p(q.x * cos - q.y * sin, q.x * sin + q.y * cos) * self.scale
    }

    fn segment(&self, segment: ProfileSegment) -> ProfileSegment {
        match segment {
            ProfileSegment::Line { to } => ProfileSegment::Line { to: self.at(to) },
            ProfileSegment::Arc { to, center, ccw } => ProfileSegment::Arc {
                to: self.at(to),
                center: self.at(center),
                ccw,
            },
            ProfileSegment::Circle { center, radius } => ProfileSegment::Circle {
                center: self.at(center),
                radius: radius * self.scale,
            },
        }
    }

    pub(super) fn all(&self, segments: &[ProfileSegment]) -> Vec<ProfileSegment> {
        segments.iter().map(|s| self.segment(*s)).collect()
    }
}

pub(super) fn placements() -> Vec<Similar> {
    let mut out = Vec::new();
    for scale in [1.0e-3, 1.0, 250.0] {
        for (angle, shift) in [
            (0.0, p(0.0, 0.0)),
            (0.5 * PI, p(0.0, 0.0)),
            (0.7, p(0.3, -1.1)),
            (-2.4, p(12.5, 40.0)),
        ] {
            out.push(Similar {
                scale,
                angle,
                shift,
            });
        }
    }
    out
}

pub(super) fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(3.0, -2.0, 7.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, 1.0, -2.0),
        )
        .unwrap(),
    ]
}

/// Two arcs over the chord from `(-3, 0)` to `(3, 0)`: the upper one a half
/// circle about the origin, the lower one about `(0, 1)`.
fn lens() -> Vec<ProfileSegment> {
    vec![
        arc(-3.0, 0.0, 0.0, 0.0, true),
        arc(3.0, 0.0, 0.0, 1.0, true),
    ]
}

/// A square of half side 4 with a half-circular bite of radius 2 about
/// `(4, 0)`, whose chord is on the right side.
fn bitten() -> Vec<ProfileSegment> {
    vec![
        line(4.0, -4.0),
        line(4.0, -2.0),
        arc(4.0, 2.0, 4.0, 0.0, false),
        line(4.0, 4.0),
        line(-4.0, 4.0),
        line(-4.0, -4.0),
    ]
}

/// A circular hole in the outline's own coordinates.
fn hole_circle(x: f64, y: f64, radius: f64) -> (Point2, f64) {
    (p(x, y), radius)
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Verdict {
    Inside,
    Touches,
    Outside,
}

fn verdict(result: &Result<crate::brep::Brep, BuildError>) -> Verdict {
    match result {
        Ok(_) => Verdict::Inside,
        Err(BuildError::LoopsIntersect {
            first_loop: 0,
            second_loop: 1,
        }) => Verdict::Touches,
        Err(BuildError::HoleOutsideOuter { hole: 0 }) => Verdict::Outside,
        Err(error) => panic!("unexpected refusal {error:?}"),
    }
}

/// Circular holes at exact special positions relative to outer arcs, then
/// moved off them by gaps on either side of the guard band.
#[test]
fn holes_at_special_positions_get_the_verdict_of_the_actual_curves() {
    use Verdict::{Inside, Outside, Touches};
    let lens_area = 4.5 * PI + 10.0 * kcore::math::atan2(3.0, 1.0) - 3.0;
    let bitten_area = 64.0 - 2.0 * PI;
    // (outline, its area, name, circle, verdict)
    let cases = [
        (
            0,
            "test point on the chord",
            hole_circle(0.0, 0.0, 0.5),
            Inside,
        ),
        (
            0,
            "chord across, off centre",
            hole_circle(1.0, 0.25, 0.5),
            Inside,
        ),
        (
            0,
            "resting on the chord",
            hole_circle(0.0, 0.5, 0.5),
            Inside,
        ),
        (
            0,
            "hanging from the chord",
            hole_circle(0.0, -0.5, 0.5),
            Inside,
        ),
        (
            0,
            "concentric with the upper arc",
            hole_circle(0.0, 0.0, 2.0),
            Inside,
        ),
        (
            0,
            "concentric with the lower arc",
            hole_circle(0.0, 1.0, 1.75),
            Inside,
        ),
        (
            0,
            "concentric, crossing the other",
            hole_circle(0.0, 0.0, 2.9),
            Touches,
        ),
        (
            0,
            "centred on the upper arc",
            hole_circle(0.0, 3.0, 0.5),
            Touches,
        ),
        (0, "centred on a joint", hole_circle(3.0, 0.0, 0.5), Touches),
        (
            0,
            "tangent inside, at the pole",
            hole_circle(0.0, 2.5, 0.5),
            Touches,
        ),
        (
            0,
            "tangent inside, at 3-4-5",
            hole_circle(1.5, 2.0, 0.5),
            Touches,
        ),
        (
            0,
            "tangent outside, at the pole",
            hole_circle(0.0, 3.5, 0.5),
            Touches,
        ),
        (0, "through a joint", hole_circle(3.5, 0.0, 0.5), Touches),
        (0, "crossing", hole_circle(0.0, 3.2, 0.5), Touches),
        (
            0,
            "outside, on the chord's line",
            hole_circle(4.0, 0.0, 0.5),
            Outside,
        ),
        (
            0,
            "outside, level with the pole",
            hole_circle(4.0, 3.0, 0.5),
            Outside,
        ),
        (0, "around the outline", hole_circle(0.0, 0.0, 9.0), Outside),
        (
            1,
            "in the bite, on its chord",
            hole_circle(4.0, 0.0, 0.5),
            Outside,
        ),
        (
            1,
            "in the bite, inside the square",
            hole_circle(3.0, 0.0, 0.5),
            Outside,
        ),
        (
            1,
            "in the bite, tangent to it",
            hole_circle(3.0, 0.0, 1.0),
            Touches,
        ),
        (
            1,
            "beside the bite, tangent",
            hole_circle(1.0, 0.0, 1.0),
            Touches,
        ),
        (
            1,
            "beside the bite, clear",
            hole_circle(1.0, 0.0, 0.75),
            Inside,
        ),
        (
            1,
            "level with a bite corner",
            hole_circle(-1.0, 2.0, 0.5),
            Inside,
        ),
        (1, "around the bite", hole_circle(4.0, 0.0, 3.0), Touches),
        (
            1,
            "through a bite corner",
            hole_circle(3.5, 2.0, 0.5),
            Touches,
        ),
    ];
    let outlines = [(lens(), lens_area), (bitten(), bitten_area)];
    for place in placements() {
        for frame in frames() {
            for (outline, name, (center, radius), expected) in cases {
                let (outer, area) = &outlines[outline];
                let radius = radius * place.scale;
                let profile = Profile {
                    outer: place.all(outer),
                    holes: vec![vec![ProfileSegment::Circle {
                        center: place.at(center),
                        radius,
                    }]],
                };
                let height = place.scale;
                let built = extrude_profile(&frame, &profile, height);
                assert_eq!(verdict(&built), expected, "{name} at {}", place.scale);
                // A millimetre part 40 m from the origin loses its volume to
                // rounding; its verdict is what matters there.
                if let (Ok(brep), true) = (built, place.scale >= 1.0) {
                    let exact = (area * place.scale * place.scale - PI * radius * radius) * height;
                    let volume = measure::volume(&brep).unwrap();
                    assert!((volume - exact).abs() <= 1.0e-9 * exact, "{name}");
                }
            }
        }
    }
}

/// Tangent holes moved off the arc by a gap: refused up to the guard band,
/// decided beyond it.
#[test]
fn near_tangent_holes_are_refused_inside_the_guard_band_only() {
    for place in placements() {
        for (gap, clear) in [
            (0.0, false),
            (1.0e-12, false),
            (-1.0e-12, false),
            (1.0e-9, false),
            (5.0e-8, false),
            (2.0e-7, true),
            (1.0e-5, true),
        ] {
            for (center, side) in [
                (p(0.0, 2.5), Verdict::Inside),
                (p(1.5, 2.0), Verdict::Inside),
                (p(0.0, 3.5), Verdict::Outside),
            ] {
                let profile = Profile {
                    outer: place.all(&lens()),
                    holes: vec![vec![ProfileSegment::Circle {
                        center: place.at(center),
                        radius: 0.5 * place.scale - gap,
                    }]],
                };
                let built = extrude_profile(&Frame::world(), &profile, 1.0);
                let expected = if clear { side } else { Verdict::Touches };
                assert_eq!(verdict(&built), expected, "gap {gap} at {}", place.scale);
            }
        }
    }
}

/// Random circles against the lens: inside exactly when the centre is
/// inside and the closed-form distance to the outline exceeds the radius.
#[test]
fn random_holes_agree_with_the_closed_form_distance() {
    // Distance to the arc of `circle` on the side `up` of the chord.
    let to_arc = |q: Point2, cy: f64, radius: f64, up: bool| {
        let v = q - p(0.0, cy);
        let foot = p(0.0, cy) + v * (radius / v.norm());
        if (foot.y > 0.0) == up {
            (v.norm() - radius).abs()
        } else {
            (q - p(3.0, 0.0)).norm().min((q - p(-3.0, 0.0)).norm())
        }
    };
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state as f64 / u64::MAX as f64
    };
    let mut seen = [0; 3];
    for _ in 0..3000 {
        let center = p(8.0 * next() - 4.0, 7.0 * next() - 3.0);
        let radius = 0.05 + 1.5 * next();
        let inside = if center.y > 0.0 {
            center.norm() < 3.0
        } else {
            (center - p(0.0, 1.0)).norm() < 10.0_f64.sqrt()
        };
        let distance =
            to_arc(center, 0.0, 3.0, true).min(to_arc(center, 1.0, 10.0_f64.sqrt(), false));
        // A circle around the whole outline is not reached by these radii.
        let expected = match (distance > radius, inside) {
            (false, _) => Verdict::Touches,
            (true, true) => Verdict::Inside,
            (true, false) => Verdict::Outside,
        };
        seen[expected as usize] += 1;
        let profile = Profile {
            outer: lens(),
            holes: vec![vec![ProfileSegment::Circle { center, radius }]],
        };
        let built = extrude_profile(&Frame::world(), &profile, 1.0);
        assert_eq!(verdict(&built), expected, "{center:?} {radius}");
    }
    assert!(seen.iter().all(|&count| count > 200), "{seen:?}");
}

/// Loops of arcs whose segments come close to each other, and pairs of
/// holes: the expected outcome of each.
#[test]
fn contacts_within_a_loop_and_between_holes_are_decided_on_the_curves() {
    let square = vec![
        line(9.0, -9.0),
        line(9.0, 9.0),
        line(-9.0, 9.0),
        line(-9.0, -9.0),
    ];
    let circle = |x: f64, y: f64, radius: f64| {
        vec![ProfileSegment::Circle {
            center: p(x, y),
            radius,
        }]
    };
    let slot = vec![
        line(1.0, -1.0),
        arc(1.0, 1.0, 1.0, 0.0, true),
        line(-1.0, 1.0),
        arc(-1.0, -1.0, -1.0, 0.0, true),
    ];
    // Four teeth between radii 2 and 3: eight arcs on two shared circles.
    let teeth = |inner: f64, outer: f64| {
        let mut out = Vec::new();
        for k in 0..8 {
            let radius = if k % 2 == 0 { outer } else { inner };
            let other = if k % 2 == 0 { inner } else { outer };
            let (sin, cos) = sincos(0.25 * PI * f64::from(k + 1));
            out.push(arc(radius * cos, radius * sin, 0.0, 0.0, true));
            out.push(line(other * cos, other * sin));
        }
        out
    };
    // A C of radii 2 and 3 whose mouth closes to `mouth`.
    let c_shape = |mouth: f64| {
        let end = |radius: f64, sign: f64| {
            let (sin, cos) = sincos(sign * 0.5 * mouth);
            p(radius * cos, radius * sin)
        };
        let (a, b, c, d) = (end(3.0, 1.0), end(3.0, -1.0), end(2.0, -1.0), end(2.0, 1.0));
        vec![
            arc(b.x, b.y, 0.0, 0.0, true),
            line(c.x, c.y),
            arc(d.x, d.y, 0.0, 0.0, false),
            line(a.x, a.y),
        ]
    };
    type Case = (
        &'static str,
        Vec<ProfileSegment>,
        Vec<Vec<ProfileSegment>>,
        Option<BuildError>,
    );
    let crossing = |loop_index, first, second| {
        Some(BuildError::SelfIntersection {
            loop_index,
            first,
            second,
        })
    };
    let nested = Some(BuildError::NestedHoles {
        first: 0,
        second: 1,
    });
    let meeting = Some(BuildError::LoopsIntersect {
        first_loop: 1,
        second_loop: 2,
    });
    let cases: Vec<Case> = vec![
        ("teeth", teeth(2.0, 3.0), vec![], None),
        (
            "arc back through its neighbour line",
            vec![
                line(2.0, 0.0),
                arc(0.0, -2.0, 2.0, -2.0, false),
                arc(-1.0, 0.0, -2.0, -2.0, true),
                line(-1.0, 3.0),
                line(-3.0, 3.0),
                line(-3.0, 0.0),
            ],
            vec![],
            // The second arc's end is not at its start's radius.
            Some(BuildError::ArcRadiusMismatch {
                loop_index: 0,
                segment: 2,
            }),
        ),
        (
            "arc across its neighbour line",
            // From (0, 0) along the x axis, back over it by an arc about
            // (3, 1) that dips below y = 0 only at its start.
            vec![
                line(4.0, 0.0),
                arc(2.0, 0.0, 3.0, 1.0, true),
                line(0.0, 3.0),
                line(0.0, 0.0),
            ],
            vec![],
            crossing(0, 0, 1),
        ),
        (
            "slot in a slot on one chord",
            square.clone(),
            vec![slot.clone(), circle(1.5, 0.0, 0.25)],
            nested,
        ),
        (
            "hole on the chord of a slot's end arc",
            square.clone(),
            vec![slot.clone(), circle(1.0, 0.0, 0.5)],
            nested,
        ),
        (
            "hole beside a slot on its axis",
            square.clone(),
            vec![slot.clone(), circle(3.0, 0.0, 0.5)],
            None,
        ),
        (
            "holes touching at their extremes",
            square.clone(),
            vec![slot.clone(), circle(3.0, 0.0, 1.0)],
            meeting,
        ),
        (
            "holes on one circle",
            square.clone(),
            vec![circle(-3.0, 0.0, 1.0), circle(-3.0, 0.0, 1.0)],
            meeting,
        ),
    ];
    for place in placements() {
        // The C's mouth has an absolute width, inside the guard band and
        // beyond it.
        let mouths: [Case; 2] = [
            (
                "closed C",
                c_shape(2.0e-8 / place.scale),
                vec![],
                crossing(0, 0, 1),
            ),
            ("open C", c_shape(2.0e-7 / place.scale), vec![], None),
        ];
        for (name, outer, holes, expected) in cases.iter().chain(&mouths) {
            for backwards in [false, true] {
                let turn = |segments: &[ProfileSegment]| {
                    let placed = place.all(segments);
                    if backwards { reversed(&placed) } else { placed }
                };
                let profile = Profile {
                    outer: turn(outer),
                    holes: holes.iter().map(|hole| turn(hole)).collect(),
                };
                let built = extrude_profile(&Frame::world(), &profile, 1.0).map(|_| ());
                let count = outer.len();
                let expected = match *expected {
                    // Segment `i` is segment `n - 1 - i` of the reversed loop.
                    Some(BuildError::SelfIntersection {
                        loop_index,
                        first,
                        second,
                    }) if backwards => Some(BuildError::SelfIntersection {
                        loop_index,
                        first: count - 1 - second,
                        second: count - 1 - first,
                    }),
                    Some(BuildError::ArcRadiusMismatch { loop_index, .. }) if backwards => {
                        Some(BuildError::ArcRadiusMismatch {
                            loop_index,
                            segment: 3,
                        })
                    }
                    expected => expected,
                };
                assert_eq!(built.err(), expected, "{name} at {}", place.scale);
            }
        }
    }
}

/// The same loop traversed the other way.
fn reversed(segments: &[ProfileSegment]) -> Vec<ProfileSegment> {
    let count = segments.len();
    let end = |index: usize| match segments[index % count] {
        ProfileSegment::Line { to } | ProfileSegment::Arc { to, .. } => to,
        ProfileSegment::Circle { center, .. } => center,
    };
    (0..count)
        .rev()
        .map(|index| {
            let to = end(index + count - 1);
            match segments[index] {
                ProfileSegment::Line { .. } => ProfileSegment::Line { to },
                ProfileSegment::Arc { center, ccw, .. } => ProfileSegment::Arc {
                    to,
                    center,
                    ccw: !ccw,
                },
                circle @ ProfileSegment::Circle { .. } => circle,
            }
        })
        .collect()
}
