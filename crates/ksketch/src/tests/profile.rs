//! Profile extraction: shapes, nesting, orientation, rejections.

use core::f64::consts::PI;

use super::{assert_solved, pt, seg};
use crate::{
    Constraint, CurveId, PointId, Profile, ProfileError, ProfileLoop, ProfileSegment,
    ProfileSource, Sketch,
};

/// Independent area oracle for loops: polygon shoelace over endpoints plus
/// circular segment areas computed from the sweep, or π r² for circles.
fn area(l: &ProfileLoop) -> f64 {
    let mut a = 0.0;
    for s in &l.segments {
        match *s {
            ProfileSegment::Line { start, end, .. } => {
                a += 0.5 * (start[0] * end[1] - end[0] * start[1]);
            }
            ProfileSegment::Arc {
                start,
                end,
                center,
                radius,
                ccw,
                ..
            } => {
                a += 0.5 * (start[0] * end[1] - end[0] * start[1]);
                let (s0, e0) = if ccw { (start, end) } else { (end, start) };
                #[allow(clippy::disallowed_methods)]
                let ang = |p: [f64; 2]| (p[1] - center[1]).atan2(p[0] - center[0]);
                let mut sweep = ang(e0) - ang(s0);
                if sweep <= 0.0 {
                    sweep += 2.0 * PI;
                }
                #[allow(clippy::disallowed_methods)]
                let seg_area = 0.5 * radius * radius * (sweep - sweep.sin());
                a += if ccw { seg_area } else { -seg_area };
            }
            ProfileSegment::Circle { radius, ccw, .. } => {
                a += if ccw {
                    PI * radius * radius
                } else {
                    -PI * radius * radius
                };
            }
        }
    }
    a
}

fn ends(s: &ProfileSegment) -> Option<([f64; 2], [f64; 2])> {
    match *s {
        ProfileSegment::Line { start, end, .. } | ProfileSegment::Arc { start, end, .. } => {
            Some((start, end))
        }
        ProfileSegment::Circle { .. } => None,
    }
}

/// Exact invariants every extracted profile must satisfy.
fn check_invariants(profiles: &[Profile]) {
    for p in profiles {
        assert!(area(&p.outer) > 0.0, "outer must be counter-clockwise");
        for h in &p.holes {
            assert!(area(h) < 0.0, "holes must be clockwise");
        }
        for l in std::iter::once(&p.outer).chain(&p.holes) {
            let n = l.segments.len();
            for i in 0..n {
                if let (Some((_, e)), Some((s, _))) =
                    (ends(&l.segments[i]), ends(&l.segments[(i + 1) % n]))
                {
                    assert_eq!(e, s, "segments must be consecutive (bit-exact)");
                }
            }
        }
    }
}

fn polygon(s: &mut Sketch, pts: &[(f64, f64)]) -> Vec<PointId> {
    let ids: Vec<_> = pts.iter().map(|&(x, y)| pt(s, x, y)).collect();
    for i in 0..ids.len() {
        seg(s, ids[i], ids[(i + 1) % ids.len()]);
    }
    ids
}

#[test]
fn rectangle_with_circular_hole() {
    let mut s = Sketch::new();
    polygon(&mut s, &[(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)]);
    let c = pt(&mut s, 2.0, 1.5);
    let hole = s.add_circle(c, 1.0, false).unwrap();
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert_eq!(profiles.len(), 1);
    assert_eq!(profiles[0].outer.segments.len(), 4);
    assert!((area(&profiles[0].outer) - 12.0).abs() < 1e-12);
    assert_eq!(
        profiles[0].holes,
        vec![ProfileLoop {
            segments: vec![ProfileSegment::Circle {
                center: [2.0, 1.5],
                radius: 1.0,
                ccw: false,
                source: hole,
            }]
        }]
    );
}

#[test]
fn clockwise_input_comes_out_counter_clockwise() {
    let mut s = Sketch::new();
    polygon(&mut s, &[(0.0, 0.0), (0.0, 2.0), (3.0, 2.0), (3.0, 0.0)]);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert!((area(&profiles[0].outer) - 6.0).abs() < 1e-12);
    // The first discovered edge stays first after reorientation.
    assert!(matches!(
        profiles[0].outer.segments[0],
        ProfileSegment::Line { source, start: [0.0, 2.0], end: [0.0, 0.0] } if source.raw() == 0
    ));
}

#[test]
fn solved_slot_profile() {
    let (mut s, _) = super::solve::slot(6.0, 1.5);
    assert_solved(&mut s);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert_eq!(profiles.len(), 1);
    let segs = &profiles[0].outer.segments;
    assert_eq!(segs.len(), 4);
    assert_eq!(
        segs.iter()
            .filter(|g| matches!(g, ProfileSegment::Arc { .. }))
            .count(),
        2
    );
    let expected = 2.0 * 1.5 * 6.0 + PI * 1.5 * 1.5;
    assert!((area(&profiles[0].outer) - expected).abs() < 1e-8);
}

#[test]
fn d_shape_line_and_arc() {
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 0.0);
    let bottom = pt(&mut s, 0.0, -1.0);
    let top = pt(&mut s, 0.0, 1.0);
    s.add_arc(c, bottom, top, false).unwrap();
    // Arc's center is a separate point from the line's endpoints.
    seg(&mut s, top, bottom);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert_eq!(profiles.len(), 1);
    assert!((area(&profiles[0].outer) - PI / 2.0).abs() < 1e-12);
}

#[test]
fn disjoint_profiles_and_island_in_hole() {
    let mut s = Sketch::new();
    polygon(
        &mut s,
        &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)],
    );
    polygon(&mut s, &[(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)]);
    let c = pt(&mut s, 5.0, 5.0);
    let island = s.add_circle(c, 1.0, false).unwrap();
    polygon(&mut s, &[(20.0, 0.0), (22.0, 0.0), (21.0, 1.0)]);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert_eq!(profiles.len(), 3);
    // Discovery order: big square (with the inner square as hole), the
    // separate triangle, then the island circle.
    assert!((area(&profiles[0].outer) - 100.0).abs() < 1e-12);
    assert_eq!(profiles[0].holes.len(), 1);
    assert!((area(&profiles[0].holes[0]) + 36.0).abs() < 1e-12);
    assert!((area(&profiles[1].outer) - 1.0).abs() < 1e-12);
    assert!(profiles[1].holes.is_empty());
    assert!(matches!(
        profiles[2].outer.segments[..],
        [ProfileSegment::Circle { source, ccw: true, .. }] if source == island
    ));
}

#[test]
fn construction_geometry_and_coincident_joins() {
    let mut s = Sketch::new();
    // Triangle whose corners are distinct ids joined by Coincident
    // constraints (solved), plus a construction diagonal that would branch.
    let p = [
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 3.0, 0.1),
        pt(&mut s, 3.2, 0.0),
        pt(&mut s, 1.0, 2.0),
        pt(&mut s, 1.0, 2.2),
        pt(&mut s, 0.1, 0.0),
    ];
    seg(&mut s, p[0], p[1]);
    seg(&mut s, p[2], p[3]);
    seg(&mut s, p[4], p[5]);
    for (a, b) in [(1, 2), (3, 4), (5, 0)] {
        s.add_constraint(Constraint::Coincident { a: p[a], b: p[b] })
            .unwrap();
    }
    let extra = pt(&mut s, 9.0, 9.0);
    s.add_line(p[0], extra, true).unwrap();
    assert_solved(&mut s);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
    assert_eq!(profiles.len(), 1);
    assert_eq!(profiles[0].outer.segments.len(), 3);
}

#[test]
fn rejections_are_typed() {
    type Build = fn(&mut Sketch) -> ProfileError;
    let cases: [(&str, Build); 8] = [
        ("open chain", |s| {
            let p = [
                pt(s, 0.0, 0.0),
                pt(s, 1.0, 0.0),
                pt(s, 1.0, 1.0),
                pt(s, 0.0, 1.0),
            ];
            seg(s, p[0], p[1]);
            seg(s, p[1], p[2]);
            seg(s, p[2], p[3]);
            ProfileError::OpenChain { point: p[0] }
        }),
        ("branching", |s| {
            let p = polygon(s, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
            seg(s, p[0], p[2]);
            ProfileError::Branching { point: p[0] }
        }),
        ("bow tie", |s| {
            polygon(s, &[(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]);
            ProfileError::Crossing {
                first: ProfileSource::Line(crate::LineId::from_raw(0)),
                second: ProfileSource::Line(crate::LineId::from_raw(2)),
            }
        }),
        ("circle crossing rectangle", |s| {
            polygon(s, &[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]);
            let c = pt(s, 2.0, 1.0);
            let k = s.add_circle(c, 0.5, false).unwrap();
            ProfileError::Crossing {
                first: ProfileSource::Line(crate::LineId::from_raw(1)),
                second: ProfileSource::Circle(k),
            }
        }),
        ("circle touching rectangle", |s| {
            polygon(s, &[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]);
            let c = pt(s, 1.0, 1.5);
            let k = s.add_circle(c, 0.5, false).unwrap();
            ProfileError::Crossing {
                first: ProfileSource::Line(crate::LineId::from_raw(2)),
                second: ProfileSource::Circle(k),
            }
        }),
        ("arc crossing line", |s| {
            // D-shape whose arc bulges through a separate inner square.
            let c = pt(s, 0.0, 0.0);
            let (b, t) = (pt(s, 0.0, -1.0), pt(s, 0.0, 1.0));
            let arc = s.add_arc(c, b, t, false).unwrap();
            seg(s, t, b);
            polygon(s, &[(0.5, -0.2), (1.5, -0.2), (1.5, 0.2), (0.5, 0.2)]);
            ProfileError::Crossing {
                first: ProfileSource::Line(crate::LineId::from_raw(1)),
                second: ProfileSource::Arc(arc),
            }
        }),
        ("overlapping circles", |s| {
            let (c1, c2) = (pt(s, 0.0, 0.0), pt(s, 1.0, 0.0));
            let k1 = s.add_circle(c1, 1.0, false).unwrap();
            let k2 = s.add_circle(c2, 1.0, false).unwrap();
            ProfileError::Crossing {
                first: ProfileSource::Circle(k1),
                second: ProfileSource::Circle(k2),
            }
        }),
        ("zero-length line", |s| {
            let p = [
                pt(s, 0.0, 0.0),
                pt(s, 1.0, 0.0),
                pt(s, 1.0, 0.0),
                pt(s, 0.0, 1.0),
            ];
            seg(s, p[0], p[1]);
            let zero = seg(s, p[1], p[2]);
            seg(s, p[2], p[3]);
            seg(s, p[3], p[0]);
            ProfileError::Degenerate {
                source: ProfileSource::Line(zero),
            }
        }),
    ];
    for (name, build) in cases {
        let mut s = Sketch::new();
        let expected = build(&mut s);
        assert_eq!(s.profiles(), Err(expected), "{name}");
    }
}

#[test]
fn unsolved_arc_is_rejected() {
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 0.0);
    let (a, b) = (pt(&mut s, 1.0, 0.0), pt(&mut s, -2.0, 0.0));
    let arc = s.add_arc(c, a, b, false).unwrap();
    seg(&mut s, b, a);
    assert_eq!(s.profiles(), Err(ProfileError::InconsistentArc { arc }));
    // Solving enforces the implicit arc constraint and fixes it.
    s.add_constraint(Constraint::Radius {
        curve: CurveId::Arc(arc),
        value: 1.0,
    })
    .unwrap();
    assert_solved(&mut s);
    let profiles = s.profiles().unwrap();
    check_invariants(&profiles);
}
