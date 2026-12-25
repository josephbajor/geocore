//! Profile extraction: shapes, nesting, orientation, rejections.

use core::f64::consts::PI;

use super::{assert_solved, pt, seg};
use kcore::error::ClassifiedError as _;

use crate::{
    ArcId, CircleId, Constraint, CurveId, LineId, PointId, Profile, ProfileError, ProfileLoop,
    ProfileOptions, ProfileSegment, ProfileSource, Sketch, TangencyKind, error_code,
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
    let cases: [(&str, Build); 9] = [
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
            ProfileError::NearContact {
                first: ProfileSource::Line(crate::LineId::from_raw(2)),
                second: ProfileSource::Circle(k),
            }
        }),
        ("vertex touching an edge", |s| {
            polygon(s, &[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]);
            polygon(s, &[(1.0, 0.0), (0.5, -1.0), (1.5, -1.0)]);
            ProfileError::NearContact {
                first: ProfileSource::Line(crate::LineId::from_raw(0)),
                second: ProfileSource::Line(crate::LineId::from_raw(4)),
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

/// Independent orientation oracle: polyline shoelace over points sampled
/// along each segment (no segment-area formula involved).
#[allow(clippy::disallowed_methods)]
fn sampled_area(l: &ProfileLoop) -> f64 {
    const N: usize = 256;
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for s in &l.segments {
        let (center, radius, a0, sweep) = match *s {
            ProfileSegment::Line { start, .. } => {
                pts.push(start);
                continue;
            }
            ProfileSegment::Arc {
                start,
                end,
                center,
                radius,
                ccw,
                ..
            } => {
                let ang = |p: [f64; 2]| (p[1] - center[1]).atan2(p[0] - center[0]);
                let mut sweep = ang(end) - ang(start);
                if ccw && sweep <= 0.0 {
                    sweep += 2.0 * PI;
                }
                if !ccw && sweep >= 0.0 {
                    sweep -= 2.0 * PI;
                }
                (center, radius, ang(start), sweep)
            }
            ProfileSegment::Circle {
                center,
                radius,
                ccw,
                ..
            } => (center, radius, 0.0, if ccw { 2.0 * PI } else { -2.0 * PI }),
        };
        for i in 0..N {
            let t = a0 + sweep * (i as f64) / (N as f64);
            pts.push([center[0] + radius * t.cos(), center[1] + radius * t.sin()]);
        }
    }
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % n]);
            0.5 * (p[0] * q[1] - q[0] * p[1])
        })
        .sum()
}

/// Orientation by the sampled shoelace, plus the closed-form invariants.
fn check_orientation(profiles: &[Profile]) {
    check_invariants(profiles);
    for p in profiles {
        assert!(sampled_area(&p.outer) > 0.0, "outer CCW (sampled)");
        for h in &p.holes {
            assert!(sampled_area(h) < 0.0, "hole CW (sampled)");
        }
    }
}

fn fix(s: &mut Sketch, point: PointId, x: f64, y: f64) {
    s.add_constraint(Constraint::Fix { point, x, y }).unwrap();
}

fn radius(s: &mut Sketch, curve: CurveId, value: f64) {
    s.add_constraint(Constraint::Radius { curve, value })
        .unwrap();
}

fn horizontal(s: &mut Sketch, a: PointId, b: PointId) {
    s.add_constraint(Constraint::HorizontalPoints { a, b })
        .unwrap();
}

/// Kind and source of each segment, per loop, per profile.
fn structure(profiles: &[Profile]) -> Vec<Vec<Vec<ProfileSource>>> {
    let src = |g: &ProfileSegment| match *g {
        ProfileSegment::Line { source, .. } => ProfileSource::Line(source),
        ProfileSegment::Arc { source, .. } => ProfileSource::Arc(source),
        ProfileSegment::Circle { source, .. } => ProfileSource::Circle(source),
    };
    profiles
        .iter()
        .map(|p| {
            std::iter::once(&p.outer)
                .chain(&p.holes)
                .map(|l| l.segments.iter().map(src).collect())
                .collect()
        })
        .collect()
}

#[test]
fn solved_g1_slots_from_perturbed_starts() {
    // Two lines tangent to two semicircles at shared endpoints; the helper
    // starts every point off its solution. Area 2 r L + π r².
    for (len, r) in [(6.0, 1.5), (1.0, 4.0), (40.0, 0.25), (2.0, 0.6)] {
        let (mut s, _) = super::solve::slot(len, r);
        assert_solved(&mut s);
        let profiles = s.profiles().unwrap();
        check_orientation(&profiles);
        assert_eq!(profiles.len(), 1);
        assert!(profiles[0].holes.is_empty());
        let expected = 2.0 * r * len + PI * r * r;
        assert!(
            (area(&profiles[0].outer) - expected).abs() < 1e-8 * expected,
            "slot {len} x {r}: {}",
            area(&profiles[0].outer)
        );
    }
}

/// S-curve of two externally tangent arcs (radius `k`, tangent at the
/// origin) closed by lines: `(-2,0)` over the left circle's top to the
/// origin, under the right circle to `(2,0)`, then lines through
/// `(3,0) (3,2) (-3,2) (-3,0)`, all times `k`. Solved from a perturbed
/// start. Area `12 k²` (the two half disks cancel).
fn s_curve(k: f64) -> (Sketch, [ArcId; 2]) {
    let mut s = Sketch::new();
    let cl = pt(&mut s, -k, 0.0);
    let cr = pt(&mut s, 1.1 * k, 0.05 * k);
    let j = pt(&mut s, 0.03 * k, -0.02 * k);
    let a = pt(&mut s, -2.05 * k, 0.04 * k);
    let b = pt(&mut s, 1.97 * k, -0.03 * k);
    let corners = [(3.0, 0.0), (3.0, 2.0), (-3.0, 2.0), (-3.0, 0.0)].map(|(x, y)| {
        let p = pt(&mut s, x * k, y * k);
        fix(&mut s, p, x * k, y * k);
        p
    });
    let left = s.add_arc(cl, j, a, false).unwrap();
    let right = s.add_arc(cr, j, b, false).unwrap();
    seg(&mut s, b, corners[0]);
    seg(&mut s, corners[0], corners[1]);
    seg(&mut s, corners[1], corners[2]);
    seg(&mut s, corners[2], corners[3]);
    seg(&mut s, corners[3], a);
    fix(&mut s, cl, -k, 0.0);
    radius(&mut s, CurveId::Arc(left), k);
    s.add_constraint(Constraint::EqualRadius {
        a: CurveId::Arc(left),
        b: CurveId::Arc(right),
    })
    .unwrap();
    s.add_constraint(Constraint::TangentCurves {
        a: CurveId::Arc(left),
        b: CurveId::Arc(right),
        kind: TangencyKind::External,
    })
    .unwrap();
    for p in [cr, a, b] {
        horizontal(&mut s, cl, p);
    }
    assert_solved(&mut s);
    (s, [left, right])
}

#[test]
fn s_curve_of_externally_tangent_arcs() {
    let (s, [left, right]) = s_curve(1.0);
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert_eq!(profiles.len(), 1);
    assert!(profiles[0].holes.is_empty());
    assert!((area(&profiles[0].outer) - 12.0).abs() < 1e-8);
    let arcs: Vec<ArcId> = profiles[0]
        .outer
        .segments
        .iter()
        .filter_map(|g| match *g {
            ProfileSegment::Arc { source, .. } => Some(source),
            _ => None,
        })
        .collect();
    assert_eq!(arcs.len(), 2);
    assert!(arcs.contains(&left) && arcs.contains(&right));
}

#[test]
fn crescents_of_tangent_and_crossing_arcs() {
    // Half moon with a zero-angle horn: outer arc on (0,0) r 2 from
    // J = (2,0) to (-2,0), line to (0,0), inner arc on (1,0) r 1 back to
    // J, internally tangent to the outer one at J. Solved from a perturbed
    // start; area 2π - π/2.
    let mut s = Sketch::new();
    let c1 = pt(&mut s, 0.0, 0.0);
    let c2 = pt(&mut s, 1.04, 0.03);
    let j = pt(&mut s, 1.97, 0.05);
    let k = pt(&mut s, -2.02, 0.03);
    let m = pt(&mut s, 0.04, -0.02);
    let outer = s.add_arc(c1, j, k, false).unwrap();
    let inner = s.add_arc(c2, j, m, false).unwrap();
    seg(&mut s, k, m);
    fix(&mut s, c1, 0.0, 0.0);
    radius(&mut s, CurveId::Arc(outer), 2.0);
    radius(&mut s, CurveId::Arc(inner), 1.0);
    s.add_constraint(Constraint::TangentCurves {
        a: CurveId::Arc(outer),
        b: CurveId::Arc(inner),
        kind: TangencyKind::Internal,
    })
    .unwrap();
    for p in [j, k, m] {
        horizontal(&mut s, c1, p);
    }
    assert_solved(&mut s);
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert_eq!(profiles.len(), 1);
    assert!((area(&profiles[0].outer) - 1.5 * PI).abs() < 1e-8);

    // Full crescent: two arcs sharing both horns (1, ±√3), the
    // intersections of circles (0,0) r 2 and (2,0) r 2: the left circle's
    // major arc and the right circle's minor arc (through the left
    // center). Area = π r² - lens = 4π - (8π/3 - 2√3).
    let mut s = Sketch::new();
    let h = 3.0f64.sqrt();
    let (ca, cb) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 2.0, 0.0));
    let (top, bottom) = (pt(&mut s, 1.0, h), pt(&mut s, 1.0, -h));
    s.add_arc(ca, top, bottom, false).unwrap();
    s.add_arc(cb, top, bottom, false).unwrap();
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert_eq!(profiles.len(), 1);
    let expected = 4.0 * PI - (8.0 * PI / 3.0 - 2.0 * h);
    assert!((area(&profiles[0].outer) - expected).abs() < 1e-12);
}

/// Cusp: a line from `J = (0,0)` towards `(2, eps)` and an arc on
/// `(0,1)` r 1 from `J` counter-clockwise to `(1,1)`, both leaving `J`
/// heading +x, closed by a line. For `eps > 0` the line re-crosses the
/// carrier at `x ≈ eps` with crossing depth `≈ eps²/8`.
fn cusp(eps: f64) -> (Sketch, LineId, ArcId) {
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 1.0);
    let j = pt(&mut s, 0.0, 0.0);
    let e = pt(&mut s, 1.0, 1.0);
    let far = pt(&mut s, 2.0, eps);
    let base = seg(&mut s, j, far);
    seg(&mut s, far, e);
    let arc = s.add_arc(c, j, e, false).unwrap();
    (s, base, arc)
}

#[test]
fn tangent_cusp_at_a_junction_is_decided_by_separation() {
    // Exact cusp: area of triangle J (2,0) (1,1) minus the circular segment
    // of the quarter arc, 1 - (π/2 - 1)/2.
    let (s, _, _) = cusp(0.0);
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert!((area(&profiles[0].outer) - (1.5 - PI / 4.0)).abs() < 1e-12);
    // tol = 1e-9 * 2. eps = 1e-5: the second carrier root is 1e-5 from J
    // (far outside any fixed junction window) but the depth 1.25e-11 is
    // inside the band: the contact is J itself. Bending the line away is
    // clear for any eps.
    for eps in [1e-5, 1e-7, -1e-5, -1e-3] {
        let (s, _, _) = cusp(eps);
        let profiles = s.profiles().unwrap();
        check_orientation(&profiles);
    }
    // eps = 1e-3: depth 1.25e-7 > tol, a provable crossing at x ≈ 1e-3.
    let (s, base, arc) = cusp(1e-3);
    assert_eq!(
        s.profiles(),
        Err(ProfileError::Crossing {
            first: ProfileSource::Line(base),
            second: ProfileSource::Arc(arc),
        })
    );
}

/// Outer: square (-10,-10)..(10,10) with its top replaced by the upper
/// semicircle on (0,10) r 10; hole: circle (0,0) r 8 as two semicircle
/// arcs; island: square (-5,-5)..(5,5); hole in the island: circle r 2.
/// Everything times `k`.
fn nested(k: f64) -> Sketch {
    let mut s = Sketch::new();
    let q = |x: f64, y: f64| (x * k, y * k);
    let o = polygon_open(
        &mut s,
        &[
            q(-10.0, 10.0),
            q(-10.0, -10.0),
            q(10.0, -10.0),
            q(10.0, 10.0),
        ],
    );
    polygon(
        &mut s,
        &[q(-5.0, -5.0), q(5.0, -5.0), q(5.0, 5.0), q(-5.0, 5.0)],
    );
    let top = pt(&mut s, 0.0, 10.0 * k);
    s.add_arc(top, o[3], o[0], false).unwrap();
    let c = pt(&mut s, 0.0, 0.0);
    let (e, w) = (pt(&mut s, 8.0 * k, 0.0), pt(&mut s, -8.0 * k, 0.0));
    s.add_arc(c, e, w, false).unwrap();
    s.add_arc(c, w, e, false).unwrap();
    s.add_circle(c, 2.0 * k, false).unwrap();
    s
}

/// Lines through consecutive points, not closed.
fn polygon_open(s: &mut Sketch, pts: &[(f64, f64)]) -> Vec<PointId> {
    let ids: Vec<_> = pts.iter().map(|&(x, y)| pt(s, x, y)).collect();
    for w in ids.windows(2) {
        seg(s, w[0], w[1]);
    }
    ids
}

#[test]
fn nested_profiles_mixing_lines_and_arcs() {
    let s = nested(1.0);
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert_eq!(profiles.len(), 2);
    let (outer, island) = (&profiles[0], &profiles[1]);
    assert!((area(&outer.outer) - (400.0 + 50.0 * PI)).abs() < 1e-9);
    assert_eq!(outer.holes.len(), 1);
    assert_eq!(outer.holes[0].segments.len(), 2);
    assert!((area(&outer.holes[0]) + 64.0 * PI).abs() < 1e-9);
    assert!((area(&island.outer) - 100.0).abs() < 1e-12);
    assert_eq!(island.holes.len(), 1);
    assert!((area(&island.holes[0]) + 4.0 * PI).abs() < 1e-12);
}

#[test]
fn construction_geometry_overlapping_profiles_is_ignored() {
    let reference = nested(1.0).profiles().unwrap();
    let mut s = nested(1.0);
    // Collinear with and overlapping the outer bottom edge, crossing the
    // outer arc, coincident with the hole carrier, through every loop.
    let (a, b) = (pt(&mut s, -20.0, -10.0), pt(&mut s, 0.0, -10.0));
    s.add_line(a, b, true).unwrap();
    let c = pt(&mut s, 10.0, 10.0);
    s.add_circle(c, 3.0, true).unwrap();
    let o = pt(&mut s, 0.0, 0.0);
    s.add_circle(o, 8.0, true).unwrap();
    let (p, q) = (pt(&mut s, 1.0, 0.0), pt(&mut s, -1.0, 0.0));
    s.add_arc(o, p, q, true).unwrap();
    let (u, v) = (pt(&mut s, -30.0, -30.0), pt(&mut s, 30.0, 30.0));
    s.add_line(u, v, true).unwrap();
    assert_eq!(s.profiles().unwrap(), reference);
}

/// Square (0,0)..(10,10) with a circle hole of center (5, cy) whose radius
/// is left to the caller.
fn square_with_circle(cy: f64, r: f64) -> (Sketch, Vec<LineId>, PointId, CircleId) {
    let mut s = Sketch::new();
    let p = polygon(
        &mut s,
        &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)],
    );
    let lines = (0..4).map(LineId::from_raw).collect();
    for (&id, (x, y)) in p
        .iter()
        .zip([(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)])
    {
        fix(&mut s, id, x, y);
    }
    let c = pt(&mut s, 5.0, cy);
    let k = s.add_circle(c, r, false).unwrap();
    (s, lines, c, k)
}

#[test]
fn near_miss_is_accepted_and_touching_is_refused_with_entities() {
    // S = 10: a gap of 1e-3 S = 0.01 to the bottom edge.
    let (s, _, _, k) = square_with_circle(3.0, 2.99);
    let profiles = s.profiles().unwrap();
    check_orientation(&profiles);
    assert_eq!(profiles.len(), 1);
    assert!(matches!(
        profiles[0].holes[..],
        [ProfileLoop { ref segments }] if matches!(
            segments[..],
            [ProfileSegment::Circle { source, ccw: false, .. }] if source == k
        )
    ));
    // The tolerance model is explicit: a band of 2e-3 S covers that gap.
    let wide = ProfileOptions::with_relative_tolerance(2e-3);
    let near = s.profiles_with(&wide).unwrap_err();
    assert_eq!(
        near,
        ProfileError::NearContact {
            first: ProfileSource::Line(LineId::from_raw(0)),
            second: ProfileSource::Circle(k),
        }
    );

    // Touching: tangency to the bottom edge solved from radius 2.7.
    let (mut s, lines, c, k) = square_with_circle(3.0, 2.7);
    fix(&mut s, c, 5.0, 3.0);
    s.add_constraint(Constraint::TangentLineCurve {
        line: lines[0],
        curve: CurveId::Circle(k),
    })
    .unwrap();
    assert_solved(&mut s);
    assert!((s.circle(k).unwrap().radius - 3.0).abs() < 1e-9);
    let err = s.profiles().unwrap_err();
    let expected = ProfileError::NearContact {
        first: ProfileSource::Line(lines[0]),
        second: ProfileSource::Circle(k),
    };
    assert_eq!(err, expected);
    assert_eq!(
        err.entities(),
        vec![ProfileSource::Line(lines[0]), ProfileSource::Circle(k)]
    );
    assert_eq!(err.code(), error_code::NEAR_CONTACT);
}

#[test]
fn profiles_are_scale_invariant() {
    let reference = nested(1.0).profiles().unwrap();
    let (curve, _) = s_curve(1.0);
    let curve_ref = curve.profiles().unwrap();
    for k in [1e-3, 1.0, 1e3] {
        let profiles = nested(k).profiles().unwrap();
        check_orientation(&profiles);
        assert_eq!(structure(&profiles), structure(&reference), "scale {k}");
        for (p, q) in profiles.iter().zip(&reference) {
            for (l, m) in std::iter::once(&p.outer)
                .chain(&p.holes)
                .zip(std::iter::once(&q.outer).chain(&q.holes))
            {
                assert!((area(l) / (k * k) - area(m)).abs() <= 1e-12 * area(m).abs());
            }
        }
        let (curve, _) = s_curve(k);
        let profiles = curve.profiles().unwrap();
        check_orientation(&profiles);
        assert_eq!(structure(&profiles), structure(&curve_ref), "scale {k}");
        assert!((area(&profiles[0].outer) / (k * k) - 12.0).abs() < 1e-8);
        // Near miss (gap 1e-3 S) and touching keep their verdicts.
        for (r, ok) in [(2.99, true), (3.0, false)] {
            let mut s = Sketch::new();
            polygon(
                &mut s,
                &[
                    (0.0, 0.0),
                    (10.0 * k, 0.0),
                    (10.0 * k, 10.0 * k),
                    (0.0, 10.0 * k),
                ],
            );
            let c = pt(&mut s, 5.0 * k, 3.0 * k);
            let circle = s.add_circle(c, r * k, false).unwrap();
            let got = s.profiles();
            if ok {
                assert_eq!(got.unwrap()[0].holes.len(), 1, "scale {k}");
            } else {
                assert_eq!(
                    got,
                    Err(ProfileError::NearContact {
                        first: ProfileSource::Line(LineId::from_raw(0)),
                        second: ProfileSource::Circle(circle),
                    }),
                    "scale {k}"
                );
            }
        }
    }
}

#[test]
fn options_and_junction_diagnostics() {
    let s = nested(1.0);
    assert_eq!(s.profiles_with(&ProfileOptions::default()), s.profiles());
    for bad in [0.0, -1e-9, 0.1, f64::NAN, f64::INFINITY] {
        let err = s
            .profiles_with(&ProfileOptions::with_relative_tolerance(bad))
            .unwrap_err();
        assert!(
            matches!(err, ProfileError::InvalidTolerance { .. }),
            "{bad}"
        );
        assert_eq!(err.code(), error_code::INVALID_TOLERANCE);
        assert!(err.entities().is_empty());
    }
    assert!(error_code::ALL.contains(&error_code::NEAR_CONTACT));
    assert!(error_code::ALL.contains(&error_code::INVALID_TOLERANCE));

    // Open chain and branching name a point; the junction lists the edges.
    let mut s = Sketch::new();
    let p = polygon(&mut s, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]);
    let diagonal = seg(&mut s, p[0], p[2]);
    assert_eq!(s.profiles(), Err(ProfileError::Branching { point: p[0] }));
    let line = |i| ProfileSource::Line(LineId::from_raw(i));
    assert_eq!(
        s.junction_entities(p[0], &ProfileOptions::default()),
        vec![line(0), line(3), ProfileSource::Line(diagonal)]
    );
    s.remove_line(LineId::from_raw(3)).unwrap();
    s.remove_line(diagonal).unwrap();
    assert_eq!(s.profiles(), Err(ProfileError::OpenChain { point: p[0] }));
    assert_eq!(
        s.junction_entities(p[0], &ProfileOptions::default()),
        vec![line(0)]
    );
    // A point that is no profile end names nothing.
    let twin = pt(&mut s, 0.0, 0.0);
    assert_eq!(
        s.junction_entities(twin, &ProfileOptions::default()),
        Vec::new(),
        "not a profile end"
    );
    let crossing = ProfileError::Crossing {
        first: line(0),
        second: ProfileSource::Arc(ArcId::from_raw(1)),
    };
    assert_eq!(
        crossing.entities(),
        vec![line(0), ProfileSource::Arc(ArcId::from_raw(1))]
    );
}
