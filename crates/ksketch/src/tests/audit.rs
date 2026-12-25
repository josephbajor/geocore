//! The profiles a mechanical designer draws all the time, constrained by
//! dimensions the way a user would, then edited across wide ranges.
//!
//! The oracle of every profile is its closed-form area as a function of the
//! dimensions alone (never of solved coordinates): a flipped arc, a mirrored
//! triangle, or a corner on the wrong side changes the area by far more than
//! the tolerance. Each edit must also stay fully constrained and extract.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use core::f64::consts::PI;

use super::{pt, seg};
use crate::{
    ArcId, Constraint as K, ConstraintId, ConstraintStatus, CurveId, ExtendedConstraint as X,
    LineId, PointId, Profile, ProfileLoop, ProfileSegment, Sketch, SolveOptions, SolveStatus,
    TangencyKind,
};

/// A dimension of an audit profile: its constraint, start value, and range.
pub(crate) struct Dim {
    pub(crate) id: ConstraintId,
    pub(crate) range: [f64; 2],
}

/// A fully constrained profile with its closed-form area.
pub(crate) struct Audit {
    pub(crate) name: &'static str,
    pub(crate) s: Sketch,
    pub(crate) dims: Vec<Dim>,
    pub(crate) start: Vec<f64>,
    pub(crate) area: fn(&[f64]) -> f64,
}

/// Records constraints and dimensions while a profile is drawn.
#[derive(Default)]
pub(crate) struct Draw {
    pub(crate) s: Sketch,
    dims: Vec<Dim>,
    start: Vec<f64>,
}

impl Draw {
    pub(crate) fn p(&mut self, x: f64, y: f64) -> PointId {
        pt(&mut self.s, x, y)
    }
    pub(crate) fn l(&mut self, a: PointId, b: PointId) -> LineId {
        seg(&mut self.s, a, b)
    }
    pub(crate) fn cl(&mut self, a: PointId, b: PointId) -> LineId {
        self.s.add_line(a, b, true).unwrap()
    }
    pub(crate) fn a(&mut self, c: PointId, a: PointId, b: PointId) -> ArcId {
        self.s.add_arc(c, a, b, false).unwrap()
    }
    pub(crate) fn k(&mut self, k: K) -> ConstraintId {
        self.s.add_constraint(k).unwrap()
    }
    pub(crate) fn x(&mut self, k: X) -> ConstraintId {
        self.s.add_extended_constraint(k).unwrap()
    }
    pub(crate) fn dim(&mut self, k: K, lo: f64, hi: f64) {
        self.start.push(k.dimension().unwrap());
        let id = self.k(k);
        self.dims.push(Dim {
            id,
            range: [lo, hi],
        });
    }
    pub(crate) fn tangent(&mut self, line: LineId, arc: ArcId) {
        self.k(K::TangentLineCurve {
            line,
            curve: CurveId::Arc(arc),
        });
    }
    pub(crate) fn done(self, name: &'static str, area: fn(&[f64]) -> f64) -> Audit {
        Audit {
            name,
            s: self.s,
            dims: self.dims,
            start: self.start,
            area,
        }
    }
}

fn loop_area(l: &ProfileLoop) -> f64 {
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    l.segments
        .iter()
        .map(|s| match s {
            ProfileSegment::Line { start, end, .. } => 0.5 * cross(*start, *end),
            ProfileSegment::Circle { radius, ccw, .. } => {
                PI * radius * radius * if *ccw { 1.0 } else { -1.0 }
            }
            ProfileSegment::Arc {
                start,
                end,
                center: c,
                radius,
                ccw,
                ..
            } => {
                let a0 = (start[1] - c[1]).atan2(start[0] - c[0]);
                let a1 = (end[1] - c[1]).atan2(end[0] - c[0]);
                let mut sweep = if *ccw { a1 - a0 } else { a0 - a1 };
                if sweep <= 0.0 {
                    sweep += 2.0 * PI;
                }
                let sign = if *ccw { 1.0 } else { -1.0 };
                // Green's theorem on the arc itself.
                0.5 * (sign * radius * radius * sweep
                    + cross(*c, [end[0] - start[0], end[1] - start[1]]))
            }
            _ => unreachable!("line and arc profiles only"),
        })
        .sum()
}

pub(crate) fn area(profiles: &[Profile]) -> f64 {
    profiles
        .iter()
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        .map(loop_area)
        .sum()
}

/// A rounded rectangle through its eight tangent points, `[lines, arcs]`
/// counter-clockwise from the bottom.
fn rounded(d: &mut Draw, w: f64, h: f64, r: f64) -> (Vec<LineId>, Vec<ArcId>, Vec<PointId>) {
    let ends = [
        (r, 0.0),
        (w - r, 0.0),
        (w, r),
        (w, h - r),
        (w - r, h),
        (r, h),
        (0.0, h - r),
        (0.0, r),
    ]
    .map(|(x, y)| d.p(x + 0.02 * w, y - 0.01 * h));
    let centers = [(w - r, r), (w - r, h - r), (r, h - r), (r, r)].map(|(x, y)| d.p(x, y));
    let lines: Vec<_> = (0..4).map(|i| d.l(ends[2 * i], ends[2 * i + 1])).collect();
    let arcs: Vec<_> = (0..4)
        .map(|i| d.a(centers[i], ends[2 * i + 1], ends[(2 * i + 2) % 8]))
        .collect();
    for i in 0..4 {
        d.tangent(lines[i], arcs[i]);
        d.tangent(lines[(i + 1) % 4], arcs[i]);
        let line = lines[i];
        d.k(if i % 2 == 0 {
            K::Horizontal { line }
        } else {
            K::Vertical { line }
        });
    }
    for i in 1..4 {
        d.k(K::EqualRadius {
            a: arcs[0].into(),
            b: arcs[i].into(),
        });
    }
    (lines, arcs, [ends.as_slice(), centers.as_slice()].concat())
}

/// Two parallel lines closed by two tangent arcs; returns its centers.
fn stadium(d: &mut Draw, x: f64, y: f64, l: f64, r: f64) -> ([PointId; 2], ArcId) {
    let c = [d.p(x, y), d.p(x + l, y)];
    let q = [(0.0, -r), (l, -r), (l, r), (0.0, r)].map(|(dx, dy)| d.p(x + dx, y + dy));
    let (bottom, top) = (d.l(q[0], q[1]), d.l(q[2], q[3]));
    let right = d.a(c[1], q[1], q[2]);
    let left = d.a(c[0], q[3], q[0]);
    for (l, a) in [(bottom, right), (top, right), (top, left), (bottom, left)] {
        d.tangent(l, a);
    }
    d.k(K::EqualRadius {
        a: right.into(),
        b: left.into(),
    });
    d.k(K::HorizontalPoints { a: c[0], b: c[1] });
    (c, left)
}

fn slotted_bracket() -> Audit {
    let (w, h, r) = (80.0, 50.0, 8.0);
    let mut d = Draw::default();
    let o = d.p(0.0, 0.0);
    d.s.fix_point(o).unwrap();
    let (lines, arcs, _) = rounded(&mut d, w, h, r);
    d.k(K::PointOnLine {
        point: o,
        line: lines[0],
    });
    d.k(K::PointOnLine {
        point: o,
        line: lines[3],
    });
    let (c, left) = stadium(&mut d, 25.0, 25.0, 30.0, 5.0);
    d.dim(
        K::DistancePointLine {
            point: o,
            line: lines[1],
            value: w,
        },
        61.0,
        600.0,
    );
    d.dim(
        K::DistancePointLine {
            point: o,
            line: lines[2],
            value: h,
        },
        42.0,
        400.0,
    );
    d.dim(
        K::Radius {
            curve: arcs[0].into(),
            value: r,
        },
        0.05,
        19.0,
    );
    d.dim(
        K::HorizontalDistance {
            a: c[0],
            b: c[1],
            value: 30.0,
        },
        0.1,
        31.0,
    );
    d.dim(
        K::Radius {
            curve: left.into(),
            value: 5.0,
        },
        0.05,
        15.0,
    );
    d.k(K::HorizontalDistance {
        a: o,
        b: c[0],
        value: 25.0,
    });
    d.k(K::VerticalDistance {
        a: o,
        b: c[0],
        value: 20.0,
    });
    d.done("slotted bracket", |v| {
        v[0] * v[1] - (4.0 - PI) * v[2] * v[2] - (2.0 * v[4] * v[3] + PI * v[4] * v[4])
    })
}

fn keyhole() -> Audit {
    // Head radius 10 about the origin, slot width 6, slot end 30 below.
    let mut d = Draw::default();
    let o = d.p(0.0, 0.0);
    d.s.fix_point(o).unwrap();
    let e = d.p(0.5, -29.0);
    let q = [(3.2, -9.0), (-2.8, -9.7), (-3.0, -30.0), (3.0, -29.0)].map(|(x, y)| d.p(x, y));
    let head = d.a(o, q[0], q[1]);
    let left = d.l(q[1], q[2]);
    let foot = d.a(e, q[2], q[3]);
    let right = d.l(q[3], q[0]);
    d.tangent(left, foot);
    d.tangent(right, foot);
    d.k(K::Vertical { line: left });
    d.k(K::Vertical { line: right });
    d.k(K::VerticalPoints { a: o, b: e });
    d.dim(
        K::Radius {
            curve: head.into(),
            value: 10.0,
        },
        3.2,
        24.0,
    );
    d.dim(
        K::Radius {
            curve: foot.into(),
            value: 3.0,
        },
        0.05,
        3.1,
    );
    d.dim(
        K::Distance {
            a: o,
            b: e,
            value: 30.0,
        },
        24.5,
        300.0,
    );
    d.done("keyhole", |v| {
        let (r, w, l) = (v[0], v[1], v[2]);
        let half = (w / r).asin();
        let h = r * half.cos();
        // Disc minus the sliver below the mouth, the slot, the round end.
        PI * r * r - (r * r * half - w * h) + 2.0 * w * (l - h) + PI * w * w / 2.0
    })
}

fn hexagon() -> Audit {
    let mut d = Draw::default();
    let a = 10.0;
    let p: Vec<_> = (0..6)
        .map(|i| {
            let t = PI / 3.0 * f64::from(i) - 2.0 * PI / 3.0;
            let w = 0.4 * f64::from(i % 3) - 0.3;
            d.p(a * t.cos() + w, a * t.sin() - w)
        })
        .collect();
    let l: Vec<_> = (0..6).map(|i| d.l(p[i], p[(i + 1) % 6])).collect();
    d.s.fix_point(p[0]).unwrap();
    d.k(K::Horizontal { line: l[0] });
    for i in 1..6 {
        d.k(K::EqualLength { a: l[0], b: l[i] });
    }
    for i in 1..4 {
        d.x(X::EqualAngle {
            a: l[i - 1],
            b: l[i],
            c: l[i],
            d: l[i + 1],
        });
    }
    d.dim(
        K::Length {
            line: l[0],
            value: a,
        },
        0.01,
        5000.0,
    );
    d.done("hexagon", |v| 1.5 * 3.0_f64.sqrt() * v[0] * v[0])
}

fn plain_stadium() -> Audit {
    let mut d = Draw::default();
    let (c, left) = stadium(&mut d, 0.0, 0.0, 30.0, 10.0);
    d.s.fix_point(c[0]).unwrap();
    d.dim(
        K::Distance {
            a: c[0],
            b: c[1],
            value: 30.0,
        },
        0.02,
        3000.0,
    );
    d.dim(
        K::Diameter {
            curve: left.into(),
            value: 20.0,
        },
        0.02,
        2000.0,
    );
    d.done("stadium", |v| v[1] * v[0] + PI * v[1] * v[1] / 4.0)
}

fn flange_section() -> Audit {
    // Half section right of a construction axis: bore 10, hub outside
    // radius 20 and height 40, flange radius 50 and thickness 12, a fillet
    // of 5 between hub and flange.
    let mut d = Draw::default();
    let o = d.p(0.0, 0.0);
    let top = d.p(0.0, 60.0);
    d.s.fix_point(o).unwrap();
    d.s.fix_point(top).unwrap();
    let axis = d.cl(o, top);
    let q = [
        (10.2, 0.0),
        (50.0, 0.3),
        (49.6, 12.0),
        (25.0, 12.3),
        (20.0, 17.0),
        (20.2, 40.0),
        (10.0, 39.8),
    ]
    .map(|(x, y)| d.p(x, y));
    let c = d.p(25.0, 17.0);
    let l = [
        d.l(q[0], q[1]),
        d.l(q[1], q[2]),
        d.l(q[2], q[3]),
        d.l(q[4], q[5]),
        d.l(q[5], q[6]),
        d.l(q[6], q[0]),
    ];
    let fillet = d.a(c, q[4], q[3]);
    d.tangent(l[2], fillet);
    d.tangent(l[3], fillet);
    for line in [l[0], l[2], l[4]] {
        d.k(K::Perpendicular { a: axis, b: line });
    }
    for line in [l[1], l[3], l[5]] {
        d.k(K::Parallel { a: axis, b: line });
    }
    d.k(K::PointOnLine {
        point: o,
        line: l[0],
    });
    for (point, value, lo, hi) in [
        (q[0], 10.0, 0.1, 19.0),
        (q[1], 50.0, 31.0, 900.0),
        (q[5], 20.0, 19.5, 25.0),
    ] {
        d.dim(
            K::DistancePointLine {
                point,
                line: axis,
                value,
            },
            lo,
            hi,
        );
    }
    d.dim(
        K::Length {
            line: l[1],
            value: 12.0,
        },
        0.1,
        30.0,
    );
    d.dim(
        K::Length {
            line: l[5],
            value: 40.0,
        },
        36.0,
        500.0,
    );
    d.dim(
        K::Radius {
            curve: fillet.into(),
            value: 5.0,
        },
        0.05,
        5.5,
    );
    d.done("flange section", |v| {
        (v[1] - v[0]) * v[3] + (v[2] - v[0]) * (v[4] - v[3]) + (1.0 - PI / 4.0) * v[5] * v[5]
    })
}

fn bolt_plate() -> Audit {
    let mut d = Draw::default();
    let o = d.p(0.0, 0.0);
    d.s.fix_point(o).unwrap();
    let p = [(-60.0, -40.0), (61.0, -40.0), (60.0, 39.0), (-60.0, 40.0)].map(|(x, y)| d.p(x, y));
    let l: Vec<_> = (0..4).map(|i| d.l(p[i], p[(i + 1) % 4])).collect();
    for (i, &line) in l.iter().enumerate() {
        d.k(if i % 2 == 0 {
            K::Horizontal { line }
        } else {
            K::Vertical { line }
        });
    }
    let diagonal = d.cl(p[0], p[2]);
    d.k(K::Midpoint {
        point: o,
        line: diagonal,
    });
    d.dim(
        K::Length {
            line: l[0],
            value: 120.0,
        },
        110.0,
        2000.0,
    );
    d.dim(
        K::Length {
            line: l[1],
            value: 80.0,
        },
        75.0,
        2000.0,
    );
    let pitch = d.s.add_circle(o, 25.0, true).unwrap();
    let mut first = None;
    let mut spokes: Vec<LineId> = Vec::new();
    for i in 0..6 {
        let t = PI / 3.0 * f64::from(i) + 0.05;
        let c = d.p(25.0 * t.cos(), 25.5 * t.sin());
        let hole = d.s.add_circle(c, 3.0 + 0.1 * f64::from(i), false).unwrap();
        d.k(K::PointOnCurve {
            point: c,
            curve: pitch.into(),
        });
        let spoke = d.cl(o, c);
        match spokes.last() {
            None => {
                d.k(K::Horizontal { line: spoke });
            }
            Some(&last) => {
                d.k(K::Angle {
                    a: last,
                    b: spoke,
                    value: PI / 3.0,
                });
            }
        }
        spokes.push(spoke);
        match first {
            None => first = Some(hole),
            Some(f) => {
                d.k(K::EqualRadius {
                    a: f.into(),
                    b: hole.into(),
                });
            }
        }
    }
    d.dim(
        K::Diameter {
            curve: pitch.into(),
            value: 50.0,
        },
        17.0,
        55.0,
    );
    d.dim(
        K::Diameter {
            curve: first.unwrap().into(),
            value: 6.0,
        },
        0.05,
        8.0,
    );
    d.done("bolt plate", |v| v[0] * v[1] - 6.0 * PI * v[3] * v[3] / 4.0)
}

fn rib() -> Audit {
    // Wall foot at the origin; the rib runs from a projected point on the
    // floor to one on the wall, relieved by an arc tangent to both.
    let mut d = Draw::default();
    let [o, a, b] = [(0.0, 0.0), (40.0, 0.0), (0.0, 30.0)].map(|(x, y)| {
        let p = d.p(x, y);
        d.s.fix_point(p).unwrap();
        p
    });
    let (floor, wall) = (d.cl(o, a), d.cl(o, b));
    let q = [(6.0, 0.1), (45.0, 0.0), (0.1, 34.0), (0.0, 6.0)].map(|(x, y)| d.p(x, y));
    let c = d.p(6.0, 6.0);
    let foot = d.l(q[0], q[1]);
    let slope = d.l(q[1], q[2]);
    let back = d.l(q[2], q[3]);
    let relief = d.a(c, q[3], q[0]);
    d.k(K::Collinear { a: floor, b: foot });
    d.k(K::Collinear { a: wall, b: back });
    d.tangent(foot, relief);
    d.tangent(back, relief);
    d.dim(
        K::DistancePointLine {
            point: o,
            line: slope,
            value: 26.0,
        },
        21.0,
        400.0,
    );
    d.dim(
        K::Angle {
            a: slope,
            b: floor,
            value: -143.0_f64.to_radians(),
        },
        -170.0_f64.to_radians(),
        -95.0_f64.to_radians(),
    );
    d.dim(
        K::Radius {
            curve: relief.into(),
            value: 6.0,
        },
        0.05,
        20.0,
    );
    d.done("rib", |v| {
        // Legs of the triangle at distance v0 with slope angle v1.
        let t = PI + v[1];
        let (x, y) = (v[0] / t.sin(), v[0] / t.cos());
        x * y / 2.0 - (1.0 - PI / 4.0) * v[2] * v[2]
    })
}

fn cam() -> Audit {
    // Base circle 20 about the origin, nose 6 at 35, flanks of radius 60
    // touching both from inside.
    let mut d = Draw::default();
    let (r, n, f, l) = (20.0, 6.0, 60.0, 35.0);
    let o = d.p(0.0, 0.0);
    d.s.fix_point(o).unwrap();
    let nose = d.p(0.3, l);
    d.k(K::VerticalPoints { a: o, b: nose });
    // Flank centers from the triangle (f - r, f - n, l).
    let (a, b): (f64, f64) = (f - r, f - n);
    let y = (a * a - b * b + l * l) / (2.0 * l);
    let x = (a * a - y * y).sqrt();
    let cl = d.p(x + 0.5, y - 0.4);
    let cr = d.p(-x + 0.2, y + 0.3);
    let on = |c: [f64; 2], from: [f64; 2], k: f64| {
        let v = [c[0] - from[0], c[1] - from[1]];
        let m = v[0].hypot(v[1]);
        (c[0] + v[0] / m * k, c[1] + v[1] / m * k)
    };
    let q = [
        on([0.0, 0.0], [x, y], r),
        on([0.0, 0.0], [-x, y], r),
        on([0.0, l], [-x, y], n),
        on([0.0, l], [x, y], n),
    ]
    .map(|(x, y)| d.p(x + 0.1, y - 0.1));
    let base = d.a(o, q[0], q[1]);
    let right = d.a(cr, q[1], q[2]);
    let tip = d.a(nose, q[2], q[3]);
    let left = d.a(cl, q[3], q[0]);
    for (a, b) in [(base, right), (right, tip), (tip, left), (left, base)] {
        d.k(K::TangentCurves {
            a: a.into(),
            b: b.into(),
            kind: TangencyKind::Internal,
        });
    }
    d.k(K::EqualRadius {
        a: right.into(),
        b: left.into(),
    });
    d.dim(
        K::Radius {
            curve: base.into(),
            value: r,
        },
        8.0,
        40.0,
    );
    d.dim(
        K::Radius {
            curve: tip.into(),
            value: n,
        },
        0.5,
        18.0,
    );
    d.dim(
        K::Radius {
            curve: right.into(),
            value: f,
        },
        58.0,
        3000.0,
    );
    d.dim(
        K::VerticalDistance {
            a: o,
            b: nose,
            value: l,
        },
        33.0,
        60.0,
    );
    d.done("cam", |v| {
        let (r, n, f, l) = (v[0], v[1], v[2], v[3]);
        let (a, b) = (f - r, f - n);
        let y = (a * a - b * b + l * l) / (2.0 * l);
        let x = (a * a - y * y).sqrt();
        // Sectors about the four centers minus the kite of centers.
        let half_o = x.atan2(y); // direction to a flank center from +y
        let half_n = x.atan2(y - l);
        let at_flank = PI - half_o - (PI - half_n);
        // Base sector: half angle half_o; tip sector: half angle pi - half_n.
        r * r * half_o + n * n * (PI - half_n) + f * f * at_flank.abs() - x * l
    })
}

fn gear_tooth() -> Audit {
    // A blank with one tooth: root circle, two straight flanks through the
    // pitch points, tip arc; all circles about the origin.
    let mut d = Draw::default();
    let o = d.p(0.0, 0.0);
    d.s.fix_point(o).unwrap();
    let up = d.p(0.0, 50.0);
    d.s.fix_point(up).unwrap();
    let axis = d.cl(o, up);
    let q = [(8.0, 38.5), (3.0, 49.9), (-3.0, 49.8), (-8.2, 38.7)].map(|(x, y)| d.p(x, y));
    let right = d.l(q[0], q[1]);
    let tip = d.a(o, q[1], q[2]);
    let left = d.l(q[2], q[3]);
    let root = d.a(o, q[3], q[0]);
    d.k(K::Symmetric {
        a: q[0],
        b: q[3],
        axis,
    });
    d.k(K::Symmetric {
        a: q[1],
        b: q[2],
        axis,
    });
    let _ = left;
    d.dim(
        K::Radius {
            curve: root.into(),
            value: 39.0,
        },
        36.0,
        44.0,
    );
    d.dim(
        K::Radius {
            curve: tip.into(),
            value: 50.0,
        },
        46.0,
        54.0,
    );
    d.dim(
        K::Angle {
            a: axis,
            b: right,
            value: 20.0_f64.to_radians(),
        },
        2.0_f64.to_radians(),
        24.0_f64.to_radians(),
    );
    d.dim(
        K::Distance {
            a: q[0],
            b: q[3],
            value: 16.0,
        },
        15.0,
        40.0,
    );
    d.done("gear tooth", |v| {
        let (r, t, phi, w) = (v[0], v[1], v[2], v[3]);
        let p = [w / 2.0, (r * r - w * w / 4.0).sqrt()];
        let u = [-phi.sin(), phi.cos()];
        let b = p[0] * u[0] + p[1] * u[1];
        let k = -b + (b * b + t * t - r * r).sqrt();
        let e = [p[0] + k * u[0], p[1] + k * u[1]];
        let (half_root, half_tip) = (p[0].atan2(p[1]), e[0].atan2(e[1]));
        r * r * (PI - half_root) + t * t * half_tip + (p[0] * e[1] - p[1] * e[0]).abs()
    })
}

pub(crate) fn all() -> Vec<Audit> {
    vec![
        slotted_bracket(),
        keyhole(),
        gear_tooth(),
        cam(),
        hexagon(),
        plain_stadium(),
        flange_section(),
        bolt_plate(),
        rib(),
    ]
}

/// Solves and checks one configuration; `Err` describes what went wrong.
pub(crate) fn check(a: &mut Audit, values: &[f64]) -> Result<usize, String> {
    let r = a.s.solve(&SolveOptions::default());
    if r.status != SolveStatus::Solved {
        return Err(format!("{:?}", r.status));
    }
    let d = r.diagnostics.unwrap();
    if d.dof != 0 || matches!(d.status, ConstraintStatus::UnderConstrained { .. }) {
        return Err(format!("dof {}", d.dof));
    }
    let got = area(&a.s.profiles().map_err(|e| format!("{e:?}"))?);
    let want = (a.area)(values);
    let scale = values.iter().fold(want.abs(), |m, v| m.max(v * v));
    if (got - want).abs() > 1e-7 * scale {
        return Err(format!("area {got} instead of {want}"));
    }
    Ok(r.substeps)
}

/// The edits of one profile: every dimension alone to each end of its range
/// and back, in one jump.
pub(crate) fn jumps(a: &Audit) -> Vec<Vec<f64>> {
    let mut out = vec![a.start.clone()];
    for (i, d) in a.dims.iter().enumerate() {
        for v in [d.range[0], d.range[1], d.range[0]] {
            let mut values = a.start.clone();
            values[i] = v;
            out.push(values);
        }
        out.push(a.start.clone());
    }
    out
}

#[test]
fn audit_profiles_jump_across_their_ranges() {
    let mut failures = Vec::new();
    for mut a in all() {
        for values in jumps(&a) {
            for (d, v) in a.dims.iter().zip(&values) {
                a.s.set_dimension(d.id, *v).unwrap();
            }
            let before = a.s.clone();
            if let Err(e) = check(&mut a, &values) {
                failures.push(format!("{}: {values:?}: {e}", a.name));
                a.s = before;
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Read off the coordinates: for every arc, whether it is more than a half
/// turn, and on which side of each line ending at it its center lies.
fn choices(s: &Sketch) -> Vec<bool> {
    let xy = |p| {
        let p = s.point(p).unwrap();
        [p.x, p.y]
    };
    let cross = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]) > 0.0
    };
    let mut out = Vec::new();
    for (_, arc) in s.arcs() {
        let c = xy(arc.center);
        out.push(cross(c, xy(arc.start), xy(arc.end)));
        for (_, l) in s.lines() {
            if [arc.start, arc.end]
                .iter()
                .any(|p| [l.start, l.end].contains(p))
            {
                out.push(cross(c, xy(l.start), xy(l.end)));
            }
        }
    }
    out
}

fn random(mut seed: u64) -> impl FnMut() -> f64 {
    move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((seed >> 33) as f64) / ((1_u64 << 31) as f64)
    }
}

#[test]
fn audit_profiles_take_edits_of_all_dimensions_at_once() {
    let mut rnd = random(12345);
    for mut a in all() {
        for _ in 0..12 {
            // Up to 45 % of the way to either end: farther out, ranges that
            // hold for one dimension alone exclude each other.
            let values: Vec<f64> = a
                .dims
                .iter()
                .zip(&a.start)
                .map(|(d, s)| {
                    let e = if rnd() < 0.5 { d.range[0] } else { d.range[1] };
                    s + 0.45 * rnd() * (e - s)
                })
                .collect();
            for (d, v) in a.dims.iter().zip(&values) {
                a.s.set_dimension(d.id, *v).unwrap();
            }
            check(&mut a, &values).unwrap_or_else(|e| panic!("{}: {values:?}: {e}", a.name));
        }
    }
}

/// Every point of `good` but the fixed ones moved by up to `amount`.
fn roughen(good: &Sketch, amount: f64, rnd: &mut impl FnMut() -> f64) -> Sketch {
    let mut s = good.clone();
    let fixed: Vec<_> = good
        .constraints()
        .filter_map(|(_, c)| match c {
            K::Fix { point, .. } => Some(point),
            _ => None,
        })
        .collect();
    for (id, p) in good.points().filter(|(id, _)| !fixed.contains(id)) {
        let mut off = || amount * 2.0 * (rnd() - 0.5);
        s.move_point(id, p.x + off(), p.y + off()).unwrap();
    }
    s
}

#[test]
fn rough_sketches_solve_to_the_drawn_choices_or_fail_typed() {
    let mut rnd = random(777);
    // Starts that show the right choices: solved, and failed typed.
    let (mut solved, mut failed) = (0, 0);
    for mut a in all() {
        let start = a.start.clone();
        check(&mut a, &start).unwrap();
        let good = a.s.clone();
        let reach = good
            .points()
            .fold(0.0_f64, |m, (_, p)| m.max(p.x.abs()).max(p.y.abs()));
        for amount in [0.02, 0.05, 0.1] {
            for _ in 0..5 {
                a.s = roughen(&good, amount * reach, &mut rnd);
                if choices(&a.s) != choices(&good) {
                    continue;
                }
                let before = a.s.clone();
                match check(&mut a, &start) {
                    Ok(_) => solved += 1,
                    Err(e) => {
                        assert!(e.starts_with("NotConverged"), "{}: {e}", a.name);
                        assert_eq!(a.s, before);
                        failed += 1;
                    }
                }
            }
        }
    }
    assert!(solved >= 80 && 20 * failed <= solved, "{solved} {failed}");
}

#[test]
fn conflict_sets_are_conflicting_and_minimal() {
    for a in all() {
        let mut s = a.s;
        assert_eq!(
            s.solve(&SolveOptions::default()).status,
            SolveStatus::Solved
        );
        // Contradict what the profile determines between two far points. The
        // sets are minimal to first order: a contradiction of several percent
        // can be out of reach of one member that hardly bears on it.
        let ids: Vec<PointId> = s.points().map(|(id, _)| id).collect();
        let (p, q) = (ids[1], ids[ids.len() - 1]);
        let (u, v) = (s.point(p).unwrap(), s.point(q).unwrap());
        let gap = (u.x - v.x).hypot(u.y - v.y);
        let extra = s
            .add_constraint(K::Distance {
                a: p,
                b: q,
                value: 1.0001 * gap,
            })
            .unwrap();
        let r = s.solve(&SolveOptions::default());
        assert_ne!(r.status, SolveStatus::Solved, "{}", a.name);
        let d = r.diagnostics.unwrap();
        assert_eq!(d.status, ConstraintStatus::OverConstrained, "{}", a.name);
        assert_eq!(d.conflict_sets.len(), 1, "{}: {d:?}", a.name);
        let set = &d.conflict_sets[0];
        let mut members = set.with.clone();
        members.push(set.constraint);
        assert!(members.contains(&extra), "{}", a.name);
        // Without any one member the rest can be met: by the original
        // configuration if it is the added one, otherwise by solving.
        for id in members {
            let mut t = s.clone();
            t.remove_any_constraint(id).unwrap();
            let r = t.solve(&SolveOptions {
                preserve_branch: false,
                ..SolveOptions::default()
            });
            assert_eq!(r.status, SolveStatus::Solved, "{} without {id}", a.name);
        }
    }
}

#[test]
fn dragging_one_freed_dimension_moves_only_that() {
    for a in all() {
        let mut s = a.s;
        assert_eq!(
            s.solve(&SolveOptions::default()).status,
            SolveStatus::Solved
        );
        let shown = s.any_constraint(a.dims[0].id).unwrap();
        s.remove_any_constraint(a.dims[0].id).unwrap();
        let freed = s.add_driven_dimension(shown).unwrap();
        let extent = a.start.iter().fold(0.0_f64, |m, v| m.max(*v));
        let ids: Vec<_> = s.points().collect();
        for (id, p) in ids {
            let mut t = s.clone();
            let r = t
                .drag(
                    id,
                    p.x + 0.02 * extent,
                    p.y - 0.01 * extent,
                    &SolveOptions::default(),
                )
                .unwrap();
            assert_eq!(r.status, SolveStatus::Solved, "{} {id}", a.name);
            assert_eq!(r.diagnostics.unwrap().dof, 1, "{} {id}", a.name);
            // The other dimensions hold, and the freed one says where the
            // drag went.
            let mut values = a.start.clone();
            values[0] = t.driven_value(freed).unwrap();
            let want = (a.area)(&values);
            let got = area(&t.profiles().unwrap());
            assert!(
                (got - want).abs() < 1e-7 * extent * extent,
                "{} {id}",
                a.name
            );
        }
    }
}
