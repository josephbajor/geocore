//! Residual formulations, one per constraint kind.
//!
//! Every residual is zero exactly when the constraint holds and is expressed
//! in length units so rows are comparably scaled. `S` below is the sketch
//! scale (defined in [`crate::solve`]); dimensionless (angular) residuals
//! are multiplied by `S`. Notation: points `p, q`, line `a -> b` with
//! direction `d = b - a`, curve center `c` and radius `r` (an arc's radius is
//! `|start - center|`), `×` is the 2D cross product.
//!
//! | constraint | rows |
//! |---|---|
//! | Coincident(p, q) | `p.x - q.x`, `p.y - q.y` |
//! | PointOnLine(p, l) | `d × (p - a) / |d|` (signed distance) |
//! | PointOnCurve(p, k) | `|p - c| - r` |
//! | Midpoint(p, l) | `p - (a + b) / 2` (two rows) |
//! | Horizontal(l) / Vertical(l) | `b.y - a.y` / `b.x - a.x` |
//! | HorizontalPoints / VerticalPoints | `p.y - q.y` / `p.x - q.x` |
//! | Parallel(l1, l2) | `S (d1 × d2) / (|d1| |d2|)` (sine of the angle) |
//! | Perpendicular(l1, l2) | `S (d1 · d2) / (|d1| |d2|)` (cosine) |
//! | Collinear(l1, l2) | signed distances of `a2` and `b2` from line 1 |
//! | Tangent(l, k) | `|d × (c - a)| / |d| - r` |
//! | Tangent(l, k) at contact `t` | `d · (t - c) / |d|` (direction ⟂ radius at `t`) |
//! | Tangent(k1, k2) | external `|c1 - c2| - (r1 + r2)`; internal `|c1 - c2| - |r1 - r2|` |
//! | Tangent(k1, k2) at contact `t` | `H(u1, σ u2) / sqrt(|u1| |u2|)`, `ui = t - ci`, `σ = -1` external, `+1` internal |
//! | TangentSided(l, k, side) | `d × (c - a) / |d| - σ r`, `σ = +1` left, `-1` right |
//! | TangentSided(l, k, side) at contact `t` | `H(d, τ) / |d|`, `τ = σ (t - c)` turned a quarter counter-clockwise |
//! | PointOnArc(p, k) | `|p - c| - r`; hinge `max(0, r (â - û) · m̂)`, `m = (b̂ - â)` turned a quarter clockwise (sweep bisector) |
//! | PointOnSegment(p, l) | `d × (p - a) / |d|`; hinge `max(0, -s, s - |d|)`, `s = d · (p - a) / |d|` |
//! | ArcLength(k, v) | `r θ - v`, `θ ∈ (0, 2π]` the counter-clockwise sweep (kernel `atan2`) |
//! | EqualAngle(l1, l2, l3, l4) | `S · 2 sin(e / 2)`, `e = φ12 - φ34` (directed angles) |
//! | SignedDistance(p, l, v) | `d × (p - a) / |d| - v` |
//! | ParallelOffset(l1, l2, v) | `S (d1 × d2) / (|d1| |d2|)`; `d1 × (a2 - a1) / |d1| - v` |
//! | Concentric | `c1 - c2` (two rows) |
//! | EqualLength | `|d1| - |d2|` |
//! | EqualRadius | `r1 - r2` |
//! | Symmetric(p, q, l) | `d × (m - a) / |d|` with `m = (p + q) / 2`; `(q - p) · d / |d|` |
//! | Fix(p, x, y) | `p.x - x`, `p.y - y` |
//! | Distance(p, q, v) | `|p - q| - v` |
//! | DistancePointLine(p, l, v) | `|d × (p - a)| / |d| - v`; for `v = 0` the signed distance (smooth) |
//! | HorizontalDistance / VerticalDistance | `q.x - p.x - v` / `q.y - p.y - v` (signed, never flips) |
//! | Length(l, v) | `|d| - v` |
//! | Angle(l1, l2, θ) | `S · sin(e) / sqrt((1 + cos e) / 2)` = `2 S sin(e / 2)`, `e = φ - θ` |
//! | Radius / Diameter | `r - v` / `2 r - v` |
//! | implicit arc | `|end - c| - |start - c|` |
//!
//! `H(v, w) = |v| |w| · 2 sin(e / 2)` with `e` the angle from `v` to `w`,
//! formed like the angle residual: zero only when `v` and `w` point the same
//! way, so contact-form tangencies keep the requested side (external versus
//! internal, left versus right) instead of the nearest configuration.
//! Hinge rows are one-sided: zero with a zero gradient while the inequality
//! holds, so they constrain nothing (and count toward no rank) there.
//!
//! The "at contact" forms are used when the contact point is known
//! statically: a line endpoint or a point shared by both curves that is an arc endpoint or
//! carries a point-on-curve constraint, possibly through coincident
//! constraints. They require the contact to lie on the curves through
//! other equations.
//!
//! Angle: with unit directions `u1, u2`, `cos φ = u1 · u2` and
//! `sin φ = u1 × u2`; `sin e` and `cos e` are formed from these and
//! `sincos(θ)` by the angle-difference identities, so no `atan2` branch cut
//! is involved. The residual `2 S sin(e/2)` is smooth on `(-π, π)`, has the
//! single root `e = 0` there, and slope `S` at the root, so it does not jump
//! between the `θ` and `θ + π` configurations.

use kcore::math::sincos;

use crate::constraint::TangencyKind;
use crate::dual::{Dual, SLOTS, V2};
use crate::system::{C, Eq, L, P, Rad};

/// Slot allocator mapping global var indices to local dual slots.
pub(crate) struct Ctx<'a> {
    x: &'a [f64],
    pub(crate) vars: [usize; SLOTS],
    pub(crate) n: usize,
    pub(crate) overflow: bool,
}

impl<'a> Ctx<'a> {
    pub(crate) fn new(x: &'a [f64]) -> Self {
        Self {
            x,
            vars: [0; SLOTS],
            n: 0,
            overflow: false,
        }
    }

    fn var(&mut self, index: usize) -> Dual {
        let Some(&value) = self.x.get(index) else {
            self.overflow = true;
            return Dual::constant(0.0);
        };
        if let Some(slot) = self.vars.iter().take(self.n).position(|&v| v == index) {
            return Dual::variable(value, slot);
        }
        if self.n >= SLOTS {
            self.overflow = true;
            return Dual::constant(value);
        }
        let slot = self.n;
        if let Some(entry) = self.vars.get_mut(slot) {
            *entry = index;
        }
        self.n += 1;
        Dual::variable(value, slot)
    }

    fn p(&mut self, p: P) -> V2 {
        V2 {
            x: self.var(p.0),
            y: self.var(p.0 + 1),
        }
    }

    fn line(&mut self, l: L) -> (V2, V2) {
        let a = self.p(l.a);
        let b = self.p(l.b);
        (a, b.sub(a))
    }

    fn center(&mut self, c: C) -> V2 {
        self.p(c.center)
    }

    fn curve(&mut self, c: C) -> (V2, Dual) {
        let center = self.p(c.center);
        let radius = match c.radius {
            Rad::Var(i) => self.var(i),
            Rad::Arc { center, start } => {
                let cc = self.p(center);
                self.p(start).sub(cc).norm()
            }
        };
        (center, radius)
    }

    /// Signed distance of `p` from the carrier of `l`.
    fn signed_distance(&mut self, p: V2, l: L) -> Dual {
        let (a, d) = self.line(l);
        d.cross(p.sub(a)) / d.norm()
    }
}

type Out = ([Dual; 2], usize);

fn one(v: Dual) -> Out {
    ([v, Dual::constant(0.0)], 1)
}

fn two(v: Dual, w: Dual) -> Out {
    ([v, w], 2)
}

/// Evaluates the residual rows of one equation.
pub(crate) fn evaluate(eq: &Eq, ctx: &mut Ctx<'_>, s: f64) -> Out {
    /// Gives one arm its own frame. Unoptimized builds reserve every arm's
    /// dual-number temporaries at once, which came to 120 KiB.
    #[inline(never)]
    fn apart(rows: impl FnOnce() -> Out) -> Out {
        rows()
    }
    match *eq {
        Eq::Coincident(p, q) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            two(p.x - q.x, p.y - q.y)
        }),
        Eq::PointOnLine(p, l) => apart(|| {
            let p = ctx.p(p);
            one(ctx.signed_distance(p, l))
        }),
        Eq::PointOnCurve(p, k) => apart(|| {
            let p = ctx.p(p);
            let (c, r) = ctx.curve(k);
            one(p.sub(c).norm() - r)
        }),
        Eq::Midpoint(p, l) => apart(|| {
            let p = ctx.p(p);
            let (a, b) = (ctx.p(l.a), ctx.p(l.b));
            let m = a.add(b);
            two(p.x - m.x * 0.5, p.y - m.y * 0.5)
        }),
        Eq::Horizontal(l) => apart(|| {
            let (_, d) = ctx.line(l);
            one(d.y)
        }),
        Eq::Vertical(l) => apart(|| {
            let (_, d) = ctx.line(l);
            one(d.x)
        }),
        Eq::HorizontalPoints(p, q) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            one(p.y - q.y)
        }),
        Eq::VerticalPoints(p, q) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            one(p.x - q.x)
        }),
        Eq::Parallel(l1, l2) => apart(|| {
            let ((_, d1), (_, d2)) = (ctx.line(l1), ctx.line(l2));
            one(d1.cross(d2) / (d1.norm() * d2.norm()) * s)
        }),
        Eq::Perpendicular(l1, l2) => apart(|| {
            let ((_, d1), (_, d2)) = (ctx.line(l1), ctx.line(l2));
            one(d1.dot(d2) / (d1.norm() * d2.norm()) * s)
        }),
        Eq::Collinear(l1, l2) => apart(|| {
            let (a2, b2) = (ctx.p(l2.a), ctx.p(l2.b));
            two(ctx.signed_distance(a2, l1), ctx.signed_distance(b2, l1))
        }),
        Eq::TangentLineCurve(l, k) => apart(|| {
            let (c, r) = ctx.curve(k);
            one(ctx.signed_distance(c, l).abs() - r)
        }),
        Eq::TangentLineCurveAt(l, at, k) => apart(|| {
            let at = ctx.p(at);
            let (_, d) = ctx.line(l);
            let c = ctx.center(k);
            one(d.dot(at.sub(c)) / d.norm())
        }),
        Eq::TangentCurvesAt(k1, k2, at, kind) => apart(|| {
            let at = ctx.p(at);
            let (c1, c2) = (ctx.center(k1), ctx.center(k2));
            let u1 = at.sub(c1);
            let u2 = at.sub(c2);
            // External: the radii at the contact point opposite ways.
            let w = match kind {
                TangencyKind::External => V2 { x: -u2.x, y: -u2.y },
                TangencyKind::Internal => u2,
            };
            let norms = u1.norm() * w.norm();
            one(half_angle(u1.cross(w), u1.dot(w), norms) / norms.sqrt())
        }),
        Eq::TangentLineCurveSided(l, k, sign) => apart(|| {
            let (c, r) = ctx.curve(k);
            one(ctx.signed_distance(c, l) - r * sign)
        }),
        Eq::TangentLineCurveSidedAt(l, at, k, sign) => apart(|| {
            let at = ctx.p(at);
            let (_, d) = ctx.line(l);
            let c = ctx.center(k);
            let u = at.sub(c);
            // Target direction: sign * (u rotated a quarter turn
            // counter-clockwise), which puts the center on the requested side.
            let tau = V2 {
                x: -u.y * sign,
                y: u.x * sign,
            };
            let dn = d.norm();
            one(half_angle(d.cross(tau), d.dot(tau), dn * tau.norm()) / dn)
        }),
        Eq::PointOnArc {
            point,
            center,
            start,
            end,
        } => apart(|| {
            let (p, c) = (ctx.p(point), ctx.p(center));
            let (a, b) = (ctx.p(start).sub(c), ctx.p(end).sub(c));
            let u = p.sub(c);
            let (ra, rb, ru) = (a.norm(), b.norm(), u.norm());
            let ah = V2 {
                x: a.x / ra,
                y: a.y / ra,
            };
            let bh = V2 {
                x: b.x / rb,
                y: b.y / rb,
            };
            let uh = V2 {
                x: u.x / ru,
                y: u.y / ru,
            };
            // Bisector of the counter-clockwise sweep: (b^ - a^) turned a
            // quarter clockwise. Inside the span iff u^ . m >= a^ . m.
            let m = V2 {
                x: bh.y - ah.y,
                y: ah.x - bh.x,
            };
            let outside = ah.sub(uh).dot(m) / m.norm() * ra;
            two(ru - ra, hinge(outside))
        }),
        Eq::PointOnSegment(p, l) => apart(|| {
            let p = ctx.p(p);
            let (a, d) = ctx.line(l);
            let n = d.norm();
            let along = d.dot(p.sub(a)) / n;
            let beyond = if along.v < 0.0 { -along } else { along - n };
            two(d.cross(p.sub(a)) / n, hinge(beyond))
        }),
        Eq::ArcLength {
            center,
            start,
            end,
            value,
        } => apart(|| {
            let c = ctx.p(center);
            let (a, b) = (ctx.p(start).sub(c), ctx.p(end).sub(c));
            let mut sweep = a.cross(b).atan2(a.dot(b));
            if sweep.v <= 0.0 {
                sweep = sweep + 2.0 * core::f64::consts::PI;
            }
            one(a.norm() * sweep - value)
        }),
        Eq::EqualAngle(l1, l2, l3, l4) => apart(|| {
            let (s1, c1) = line_angle(ctx, l1, l2);
            let (s2, c2) = line_angle(ctx, l3, l4);
            let sin_e = s1 * c2 - c1 * s2;
            let cos_e = c1 * c2 + s1 * s2;
            one(half_angle(sin_e, cos_e, Dual::constant(1.0)) * s)
        }),
        Eq::SignedDistance(p, l, v) => apart(|| {
            let p = ctx.p(p);
            one(ctx.signed_distance(p, l) - v)
        }),
        Eq::ParallelOffset(l1, l2, v) => apart(|| {
            let ((_, d1), (a2, d2)) = (ctx.line(l1), ctx.line(l2));
            let par = d1.cross(d2) / (d1.norm() * d2.norm()) * s;
            two(par, ctx.signed_distance(a2, l1) - v)
        }),
        Eq::TangentCurves(k1, k2, kind) => apart(|| {
            let ((c1, r1), (c2, r2)) = (ctx.curve(k1), ctx.curve(k2));
            let d = c1.sub(c2).norm();
            one(match kind {
                TangencyKind::External => d - (r1 + r2),
                TangencyKind::Internal => d - (r1 - r2).abs(),
            })
        }),
        Eq::Concentric(k1, k2) => apart(|| {
            let ((c1, _), (c2, _)) = (ctx.curve(k1), ctx.curve(k2));
            two(c1.x - c2.x, c1.y - c2.y)
        }),
        Eq::EqualLength(l1, l2) => apart(|| {
            let ((_, d1), (_, d2)) = (ctx.line(l1), ctx.line(l2));
            one(d1.norm() - d2.norm())
        }),
        Eq::EqualRadius(k1, k2) => apart(|| {
            let ((_, r1), (_, r2)) = (ctx.curve(k1), ctx.curve(k2));
            one(r1 - r2)
        }),
        Eq::Symmetric(p, q, l) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            let (a, d) = ctx.line(l);
            let n = d.norm();
            let m = p.add(q);
            let m = V2 {
                x: m.x * 0.5,
                y: m.y * 0.5,
            };
            two(d.cross(m.sub(a)) / n, q.sub(p).dot(d) / n)
        }),
        Eq::Fix(p, x, y) => apart(|| {
            let p = ctx.p(p);
            two(p.x - x, p.y - y)
        }),
        Eq::Distance(p, q, v) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            one(p.sub(q).norm() - v)
        }),
        Eq::DistancePointLine(p, l, v) => apart(|| {
            let p = ctx.p(p);
            let dist = ctx.signed_distance(p, l);
            one(if v == 0.0 { dist } else { dist.abs() - v })
        }),
        Eq::HorizontalDistance(p, q, v) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            one(q.x - p.x - v)
        }),
        Eq::VerticalDistance(p, q, v) => apart(|| {
            let (p, q) = (ctx.p(p), ctx.p(q));
            one(q.y - p.y - v)
        }),
        Eq::Length(l, v) => apart(|| {
            let (_, d) = ctx.line(l);
            one(d.norm() - v)
        }),
        Eq::Angle(l1, l2, theta) => one(angle_residual(ctx, l1, l2, theta, s)),
        Eq::Radius(k, v) => apart(|| {
            let (_, r) = ctx.curve(k);
            one(r - v)
        }),
        Eq::Diameter(k, v) => apart(|| {
            let (_, r) = ctx.curve(k);
            one(r * 2.0 - v)
        }),
        Eq::ArcConsistency { center, start, end } => apart(|| {
            let c = ctx.p(center);
            let (st, en) = (ctx.p(start), ctx.p(end));
            one(en.sub(c).norm() - st.sub(c).norm())
        }),
    }
}

/// Floor for `(1 + cos e) / 2` in the angle residual. Reached only within
/// about `2e-4` rad of the antipodal configuration `e = π`.
const ANGLE_HALF_COS_FLOOR: f64 = 1e-8;

/// One-sided hinge `max(0, g)` with a zero gradient on the inactive side.
fn hinge(g: Dual) -> Dual {
    if g.v > 0.0 { g } else { Dual::constant(0.0) }
}

/// `sin e / sqrt((1 + cos e) / 2) = 2 sin(e / 2)` (times `norm`) from
/// `norm sin e` and `norm cos e`, `norm > 0`: smooth on `(-π, π)` with the
/// single root `e = 0`.
fn half_angle(sin_e: Dual, cos_e: Dual, norm: Dual) -> Dual {
    let mut half = (cos_e / norm + 1.0) * 0.5;
    if half.v < ANGLE_HALF_COS_FLOOR {
        half = Dual::constant(ANGLE_HALF_COS_FLOOR);
    }
    sin_e / half.sqrt()
}

/// `(sin φ, cos φ)` of the counter-clockwise angle from line 1 to line 2.
fn line_angle(ctx: &mut Ctx<'_>, l1: L, l2: L) -> (Dual, Dual) {
    let ((_, d1), (_, d2)) = (ctx.line(l1), ctx.line(l2));
    let norms = d1.norm() * d2.norm();
    (d1.cross(d2) / norms, d1.dot(d2) / norms)
}

fn angle_residual(ctx: &mut Ctx<'_>, l1: L, l2: L, theta: f64, s: f64) -> Dual {
    let (sin_phi, cos_phi) = line_angle(ctx, l1, l2);
    let (st, ct) = sincos(theta);
    let sin_e = sin_phi * ct - cos_phi * st;
    let cos_e = cos_phi * ct + sin_phi * st;
    half_angle(sin_e, cos_e, Dual::constant(1.0)) * s
}
