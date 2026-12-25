//! Certified charts of a meeting.
//!
//! A chart is a plane rectangle `R` in an orthonormal frame `(t, e, w)` over
//! which both surfaces are certified to be graphs: windows of either
//! parameter plane are known in which every point of `R` has exactly one
//! surface point above it. There the meeting is the zero set of one function
//! of two variables, the difference `g` of the two heights, whose gradient
//! and Hessian are enclosed from the normals and second derivatives over the
//! windows. The kinds of charts differ in what they prove about `g`:
//!
//! * a *cross* tube: `g_e ≠ 0` on `R` and the zero set leaves `R` only
//!   through `|t| = h`: exactly one arc, a graph over `t`;
//! * a *ridge* tube: `g_ee ≠ 0` and the zero set of `g_e` is such an arc:
//!   the surfaces can only touch along it, or meet within a band about it;
//! * a *core*: `|g| ≤ EPS_OFF` on all of `R` about a point where the normals
//!   are parallel and `|g| ≤ EPS_ON`.

use core::f64::consts::PI;

use kgeom::vec::{Point3, Vec3};

use super::meet_sheet::Sheet;
use super::ring::{dot, point};
use crate::numeric::{EPS_OFF, EPS_ON};
use crate::ssi::num::{Iv, Num};

/// An origin with an orthonormal frame, about the common centre.
#[derive(Debug, Clone, Copy)]
pub(super) struct Axes {
    pub(super) o: Vec3,
    pub(super) t: Vec3,
    pub(super) e: Vec3,
    pub(super) w: Vec3,
}

impl Axes {
    pub(super) fn new(o: Vec3, t: Vec3, w: Vec3) -> Option<Self> {
        let w = w.normalized()?;
        let t = (t - w * t.dot(w)).normalized()?;
        Some(Self {
            o,
            t,
            e: w.cross(t),
            w,
        })
    }

    pub(super) fn plane(&self, p: Vec3) -> [f64; 2] {
        let d = p - self.o;
        [d.dot(self.t), d.dot(self.e)]
    }

    fn coordinates(&self, p: &[Iv; 3]) -> [Iv; 3] {
        let o = point(self.o);
        let d: [Iv; 3] = core::array::from_fn(|k| p[k] - o[k]);
        [self.t, self.e, self.w].map(|a| dot(&d, &point(a)))
    }
}

/// Largest jump of a unit slope over a patch border: the canonical form
/// admits joints that are smooth to `1e-9` of the control polygon's steps.
const JUMP: f64 = 1e-7;

/// Shares of the turn around a pole in each patch: for a tube, and for the
/// core of a contact, where the normals must be known far better.
const TUBE_SHARES: usize = 8;
const CORE_SHARES: usize = 32;

/// Two sheets.
pub(super) type Pair<'a, 'b> = &'b [Sheet<'a>; 2];

/// A surface point over a plane point.
#[derive(Debug, Clone, Copy)]
pub(super) struct Above {
    pub(super) uv: [f64; 2],
    pub(super) p: Vec3,
    pub(super) n: Vec3,
    pub(super) z: f64,
    pub(super) slope: [f64; 2],
}

/// Parameters of the surface point over `xy`, by Newton steps.
fn lift(sheet: &Sheet, axes: &Axes, xy: [f64; 2], guess: [f64; 2]) -> Option<[f64; 2]> {
    let width = sheet.domain.map(|d| d.1 - d.0);
    let flat = |v: Vec3| [v.dot(axes.t), v.dot(axes.e)];
    let near_pole = || {
        (0..2).find_map(|axis| {
            [false, true]
                .into_iter()
                .find(|&high| {
                    sheet.surface.poles(axis)[usize::from(high)].is_some() && {
                        let (lo, hi) = sheet.domain[axis];
                        let x = if high {
                            hi - guess[axis]
                        } else {
                            guess[axis] - lo
                        };
                        x < 0.4 * width[axis]
                    }
                })
                .map(|high| (axis, high))
        })
    };
    let size = sheet.size;
    let run = |mut uv: [f64; 2]| {
        let mut last = f64::INFINITY;
        for _ in 0..25 {
            let d = sheet.eval(uv);
            let at = axes.plane(d.p);
            let r = [xy[0] - at[0], xy[1] - at[1]];
            // About a pole one parameter is ill determined while the place
            // is not: converge in space.
            let off = r[0].abs().max(r[1].abs());
            if off <= 1e-16 * size || (off < 1e-12 * size && off >= 0.5 * last) {
                return Some(uv);
            }
            last = off;
            let (a, b) = (flat(d.d[0]), flat(d.d[1]));
            let det = a[0] * b[1] - a[1] * b[0];
            let step = [
                (r[0] * b[1] - r[1] * b[0]) / det,
                (a[0] * r[1] - a[1] * r[0]) / det,
            ];
            if !(step[0].is_finite() && step[1].is_finite()) {
                return None;
            }
            let share = (step[0].abs() / width[0]).max(step[1].abs() / width[1]);
            let cut = if share > 0.2 { 0.2 / share } else { 1.0 };
            uv = [uv[0] + cut * step[0], uv[1] + cut * step[1]];
            for axis in 0..2 {
                let (lo, hi) = sheet.domain[axis];
                let slack = if sheet.period[axis].is_some() {
                    continue;
                } else if sheet.has_border(axis, false) || sheet.has_border(axis, true) {
                    0.5 * width[axis]
                } else {
                    0.0
                };
                if uv[axis] < lo - slack || uv[axis] > hi + slack {
                    return None;
                }
                let [low, high] = sheet.surface.poles(axis);
                if (low.is_some() && uv[axis] <= lo) || (high.is_some() && uv[axis] >= hi) {
                    return None;
                }
            }
        }
        (last < 1e-12 * size).then_some(uv)
    };
    let direct = run(guess);
    let Some((axis, high)) = near_pole() else {
        return direct;
    };
    if direct.is_some() {
        return direct;
    }
    // About a pole the parameters are polar: start again from the spoke
    // that points the right way.
    let q = sheet.surface.poles(axis)[usize::from(high)]? - sheet.centre;
    let centre = axes.plane(q);
    let goal = [xy[0] - centre[0], xy[1] - centre[1]];
    let far = (goal[0] * goal[0] + goal[1] * goal[1]).sqrt();
    let (lo, hi) = sheet.domain[axis];
    let (at, sign) = if high { (hi, -1.0) } else { (lo, 1.0) };
    let mut uv = guess;
    uv[axis] = at;
    if far <= 1e-15 * (1.0 + axes.o.norm()) {
        return Some(uv);
    }
    const SPOKES: usize = 48;
    let around = 1 - axis;
    let mut best: Option<(f64, [f64; 2])> = None;
    for i in 0..SPOKES {
        let mut uv = uv;
        uv[around] = sheet.domain[around].0 + width[around] * (i as f64 + 0.5) / SPOKES as f64;
        let s = flat(sheet.eval(uv).d[axis] * sign);
        let speed = (s[0] * s[0] + s[1] * s[1]).sqrt();
        let cos = (s[0] * goal[0] + s[1] * goal[1]) / (speed * far);
        if speed > 0.0 && best.is_none_or(|b| cos > b.0) {
            uv[axis] = at + sign * (far / speed).min(0.3 * width[axis]);
            best = Some((cos, uv));
        }
    }
    let found = run(best?.1)?;
    // Keep to the turn of the guess.
    let mut found = found;
    if let Some(p) = sheet.period[around] {
        found[around] += ((guess[around] - found[around]) / p).round() * p;
    }
    Some(found)
}

pub(super) fn above(sheet: &Sheet, axes: &Axes, xy: [f64; 2], guess: [f64; 2]) -> Option<Above> {
    let uv = lift(sheet, axes, xy, guess)?;
    let p = sheet.eval(uv).p;
    let n = sheet.normal(uv);
    let up = n.dot(axes.w);
    let slope = [-n.dot(axes.t) / up, -n.dot(axes.e) / up];
    // Remove what is left of the plane residual to first order.
    let at = axes.plane(p);
    let z = (p - axes.o).dot(axes.w) + slope[0] * (xy[0] - at[0]) + slope[1] * (xy[1] - at[1]);
    (z.is_finite() && slope[0].is_finite() && slope[1].is_finite() && up.abs() > 0.05)
        .then_some(Above { uv, p, n, z, slope })
}

/// Both surfaces over a plane point.
#[derive(Debug, Clone, Copy)]
pub(super) struct Gap {
    pub(super) xy: [f64; 2],
    pub(super) on: [Above; 2],
    pub(super) g: f64,
    pub(super) dg: [f64; 2],
}

pub(super) fn gap(pair: Pair, axes: &Axes, xy: [f64; 2], guess: [[f64; 2]; 2]) -> Option<Gap> {
    let a = above(&pair[0], axes, xy, guess[0])?;
    let b = above(&pair[1], axes, xy, guess[1])?;
    Some(Gap {
        xy,
        on: [a, b],
        g: a.z - b.z,
        dg: [a.slope[0] - b.slope[0], a.slope[1] - b.slope[1]],
    })
}

impl Gap {
    pub(super) fn uv(&self) -> [[f64; 2]; 2] {
        self.on.map(|x| x.uv)
    }

    pub(super) fn middle(&self) -> Vec3 {
        (self.on[0].p + self.on[1].p) * 0.5
    }
}

/// Difference Hessian `(tt, te, ee)` by central differences of fourth order
/// over gradients up to `2d` away.
pub(super) fn bend(pair: Pair, axes: &Axes, at: &Gap, d: f64) -> Option<[f64; 3]> {
    let [x, y] = at.xy;
    let guess = at.uv();
    let g = |dx: f64, dy: f64| gap(pair, axes, [x + dx, y + dy], guess).map(|g| g.dg);
    let slope = |x: f64, y: f64| {
        let (a, b, c, e) = (
            g(-2.0 * x, -2.0 * y)?,
            g(-x, -y)?,
            g(x, y)?,
            g(2.0 * x, 2.0 * y)?,
        );
        Some([0, 1].map(|k| (8.0 * (c[k] - b[k]) - (e[k] - a[k])) / (12.0 * d)))
    };
    let (t, e) = (slope(d, 0.0)?, slope(0.0, d)?);
    Some([t[0], 0.5 * (t[1] + e[0]), e[1]])
}

/// A point of a meeting or a ridge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Spot {
    pub(super) p: Vec3,
    pub(super) uv: [[f64; 2]; 2],
    pub(super) n: [Vec3; 2],
    /// Unit direction of the curve, along `n_a × n_b` on a meeting.
    pub(super) t: Vec3,
    /// Sine of the angle between the surfaces.
    pub(super) sine: f64,
}

impl Spot {
    pub(super) fn of(g: &Gap) -> Option<Spot> {
        let n = g.on.map(|x| x.n);
        let c = n[0].cross(n[1]);
        Some(Spot {
            p: g.middle(),
            uv: g.uv(),
            n,
            t: c.normalized()?,
            sine: c.norm(),
        })
    }

    /// The frame in which both normals lean equally, or for a touch the
    /// normal of the first surface.
    pub(super) fn axes(&self, ridge: bool) -> Option<Axes> {
        let side = if self.n[0].dot(self.n[1]) < 0.0 {
            -1.0
        } else {
            1.0
        };
        let w = if ridge {
            self.n[0]
        } else {
            self.n[0] + self.n[1] * side
        };
        Axes::new(self.p, self.t, w)
    }
}

/// A window of one parameter plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Side {
    pub(super) rect: [Iv; 2],
    /// Direction of the pole whose whole surroundings this is.
    pub(super) cap: Option<usize>,
}

impl Side {
    /// Whether the window holds a parameter rectangle up to whole periods.
    pub(super) fn holds(&self, sheet: &Sheet, rect: [Iv; 2]) -> bool {
        (0..2).all(|k| {
            if self.cap == Some(1 - k) {
                return true;
            }
            let (w, mut x) = (self.rect[k], rect[k]);
            if self.cap == Some(k) {
                // Nothing is beyond the pole.
                let (lo, hi) = sheet.domain[k];
                x = Iv::new(x.lo().clamp(lo, hi), x.hi().clamp(lo, hi));
            }
            let inside = |x: Iv| w.lo() <= x.lo() && x.hi() <= w.hi();
            match sheet.period[k] {
                None => inside(x),
                Some(p) => {
                    let n = ((w.mid() - x.mid()) / p).round();
                    inside(x + Iv::pt(n) * Iv::pt(p))
                }
            }
        })
    }
}

/// What is certified of one surface over a chart's rectangle.
struct Cover {
    side: Side,
    /// Gradient of the height.
    slope: [Iv; 2],
    /// Height and gradient over the origin.
    height: Iv,
    here: [Iv; 2],
    /// `∂(x, y)/∂(u, v)` by rows.
    jacobian: Option<[[Iv; 2]; 2]>,
    hessian: Option<[Iv; 3]>,
    /// Parameter change per unit of `x` and of `y`, at most.
    rate: [[f64; 2]; 2],
}

/// Cover the rectangle by a window about `at`, whose point lies over the
/// origin up to a tiny offset.
/// `shares` parts of the turn around a pole within each patch are enclosed
/// one by one.
fn cover(sheet: &Sheet, axes: &Axes, half: [f64; 2], at: [f64; 2], shares: usize) -> Option<Cover> {
    let q = axes.coordinates(&sheet.place(at));
    window(sheet, axes, half, at, &q).or_else(|| cap(sheet, axes, half, &q, at, shares))
}

fn slopes(n: &[Iv; 3], axes: &Axes) -> Option<[Iv; 2]> {
    let up = dot(n, &point(axes.w));
    if up.has_zero() || !up.is_finite() {
        return None;
    }
    Some([axes.t, axes.e].map(|a| (-dot(n, &point(a))).div(up)))
}

fn over_origin(
    sheet: &Sheet,
    axes: &Axes,
    at: [f64; 2],
    q: &[Iv; 3],
    slope: &[Iv; 2],
) -> Option<(Iv, [Iv; 2])> {
    let here = slopes(&sheet.normal_at(at), axes)?;
    Some((q[2] - slope[0] * q[0] - slope[1] * q[1], here))
}

fn window(sheet: &Sheet, axes: &Axes, half: [f64; 2], at: [f64; 2], q: &[Iv; 3]) -> Option<Cover> {
    let d = sheet.eval(at).d;
    let flat = |v: Vec3| [v.dot(axes.t), v.dot(axes.e)];
    let (a, b) = (flat(d[0]), flat(d[1]));
    let det = a[0] * b[1] - a[1] * b[0];
    let inverse = [[b[1] / det, -b[0] / det], [-a[1] / det, a[0] / det]];
    let need: [f64; 2] = core::array::from_fn(|k| {
        inverse[k][0].abs() * (half[0] + q[0].mag()) + inverse[k][1].abs() * (half[1] + q[1].mag())
    });
    if !(need[0].is_finite() && need[1].is_finite()) {
        return None;
    }
    'grow: for grow in [1.15, 1.5, 2.2] {
        let wide = need.map(|x| grow * x);
        let rect: [Iv; 2] = core::array::from_fn(|k| Iv::pt(at[k]) + Iv::new(-wide[k], wide[k]));
        for (k, range) in rect.iter().enumerate() {
            let width = sheet.domain[k].1 - sheet.domain[k].0;
            if range.width() > 0.9 * width {
                return None;
            }
            for high in [false, true] {
                let end = if high {
                    sheet.domain[k].1
                } else {
                    sheet.domain[k].0
                };
                let past = if high {
                    range.hi() >= end
                } else {
                    range.lo() <= end
                };
                if sheet.surface.poles(k)[usize::from(high)].is_some() && past {
                    return None;
                }
            }
        }
        let parts = sheet.parts(rect, true)?;
        let mut slope: Option<[Iv; 2]> = None;
        let mut jacobian: Option<[[Iv; 2]; 2]> = None;
        let mut hessian: Option<[Iv; 3]> = None;
        let join = |old: Option<[Iv; 2]>, new: [Iv; 2]| {
            old.map_or(new, |o| [o[0].hull(new[0]), o[1].hull(new[1])])
        };
        for part in &parts {
            let s = slopes(&part.n, axes)?;
            let j = [axes.t, axes.e].map(|a| [0, 1].map(|k| dot(&part.d[k], &point(a))));
            let up = dot(&part.n, &point(axes.w));
            let form = part.dd.map(|x| dot(&x, &part.n).div(up));
            let i = invert(&j)?;
            // Hᵢⱼ = Σ Kₐᵢ K_bj L_ab with K = ∂(u, v)/∂(x, y).
            let entry = |x: usize, y: usize| {
                i[0][x] * i[0][y] * form[0]
                    + (i[0][x] * i[1][y] + i[1][x] * i[0][y]) * form[1]
                    + i[1][x] * i[1][y] * form[2]
            };
            let h = [entry(0, 0), entry(0, 1), entry(1, 1)];
            hessian = Some(hessian.map_or(h, |o| core::array::from_fn(|k| o[k].hull(h[k]))));
            slope = Some(join(slope, s));
            jacobian =
                Some(jacobian.map_or(j, |o| [join(Some(o[0]), j[0]), join(Some(o[1]), j[1])]));
        }
        let (mut slope, jacobian, hessian) = (slope?, jacobian?, hessian?);
        // `uv ↦ uv − K (P(uv) − x)` maps the window into itself for every
        // `x` of the rectangle and contracts it. Within one patch the
        // defect is a Taylor remainder; over a border the first derivatives
        // may jump, and only their hull counts.
        let defect = |j: &[[Iv; 2]; 2], k: usize| -> f64 {
            (0..2)
                .map(|l| {
                    let one = Iv::pt(if k == l { 1.0 } else { 0.0 });
                    let x = (0..2).fold(one, |x, m| x - Iv::pt(inverse[k][m]) * j[m][l]);
                    x.mag() * wide[l] * (1.0 + 1e-12)
                })
                .sum()
        };
        let turn = [0, 1].map(|k| defect(&jacobian, k));
        let slack = if let [part] = &parts[..] {
            let rest = [axes.t, axes.e].map(|a| {
                let second = part.dd.map(|x| dot(&x, &point(a)).mag());
                0.5 * (second[0] * wide[0] * wide[0] + second[2] * wide[1] * wide[1])
                    + second[1] * wide[0] * wide[1]
            });
            let start = [axes.t, axes.e].map(|a| [0, 1].map(|k| dot(&part.start[k], &point(a))));
            [0, 1].map(|k| {
                let bow = inverse[k][0].abs() * rest[0] + inverse[k][1].abs() * rest[1];
                (defect(&start, k) + bow) * (1.0 + 1e-12)
            })
        } else {
            turn
        };
        for k in 0..2 {
            if !(need[k] * (1.0 + 1e-12) + slack[k] < wide[k] && turn[k] < 0.95 * wide[k]) {
                continue 'grow;
            }
        }
        let share = (0..2).fold(0.0_f64, |m, k| m.max(turn[k] / wide[k]));
        let (height, here) = over_origin(sheet, axes, at, q, &slope)?;
        // The gradient about its value at the origin is tighter. It is
        // continuous over patch borders up to what the canonical form
        // calls smooth.
        let jump = if parts.len() > 1 { JUMP } else { 0.0 };
        let reach = [0, 1].map(|k| {
            let x = half[k] + q[k].mag();
            Iv::new(-x, x)
        });
        for k in 0..2 {
            let x = here[k] + hessian[k] * reach[0] + hessian[k + 1] * reach[1];
            slope[k] = slope[k].meet(x.inflate(jump)).unwrap_or(slope[k]);
        }
        return Some(Cover {
            side: Side { rect, cap: None },
            slope,
            height,
            here,
            jacobian: Some(jacobian),
            hessian: Some(hessian),
            rate: inverse.map(|row| row.map(|x| x.abs() / (1.0 - share).max(0.05))),
        });
    }
    None
}

/// The whole surroundings of a pole. The reduced normal is certified to one
/// side of the plane, so the projection is a local homeomorphism, and the
/// image of the rim winds once about the rectangle: each of its points is
/// covered once.
fn cap(
    sheet: &Sheet,
    axes: &Axes,
    half: [f64; 2],
    q: &[Iv; 3],
    at: [f64; 2],
    shares: usize,
) -> Option<Cover> {
    let reach = (half[0] * half[0] + half[1] * half[1]).sqrt() + q[0].mag() + q[1].mag();
    for axis in 0..2 {
        let around = 1 - axis;
        if sheet.period[around].is_none() {
            continue;
        }
        for high in [false, true] {
            let Some(pole) = sheet.surface.poles(axis)[usize::from(high)] else {
                continue;
            };
            let away = (pole - sheet.centre - axes.o).norm();
            if away > 10.0 * reach {
                continue;
            }
            let (lo, hi) = sheet.domain[axis];
            let (end, sign) = if high { (hi, -1.0) } else { (lo, 1.0) };
            let turn = Iv::new(sheet.domain[around].0, sheet.domain[around].1);
            let spoke = (0..16).fold(f64::INFINITY, |m, i| {
                let mut uv = [end; 2];
                uv[around] = turn.lo() + turn.width() * f64::from(i) / 16.0;
                let s = sheet.eval(uv).d[axis];
                m.min((s - axes.w * s.dot(axes.w)).norm())
            });
            let mut depth = 1.25 * (reach + away) / spoke;
            for _ in 0..4 {
                let short = depth < 0.45 * (hi - lo);
                if !short {
                    break;
                }
                let rim = end + sign * depth;
                let mut rect = [turn; 2];
                rect[axis] = Iv::new(end, rim);
                // The point over the origin fixes the height: it must be of
                // this window.
                if rect[axis].lo() <= at[axis]
                    && at[axis] <= rect[axis].hi()
                    && let Some(slope) =
                        rim_and_slopes(sheet, axes, half, rect, (axis, rim), shares)
                    && let Some((height, here)) = over_origin(sheet, axes, at, q, &slope)
                {
                    return Some(Cover {
                        side: Side {
                            rect,
                            cap: Some(axis),
                        },
                        slope,
                        height,
                        here,
                        jacobian: None,
                        hessian: None,
                        rate: [[0.0; 2]; 2],
                    });
                }
                depth *= 1.3;
            }
        }
    }
    None
}

fn rim_and_slopes(
    sheet: &Sheet,
    axes: &Axes,
    half: [f64; 2],
    rect: [Iv; 2],
    (axis, rim): (usize, f64),
    shares: usize,
) -> Option<[Iv; 2]> {
    let around = 1 - axis;
    let frame = [axes.t, axes.e, axes.w];
    let cuts = &sheet.surface.cuts()[around];
    let mut slope: Option<[Iv; 2]> = None;
    let mut sign = 0.0;
    let mut wound = 0.0;
    let angle = |u: f64| {
        let mut uv = [rim; 2];
        uv[around] = u;
        let p = axes.plane(sheet.eval(uv).p);
        kcore::math::atan2(p[1], p[0])
    };
    for pair in cuts.windows(2) {
        for i in 0..shares {
            let end = |i: usize| {
                if i == shares {
                    pair[1]
                } else {
                    pair[0] + (pair[1] - pair[0]) * i as f64 / shares as f64
                }
            };
            let mut cell = rect;
            cell[around] = Iv::new(end(i), end(i + 1));
            for [along, across, up] in sheet.turned(cell, around, &frame, shares > TUBE_SHARES)? {
                if up.has_zero() || !up.is_finite() || up.mid() * sign < 0.0 {
                    return None;
                }
                sign = up.mid();
                let s = [(-along).div(up), (-across).div(up)];
                slope = Some(slope.map_or(s, |o| [o[0].hull(s[0]), o[1].hull(s[1])]));
            }
            // The rim's share lies in one of the half-planes off the
            // rectangle, so its angle changes by less than a half turn.
            let thin = 1e-9 * (sheet.domain[axis].1 - sheet.domain[axis].0);
            cell[axis] = Iv::new(rim, rim + if rim > rect[axis].mid() { thin } else { -thin });
            let mut hull: Option<[Iv; 2]> = None;
            for part in sheet.parts(cell, false)? {
                let c = axes.coordinates(&part.p);
                let c = [c[0], c[1]];
                hull = Some(hull.map_or(c, |o| [o[0].hull(c[0]), o[1].hull(c[1])]));
            }
            let hull = hull?;
            if !(0..2).any(|k| hull[k].lo() > half[k] || hull[k].hi() < -half[k]) {
                return None;
            }
            let mut d = angle(end(i + 1)) - angle(end(i));
            if d > PI {
                d -= 2.0 * PI;
            } else if d < -PI {
                d += 2.0 * PI;
            }
            wound += d;
        }
    }
    ((wound.abs() - 2.0 * PI).abs() < 0.1).then_some(slope?)
}

/// Inverse of an interval matrix by Cramer's rule.
fn invert(m: &[[Iv; 2]; 2]) -> Option<[[Iv; 2]; 2]> {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    if det.has_zero() {
        return None;
    }
    Some([
        [m[1][1].div(det), (-m[0][1]).div(det)],
        [(-m[1][0]).div(det), m[0][0].div(det)],
    ])
}

fn less(a: &[Iv; 2], b: &[Iv; 2]) -> [Iv; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

/// A chart that has been certified.
#[derive(Debug, Clone, Copy)]
pub(super) struct Chart {
    pub(super) axes: Axes,
    pub(super) half: [f64; 2],
    pub(super) sides: [Side; 2],
}

impl Chart {
    /// Whether all common points of two pieces of the sheets lie in the
    /// chart: `rects` hold their parameters, `over` their plane places.
    pub(super) fn holds(&self, pair: Pair, rects: [[Iv; 2]; 2], over: [(f64, f64); 2]) -> bool {
        (0..2).all(|k| over[k].0 >= -self.half[k] && over[k].1 <= self.half[k])
            && (0..2).all(|i| self.sides[i].holds(&pair[i], rects[i]))
    }

    /// Whether the chart holds a spot, and everything within `slack` of it
    /// in the plane. The exact point of an arc that near the spot is then in
    /// the chart too: the short path between them lifts to the surface in
    /// one way only, so it stays in the windows of both charts.
    pub(super) fn has(&self, pair: Pair, spot: &Spot, slack: f64) -> bool {
        let at = self.axes.plane(spot.p);
        let over = at.map(|x| (x - slack, x + slack));
        let rects = core::array::from_fn(|i| pair[i].home(spot.uv[i]).map(Iv::pt));
        self.holds(pair, rects, over)
    }
}

/// A certified tube: the chart, and its one arc.
#[derive(Debug, Clone, Copy)]
pub(super) struct Tube {
    pub(super) chart: Chart,
    pub(super) spot: Spot,
    /// How far the arc is from the spot, at most.
    pub(super) slack: f64,
    /// Lower bound of `|g_e|` (cross) or `|g_ee|` (ridge).
    pub(super) steep: f64,
    /// Factor from distance to a surface to height over the plane.
    pub(super) lean: f64,
}

/// Certify the chart of half-length `h` about a spot. Besides the arc, each
/// parameter of an open direction is certified monotone along the arc or
/// clear of its border, so that the arc is inside the domains on one
/// interval at most.
pub(super) fn tube(pair: Pair, spot: &Spot, h: f64, ridge: bool) -> Option<Tube> {
    let axes = spot.axes(ridge)?;
    let half = [h, 0.6 * h];
    let a = cover(&pair[0], &axes, half, spot.uv[0], TUBE_SHARES)?;
    let b = cover(&pair[1], &axes, half, spot.uv[1], TUBE_SHARES)?;
    let (value, along, across) = if ridge {
        let (p, q) = (a.hessian?, b.hessian?);
        (a.here[1] - b.here[1], p[1] - q[1], p[2] - q[2])
    } else {
        let d = less(&a.slope, &b.slope);
        (a.height - b.height, d[0], d[1])
    };
    if across.has_zero() || !across.is_finite() {
        return None;
    }
    let steep = across.mig();
    let off = (value.mag() + along.mag() * half[0]) / steep;
    let inside = off * (1.0 + 1e-12) < half[1];
    if !inside {
        return None;
    }
    let turn = -along.div(across);
    let slack = value.mag() / steep * (1.0 + 1e-12);
    let mut miss = 0.0_f64;
    for (i, cover) in [&a, &b].into_iter().enumerate() {
        let sheet = &pair[i];
        let q = axes.coordinates(&sheet.place(spot.uv[i]));
        miss = miss.max(q[0].mag() + q[1].mag());
        for k in 0..2 {
            if cover.side.cap.is_some() {
                // A pole has no border next to it.
                continue;
            }
            let r = cover.rate[k];
            let blur = (r[0] * q[0].mag() + r[1] * (q[1].mag() + slack)) * (1.0 + 1e-12)
                + 1e-15 * (sheet.domain[k].1 - sheet.domain[k].0);
            let rect = cover.side.rect[k];
            for high in [false, true] {
                let end = if high {
                    sheet.domain[k].1
                } else {
                    sheet.domain[k].0
                };
                let beyond = if high {
                    rect.hi() >= end
                } else {
                    rect.lo() <= end
                };
                if !beyond || !sheet.has_border(k, high) {
                    continue;
                }
                let inverse = invert(&cover.jacobian?)?;
                let rate = inverse[k][0] + inverse[k][1] * turn;
                if !rate.has_zero() {
                    continue;
                }
                let x = Iv::pt(spot.uv[i][k]) + rate * Iv::new(-half[0], half[0]);
                let x = x.inflate(blur);
                if !(x.hi() < end || x.lo() > end) {
                    return None;
                }
            }
        }
    }
    let lean = [&a, &b].into_iter().fold(1.0_f64, |m, c| {
        let s = c.slope[0].sqr() + c.slope[1].sqr() + Iv::pt(1.0);
        m.max(Num::sqrt(s).hi())
    });
    Some(Tube {
        chart: Chart {
            axes,
            half,
            sides: [a.side, b.side],
        },
        spot: *spot,
        slack: 2.0 * (slack + miss) * lean,
        steep,
        lean,
    })
}

/// Shape of the height difference at a contact.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shape {
    /// Certified definite Hessian, and no zero near the rim of the core.
    Bowl,
    /// Certified indefinite Hessian.
    Saddle,
    /// No Hessian at a pole.
    Unknown,
}

/// A certified contact chart.
#[derive(Debug, Clone, Copy)]
pub(super) struct Core {
    pub(super) chart: Chart,
    pub(super) spot: Spot,
    pub(super) gap: Iv,
    pub(super) shape: Shape,
}

/// Certify a core about a point with parallel normals; `bend` are the
/// principal second differences along `t` and `e` of the frame.
pub(super) fn core(pair: Pair, spot: &Spot, bend: [f64; 2], most: f64) -> Option<Core> {
    let axes = spot.axes(true)?;
    let full = bend.map(|b| (0.8 * EPS_OFF / b.abs()).sqrt().min(most));
    let mut share = 1.0;
    while share > 0.05 {
        let half = full.map(|x| share * x);
        share *= 0.8;
        let made = [0, 1].map(|i| cover(&pair[i], &axes, half, spot.uv[i], CORE_SHARES));
        let [Some(a), Some(b)] = made else { continue };
        let gap = a.height - b.height;
        let shape = if let (Some(p), Some(q)) = (a.hessian, b.hessian) {
            let h: [Iv; 3] = core::array::from_fn(|k| p[k] - q[k]);
            let here = less(&a.here, &b.here);
            let first = here[0].mag() * half[0] + here[1].mag() * half[1];
            let second = 0.5 * (h[0].mag() * half[0] * half[0] + h[2].mag() * half[1] * half[1])
                + h[1].mag() * half[0] * half[1];
            let flat = gap.mag() + first + second <= EPS_OFF;
            if !flat {
                continue;
            }
            let det = h[0] * h[2] - h[1].sqr();
            if det.lo() > 0.0 {
                // Least value of the quadratic part on either pair of sides.
                let on = |k: usize, other: Iv| {
                    0.5 * half[k] * half[k] * det.lo() / other.mag() * (1.0 - 1e-12)
                };
                let clear = on(0, h[2]).min(on(1, h[0])) > gap.mag() + first;
                if !clear {
                    continue;
                }
                Shape::Bowl
            } else if det.hi() < 0.0 {
                Shape::Saddle
            } else {
                continue;
            }
        } else {
            let d = less(&a.slope, &b.slope);
            let flat = gap.mag() + d[0].mag() * half[0] + d[1].mag() * half[1] <= EPS_OFF;
            if !flat {
                continue;
            }
            // Without a Hessian a loop about the point could not be told
            // from the point, unless it would lie well inside the core.
            if gap.mag() > 0.01 * EPS_ON {
                return None;
            }
            Shape::Unknown
        };
        return Some(Core {
            chart: Chart {
                axes,
                half,
                sides: [a.side, b.side],
            },
            spot: *spot,
            gap,
            shape,
        });
    }
    None
}

/// The stored place of a point about the common centre.
pub(super) fn outward(p: Vec3, centre: Vec3) -> Point3 {
    p + centre
}
