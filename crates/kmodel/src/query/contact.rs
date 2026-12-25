//! Certified contacts of a curve with a carrier surface at the kernel's
//! tolerance.
//!
//! The signed distance `s(t)` of the curve point from the carrier and its
//! derivative are enclosed over parameter pieces. A piece is *clear* when
//! `|s| > EPS_OFF` throughout, *on* when `|s| ≤ EPS_ON` throughout,
//! *monotone* when `s'` keeps one sign, and is split otherwise. Between two
//! consecutive clear pieces lies one *episode* of the curve near the
//! surface:
//!
//! * one monotone run from one side to the other is a [`Kind::Cross`] with
//!   exactly one root;
//! * a run that turns or flattens within the coincidence threshold is a
//!   [`Kind::Touch`], unless it leaves on the other side (a crossing of
//!   higher order, reported as a flat crossing);
//! * a curve on the surface over its whole range is [`Kind::Along`];
//! * anything that comes into the guard band without meeting the surface
//!   within the threshold, or cannot be resolved, is [`Kind::Unsure`].
//!
//! No contact can be missed: every part of the range is covered by pieces
//! whose class is certified. The rule is the same for every carrier class
//! and for lines, circles, ellipses and intersection curves.

use super::expansion::offset_range;
use super::index::{FaceData, Inquiry, Sheet};
use super::pierce;
use super::track::Track;
use crate::geom::{Fr, Surface};
use crate::numeric::{EPS_OFF, EPS_ON, GRAZE_COSINE, IVec3, ipt, ispan, isqrt};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Initial number of pieces.
const START: usize = 8;
/// Work cap in pieces.
const BUDGET: usize = 4000;
/// Offset at the middle of the range below which the curve may follow the
/// surface.
const NEAR: f64 = 1e-2;
/// Largest certified uncertainty of a crossing point along the curve.
const SHARP: f64 = 0.25 * EPS_ON;

/// How a curve meets a carrier.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Kind {
    /// Through the surface; `flat` when it is tangent within the threshold.
    Cross {
        /// Tangential within the threshold.
        flat: bool,
    },
    /// Tangent without crossing.
    Touch,
    /// On the surface over the whole range.
    Along,
    /// Inside the guard band, or undecided.
    Unsure,
}

/// One contact.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Contact {
    /// Parameter of the crossing or of the closest approach.
    pub t: f64,
    /// Parameters over which the curve stays near the surface.
    pub span: (f64, f64),
    /// Kind of contact.
    pub kind: Kind,
    /// The signed distance rises through the contact (crossings).
    pub rising: bool,
    /// The signed distance is strictly monotone over the span, which the
    /// range cuts off: `t` is that end.
    pub cut_off: bool,
}

/// Quotient enclosure; the whole line when undefined.
fn ratio(a: Interval, b: Interval) -> Interval {
    a.checked_div(b)
        .unwrap_or_else(|| ispan(f64::NEG_INFINITY, f64::INFINITY))
}

/// `a·b` where an infinite factor makes the product the whole line.
fn times(a: Interval, b: Interval) -> Interval {
    let finite = |i: Interval| i.lo().is_finite() && i.hi().is_finite();
    if finite(a) && finite(b) {
        a * b
    } else {
        ispan(f64::NEG_INFINITY, f64::INFINITY)
    }
}

/// Enclosure of the signed distance from the carrier (on a cone, from the
/// nappe with this sign) over a box.
pub(super) fn offset(surf: &Surface, nappe: f64, p: IVec3) -> Interval {
    let rho = |l: &IVec3| isqrt(l.x.square() + l.y.square());
    match surf {
        Surface::Plane(f) => f.ilocal(p).z,
        Surface::Cyl(f, r) => rho(&f.ilocal(p)) - ipt(*r),
        Surface::Cone(k) => {
            let l = k.f.ilocal(p);
            (rho(&l) - ipt(nappe * k.r)) * ipt(k.ca) - l.z * ipt(nappe * k.sa)
        }
        Surface::Sphere(f, r) => f.ilocal(p).norm() - ipt(*r),
        Surface::Torus(f, big, small) => {
            let l = f.ilocal(p);
            isqrt((rho(&l) - ipt(*big)).square() + l.z.square()) - ipt(*small)
        }
    }
}

/// Enclosures of [`offset`] and of its derivative along `c` over `t`.
pub(super) fn signed(surf: &Surface, nappe: f64, c: &Track, t: Interval) -> (Interval, Interval) {
    let (p, v) = c.both(t);
    let s = offset(surf, nappe, p);
    let local = |f: &Fr| {
        let w = |d: Vec3| v.dot(IVec3::of(d));
        (f.ilocal(p), [w(f.x), w(f.y), w(f.z)])
    };
    let slope = |l: &IVec3, d: &[Interval; 3]| {
        ratio(l.x * d[0] + l.y * d[1], isqrt(l.x.square() + l.y.square()))
    };
    let ds = match surf {
        Surface::Plane(f) => v.dot(IVec3::of(f.z)),
        Surface::Cyl(f, _) => {
            let (l, d) = local(f);
            slope(&l, &d)
        }
        Surface::Cone(k) => {
            let (l, d) = local(&k.f);
            times(slope(&l, &d), ipt(k.ca)) - d[2] * ipt(nappe * k.sa)
        }
        Surface::Sphere(f, _) => {
            let (l, d) = local(f);
            ratio(l.x * d[0] + l.y * d[1] + l.z * d[2], l.norm())
        }
        Surface::Torus(f, big, _) => {
            let (l, d) = local(f);
            let g = isqrt(l.x.square() + l.y.square()) - ipt(*big);
            let h = isqrt(g.square() + l.z.square());
            ratio(times(slope(&l, &d), g) + l.z * d[2], h)
        }
    };
    (s, ds)
}

impl Inquiry {
    /// The contacts of an edge with a face's carrier.
    pub(super) fn face_meets(&self, face: &FaceData, e: usize) -> Vec<Contact> {
        match &face.surf {
            Sheet::Plain(surf) => self.edge_contacts(surf, face.nappe, e),
            Sheet::Spline(skin) => {
                pierce::contacts(skin, &self.edges[e].curve, self.edges[e].range)
            }
        }
    }

    /// The contacts of an edge with a carrier. A closed edge has no ends: its
    /// range starts where the edge is farthest from the carrier, so that no
    /// contact is cut in two.
    pub(super) fn edge_contacts(&self, surf: &Surface, nappe: f64, e: usize) -> Vec<Contact> {
        let edge = &self.edges[e];
        let mut range = edge.range;
        if edge.ring {
            let away = |t: f64| mid(offset(surf, nappe, edge.curve.ieval(ipt(t)))).abs();
            let mut best = (away(range.0), range.0);
            let period = edge.curve.period();
            for k in 1..START {
                let t = range.0 + period * (k as f64) / (START as f64);
                let gap = away(t);
                if gap > best.0 {
                    best = (gap, t);
                }
            }
            range = (best.1, best.1 + period);
        }
        contacts(surf, nappe, &edge.curve, range)
    }
}

fn mid(i: Interval) -> f64 {
    i.lo().midpoint(i.hi())
}

/// Class of a piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    /// Beyond the guard band; whether on the positive side.
    Clear(bool),
    /// Within the threshold.
    On,
    /// `s` strictly monotone; whether rising.
    Mono(bool),
    /// In the guard band or undecided.
    Guard,
}

/// The contacts of `c` over `range` with the carrier, in parameter order.
pub(super) fn contacts(surf: &Surface, nappe: f64, c: &Track, range: (f64, f64)) -> Vec<Contact> {
    let (t0, t1) = range;
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Vec::new();
    }
    let unsure = |a: f64, b: f64| Contact {
        t: 0.5 * (a + b),
        span: (a, b),
        kind: Kind::Unsure,
        rising: false,
        cut_off: false,
    };
    let whole = signed(surf, nappe, c, ispan(t0, t1)).0;
    if whole.lo() > EPS_OFF || whole.hi() < -EPS_OFF {
        return Vec::new();
    }
    let along = Contact {
        t: 0.5 * (t0 + t1),
        span: range,
        kind: Kind::Along,
        rising: false,
        cut_off: false,
    };
    if let Track::Section(m) = c
        && m.follows(surf, nappe)
    {
        return vec![along];
    }
    if let Track::Plain(c) = c
        && mid(offset(surf, nappe, c.ieval(ipt(0.5 * (t0 + t1))))).abs() < NEAR
        && let Some(s) = offset_range(surf, nappe, c, range)
    {
        if s.lo() > EPS_OFF || s.hi() < -EPS_OFF {
            return Vec::new();
        }
        if s.lo() >= -EPS_ON && s.hi() <= EPS_ON {
            return vec![along];
        }
    }
    let speed = c.ideriv(ispan(t0, t1)).norm().hi().max(1e-300);
    let floor = 0.01 * EPS_ON / speed;
    // A slope beyond this is a clean crossing however short the piece is.
    let steep = GRAZE_COSINE * speed;
    let mut stack: Vec<(f64, f64)> = match c {
        Track::Section(m) => m.pieces(range),
        Track::Plain(_) => (0..START)
            .map(|k| {
                let at = |k: usize| {
                    if k == START {
                        t1
                    } else {
                        t0 + (t1 - t0) * (k as f64) / (START as f64)
                    }
                };
                (at(k), at(k + 1))
            })
            .collect(),
    };
    stack.reverse();
    let mut pieces: Vec<(f64, f64, Class)> = Vec::new();
    let mut work = 0;
    while let Some((a, b)) = stack.pop() {
        work += 1;
        if work > BUDGET {
            return vec![unsure(t0, t1)];
        }
        let m = 0.5 * (a + b);
        let (s, d) = signed(surf, nappe, c, ispan(a, b));
        // The mean-value form is tighter on small pieces.
        let at = signed(surf, nappe, c, ipt(m)).0;
        let h = 0.5 * (b - a);
        let centred = at + times(d, ispan(-h, h));
        let (lo, hi) = (s.lo().max(centred.lo()), s.hi().min(centred.hi()));
        let class = if lo > EPS_OFF {
            Class::Clear(true)
        } else if hi < -EPS_OFF {
            Class::Clear(false)
        } else if d.lo() > steep {
            Class::Mono(true)
        } else if d.hi() < -steep {
            Class::Mono(false)
        } else if lo >= -EPS_ON && hi <= EPS_ON {
            Class::On
        } else if d.lo() > 0.0 {
            Class::Mono(true)
        } else if d.hi() < 0.0 {
            Class::Mono(false)
        } else if (lo > EPS_ON && hi <= EPS_OFF)
            || (hi < -EPS_ON && lo >= -EPS_OFF)
            || b - a <= floor
            || m <= a
            || m >= b
        {
            Class::Guard
        } else {
            stack.push((m, b));
            stack.push((a, m));
            continue;
        };
        pieces.push((a, b, class));
    }
    episodes(surf, nappe, c, &pieces)
}

/// Merge classified pieces into contacts.
fn episodes(surf: &Surface, nappe: f64, c: &Track, pieces: &[(f64, f64, Class)]) -> Vec<Contact> {
    let mut out = Vec::new();
    let at = |t: f64| signed(surf, nappe, c, ipt(t)).0;
    // The certified side at a parameter, when it has one.
    let side = |t: f64| {
        let s = at(t);
        if s.lo() > 0.0 {
            Some(true)
        } else if s.hi() < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    if pieces.iter().all(|p| p.2 == Class::On) {
        if let (Some(a), Some(b)) = (pieces.first(), pieces.last()) {
            out.push(Contact {
                t: 0.5 * (a.0 + b.1),
                span: (a.0, b.1),
                kind: Kind::Along,
                rising: false,
                cut_off: false,
            });
        }
        return out;
    }
    let mut i = 0;
    while i < pieces.len() {
        if matches!(pieces[i].2, Class::Clear(_)) {
            i += 1;
            continue;
        }
        let mut j = i;
        while j + 1 < pieces.len() && !matches!(pieces[j + 1].2, Class::Clear(_)) {
            j += 1;
        }
        let run = &pieces[i..=j];
        // Split the run into monotone stretches; a turn between two of them
        // that is certified clear at the joint separates two contacts.
        let clear = |t: f64| {
            let s = at(t);
            s.lo() > EPS_OFF || s.hi() < -EPS_OFF
        };
        let mut first = 0;
        for k in 0..run.len() {
            let turn = k + 1 < run.len() && run[k + 1].2 != run[k].2 && clear(run[k].1);
            if turn || k + 1 == run.len() {
                out.extend(episode(surf, nappe, c, &run[first..=k], &side));
                first = k + 1;
            }
        }
        i = j + 1;
    }
    out
}

fn episode(
    surf: &Surface,
    nappe: f64,
    c: &Track,
    run: &[(f64, f64, Class)],
    side: &dyn Fn(f64) -> Option<bool>,
) -> Option<Contact> {
    let (a, b) = (run.first()?.0, run.last()?.1);
    let (sa, sb) = (side(a), side(b));
    let unsure = Contact {
        t: 0.5 * (a + b),
        span: (a, b),
        kind: Kind::Unsure,
        rising: false,
        cut_off: false,
    };
    let clear = |t: f64| {
        let s = signed(surf, nappe, c, ipt(t)).0;
        s.lo() > EPS_OFF || s.hi() < -EPS_OFF
    };
    if let Class::Mono(rising) = run[0].2
        && run.iter().all(|p| p.2 == Class::Mono(rising))
    {
        return match (sa, sb) {
            (Some(x), Some(y)) if x != y => {
                let (t, error) = root(surf, nappe, c, a, b, rising);
                let kind = if error <= SHARP {
                    Kind::Cross { flat: false }
                } else {
                    Kind::Unsure
                };
                Some(Contact {
                    t,
                    span: (t, t),
                    kind,
                    rising,
                    cut_off: false,
                })
            }
            // Stays on one side: away from the band at its near end, or an
            // approach that the range cuts off inside the band.
            (Some(_), Some(_)) if clear(a) && clear(b) => None,
            _ if clear(a) || clear(b) => {
                // Cut off inside the band at one end: the band reaches back
                // from there to where the curve comes clear.
                let (end, mut far) = if clear(a) { (b, a) } else { (a, b) };
                let mut near = end;
                for _ in 0..60 {
                    let m = 0.5 * (near + far);
                    if clear(m) {
                        far = m;
                    } else {
                        near = m;
                    }
                }
                Some(Contact {
                    t: end,
                    span: (end.min(far), end.max(far)),
                    cut_off: true,
                    ..unsure
                })
            }
            _ => Some(unsure),
        };
    }
    let on: Vec<&(f64, f64, Class)> = run.iter().filter(|p| p.2 == Class::On).collect();
    let (Some(first), Some(last)) = (on.first(), on.last()) else {
        return Some(unsure);
    };
    if run.iter().any(|p| p.2 == Class::Guard) || !clear(a) || !clear(b) {
        return Some(unsure);
    }
    let (Some(sa), Some(sb)) = (sa, sb) else {
        return Some(unsure);
    };
    let t = flat_point(surf, nappe, c, first.0, last.1);
    Some(Contact {
        t,
        span: (a, b),
        kind: if sa == sb {
            Kind::Touch
        } else {
            Kind::Cross { flat: true }
        },
        rising: !sa && sb,
        cut_off: false,
    })
}

/// The root of the monotone `s` on `[a, b]` with a certified bound of its
/// error in length along the curve.
fn root(surf: &Surface, nappe: f64, c: &Track, a: f64, b: f64, rising: bool) -> (f64, f64) {
    let (mut lo, mut hi) = (a, b);
    let mut t = 0.5 * (a + b);
    for _ in 0..80 {
        let (s, d) = signed(surf, nappe, c, ipt(t));
        if s.lo() > 0.0 {
            if rising { hi = t } else { lo = t }
        } else if s.hi() < 0.0 {
            if rising { lo = t } else { hi = t }
        } else {
            break;
        }
        // Newton, safeguarded by the certified bracket.
        let next = t - mid(s) / mid(d);
        let next = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
        if next == t || next <= lo || next >= hi {
            break;
        }
        t = next;
    }
    let s = signed(surf, nappe, c, ipt(t)).0;
    let d = signed(surf, nappe, c, ispan(a, b)).1;
    let near = signed(surf, nappe, c, ispan(t.next_down(), t.next_up())).1;
    // The slope over the whole bracket bounds the error; close to the root
    // the local slope is representative and far sharper on long brackets.
    let slope = |d: Interval| d.lo().abs().min(d.hi().abs());
    let speed = c.ideriv(ipt(t)).norm().hi();
    let gap = s.lo().abs().max(s.hi().abs());
    let guess = gap / slope(near).max(1e-300);
    let around = signed(
        surf,
        nappe,
        c,
        ispan((t - 4.0 * guess).max(a), (t + 4.0 * guess).min(b)),
    )
    .1;
    let sharp = if around.contains_zero() {
        slope(d)
    } else {
        slope(around)
    };
    (t, speed * gap / sharp.max(1e-300))
}

/// The point of `[a, b]` where `s` is flattest: the sign change of `s'`, or
/// the middle.
fn flat_point(surf: &Surface, nappe: f64, c: &Track, a: f64, b: f64) -> f64 {
    let slope = |t: f64| mid(signed(surf, nappe, c, ipt(t)).1);
    let (da, db) = (slope(a), slope(b));
    if !(da.is_finite() && db.is_finite() && da * db < 0.0) {
        return 0.5 * (a + b);
    }
    let (mut lo, mut hi) = (a, b);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if m <= lo || m >= hi {
            break;
        }
        if slope(m) * da > 0.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}
