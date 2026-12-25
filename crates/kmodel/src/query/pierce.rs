//! Where a curve meets a face on a spline.
//!
//! The curve parameter and the two surface parameters are divided together.
//! A cell is dropped when the boxes of its two parts are apart by more than
//! the guard length, or when the face does not reach into it. On a cell
//! where the determinant of the curve's direction and the surface's two
//! derivatives keeps its sign, curve and surface have at most one common
//! point: Newton's method finds it, inside the cell or outside. At a pole
//! the parameters degenerate but the surface does not, and the surface's
//! limit normal takes the place of the two derivatives on a small cell.
//!
//! What remains at a small size without a certified angle is a tangency or
//! a near miss: an [`Kind::Unsure`] contact, with the stretch of the curve
//! it covers.

use super::contact::{Contact, Kind};
use super::skin::{Cell, Fence, Skin};
use super::track::Track;
use crate::freeform::ring::{cross, dot};
use crate::freeform::surface::Ders;
use crate::numeric::{EPS_OFF, EPS_ON, ispan};
use crate::ssi::num::{Iv, Num};
use kgeom::vec::Vec3;

/// Work cap, in cells.
const BUDGET: usize = 20_000;
/// Size of the cells at which a tangency is no longer divided.
const SMALL: f64 = 1e-4;
/// Size at which a cell that keeps near the curve is given up.
const LEAST: f64 = 1e-9;
/// Contacts on one crossing closer than this along the curve are one.
const SAME: f64 = 1e-6;

/// Part of a search: a cell of the face and a range of the curve.
struct Pair {
    cell: Cell,
    t: Iv,
}

/// A common point.
struct Hit {
    t: f64,
    uv: [f64; 2],
    gap: f64,
}

struct Search<'a> {
    skin: &'a Skin,
    track: &'a Track,
    range: (f64, f64),
    /// Distance that counts as zero.
    good: f64,
}

/// The contacts of `track` over `range` with the face, in parameter order.
/// Every one is within the guard length of the face or its border; which
/// part of the face it is on is for the caller to locate.
pub(super) fn contacts(skin: &Skin, track: &Track, range: (f64, f64)) -> Vec<Contact> {
    if !(range.0.is_finite() && range.1.is_finite() && range.0 < range.1) {
        return Vec::new();
    }
    let search = Search {
        skin,
        track,
        range,
        good: 1e-13 * (1.0 + skin.surface().reach()),
    };
    let mut stack: Vec<Pair> = track
        .cells(range)
        .into_iter()
        .rev()
        .map(|(a, b)| Pair {
            cell: skin.root(),
            t: Iv::new(a, b),
        })
        .collect();
    let mut out = Vec::new();
    let mut work = 0;
    while let Some(pair) = stack.pop() {
        work += 1;
        if work > BUDGET {
            return vec![unsure(range)];
        }
        search.step(pair, &mut stack, &mut out);
    }
    merge(out, track)
}

fn unsure(span: (f64, f64)) -> Contact {
    Contact {
        t: 0.5 * (span.0 + span.1),
        span,
        kind: Kind::Unsure,
        rising: false,
        cut_off: false,
    }
}

impl Search<'_> {
    fn step(&self, mut pair: Pair, stack: &mut Vec<Pair>, out: &mut Vec<Contact>) {
        if matches!(pair.cell.fence, Fence::Out) {
            return;
        }
        let x = self.track.enclose(ispan(pair.t.lo(), pair.t.hi()));
        let Some(t) = self.clip(&x, &pair.cell.place, pair.t) else {
            return;
        };
        let long = |t: Iv| {
            let [a, b, c] = x[1].map(Iv::mag);
            (a * a + b * b + c * c).sqrt() * t.width()
        };
        let x = if t.width() < 0.9 * pair.t.width() {
            self.track.enclose(ispan(t.lo(), t.hi()))
        } else {
            x
        };
        pair.t = t;
        let size = pair.cell.size().max(long(t));
        if self.skin.is_fine(&pair.cell) {
            let d = self.skin.ders(&pair.cell);
            let turn = dot(&x[1], &cross(&d.d[0], &d.d[1]));
            let polar = size <= SMALL && self.is_polar(&pair.cell);
            let certain = if polar {
                dot(&x[1], &self.limit_normal(&pair.cell))
            } else {
                turn
            };
            if certain.has_zero() {
                if size <= SMALL {
                    if !self.misses(&x, &d, &pair) {
                        out.push(unsure((t.lo(), t.hi())));
                    }
                    return;
                }
            } else if self.settle(&pair, polar, certain.lo() > 0.0, size, out) {
                return;
            }
        }
        self.split(pair, long(t), stack);
    }

    /// Settle a cell that holds at most one common point.
    fn settle(
        &self,
        pair: &Pair,
        polar: bool,
        rising: bool,
        size: f64,
        out: &mut Vec<Contact>,
    ) -> bool {
        let hit = if polar {
            self.approach(pair)
        } else {
            self.newton(pair)
        };
        let mut push = |hit: &Hit, kind: Kind| {
            out.push(Contact {
                t: hit.t,
                span: (hit.t, hit.t),
                kind,
                rising,
                cut_off: false,
            });
            true
        };
        let clean = Kind::Cross { flat: false };
        if hit.gap <= self.good {
            let cell = &pair.cell;
            let wide = [cell.uv[0], cell.uv[1], pair.t];
            let at = [hit.uv[0], hit.uv[1], hit.t];
            let inside = (0..3).all(|k| {
                let slack = 1e-3 * wide[k].width() + 1e-12 * (1.0 + at[k].abs());
                at[k] >= wide[k].lo() - slack && at[k] <= wide[k].hi() + slack
            });
            if inside || polar || size <= SMALL {
                return push(&hit, clean);
            }
            // The only common point of a box that holds the cell too.
            let hull: [Iv; 3] = core::array::from_fn(|k| wide[k].hull(Iv::pt(at[k])));
            return self.is_steep(hull);
        }
        // The curve passes the border of the surface, or ends at it.
        if size <= LEAST || size <= SMALL && hit.gap <= EPS_ON {
            let near = hit.gap <= EPS_ON;
            return push(&hit, if near { clean } else { Kind::Unsure });
        }
        false
    }

    /// Whether the determinant keeps its sign over a box inside one patch.
    fn is_steep(&self, [u, v, t]: [Iv; 3]) -> bool {
        let surface = self.skin.surface();
        let whole = |k: usize, x: Iv| surface.cell_at(k, x.lo()) == surface.cell_at(k, x.mid());
        if !(whole(0, u) && whole(1, v)) || u.width().max(v.width()).is_nan() {
            return false;
        }
        let d = surface.enclose([u, v], false);
        let x = self.track.enclose(ispan(t.lo(), t.hi()));
        !dot(&x[1], &cross(&d.d[0], &d.d[1])).has_zero()
    }

    fn is_polar(&self, cell: &Cell) -> bool {
        let surface = self.skin.surface();
        let domain = surface.domain();
        (0..2).any(|k| {
            let poles = surface.poles(k);
            let ends = [
                cell.uv[k].lo() <= domain[k].0,
                cell.uv[k].hi() >= domain[k].1,
            ];
            (0..2).any(|side| ends[side] && poles[side].is_some())
        })
    }

    /// The normal over a cell at a pole, up to a positive factor.
    fn limit_normal(&self, cell: &Cell) -> [Iv; 3] {
        let surface = self.skin.surface();
        let at = [0, 1].map(|k| surface.cell_at(k, cell.uv[k].mid()));
        surface.patches()[surface.patch_index(at)]
            .local_over(cell.uv)
            .m
    }

    fn state(&self, uv: [f64; 2], t: f64) -> Hit {
        let gap = self.track.eval(t).dist(self.skin.surface().eval(uv));
        Hit { t, uv, gap }
    }

    /// Newton's method for the common point, kept in the domain.
    fn newton(&self, pair: &Pair) -> Hit {
        let surface = self.skin.surface();
        let domain = surface.domain();
        let mut best = self.state(pair.cell.middle(), pair.t.mid());
        let (mut uv, mut t) = (best.uv, best.t);
        for _ in 0..30 {
            let d = surface.eval_derivs(uv, 1);
            let (p, v) = self.track.first(t);
            let w = p - d.p;
            // `a S_u + b S_v − c v = w`.
            let n = d.du.cross(d.dv);
            let det = n.dot(v);
            let c = -n.dot(w) / det;
            let r = w + v * c;
            let square = n.dot(n);
            let a = r.cross(d.dv).dot(n) / square;
            let b = d.du.cross(r).dot(n) / square;
            if !(a.is_finite() && b.is_finite() && c.is_finite()) {
                break;
            }
            for (k, step) in [a, b].into_iter().enumerate() {
                let (lo, hi) = domain[k];
                let most = 0.5 * (hi - lo);
                uv[k] = (uv[k] + step.clamp(-most, most)).clamp(lo, hi);
            }
            t = (t + c).clamp(self.range.0, self.range.1);
            let next = self.state(uv, t);
            let done = next.gap >= 0.5 * best.gap && best.gap <= self.good;
            if next.gap < best.gap {
                best = next;
            }
            if done {
                break;
            }
        }
        best
    }

    /// The common point near a pole: the pole itself, or by steps along the
    /// curve to the tangent plane at the nearest surface point.
    fn approach(&self, pair: &Pair) -> Hit {
        let surface = self.skin.surface();
        let mut t = pair.t.mid();
        let mut best = self.state(pair.cell.middle(), t);
        for (k, end) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            let domain = surface.domain()[k];
            let x = [domain.0, domain.1][end];
            let Some(pole) =
                surface.poles(k)[end].filter(|_| (pair.cell.uv[k] - Iv::pt(x)).has_zero())
            else {
                continue;
            };
            let mut uv = pair.cell.middle();
            uv[k] = x;
            for _ in 0..8 {
                let here = self.state(uv, t);
                if here.gap < best.gap {
                    best = here;
                }
                let (p, v) = self.track.first(t);
                let step = (pole - p).dot(v) / v.norm_sq();
                if !step.is_finite() || best.gap <= self.good {
                    break;
                }
                t = (t + step).clamp(self.range.0, self.range.1);
            }
        }
        if best.gap <= self.good {
            return best;
        }
        for _ in 0..12 {
            let (p, v) = self.track.first(t);
            let (uv, _) = self.skin.foot(p);
            let here = self.state(uv, t);
            if here.gap < best.gap {
                best = here;
            }
            if best.gap <= self.good {
                break;
            }
            let n = self.skin.normal(uv);
            let step = (p - self.skin.surface().eval(uv)).dot(n) / v.dot(n);
            if !step.is_finite() {
                break;
            }
            t = (t - step).clamp(self.range.0, self.range.1);
        }
        best
    }

    /// The part of a curve range within the guard length of a box; `None`
    /// when there is none.
    fn clip(&self, x: &[[Iv; 3]; 3], place: &[Iv; 3], t: Iv) -> Option<Iv> {
        let mut out = t;
        let m = t.mid();
        let mut middle = None;
        for k in 0..3 {
            let near = place[k].inflate(EPS_OFF);
            x[0][k].meet(near)?;
            if x[1][k].has_zero() {
                continue;
            }
            // `x(m) + x'·(t − m)` must reach the box.
            let at = middle.get_or_insert_with(|| self.track.enclose(ispan(m, m))[0]);
            let reach = Num::div(near - at[k], x[1][k]) + Iv::pt(m);
            if reach.lo().is_finite() && reach.hi().is_finite() {
                out = out.meet(reach)?;
            }
        }
        Some(out)
    }

    /// Whether the mean-value form keeps a cell and the curve apart along
    /// the normal at the cell's middle.
    fn misses(&self, x: &[[Iv; 3]; 3], d: &Ders<Iv>, pair: &Pair) -> bool {
        let n = cross(&d.d[0], &d.d[1]).map(Iv::mid);
        let Some(n) = Vec3::from_array(n).normalized() else {
            return false;
        };
        let size = n.norm();
        let n = n.to_array().map(Iv::pt);
        let m = Iv::pt(pair.t.mid());
        let uv = pair.cell.uv.map(|x| Iv::pt(x.mid()));
        let on = self.track.enclose(ispan(m.lo(), m.lo()))[0];
        let at = self.skin.surface().enclose(uv, false).p;
        let apart: [Iv; 3] = core::array::from_fn(|k| on[k] - at[k]);
        let gap = dot(&apart, &n) + dot(&x[1], &n) * (pair.t - m)
            - dot(&d.d[0], &n) * (pair.cell.uv[0] - uv[0])
            - dot(&d.d[1], &n) * (pair.cell.uv[1] - uv[1]);
        gap.mig() > EPS_OFF * size * (1.0 + 1e-12)
    }

    /// Divide the longer part.
    fn split(&self, pair: Pair, long: f64, stack: &mut Vec<Pair>) {
        let m = pair.t.mid();
        if long > pair.cell.size() && pair.t.lo() < m && m < pair.t.hi() {
            for t in [Iv::new(m, pair.t.hi()), Iv::new(pair.t.lo(), m)] {
                stack.push(Pair {
                    cell: pair.cell.clone(),
                    t,
                });
            }
            return;
        }
        if let Some([low, high]) = self.skin.split(&pair.cell) {
            let t = pair.t;
            stack.push(Pair { cell: high, t });
            stack.push(Pair { cell: low, t });
        }
    }
}

/// One contact per crossing, in order.
fn merge(mut found: Vec<Contact>, track: &Track) -> Vec<Contact> {
    found.sort_by(|a, b| a.span.0.total_cmp(&b.span.0).then(a.t.total_cmp(&b.t)));
    let near = |a: f64, b: f64| track.eval(a).dist(track.eval(b)) <= SAME;
    let mut out: Vec<Contact> = Vec::with_capacity(found.len());
    for c in found {
        let twin = out.iter_mut().rev().find(|k| match (k.kind, c.kind) {
            (Kind::Unsure, Kind::Unsure) => c.span.0 <= k.span.1 || near(k.span.1, c.span.0),
            (Kind::Unsure, _) | (_, Kind::Unsure) => false,
            _ => k.rising == c.rising && near(k.t, c.t),
        });
        match twin {
            Some(k) if k.kind == Kind::Unsure => {
                *k = unsure((k.span.0.min(c.span.0), k.span.1.max(c.span.1)));
            }
            Some(_) => {}
            None => out.push(c),
        }
    }
    out
}
