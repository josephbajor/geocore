//! A spline surface around a pole, seen from the pole.
//!
//! Next to a pole `Q` the surface is `S = Q + λ R` with `λ` the distance from
//! the pole's side of the domain. The parameters degenerate there, `R` does
//! not: it is the spoke from the pole to the point, up to a positive factor.

use super::SplineSurface;
use super::bern::hull;
use super::ring::{cross, dot, minus, point};
use super::surface::Net;
use crate::ssi::num::{Iv, Num};
use kgeom::vec::Vec3;

/// Spokes over a rectangle next to a pole, both up to one positive factor.
#[derive(Debug, Clone, Copy)]
pub struct Spokes {
    /// `R`.
    pub out: [Iv; 3],
    /// Its derivative along the parameter around the pole.
    pub around: [Iv; 3],
}

/// The spokes for parameters `around` inside the domain and up to `depth`
/// (in the parameter across) from the pole on side `(axis, high)`; `None`
/// when `depth` leaves the patches next to the pole.
pub fn spokes(
    surface: &SplineSurface,
    (axis, high): (usize, bool),
    around: Iv,
    depth: f64,
) -> Option<Spokes> {
    let cuts = surface.cuts();
    let row = if high { cuts[axis].len() - 2 } else { 0 };
    if depth > cuts[axis][row + 1] - cuts[axis][row] {
        return None;
    }
    let other = 1 - axis;
    let first = surface.cell_at(other, around.lo());
    let mut last = surface.cell_at(other, around.hi());
    if last > first && cuts[other][last] == around.hi() {
        last -= 1;
    }
    let mut out: Option<Spokes> = None;
    for column in first..=last {
        let mut cell = [row; 2];
        cell[other] = column;
        let patch = &surface.patches()[surface.patch_index(cell)];
        let (_, _, _, net) = patch.pole_net()?;
        let share = |k: usize, x: f64| {
            (Iv::pt(x) - Iv::pt(patch.a[k])).div(Iv::pt(patch.b[k]) - Iv::pt(patch.a[k]))
        };
        let mut window = [[Iv::ZERO; 2]; 2];
        window[other] = [
            share(other, around.lo().max(patch.a[other])),
            share(other, around.hi().min(patch.b[other])),
        ];
        window[axis] = if high {
            [share(axis, patch.b[axis] - depth), Iv::pt(1.0)]
        } else {
            [Iv::ZERO, share(axis, patch.a[axis] + depth)]
        };
        let part = net.restrict(window);
        // The net holds `N = R w`: its direction is that of `R`, and
        // `w R_u = N_u − (w_u / w) N`.
        let values = |net: &Net, k: usize| {
            let [nu, nv] = net.n;
            hull(
                (0..=nu)
                    .flat_map(|i| (0..=nv).map(move |j| (i, j)))
                    .map(|(i, j)| net.at(i, j)[k]),
            )
        };
        let width = window[other][1] - window[other][0];
        let rates = |net: &Net, k: usize| {
            let step = |i: usize, j: usize| {
                let next = if other == 0 { (i + 1, j) } else { (i, j + 1) };
                net.at(next.0, next.1)[k] - net.at(i, j)[k]
            };
            let [nu, nv] = net.n;
            let count = if other == 0 {
                (nu, nv + 1)
            } else {
                (nu + 1, nv)
            };
            let pairs = (0..count.0).flat_map(|i| (0..count.1).map(move |j| (i, j)));
            hull(pairs.map(|(i, j)| step(i, j)))
                .scale(net.n[other] as f64)
                .div(width)
        };
        let full = patch.net.restrict(window);
        let bend = rates(&full, 3).div(values(&full, 3));
        let toward = [0, 1, 2].map(|k| values(&part, k));
        let next = Spokes {
            out: toward,
            around: core::array::from_fn(|k| rates(&part, k) - bend * toward[k]),
        };
        let join = |a: [Iv; 3], b: [Iv; 3]| core::array::from_fn(|k| a[k].hull(b[k]));
        out = Some(out.map_or(next, |o| Spokes {
            out: join(o.out, next.out),
            around: join(o.around, next.around),
        }));
    }
    out
}

/// Whether the surface certainly meets itself nowhere within `depth` of a
/// pole.
///
/// Seen along the normal `n` at the pole the spokes turn one way all along
/// every parallel, once in all, and the surface faces `n` everywhere. The
/// view is then a local homeomorphism off the pole that takes every parallel
/// once around it: along a ray of the view the parallels follow each other
/// outward, so no point is covered twice. Where the other parameter is not
/// closed the spokes make less than a turn, and a ray may leave through one
/// of the two sides and come back: the distance from the pole must grow
/// along those, too.
pub fn fans_out(surface: &SplineSurface, side: (usize, bool), n: Vec3, depth: f64) -> bool {
    const CELLS: usize = 64;
    let (axis, high) = side;
    let other = 1 - axis;
    let closed = surface.period(other).is_some();
    let (lo, hi) = surface.domain()[other];
    let up = point(n);
    let mut sense = 0.0;
    let mut total = 0.0;
    let cut = |k: usize| {
        if k == CELLS {
            hi
        } else {
            lo + (hi - lo) * k as f64 / CELLS as f64
        }
    };
    let mut last: Option<Vec3> = None;
    let mut first: Option<Vec3> = None;
    for k in 0..CELLS {
        let around = Iv::new(cut(k), cut(k + 1));
        let Some(s) = spokes(surface, side, around, depth) else {
            return false;
        };
        let turning = dot(&cross(&s.out, &s.around), &up);
        let way = if turning.lo() > 0.0 {
            1.0
        } else if turning.hi() < 0.0 {
            -1.0
        } else {
            return false;
        };
        if sense != 0.0 && sense != way {
            return false;
        }
        sense = way;
        // The reduced normal over the same rectangle.
        let mut uv = [around; 2];
        let (a, b) = surface.domain()[axis];
        uv[axis] = if high {
            Iv::new(b - depth, b)
        } else {
            Iv::new(a, a + depth)
        };
        let (i, mut j) = (
            surface.cell_at(other, around.lo()),
            surface.cell_at(other, around.hi()),
        );
        if j > i && surface.cuts()[other][j] == around.hi() {
            j -= 1;
        }
        for column in i..=j {
            let mut cell = [if high {
                surface.cuts()[axis].len() - 2
            } else {
                0
            }; 2];
            cell[other] = column;
            let patch = &surface.patches()[surface.patch_index(cell)];
            let mut part = uv;
            part[other] = Iv::new(
                around.lo().max(patch.a[other]),
                around.hi().min(patch.b[other]),
            );
            if dot(&patch.local_over(part).m, &up).lo() <= 0.0 {
                return false;
            }
            if !closed && (k == 0 || k + 1 == CELLS) {
                let away = Iv::pt(if high { -1.0 } else { 1.0 });
                let along = patch.over(part, false).d[axis].map(|x| x * away);
                let flat = dot(&s.out, &along) - dot(&s.out, &up) * dot(&along, &up);
                if flat.lo() <= 0.0 {
                    return false;
                }
            }
        }
        // The angle turned, from the middles of the cells.
        let mid = Vec3::new(s.out[0].mid(), s.out[1].mid(), s.out[2].mid());
        let flat = mid - n * mid.dot(n);
        if let Some(l) = last {
            total += kcore::math::atan2(l.cross(flat).dot(n), l.dot(flat));
        }
        first = first.or(Some(flat));
        last = Some(flat);
        // A cell of less than a quarter turn cannot hide a whole one.
        let spread = minus(&s.out, &point(mid));
        let blur: f64 = spread.iter().map(|x| x.mag() * x.mag()).sum::<f64>().sqrt();
        if blur >= 0.7 * flat.norm() {
            return false;
        }
    }
    if !closed {
        // The outer halves of the two end cells are not in the sum.
        return total.abs() < core::f64::consts::TAU - 1.0;
    }
    if let (Some(l), Some(f)) = (last, first) {
        total += kcore::math::atan2(l.cross(f).dot(n), l.dot(f));
    }
    (total.abs() - core::f64::consts::TAU).abs() < 1.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::freeform::make;
    use kgeom::vec::Point3;

    /// Against points of the surface near the pole of a dome.
    #[test]
    fn spokes_hold_the_directions_of_points_next_to_a_pole() {
        let meridian = make::conic(
            Point3::default(),
            Vec3::new(0.0, 0.0, -2.0),
            Vec3::new(1.0, 0.0, 0.0),
            (0.0, core::f64::consts::PI),
        )
        .unwrap();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let turn = (0.0, core::f64::consts::TAU);
        let s = make::revolution(&meridian, Point3::default(), z, turn, 1e-12).unwrap();
        let axis = (0..2).find(|&k| s.poles(k)[1].is_some()).unwrap();
        let q = s.poles(axis)[1].unwrap();
        let (lo, hi) = s.domain()[1 - axis];
        let top = s.domain()[axis].1;
        for k in 0..16 {
            let at = |i: usize| lo + (hi - lo) * i as f64 / 16.0;
            let found = spokes(&s, (axis, true), Iv::new(at(k), at(k + 1)), 0.1).unwrap();
            for i in 0..=4 {
                for j in 1..=4 {
                    let mut uv = [0.0; 2];
                    uv[1 - axis] = at(k) + (at(k + 1) - at(k)) * f64::from(i) / 4.0;
                    uv[axis] = top - 0.025 * f64::from(j);
                    let d = (s.eval(uv) - q).normalized().unwrap().to_array();
                    // Some positive multiple of the direction is in the box.
                    let range = (0..3).fold(Iv::new(1e-9, 1e9), |r, c| {
                        if d[c].abs() < 1e-9 {
                            return r;
                        }
                        let part = found.out[c].inflate(1e-9).div(Iv::pt(d[c]));
                        r.meet(part).unwrap_or(Iv::pt(f64::NAN))
                    });
                    assert!(range.lo() <= range.hi(), "{k} {i} {j}: {found:?} {d:?}");
                }
            }
        }
        let n = if s.normal([s.domain()[0].0, top]).is_some_and(|n| n.z > 0.0) {
            z
        } else {
            -z
        };
        assert!(fans_out(&s, (axis, true), n, 0.1));
        assert!(!fans_out(&s, (axis, true), -n, 0.1));
    }
}
