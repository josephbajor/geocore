//! Spline carrier surfaces in canonical form.

use kgeom::nurbs::NurbsSurface;
use kgeom::surface::{Dir, Surface, SurfaceDerivs};
use kgeom::vec::{Point3, Vec3};

use super::FreeformError;
use super::bern::{
    H, H0, MAX_DEGREE, ORDER, basis, horner, hull, powers, restrict, span_coefficients,
};
use super::curve::{MAX_PIECES, SMOOTH, joins_smoothly, lift, lift_about, local, reach, span_at};
use super::ring::{Field, Ring, cross, dot, norm, point};
use crate::ssi::num::{Iv, Num};

/// Cells a regularity proof may visit.
const REGULARITY_CELLS: usize = 1 << 16;

/// A tensor Bernstein net of homogeneous coefficients over a rectangle.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Net {
    /// Degrees.
    pub(super) n: [usize; 2],
    /// Coefficients, `u` major.
    pub(super) c: Vec<H>,
}

/// Value and derivatives `f, f_u, f_v, f_uu, f_uv, f_vv`.
type Six<T> = [T; 6];

/// `(order in u, order in v)` of the entries of a [`Six`].
const ORDERS: [(usize, usize); 6] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];

impl Net {
    pub(super) fn at(&self, i: usize, j: usize) -> &H {
        &self.c[i * (self.n[1] + 1) + j]
    }

    /// The first `count` entries at local parameters, scaled by the rates of
    /// the local parameters.
    fn eval<T: Ring>(&self, s: [T; 2], rate: [Iv; 2], count: usize) -> Six<[T; 4]> {
        let zero = T::of(Iv::ZERO);
        let (bu, bv) = (basis(self.n[0], s[0]), basis(self.n[1], s[1]));
        let mut out = [[zero; 4]; 6];
        // Contract along v once per v-order in use.
        let mut rows = [[[zero; 4]; ORDER]; 3];
        for (order, rows) in rows.iter_mut().enumerate() {
            if !ORDERS[..count].iter().any(|o| o.1 == order) {
                continue;
            }
            for (i, row) in rows.iter_mut().enumerate().take(self.n[0] + 1) {
                for (j, weight) in bv[order].iter().enumerate().take(self.n[1] + 1) {
                    let c = self.at(i, j);
                    for k in 0..4 {
                        row[k] = row[k] + weight.times(c[k]);
                    }
                }
            }
        }
        for (slot, &(du, dv)) in out.iter_mut().zip(&ORDERS[..count]) {
            let mut scale = Iv::pt(1.0);
            for _ in 0..du {
                scale = scale * rate[0];
            }
            for _ in 0..dv {
                scale = scale * rate[1];
            }
            for k in 0..4 {
                slot[k] = (0..=self.n[0])
                    .fold(zero, |acc, i| acc + bu[du][i] * rows[dv][i][k])
                    .times(scale);
            }
        }
        out
    }

    /// The net of the same polynomial over a local sub-rectangle.
    pub(super) fn restrict(&self, s: [[Iv; 2]; 2]) -> Net {
        let [nu, nv] = self.n;
        let mut c = self.c.clone();
        for i in 0..=nu {
            let row = core::array::from_fn(|j| if j <= nv { *self.at(i, j) } else { H0 });
            let row = restrict(&row, nv, s[1][0], s[1][1]);
            c[i * (nv + 1)..(i + 1) * (nv + 1)].copy_from_slice(&row[..=nv]);
        }
        for j in 0..=nv {
            let col = core::array::from_fn(|i| if i <= nu { c[i * (nv + 1) + j] } else { H0 });
            let col = restrict(&col, nu, s[0][0], s[0][1]);
            for i in 0..=nu {
                c[i * (nv + 1) + j] = col[i];
            }
        }
        Net { n: self.n, c }
    }

    /// The net of `S − c`.
    fn about(&self, c: [Iv; 3]) -> Net {
        let shifted =
            |h: &H| core::array::from_fn(|k| if k < 3 { h[k] - c[k] * h[3] } else { h[3] });
        Net {
            n: self.n,
            c: self.c.iter().map(shifted).collect(),
        }
    }

    /// Box of the projected controls: it holds the whole patch.
    pub(super) fn box_of(&self) -> [Iv; 3] {
        core::array::from_fn(|k| hull(self.c.iter().map(|h| h[k].div(h[3]))))
    }

    /// Hulls of the first `count` entries over the net's own rectangle of
    /// the given parameter widths.
    fn hulls(&self, width: [Iv; 2], count: usize) -> Six<[Iv; 4]> {
        let [nu, nv] = self.n;
        let mut out = [[Iv::ZERO; 4]; 6];
        for (slot, &(du, dv)) in out.iter_mut().zip(&ORDERS[..count]) {
            if du > nu || dv > nv {
                continue;
            }
            let falling = |n: usize, d: usize| (0..d).fold(1.0, |acc, k| acc * (n - k) as f64);
            let mut scale = Iv::pt(falling(nu, du) * falling(nv, dv));
            for _ in 0..du {
                scale = scale.div(width[0]);
            }
            for _ in 0..dv {
                scale = scale.div(width[1]);
            }
            for (k, value) in slot.iter_mut().enumerate() {
                let along_v = |i: usize, j: usize| match dv {
                    0 => self.at(i, j)[k],
                    1 => self.at(i, j + 1)[k] - self.at(i, j)[k],
                    _ => self.at(i, j + 2)[k] - self.at(i, j + 1)[k].scale(2.0) + self.at(i, j)[k],
                };
                let entry = |i: usize, j: usize| match du {
                    0 => along_v(i, j),
                    1 => along_v(i + 1, j) - along_v(i, j),
                    _ => along_v(i + 2, j) - along_v(i + 1, j).scale(2.0) + along_v(i, j),
                };
                *value = hull(
                    (0..=nu - du)
                        .flat_map(|i| (0..=nv - dv).map(move |j| (i, j)))
                        .map(|(i, j)| entry(i, j)),
                ) * scale;
            }
        }
        out
    }
}

/// A side of the patch that is one point: `S = Q + λ R`, `λ` the local
/// distance from the side, so that every quantity vanishing at the pole has
/// its factor `λ` explicit.
#[derive(Debug, Clone, PartialEq)]
struct PoleNet {
    axis: usize,
    high: bool,
    q: [Iv; 3],
    /// `R w`, one degree lower along `axis`.
    net: Net,
}

/// Position, first and second derivatives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ders<T> {
    /// `S`.
    pub p: [T; 3],
    /// `S_u, S_v`.
    pub d: [[T; 3]; 2],
    /// `S_uu, S_uv, S_vv`.
    pub dd: [[T; 3]; 3],
}

impl Ders<Iv> {
    /// Smallest enclosures holding both.
    pub fn hull(&self, other: &Ders<Iv>) -> Ders<Iv> {
        join(self, other)
    }
}

/// Position and normal with the pole factor split off: `S_u × S_v = λ m`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Local<T> {
    /// `S`.
    pub p: [T; 3],
    /// Reduced normal `m`, nonzero on the whole patch including its pole.
    pub m: [T; 3],
    /// `λ`: one away from a pole.
    pub lambda: T,
}

/// One polynomial patch.
#[derive(Debug, Clone, PartialEq)]
pub struct Patch {
    /// Lower parameter corner.
    pub a: [f64; 2],
    /// Upper parameter corner.
    pub b: [f64; 2],
    pub(super) net: Net,
    pole: Option<PoleNet>,
}

fn quotient<T: Field>(h: &Six<[T; 4]>, second: bool) -> Ders<T> {
    derivatives(core::array::from_fn(|k| h[0][k].over(h[0][3])), h, second)
}

/// The quotient rule given the position.
fn derivatives<T: Field>(p: [T; 3], h: &Six<[T; 4]>, second: bool) -> Ders<T> {
    let w = h[0][3];
    let zero = T::of(Iv::ZERO);
    let d: [[T; 3]; 2] = core::array::from_fn(|a| {
        core::array::from_fn(|k| (h[1 + a][k] - p[k] * h[1 + a][3]).over(w))
    });
    let dd = if second {
        core::array::from_fn(|s| {
            let (a, b) = [(0, 0), (0, 1), (1, 1)][s];
            core::array::from_fn(|k| {
                (h[3 + s][k] - d[a][k] * h[1 + b][3] - d[b][k] * h[1 + a][3] - p[k] * h[3 + s][3])
                    .over(w)
            })
        })
    } else {
        [[zero; 3]; 3]
    };
    Ders { p, d, dd }
}

/// Share of a patch below which derivatives are taken over a wider part.
pub(super) const SLIVER: f64 = 1e-5;

impl Patch {
    fn rate(&self) -> [Iv; 2] {
        core::array::from_fn(|k| Iv::pt(1.0).div(Iv::pt(self.b[k]) - Iv::pt(self.a[k])))
    }

    fn locals<T: Ring>(&self, uv: [T; 2]) -> [T; 2] {
        core::array::from_fn(|k| local(uv[k], self.a[k], self.b[k]))
    }

    /// Position and derivatives (`dd` is zero unless `second`).
    pub fn ders<T: Field>(&self, uv: [T; 2], second: bool) -> Ders<T> {
        let count = if second { 6 } else { 3 };
        quotient(&self.net.eval(self.locals(uv), self.rate(), count), second)
    }

    /// Position alone.
    pub fn point<T: Field>(&self, uv: [T; 2]) -> [T; 3] {
        let h = self.net.eval(self.locals(uv), self.rate(), 1)[0];
        core::array::from_fn(|k| h[k].over(h[3]))
    }

    /// `S(m + (e − m) x)` for a pair of ring elements `x` in `[−1, 1]`.
    pub(super) fn about<T: Field>(&self, m: [f64; 2], e: [f64; 2], x: [T; 2]) -> [T; 3] {
        let [nu, nv] = self.net.n;
        let at = |k: usize, t: f64| local(Iv::pt(t), self.a[k], self.b[k]);
        let mut rows = [[T::of(Iv::ZERO); 4]; ORDER];
        let mut c = self.net.c.clone();
        for j in 0..=nv {
            let col = core::array::from_fn(|i| if i <= nu { c[i * (nv + 1) + j] } else { H0 });
            let col = powers(&col, nu, at(0, m[0]), at(0, e[0]));
            for i in 0..=nu {
                c[i * (nv + 1) + j] = col[i];
            }
        }
        for (i, row) in rows.iter_mut().enumerate().take(nu + 1) {
            let line = core::array::from_fn(|j| if j <= nv { c[i * (nv + 1) + j] } else { H0 });
            *row = horner(&powers(&line, nv, at(1, m[1]), at(1, e[1])), nv, x[1]);
        }
        let h: [T; 4] = core::array::from_fn(|k| {
            (0..nu)
                .rev()
                .fold(rows[nu][k], |acc, i| acc * x[0] + rows[i][k])
        });
        core::array::from_fn(|k| h[k].over(h[3]))
    }

    /// Position and reduced normal.
    pub fn local<T: Field>(&self, uv: [T; 2]) -> Local<T> {
        let (s, rate) = (self.locals(uv), self.rate());
        let h = self.net.eval(s, rate, 3);
        let Some(pole) = &self.pole else {
            let d = quotient(&h, false);
            return Local {
                p: d.p,
                m: cross(&d.d[0], &d.d[1]),
                lambda: T::of(Iv::pt(1.0)),
            };
        };
        let mut r = pole.net.eval(s, rate, 3);
        for (row, full) in r.iter_mut().zip(&h) {
            row[3] = full[3];
        }
        let lambda = pole.lambda(s[pole.axis]);
        pole.combine(&quotient(&r, false), lambda, rate[pole.axis])
    }

    /// Position and derivatives over a parameter box inside the patch.
    pub fn over(&self, uv: [Iv; 2], second: bool) -> Ders<Iv> {
        let net = self.net.restrict(self.window(uv));
        let count = if second { 6 } else { 3 };
        // About a point of the patch the numerators `X − cw` are small, so
        // the quotient rule does not subtract two large boxes.
        let place = net.box_of();
        let c = place.map(|x| Iv::pt(x.mid()));
        let near = core::array::from_fn(|k| place[k] - c[k]);
        let ders = derivatives(near, &net.about(c).hulls(widths(uv), count), second);
        Ders { p: place, ..ders }
    }

    /// The net over a box in the coordinates along three axes.
    fn turned(&self, uv: [Iv; 2], axes: &[[Iv; 3]; 3]) -> Net {
        let mut net = self.net.restrict(self.window(uv));
        for h in &mut net.c {
            let x = *h;
            for (k, a) in axes.iter().enumerate() {
                h[k] = x[0] * a[0] + x[1] * a[1] + x[2] * a[2];
            }
        }
        net
    }

    /// [`Patch::over`] in the coordinates along three axes: components along
    /// an axis nearly normal to the surface stay as small as they are.
    fn over_along(&self, uv: [Iv; 2], axes: &[[Iv; 3]; 3]) -> Ders<Iv> {
        let net = self.turned(uv, axes);
        let place = net.box_of();
        let c = place.map(|x| Iv::pt(x.mid()));
        let near = core::array::from_fn(|k| place[k] - c[k]);
        let ders = derivatives(near, &net.about(c).hulls(widths(uv), 6), true);
        Ders { p: place, ..ders }
    }

    /// Bernstein coefficients, the second parameter fastest, of
    /// `(n · S − level) w`, whose zeros are the patch's points on a plane;
    /// with the degrees.
    pub fn heights(&self, n: Vec3, level: f64) -> ([usize; 2], Vec<Iv>) {
        let n = point(n);
        let level = Iv::pt(level);
        let height = |h: &H| h[0] * n[0] + h[1] * n[1] + h[2] * n[2] - level * h[3];
        (self.net.n, self.net.c.iter().map(height).collect())
    }

    /// Position and reduced normal over a parameter box inside the patch.
    pub fn local_over(&self, uv: [Iv; 2]) -> Local<Iv> {
        let Some(pole) = &self.pole else {
            let d = self.over(uv, false);
            return Local {
                p: d.p,
                m: cross(&d.d[0], &d.d[1]),
                lambda: Iv::pt(1.0),
            };
        };
        let window = self.window(uv);
        let full = self.net.restrict(window).hulls(widths(uv), 3);
        let mut r = pole.net.restrict(window).hulls(widths(uv), 3);
        for (row, full) in r.iter_mut().zip(&full) {
            row[3] = full[3];
        }
        let s = self.locals(uv)[pole.axis];
        let lambda = pole.lambda(s);
        let local = pole.combine(&quotient(&r, false), lambda, self.rate()[pole.axis]);
        Local {
            p: self.net.restrict(window).box_of(),
            ..local
        }
    }

    fn window(&self, uv: [Iv; 2]) -> [[Iv; 2]; 2] {
        core::array::from_fn(|k| {
            [uv[k].lo(), uv[k].hi()].map(|x| local(Iv::pt(x), self.a[k], self.b[k]))
        })
    }

    /// `(S − q) · n` over a parameter box inside the patch.
    pub fn height_over(&self, uv: [Iv; 2], q: &[Iv; 3], n: &[Iv; 3]) -> Iv {
        let net = self.net.restrict(self.window(uv));
        hull(
            net.c
                .iter()
                .map(|h| (0..3).fold(Iv::ZERO, |acc, k| acc + (h[k].div(h[3]) - q[k]) * n[k])),
        )
    }

    /// `(axis, high side, pole, factor net)` of a patch with a pole.
    pub(super) fn pole_net(&self) -> Option<(usize, bool, [Iv; 3], &Net)> {
        self.pole.as_ref().map(|p| (p.axis, p.high, p.q, &p.net))
    }

    /// The patch's rectangle.
    pub fn domain(&self) -> [Iv; 2] {
        core::array::from_fn(|k| Iv::new(self.a[k], self.b[k]))
    }
}

fn widths(uv: [Iv; 2]) -> [Iv; 2] {
    uv.map(|x| Iv::pt(x.hi()) - Iv::pt(x.lo()))
}

impl PoleNet {
    fn lambda<T: Ring>(&self, s: T) -> T {
        if self.high { T::of(Iv::pt(1.0)) - s } else { s }
    }

    /// `S = Q + λR` and `S_u × S_v = λ m` from `R` and its derivatives.
    fn combine<T: Field>(&self, r: &Ders<T>, lambda: T, rate: Iv) -> Local<T> {
        let slope = if self.high { -rate } else { rate };
        let p = core::array::from_fn(|k| T::of(self.q[k]) + lambda * r.p[k]);
        let across: [T; 3] =
            core::array::from_fn(|k| r.p[k].times(slope) + lambda * r.d[self.axis][k]);
        let around = r.d[1 - self.axis];
        let m = if self.axis == 1 {
            cross(&around, &across)
        } else {
            cross(&across, &around)
        };
        Local { p, m, lambda }
    }

    /// Divide the pole out of a net whose side `(axis, high)` is the point
    /// `q`: `X − Q w = λ T`.
    fn of(net: &Net, axis: usize, high: bool, q: Point3) -> PoleNet {
        let q = point(q);
        let mut n = net.n;
        let full = n[axis];
        n[axis] -= 1;
        let mut c = Vec::with_capacity((n[0] + 1) * (n[1] + 1));
        for i in 0..=n[0] {
            for j in 0..=n[1] {
                let along = if axis == 0 { i } else { j };
                let (source, factor) = if high {
                    (along, full - along)
                } else {
                    (along + 1, along + 1)
                };
                let h = if axis == 0 {
                    net.at(source, j)
                } else {
                    net.at(i, source)
                };
                let factor = Iv::pt(full as f64).div(Iv::pt(factor as f64));
                c.push(core::array::from_fn(|k| {
                    if k < 3 {
                        (h[k] - q[k] * h[3]) * factor
                    } else {
                        Iv::ZERO
                    }
                }));
            }
        }
        PoleNet {
            axis,
            high,
            q,
            net: Net { n, c },
        }
    }
}

/// A tensor-product B-spline or NURBS carrier in canonical form.
///
/// Clamped knots, degrees at most [`MAX_DEGREE`], positive weights, one
/// tangent plane at every point (a crease is an edge, so a creased spline is
/// several carriers) and a normal `S_u × S_v` certified nonzero everywhere
/// except at *poles*: whole sides of the domain that are one point, where
/// the normal still has a certified limit and the surface one tangent plane. The natural normal is
/// `S_u × S_v`. A direction whose end rows coincide exactly and join with
/// one tangent plane is closed and its parameter wraps; no edge runs along
/// the seam.
#[derive(Debug, Clone, PartialEq)]
pub struct SplineSurface {
    nurbs: NurbsSurface,
    patches: Vec<Patch>,
    cuts: [Vec<f64>; 2],
    closed: [bool; 2],
    poles: [[Option<Point3>; 2]; 2],
}

/// Distinct spans `(knot index, a, b)` of one direction; a lone span between
/// two poles is halved so that no patch has more than one.
fn spans(knots: &[f64], p: usize, halve: bool) -> Vec<(usize, f64, f64)> {
    let mut out: Vec<(usize, f64, f64)> = (p..knots.len() - p - 1)
        .filter(|&r| knots[r] < knots[r + 1])
        .map(|r| (r, knots[r], knots[r + 1]))
        .collect();
    if let ([(r, a, b)], true) = (&out[..], halve) {
        let (r, a, b) = (*r, *a, *b);
        let m = 0.5 * (a + b);
        out = vec![(r, a, m), (r, m, b)];
    }
    out
}

/// Bernstein net of the patch over two knot spans, `control` giving the
/// homogeneous controls.
fn patch_net(
    nurbs: &NurbsSurface,
    [(ru, au, bu), (rv, av, bv)]: [(usize, f64, f64); 2],
    control: impl Fn(usize) -> H,
) -> Net {
    let n = [nurbs.degree_u(), nurbs.degree_v()];
    let [p, q] = n;
    let [ku, kv] = [Dir::U, Dir::V].map(|d| nurbs.knots(d).as_slice());
    let nv = nurbs.net_size().1;
    // Blossom along v for each active u-row, then along u.
    let rows: Vec<[H; ORDER]> = (0..=p)
        .map(|i| span_coefficients(kv, q, rv, (av, bv), |j| control((ru - p + i) * nv + j)))
        .collect();
    let mut c = vec![H0; (p + 1) * (q + 1)];
    for j in 0..=q {
        let col = span_coefficients(ku, p, ru, (au, bu), |i| rows[i + p - ru][j]);
        for i in 0..=p {
            c[i * (q + 1) + j] = col[i];
        }
    }
    Net { n, c }
}

impl SplineSurface {
    /// Validate a spline as a carrier.
    pub fn new(nurbs: NurbsSurface) -> Result<Self, FreeformError> {
        let n = [nurbs.degree_u(), nurbs.degree_v()];
        if n[0] > MAX_DEGREE || n[1] > MAX_DEGREE {
            return Err(FreeformError::Invalid("spline degree above the limit"));
        }
        let knots = [Dir::U, Dir::V].map(|d| nurbs.knots(d).as_slice().to_vec());
        if ![Dir::U, Dir::V]
            .into_iter()
            .all(|d| nurbs.knots(d).is_clamped())
        {
            return Err(FreeformError::Invalid("spline knots are not clamped"));
        }
        let (nu, nv) = nurbs.net_size();
        let size = [nu, nv];
        // Control `(along, across)` of a direction.
        let index = |axis: usize, i: usize, j: usize| {
            if axis == 0 { i * nv + j } else { j * nv + i }
        };
        let weight = |i: usize| nurbs.weights().map(|w| w[i]);
        let poles: [[Option<Point3>; 2]; 2] = core::array::from_fn(|axis| {
            [0, size[axis] - 1].map(|end| {
                let first = nurbs.points()[index(axis, end, 0)];
                (1..size[1 - axis])
                    .all(|j| nurbs.points()[index(axis, end, j)] == first)
                    .then_some(first)
            })
        });
        if poles[0].iter().any(Option::is_some) && poles[1].iter().any(Option::is_some) {
            return Err(FreeformError::NotSupported("poles on adjacent sides"));
        }
        let cells: [Vec<(usize, f64, f64)>; 2] = core::array::from_fn(|axis| {
            spans(
                &knots[axis],
                n[axis],
                poles[axis].iter().all(Option::is_some),
            )
        });
        if cells[0].len().saturating_mul(cells[1].len()) > MAX_PIECES {
            return Err(FreeformError::Limit("spline patches"));
        }
        let mut patches = Vec::with_capacity(cells[0].len() * cells[1].len());
        for &(ru, au, bu) in &cells[0] {
            for &(rv, av, bv) in &cells[1] {
                let spans = [(ru, au, bu), (rv, av, bv)];
                patches.push(Patch {
                    a: [au, av],
                    b: [bu, bv],
                    net: patch_net(&nurbs, spans, |i| lift(nurbs.points()[i], weight(i))),
                    pole: None,
                });
            }
        }
        let cuts = core::array::from_fn(|axis| {
            let mut cuts: Vec<f64> = cells[axis].iter().map(|c| c.1).collect();
            cuts.extend(cells[axis].last().map(|c| c.2));
            cuts
        });
        for patch in &mut patches {
            for axis in 0..2 {
                for (end, pole) in poles[axis].iter().enumerate() {
                    let at = [patch.a, patch.b][end][axis];
                    let bound = [
                        cells[axis].first().map(|c| c.1),
                        cells[axis].last().map(|c| c.2),
                    ];
                    if let (Some(q), true) = (pole, Some(at) == bound[end]) {
                        patch.pole = Some(PoleNet::of(&patch.net, axis, end == 1, *q));
                    }
                }
            }
        }
        let mut surface = Self {
            nurbs,
            patches,
            cuts,
            closed: [false; 2],
            poles,
        };
        surface.closed = [surface.seam_closes(0), surface.seam_closes(1)];
        surface.refuse_creases()?;
        surface.refuse_tips()?;
        surface.certify_regular()?;
        Ok(surface)
    }

    /// Whether two neighbouring patch strips join smoothly. The rows are
    /// taken about a point of the cut: from the nets at hand, and when their
    /// rounding, that of the model coordinates, does not let it be decided,
    /// from controls moved before the weights come in.
    fn joins(&self, axis: usize, before: usize, after: usize) -> bool {
        [false, true]
            .into_iter()
            .any(|anew| joins_smoothly(&self.joint(axis, before, after, anew)))
    }

    /// Control rows of two neighbouring patch strips around a cut, about a
    /// point of the cut.
    fn joint(&self, axis: usize, before: usize, after: usize, anew: bool) -> Vec<[H; 3]> {
        let n = self.patches[0].net.n;
        let across = self.cuts[1 - axis].len() - 1;
        let first = |along: usize| {
            let cell = if axis == 0 { [along, 0] } else { [0, along] };
            &self.patches[self.patch_index(cell)]
        };
        let centre = self.nurbs.eval(first(after).a);
        let [ku, kv] = [Dir::U, Dir::V].map(|d| self.nurbs.knots(d).as_slice());
        let about = |patch: &Patch| {
            if !anew {
                return patch.net.about(point(centre));
            }
            let ([au, av], [bu, bv]) = (patch.a, patch.b);
            let spans = [(span_at(ku, au), au, bu), (span_at(kv, av), av, bv)];
            patch_net(&self.nurbs, spans, |i| {
                let weight = self.nurbs.weights().map(|w| w[i]);
                lift_about(self.nurbs.points()[i], weight, centre)
            })
        };
        let mut rows = Vec::new();
        for k in 0..across {
            let at = |along: usize| {
                if axis == 0 {
                    self.patch_index([along, k])
                } else {
                    self.patch_index([k, along])
                }
            };
            let (x, y) = (
                about(&self.patches[at(before)]),
                about(&self.patches[at(after)]),
            );
            for j in 0..=n[1 - axis] {
                let get = |net: &Net, i: usize| {
                    if axis == 0 {
                        *net.at(i, j)
                    } else {
                        *net.at(j, i)
                    }
                };
                rows.push([get(&x, n[axis] - 1), get(&y, 0), get(&y, 1)]);
            }
        }
        rows
    }

    fn seam_closes(&self, axis: usize) -> bool {
        let (nu, nv) = self.nurbs.net_size();
        let (count, across) = if axis == 0 { (nu, nv) } else { (nv, nu) };
        let index = |i: usize, j: usize| if axis == 0 { i * nv + j } else { j * nv + i };
        let same = (0..across).all(|j| {
            let (a, b) = (index(0, j), index(count - 1, j));
            self.nurbs.points()[a] == self.nurbs.points()[b]
                && self.nurbs.weights().is_none_or(|w| w[a] == w[b])
        });
        same && self.poles[axis].iter().all(Option::is_none)
            && self.joins(axis, self.cuts[axis].len() - 2, 0)
    }

    fn refuse_creases(&self) -> Result<(), FreeformError> {
        for (axis, dir) in [Dir::U, Dir::V].into_iter().enumerate() {
            let degree = self.patches[0].net.n[axis];
            for i in 1..self.cuts[axis].len() - 1 {
                let at = self.cuts[axis][i];
                let sharp = self.nurbs.knots(dir).multiplicity(at) >= degree;
                if sharp && !self.joins(axis, i - 1, i) {
                    return Err(FreeformError::Crease { at });
                }
            }
        }
        Ok(())
    }

    /// At a pole the first derivatives across the side span one plane: the
    /// control row next to it is flat. A cone's apex is refused.
    fn refuse_tips(&self) -> Result<(), FreeformError> {
        let (nu, nv) = self.nurbs.net_size();
        let domain = self.domain();
        for (axis, sides) in self.poles.iter().enumerate() {
            let (count, across) = if axis == 0 { (nu, nv) } else { (nv, nu) };
            for (end, pole) in sides.iter().enumerate() {
                let Some(q) = pole else { continue };
                let row = if end == 0 { 1 } else { count - 2 };
                let spokes: Vec<Vec3> = (0..across)
                    .map(|j| {
                        if axis == 0 {
                            row * nv + j
                        } else {
                            j * nv + row
                        }
                    })
                    .map(|i| self.nurbs.points()[i] - *q)
                    .collect();
                let turn = spokes
                    .windows(2)
                    .fold(Vec3::new(0.0, 0.0, 0.0), |sum, pair| {
                        sum + pair[0].cross(pair[1])
                    });
                let flat = turn
                    .normalized()
                    .is_some_and(|n| spokes.iter().all(|v| v.dot(n).abs() <= SMOOTH * v.norm()));
                if !flat {
                    let mut at = domain.map(|d| 0.5 * (d.0 + d.1));
                    at[axis] = [domain[axis].0, domain[axis].1][end];
                    return Err(FreeformError::Irregular { at });
                }
            }
        }
        Ok(())
    }

    fn certify_regular(&self) -> Result<(), FreeformError> {
        let mut cells = 0;
        for patch in &self.patches {
            let mut stack = vec![patch.domain()];
            while let Some(uv) = stack.pop() {
                cells += 1;
                let m = patch.local_over(uv).m;
                let mid = Vec3::new(m[0].mid(), m[1].mid(), m[2].mid());
                let along = mid.normalized().map_or(0.0, |u| dot(&m, &point(u)).lo());
                if along > 0.0 || norm(&m).lo() > 0.0 {
                    continue;
                }
                let at = uv.map(Iv::mid);
                // Halve the direction that is longer relative to the patch.
                let share: [f64; 2] =
                    core::array::from_fn(|k| uv[k].width() / (patch.b[k] - patch.a[k]));
                let k = usize::from(share[1] > share[0]);
                if cells >= REGULARITY_CELLS || share[k] < 1e-9 {
                    return Err(FreeformError::Irregular { at });
                }
                let (mut low, mut high) = (uv, uv);
                low[k] = Iv::new(uv[k].lo(), at[k]);
                high[k] = Iv::new(at[k], uv[k].hi());
                stack.push(high);
                stack.push(low);
            }
        }
        Ok(())
    }

    /// The stored spline.
    pub fn nurbs(&self) -> &NurbsSurface {
        &self.nurbs
    }

    /// Polynomial patches, `u` major.
    pub fn patches(&self) -> &[Patch] {
        &self.patches
    }

    /// Patch boundaries of each direction, ends included.
    pub fn cuts(&self) -> &[Vec<f64>; 2] {
        &self.cuts
    }

    /// Index of the patch in column `cell[0]` and row `cell[1]`.
    pub fn patch_index(&self, cell: [usize; 2]) -> usize {
        cell[0] * (self.cuts[1].len() - 1) + cell[1]
    }

    /// Parameter domain `[(u0, u1), (v0, v1)]`.
    pub fn domain(&self) -> [(f64, f64); 2] {
        core::array::from_fn(|k| (self.cuts[k][0], self.cuts[k][self.cuts[k].len() - 1]))
    }

    /// Period of a closed direction.
    pub fn period(&self, axis: usize) -> Option<f64> {
        let (lo, hi) = self.domain()[axis];
        self.closed[axis].then_some(hi - lo)
    }

    /// The points that the low and high side of a direction collapse to.
    pub fn poles(&self, axis: usize) -> [Option<Point3>; 2] {
        self.poles[axis]
    }

    /// Whether the surface has no boundary: each direction is closed or ends
    /// in poles, as on a sphere or a torus.
    pub fn is_closed(&self) -> bool {
        (0..2).all(|k| self.closed[k] || self.poles[k].iter().all(Option::is_some))
            && self.closed.iter().any(|&c| c)
    }

    /// Bring a parameter of a closed direction into the domain; clamp others.
    pub fn wrapped(&self, uv: [f64; 2]) -> [f64; 2] {
        core::array::from_fn(|k| {
            let (lo, hi) = self.domain()[k];
            let x = uv[k];
            match self.period(k) {
                Some(p) if !(lo..=hi).contains(&x) => {
                    (x - ((x - lo) / p).floor() * p).clamp(lo, hi)
                }
                _ => x.clamp(lo, hi),
            }
        })
    }

    /// Position at a (wrapped) parameter pair.
    pub fn eval(&self, uv: [f64; 2]) -> Point3 {
        self.nurbs.eval(self.wrapped(uv))
    }

    /// Position and derivatives to `order` (at most 2).
    pub fn eval_derivs(&self, uv: [f64; 2], order: usize) -> SurfaceDerivs {
        self.nurbs.eval_derivs(self.wrapped(uv), order)
    }

    /// Unit natural normal, continuous into the poles.
    pub fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        let uv = self.wrapped(uv);
        let cell = core::array::from_fn(|k| self.cell_at(k, uv[k]));
        let m = self.patches[self.patch_index(cell)].local(uv.map(Iv::pt)).m;
        Vec3::new(m[0].mid(), m[1].mid(), m[2].mid()).normalized()
    }

    /// Strip of a direction holding an in-domain parameter.
    pub fn cell_at(&self, axis: usize, x: f64) -> usize {
        let cuts = &self.cuts[axis];
        cuts.partition_point(|&c| c <= x)
            .saturating_sub(1)
            .min(cuts.len() - 2)
    }

    /// Position and derivatives over a parameter box inside the domain.
    pub fn over(&self, uv: [Iv; 2], second: bool) -> Ders<Iv> {
        let mut out: Option<Ders<Iv>> = None;
        let cells: [(usize, usize); 2] = core::array::from_fn(|k| {
            let low = self.cell_at(k, uv[k].lo());
            let mut high = self.cell_at(k, uv[k].hi());
            if high > low && self.cuts[k][high] == uv[k].hi() && uv[k].width() > 0.0 {
                high -= 1;
            }
            (low, high)
        });
        for i in cells[0].0..=cells[0].1 {
            for j in cells[1].0..=cells[1].1 {
                let patch = &self.patches[self.patch_index([i, j])];
                let part: [Iv; 2] = core::array::from_fn(|k| {
                    Iv::new(
                        uv[k].lo().max(patch.a[k]).min(patch.b[k]),
                        uv[k].hi().min(patch.b[k]).max(patch.a[k]),
                    )
                });
                let next = if part.iter().any(|x| x.width() == 0.0) {
                    patch.ders(part, second)
                } else {
                    patch.over(part, second)
                };
                out = Some(out.map_or(next, |old| join(&old, &next)));
            }
        }
        out.unwrap_or(Ders {
            p: [Iv::WHOLE; 3],
            d: [[Iv::WHOLE; 3]; 2],
            dd: [[Iv::WHOLE; 3]; 3],
        })
    }

    /// [`SplineSurface::over`] for boxes of any size: the derivatives over a
    /// sliver of a patch, whose differences would drown in rounding, are
    /// taken over a wider part of the patch.
    pub fn enclose(&self, uv: [Iv; 2], second: bool) -> Ders<Iv> {
        let cells = [0, 1].map(|k| (self.cell_at(k, uv[k].lo()), self.cell_at(k, uv[k].hi())));
        let mut out: Option<Ders<Iv>> = None;
        for i in cells[0].0..=cells[0].1 {
            for j in cells[1].0..=cells[1].1 {
                let patch = &self.patches[self.patch_index([i, j])];
                let within = |x: f64, k: usize| x.max(patch.a[k]).min(patch.b[k]);
                let part = [0, 1].map(|k| Iv::new(within(uv[k].lo(), k), within(uv[k].hi(), k)));
                let next = if part.iter().all(|x| x.width() == 0.0) {
                    patch.ders(part, second)
                } else {
                    let wide = [0, 1].map(|k| {
                        let least = SLIVER * (patch.b[k] - patch.a[k]);
                        if part[k].width() >= least {
                            return part[k];
                        }
                        let x = part[k].inflate(0.5 * least);
                        Iv::new(within(x.lo(), k), within(x.hi(), k))
                    });
                    let ders = patch.over(wide, second);
                    if wide == part {
                        ders
                    } else {
                        Ders {
                            p: patch.net.restrict(patch.window(part)).box_of(),
                            ..ders
                        }
                    }
                };
                out = Some(out.map_or(next, |old| join(&old, &next)));
            }
        }
        out.unwrap_or(Ders {
            p: [Iv::WHOLE; 3],
            d: [[Iv::WHOLE; 3]; 2],
            dd: [[Iv::WHOLE; 3]; 3],
        })
    }

    /// [`SplineSurface::enclose`] with second derivatives in the coordinates
    /// along three axes, for a box inside one patch.
    pub fn enclose_along(&self, uv: [Iv; 2], axes: &[Vec3; 3]) -> Ders<Iv> {
        let axes = axes.map(point);
        let at = [0, 1].map(|k| self.cell_at(k, uv[k].mid()));
        let patch = &self.patches[self.patch_index(at)];
        let within = |x: f64, k: usize| x.max(patch.a[k]).min(patch.b[k]);
        let part = [0, 1].map(|k| Iv::new(within(uv[k].lo(), k), within(uv[k].hi(), k)));
        let wide = [0, 1].map(|k| {
            let x = part[k].inflate(0.5 * SLIVER * (patch.b[k] - patch.a[k]));
            Iv::new(within(x.lo(), k), within(x.hi(), k))
        });
        Ders {
            p: patch.turned(part, &axes).box_of(),
            ..patch.over_along(wide, &axes)
        }
    }

    /// The image under a point map. When the map reverses orientation the
    /// `u` parameter is negated, so that the natural normal of the image is
    /// the image of the natural normal.
    pub fn image(
        &self,
        map: impl Fn(Point3) -> Point3,
        reverses: bool,
    ) -> Result<Self, FreeformError> {
        let (nu, nv) = self.nurbs.net_size();
        let mut knots_u = self.nurbs.knots(Dir::U).as_slice().to_vec();
        if reverses {
            knots_u = knots_u.iter().rev().map(|k| -k).collect();
        }
        let order: Vec<usize> = (0..nu)
            .flat_map(|i| {
                let i = if reverses { nu - 1 - i } else { i };
                (0..nv).map(move |j| i * nv + j)
            })
            .collect();
        let points = order.iter().map(|&i| map(self.nurbs.points()[i])).collect();
        let weights = self
            .nurbs
            .weights()
            .map(|w| order.iter().map(|&i| w[i]).collect());
        NurbsSurface::new(
            self.nurbs.degree_u(),
            self.nurbs.degree_v(),
            knots_u,
            self.nurbs.knots(Dir::V).as_slice().to_vec(),
            points,
            weights,
        )
        .map_err(|_| FreeformError::Invalid("spline image"))
        .and_then(Self::new)
    }

    /// Largest coordinate magnitude of the control points.
    pub fn reach(&self) -> f64 {
        reach(self.nurbs.points())
    }
}

fn join(a: &Ders<Iv>, b: &Ders<Iv>) -> Ders<Iv> {
    let three = |x: &[Iv; 3], y: &[Iv; 3]| core::array::from_fn(|k| x[k].hull(y[k]));
    Ders {
        p: three(&a.p, &b.p),
        d: core::array::from_fn(|i| three(&a.d[i], &b.d[i])),
        dd: core::array::from_fn(|i| three(&a.dd[i], &b.dd[i])),
    }
}
