//! A spline surface prepared for meeting another one.
//!
//! The Bernstein nets are taken about a centre near the meeting, in interval
//! arithmetic from the stored controls, so that enclosures are as tight far
//! from the origin as near it. Every query also works a little outside the
//! domain: seams wrap, and past a border the last polynomial is continued.

use kgeom::surface::Dir;
use kgeom::vec::{Point3, Vec3};

use super::SplineSurface;
use super::bern::{H, H0, ORDER, hull, mix, span_coefficients};
use super::ring::{cross, dot, point};
use super::surface::{Net, Patch};
use crate::ssi::num::{Iv, Jet, Num};

/// Position and derivatives in plain arithmetic.
#[derive(Debug, Clone, Copy)]
pub(super) struct Flat {
    pub(super) p: Vec3,
    pub(super) d: [Vec3; 2],
}

/// Enclosures over a rectangle within one polynomial patch.
pub(super) struct Part {
    pub(super) p: [Iv; 3],
    pub(super) d: [[Iv; 3]; 2],
    pub(super) dd: [[Iv; 3]; 3],
    /// First derivatives at the middle, with `second` only.
    pub(super) start: [[Iv; 3]; 2],
    /// A positive multiple of the natural normal, nonzero into a pole.
    pub(super) n: [Iv; 3],
}

/// A prepared surface.
pub(super) struct Sheet<'a> {
    pub(super) surface: &'a SplineSurface,
    nets: Vec<Net>,
    plain: Vec<Vec<[f64; 4]>>,
    degree: [usize; 2],
    pub(super) domain: [(f64, f64); 2],
    pub(super) period: [Option<f64>; 2],
    pub(super) centre: Vec3,
    /// Largest distance of a control point from the centre.
    pub(super) size: f64,
}

impl<'a> Sheet<'a> {
    pub(super) fn new(surface: &'a SplineSurface, centre: Vec3) -> Self {
        let nurbs = surface.nurbs();
        let knots = [Dir::U, Dir::V].map(|d| nurbs.knots(d).as_slice());
        let degree = [nurbs.degree_u(), nurbs.degree_v()];
        let nv = nurbs.net_size().1;
        let [p, q] = degree;
        let control = |i: usize, j: usize| {
            let at = i * nv + j;
            lift_about(nurbs.points()[at], nurbs.weights().map(|w| w[at]), centre)
        };
        let nets: Vec<Net> = surface
            .patches()
            .iter()
            .map(|patch| {
                let r: [usize; 2] =
                    core::array::from_fn(|k| knots[k].partition_point(|x| *x <= patch.a[k]) - 1);
                let rows: Vec<[H; ORDER]> = (0..=p)
                    .map(|i| {
                        span_coefficients(knots[1], q, r[1], (patch.a[1], patch.b[1]), |j| {
                            control(r[0] - p + i, j)
                        })
                    })
                    .collect();
                let mut c = vec![H0; (p + 1) * (q + 1)];
                for j in 0..=q {
                    let col = span_coefficients(knots[0], p, r[0], (patch.a[0], patch.b[0]), |i| {
                        rows[i + p - r[0]][j]
                    });
                    for i in 0..=p {
                        c[i * (q + 1) + j] = col[i];
                    }
                }
                Net { n: degree, c }
            })
            .collect();
        let plain = nets
            .iter()
            .map(|net| net.c.iter().map(|h| h.map(Iv::mid)).collect())
            .collect();
        Self {
            surface,
            nets,
            plain,
            degree,
            domain: surface.domain(),
            period: [surface.period(0), surface.period(1)],
            centre,
            size: nurbs
                .points()
                .iter()
                .fold(0.0, |m, p| (*p - centre).norm().max(m)),
        }
    }

    /// Whether a direction ends in a border at that side.
    pub(super) fn has_border(&self, axis: usize, high: bool) -> bool {
        self.period[axis].is_none() && self.surface.poles(axis)[usize::from(high)].is_none()
    }

    /// The parameters shifted by whole periods into the domain.
    pub(super) fn home(&self, uv: [f64; 2]) -> [f64; 2] {
        core::array::from_fn(|k| match self.period[k] {
            Some(p) => {
                let (lo, hi) = self.domain[k];
                if (lo..=hi).contains(&uv[k]) {
                    uv[k]
                } else {
                    (uv[k] - ((uv[k] - lo) / p).floor() * p).clamp(lo, hi)
                }
            }
            None => uv[k],
        })
    }

    /// The patch that rules at in-domain or continued parameters.
    pub(super) fn patch_at(&self, home: [f64; 2]) -> usize {
        self.surface
            .patch_index([0, 1].map(|k| self.surface.cell_at(k, home[k])))
    }

    /// Position and first derivatives in one patch.
    fn eval_in(&self, patch: usize, home: [f64; 2]) -> Flat {
        let frame = &self.surface.patches()[patch];
        let [p, q] = self.degree;
        let rate = [0, 1].map(|k| 1.0 / (frame.b[k] - frame.a[k]));
        let bu = basis(p, (home[0] - frame.a[0]) * rate[0]);
        let bv = basis(q, (home[1] - frame.a[1]) * rate[1]);
        let c = &self.plain[patch];
        let mut h = [[0.0; 4]; 3];
        for i in 0..=p {
            let mut row = [[0.0; 4]; 2];
            for j in 0..=q {
                let x = &c[i * (q + 1) + j];
                for k in 0..4 {
                    row[0][k] += bv[0][j] * x[k];
                    row[1][k] += bv[1][j] * x[k];
                }
            }
            for k in 0..4 {
                h[0][k] += bu[0][i] * row[0][k];
                h[1][k] += bu[1][i] * row[0][k];
                h[2][k] += bu[0][i] * row[1][k];
            }
        }
        let v = |h: &[f64; 4]| Vec3::new(h[0], h[1], h[2]);
        let w = 1.0 / h[0][3];
        let at = v(&h[0]) * w;
        let d = [0, 1].map(|k| (v(&h[k + 1]) - at * h[k + 1][3]) * (w * rate[k]));
        Flat { p: at, d }
    }

    pub(super) fn eval(&self, uv: [f64; 2]) -> Flat {
        let home = self.home(uv);
        self.eval_in(self.patch_at(home), home)
    }

    /// Unit natural normal, continuous into poles.
    pub(super) fn normal(&self, uv: [f64; 2]) -> Vec3 {
        let home = self.home(uv);
        let patch = self.patch_at(home);
        let n = if self.surface.patches()[patch].pole_net().is_some() {
            let m = self.surface.patches()[patch].local::<f64>(home).m;
            Vec3::from_array(m)
        } else {
            let d = self.eval_in(patch, home).d;
            d[0].cross(d[1])
        };
        n.normalized().unwrap_or(Vec3::new(0.0, 0.0, 1.0))
    }

    /// Enclosure of one point.
    pub(super) fn place(&self, uv: [f64; 2]) -> [Iv; 3] {
        let home = self.home(uv);
        let patch = self.patch_at(home);
        let f = &self.surface.patches()[patch];
        let window = [0, 1].map(|k| {
            let s = local(Iv::pt(home[k]), f.a[k], f.b[k]);
            [s, s]
        });
        self.nets[patch].restrict(window).box_of()
    }

    /// Enclosure of the reduced normal at one point.
    pub(super) fn normal_at(&self, uv: [f64; 2]) -> [Iv; 3] {
        let home = self.home(uv);
        let patch = self.patch_at(home);
        self.surface.patches()[patch].local(home.map(Iv::pt)).m
    }

    /// Enclosures over a parameter rectangle, one per patch it runs over.
    /// With `second` the rectangle must be clear of poles.
    pub(super) fn parts(&self, rect: [Iv; 2], second: bool) -> Option<Vec<Part>> {
        let strips = [self.strips(0, rect[0])?, self.strips(1, rect[1])?];
        let mut out = Vec::with_capacity(strips[0].len() * strips[1].len());
        for &(i, u) in &strips[0] {
            for &(j, v) in &strips[1] {
                let patch = self.surface.patch_index([i, j]);
                out.push(self.part(patch, [u, v], second));
            }
        }
        Some(out)
    }

    /// Reduced normals in a frame over a rectangle next to a pole, within one
    /// patch in the direction around it.
    pub(super) fn turned(
        &self,
        rect: [Iv; 2],
        around: usize,
        frame: &[Vec3; 3],
        fine: bool,
    ) -> Option<Vec<[Iv; 3]>> {
        let strips = [self.strips(0, rect[0])?, self.strips(1, rect[1])?];
        let mut out = Vec::new();
        for &(i, u) in &strips[0] {
            for &(j, v) in &strips[1] {
                let f = &self.surface.patches()[self.surface.patch_index([i, j])];
                out.push(if fine {
                    turning(f, [u, v], around, frame)
                } else {
                    framed(f, [u, v], frame)
                });
            }
        }
        Some(out)
    }

    /// Strips of a direction met by a range, each with its share.
    fn strips(&self, axis: usize, x: Iv) -> Option<Vec<(usize, Iv)>> {
        let cuts = &self.surface.cuts()[axis];
        let count = cuts.len() - 1;
        let mut out = Vec::new();
        let mut add = |x: Iv, open: bool| {
            for j in 0..count {
                let a = if open && j == 0 {
                    f64::NEG_INFINITY
                } else {
                    cuts[j]
                };
                let b = if open && j + 1 == count {
                    f64::INFINITY
                } else {
                    cuts[j + 1]
                };
                let (mut lo, mut hi) = (x.lo().max(a), x.hi().min(b));
                if lo < hi {
                    // Differences over a sliver, as rounding leaves beyond
                    // a cut, would drown: take a larger share instead.
                    let least = 1e-7 * (cuts[j + 1] - cuts[j]);
                    if hi - lo < least && x.width() > least {
                        if lo <= cuts[j] {
                            hi = lo + least;
                        } else {
                            lo = hi - least;
                        }
                    }
                    out.push((j, Iv::new(lo, hi)));
                }
            }
        };
        if let Some(p) = self.period[axis] {
            let (lo, _) = self.domain[axis];
            let first = ((x.lo() - lo) / p).floor();
            let last = ((x.hi() - lo) / p).floor();
            let few = last - first <= 2.0;
            if !few {
                return None;
            }
            let mut turn = first;
            while turn <= last {
                let home = if turn == 0.0 {
                    x
                } else {
                    x - Iv::pt(turn) * Iv::pt(p)
                };
                add(home, false);
                turn += 1.0;
            }
        } else {
            add(x, true);
        }
        (!out.is_empty()).then_some(out)
    }

    fn part(&self, patch: usize, rect: [Iv; 2], second: bool) -> Part {
        let f = &self.surface.patches()[patch];
        let window =
            [0, 1].map(|k| [rect[k].lo(), rect[k].hi()].map(|x| local(Iv::pt(x), f.a[k], f.b[k])));
        let net = self.nets[patch].restrict(window);
        let width = rect.map(|x| Iv::pt(x.hi()) - Iv::pt(x.lo()));
        let (p, mut d, dd) = enclose(&net, width, second);
        let mut start = [[Iv::ZERO; 3]; 2];
        let n = if second {
            // About the middle: tight to second order.
            start = f.ders(rect.map(|x| Iv::pt(x.mid())), false).d;
            let half = width.map(|w| Iv::new(-0.5, 0.5) * Iv::pt(w.hi() * (1.0 + 1e-12)));
            let about = |mid: Iv, u: Iv, v: Iv, plain: Iv| {
                (mid + u * half[0] + v * half[1])
                    .meet(plain)
                    .unwrap_or(plain)
            };
            for (a, row) in d.iter_mut().enumerate() {
                for k in 0..3 {
                    row[k] = about(start[a][k], dd[a][k], dd[a + 1][k], row[k]);
                }
            }
            let along = [
                plus(&cross(&dd[0], &d[1]), &cross(&d[0], &dd[1])),
                plus(&cross(&dd[1], &d[1]), &cross(&d[0], &dd[2])),
            ];
            let (near, plain) = (cross(&start[0], &start[1]), cross(&d[0], &d[1]));
            core::array::from_fn(|k| about(near[k], along[0][k], along[1][k], plain[k]))
        } else if f.pole_net().is_some() {
            f.local_over(rect).m
        } else {
            cross(&d[0], &d[1])
        };
        Part { p, d, dd, start, n }
    }
}

/// Reduced normals over a rectangle in a frame.
fn framed(f: &Patch, rect: [Iv; 2], frame: &[Vec3; 3]) -> [Iv; 3] {
    let m = f.local_over(rect).m;
    frame.map(|a| dot(&m, &point(a)))
}

/// Reduced normals over a rectangle by a series in one parameter: next to a
/// pole they hardly depend on the turn around it, though every factor does.
/// In a frame, since its components may vary only through the length.
fn turning(f: &Patch, rect: [Iv; 2], around: usize, frame: &[Vec3; 3]) -> [Iv; 3] {
    const TERMS: usize = 7;
    let plain = framed(f, rect, frame);
    let (a, b) = (rect[around].lo(), rect[around].hi());
    let mid = rect[around].mid();
    let half = Iv::pt((b - mid).max(mid - a) * (1.0 + 1e-12));
    let along = |x: Iv| {
        let mut uv = rect.map(Jet::<Iv, TERMS>::cst);
        uv[around] = Jet::cst(Iv::pt(mid) + half * x);
        uv[around].c[1] = half;
        let m = f.local(uv).m;
        frame.map(|a| {
            let a = point(a);
            m[0].mul_s(a[0]) + m[1].mul_s(a[1]) + m[2].mul_s(a[2])
        })
    };
    let (near, all) = (along(Iv::ZERO), along(Iv::new(-1.0, 1.0)));
    core::array::from_fn(|k| {
        let mut sum = near[k].c[0];
        for i in 1..TERMS {
            let c = if i + 1 == TERMS { &all } else { &near };
            sum = sum + c[k].c[i] * Iv::new(-1.0, 1.0);
        }
        sum.meet(plain[k]).unwrap_or(plain[k])
    })
}

fn plus(a: &[Iv; 3], b: &[Iv; 3]) -> [Iv; 3] {
    core::array::from_fn(|k| a[k] + b[k])
}

/// `(t − a) / (b − a)`.
fn local(t: Iv, a: f64, b: f64) -> Iv {
    (t - Iv::pt(a)).div(Iv::pt(b) - Iv::pt(a))
}

/// Bernstein values and first derivatives in the local parameter.
fn basis(n: usize, s: f64) -> [[f64; ORDER]; 2] {
    let r = 1.0 - s;
    let mut b = [0.0; ORDER];
    b[0] = 1.0;
    let mut lower = b;
    for k in 1..=n {
        lower = b;
        let mut next = [0.0; ORDER];
        for i in 0..k {
            next[i] += b[i] * r;
            next[i + 1] += b[i] * s;
        }
        b = next;
    }
    let slope = core::array::from_fn(|i| {
        let left = if i > 0 { lower[i - 1] } else { 0.0 };
        if i <= n {
            n as f64 * (left - if i < n { lower[i] } else { 0.0 })
        } else {
            0.0
        }
    });
    [b, slope]
}

/// Homogeneous lift of a control point about a centre.
fn lift_about(p: Point3, w: Option<f64>, c: Vec3) -> H {
    let w = Iv::pt(w.unwrap_or(1.0));
    let (p, c) = (p.to_array(), c.to_array());
    let x = |k: usize| (Iv::pt(p[k]) - Iv::pt(c[k])) * w;
    [x(0), x(1), x(2), w]
}

type Hulls = ([Iv; 3], [[Iv; 3]; 2], [[Iv; 3]; 3]);

/// Position and derivatives over the net's own rectangle of these widths.
pub(super) fn enclose(net: &Net, width: [Iv; 2], second: bool) -> Hulls {
    let [nu, nv] = net.n;
    let p = net.box_of();
    let c = p.map(|x| Iv::pt(x.mid()));
    let near: [Iv; 3] = core::array::from_fn(|k| p[k] - c[k]);
    let h: Vec<H> = net
        .c
        .iter()
        .map(|h| core::array::from_fn(|k| if k < 3 { h[k] - c[k] * h[3] } else { h[3] }))
        .collect();
    let at = |i: usize, j: usize, k: usize| h[i * (nv + 1) + j][k];
    let w = hull(h.iter().map(|h| h[3]));
    // Hull of the differences of order `(du, dv)`.
    let rate = |du: usize, dv: usize| -> H {
        if du > nu || dv > nv {
            return H0;
        }
        let falling = |n: usize, d: usize| (0..d).fold(1.0, |acc, k| acc * (n - k) as f64);
        let mut scale = Iv::pt(falling(nu, du) * falling(nv, dv));
        for _ in 0..du {
            scale = scale.div(width[0]);
        }
        for _ in 0..dv {
            scale = scale.div(width[1]);
        }
        core::array::from_fn(|k| {
            let along = |i: usize, j: usize| match dv {
                0 => at(i, j, k),
                1 => at(i, j + 1, k) - at(i, j, k),
                _ => at(i, j + 2, k) - at(i, j + 1, k).scale(2.0) + at(i, j, k),
            };
            let entry = |i: usize, j: usize| match du {
                0 => along(i, j),
                1 => along(i + 1, j) - along(i, j),
                _ => along(i + 2, j) - along(i + 1, j).scale(2.0) + along(i, j),
            };
            hull((0..=nu - du).flat_map(|i| (0..=nv - dv).map(move |j| entry(i, j)))) * scale
        })
    };
    let first = [rate(1, 0), rate(0, 1)];
    let d: [[Iv; 3]; 2] = core::array::from_fn(|a| {
        core::array::from_fn(|k| (first[a][k] - near[k] * first[a][3]).div(w))
    });
    let mut dd = [[Iv::ZERO; 3]; 3];
    if second {
        for (slot, (a, b)) in dd.iter_mut().zip([(0, 0), (0, 1), (1, 1)]) {
            let r = rate(
                usize::from(a == 0) + usize::from(b == 0),
                usize::from(a == 1) + usize::from(b == 1),
            );
            *slot = core::array::from_fn(|k| {
                (r[k] - d[a][k] * first[b][3] - d[b][k] * first[a][3] - near[k] * r[3]).div(w)
            });
        }
    }
    (p, d, dd)
}

/// A piece of a sheet in its subdivision tree.
pub(super) struct Piece {
    patch: usize,
    /// Local rectangle, dyadic and exact.
    s: [[f64; 2]; 2],
    /// Enclosing global rectangle.
    pub(super) rect: [Iv; 2],
    net: Net,
    pub(super) c: Vec3,
    /// Normal and two tangents of an almost orthonormal frame.
    pub(super) axes: [Vec3; 3],
    ext: [(f64, f64); 3],
    /// Tangent of the half-angle of a cone about `axes[0]` that holds every
    /// normal; infinite when unknown.
    pub(super) spread: f64,
    pub(super) size: f64,
    longer: usize,
    kids: Option<[usize; 2]>,
}

/// Lazily refined pieces of one sheet, shared by all pairs they occur in.
pub(super) struct Tree {
    pub(super) pieces: Vec<Piece>,
}

impl Tree {
    pub(super) fn new(sheet: &Sheet) -> Self {
        let pieces = (0..sheet.nets.len())
            .map(|k| piece(sheet, k, [[0.0, 1.0]; 2], sheet.nets[k].clone()))
            .collect();
        Self { pieces }
    }

    pub(super) fn kids(&mut self, sheet: &Sheet, index: usize) -> [usize; 2] {
        if let Some(kids) = self.pieces[index].kids {
            return kids;
        }
        let parent = &self.pieces[index];
        let k = parent.longer;
        let halves = halve(&parent.net, k);
        let m = 0.5 * (parent.s[k][0] + parent.s[k][1]);
        let mut s = [parent.s; 2];
        s[0][k][1] = m;
        s[1][k][0] = m;
        let patch = parent.patch;
        let at = self.pieces.len();
        for (s, net) in s.into_iter().zip(halves) {
            self.pieces.push(piece(sheet, patch, s, net));
        }
        self.pieces[index].kids = Some([at, at + 1]);
        [at, at + 1]
    }
}

fn halve(net: &Net, axis: usize) -> [Net; 2] {
    let half = Iv::pt(0.5);
    let n = net.n;
    let mut out = [net.clone(), net.clone()];
    let index = |i: usize, j: usize| {
        if axis == 0 {
            i * (n[1] + 1) + j
        } else {
            j * (n[1] + 1) + i
        }
    };
    let p = n[axis];
    for j in 0..=n[1 - axis] {
        let mut row = [H0; ORDER];
        for (i, slot) in row.iter_mut().enumerate().take(p + 1) {
            *slot = net.c[index(i, j)];
        }
        for k in 0..=p {
            out[0].c[index(k, j)] = row[0];
            out[1].c[index(p - k, j)] = row[p - k];
            for i in 0..p - k {
                row[i] = mix(&row[i], &row[i + 1], half);
            }
        }
    }
    out
}

fn piece(sheet: &Sheet, patch: usize, s: [[f64; 2]; 2], net: Net) -> Piece {
    let f = &sheet.surface.patches()[patch];
    let rect: [Iv; 2] = core::array::from_fn(|k| {
        let end = |x: f64| {
            if x == 0.0 {
                Iv::pt(f.a[k])
            } else if x == 1.0 {
                Iv::pt(f.b[k])
            } else {
                Iv::pt(f.a[k]) + (Iv::pt(f.b[k]) - Iv::pt(f.a[k])) * Iv::pt(x)
            }
        };
        let (a, b) = (end(s[k][0]), end(s[k][1]));
        Iv::new(a.lo().max(f.a[k]), b.hi().min(f.b[k]))
    });
    let width: [Iv; 2] = core::array::from_fn(|k| {
        (Iv::pt(f.b[k]) - Iv::pt(f.a[k])) * (Iv::pt(s[k][1]) - Iv::pt(s[k][0]))
    });
    let (p, d, _) = enclose(&net, width, false);
    let n = match f.pole_net() {
        None => cross(&d[0], &d[1]),
        Some(_) => f.local(rect.map(|x| Iv::pt(x.mid()))).m,
    };
    let v = |x: &[Iv; 3]| Vec3::new(x[0].mid(), x[1].mid(), x[2].mid());
    let z = v(&n).normalized().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    let long: [f64; 2] = core::array::from_fn(|k| super::ring::norm(&d[k]).hi() * width[k].hi());
    let longer = usize::from(long[1] > long[0]);
    let x = v(&d[longer]);
    let x = (x - z * x.dot(z)).normalized().unwrap_or_else(|| across(z));
    let axes = [z, x, z.cross(x)];
    let c = v(&p);
    let ext = axes.map(|a| {
        let (a, c) = (point(a), point(c));
        let r = hull(net.c.iter().map(|h| {
            let q: [Iv; 3] = core::array::from_fn(|k| h[k].div(h[3]) - c[k]);
            dot(&q, &a)
        }));
        (r.lo(), r.hi())
    });
    let lean = |[along, x, y]: [Iv; 3]| {
        let flat = (x.mag() * x.mag() + y.mag() * y.mag()).sqrt() / along.lo();
        if along.lo() > 0.0 && flat.is_finite() {
            flat * (1.0 + 1e-14) + 1e-15
        } else {
            f64::INFINITY
        }
    };
    let spread = match f.pole_net() {
        None => lean(axes.map(|a| dot(&n, &point(a)))),
        // Next to a pole a small piece still turns far around it: enclose
        // the normals over shares of the turn.
        Some((axis, high, ..)) => {
            let touches = s[axis][usize::from(high)] == if high { 1.0 } else { 0.0 };
            let around = 1 - axis;
            let count = if touches { 8 } else { 1 };
            let at = |i: usize| {
                if i == count {
                    rect[around].hi()
                } else {
                    rect[around].lo() + rect[around].width() * i as f64 / count as f64
                }
            };
            (0..count).fold(0.0_f64, |most, i| {
                let mut part = rect;
                part[around] = Iv::new(at(i), at(i + 1));
                let n = if touches {
                    turning(f, part, around, &axes)
                } else {
                    framed(f, part, &axes)
                };
                most.max(lean(n))
            })
        }
    };
    let size = ((ext[1].1 - ext[1].0).powi(2)
        + (ext[2].1 - ext[2].0).powi(2)
        + (ext[0].1 - ext[0].0).powi(2))
    .sqrt();
    Piece {
        patch,
        s,
        rect,
        net,
        c,
        axes,
        ext,
        spread,
        size,
        longer,
        kids: None,
    }
}

/// A unit vector normal to `z`.
pub(super) fn across(z: Vec3) -> Vec3 {
    let a = z.to_array().map(f64::abs);
    let e = if a[0] <= a[1] && a[0] <= a[2] {
        Vec3::new(1.0, 0.0, 0.0)
    } else if a[1] <= a[2] {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    (e - z * e.dot(z)).normalized().unwrap_or(e)
}

impl Piece {
    pub(super) fn mid(&self) -> [f64; 2] {
        self.rect.map(Iv::mid)
    }

    /// Certified range of `(x − o) · d` over the piece, `d` about unit.
    pub(super) fn range(&self, o: Vec3, d: Vec3) -> (f64, f64) {
        let away = self.c - o;
        let at = away.dot(d);
        // Rounding of the plain arithmetic here, and the frame's defect.
        let slack = 4e-15 * (away.norm() + self.size + self.c.norm() + o.norm());
        let (mut lo, mut hi) = (at - slack, at + slack);
        for (axis, ext) in self.axes.iter().zip(self.ext) {
            let k = axis.dot(d);
            let (a, b) = (k * ext.0, k * ext.1);
            lo += a.min(b);
            hi += a.max(b);
        }
        (lo, hi)
    }

    /// Whether the normals of two pieces may be parallel somewhere.
    pub(super) fn may_be_parallel(&self, other: &Piece) -> bool {
        // tan of the angle between the axes against tan of the sum.
        let (n, m) = (self.axes[0], other.axes[0]);
        let (s, c) = (n.cross(m).norm(), n.dot(m).abs());
        let (a, b) = (self.spread, other.spread);
        if !(a.is_finite() && b.is_finite()) || a * b >= 1.0 {
            return true;
        }
        s * (1.0 - a * b) <= c * (a + b) * (1.0 + 1e-12) + 1e-14
    }

    /// Whether the pieces are certified farther apart than `margin`.
    pub(super) fn apart(&self, other: &Piece, margin: f64) -> bool {
        let o = (self.c + other.c) * 0.5;
        let split = |d: Vec3| {
            let (a, b) = (self.range(o, d), other.range(o, d));
            a.0 - b.1 > margin || b.0 - a.1 > margin
        };
        if self.axes.iter().chain(&other.axes).copied().any(split) {
            return true;
        }
        if let Some(d) = self.axes[0].cross(other.axes[0]).normalized()
            && split(d)
        {
            return true;
        }
        (other.c - self.c).normalized().is_some_and(split)
    }
}
