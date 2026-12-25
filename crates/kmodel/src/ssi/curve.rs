//! The intersection-curve value: one connected component of the meeting of
//! two analytic surfaces, with an explicit smooth parametrization.
//!
//! The component lives on the host's fiber torus `F(u, ψ) = 0` (see
//! [`super::fiber`]). Its parameter `ζ` is one of
//!
//! * **winding** (`Branch::Root`): `ζ = u`, `σ(u) = ±Π_j 2 sin((u − u_j)/2) · √G(u)`
//!   where `u_j` are certified tangency nodes and `G = D / Π 2(1 − cos(u − u_j))`
//!   is the deflated discriminant (a trigonometric polynomial, positive). With
//!   no node this is `σ = ±√D`; an odd number of nodes makes the curve close
//!   only after `4π` (Viviani's curve);
//! * **loop** (`Branch::Loop`): a component over `[u₀, u₁]` where `D ≥ 0`,
//!   `u = m + h sin θ`, `ζ = θ`, and
//!   `σ = cos θ · Π_j 2 sin(h(z − z_j)/2) · √(H(u) (h²/2) sinc(h(1+z)/2) sinc(h(1−z)/2))`
//!   with `z = sin θ` and `H = D / ((cos(u − m) − cos h) Π_j 2(1 − cos(u − u_j)))`.
//!   The two square-root branches of `D` become one analytic periodic
//!   function: the turning points `θ = ±π/2` are regular points;
//! * **graph** (`Branch::Graph`): the fiber equation has a known root (at
//!   infinity for a plane cutter or an asymptotic ruling, at the cone apex
//!   when the apex lies on the cutter), the other is `s = num(u)/den(u)`,
//!   `ζ = u`.
//!
//! The public parameter is `t` with `ζ = dir · t + off`; the domain is a
//! period `[0, P)` (closed component) or an open interval (a component that
//! runs to infinity along a line fiber: hyperbola and parabola branches).

use core::f64::consts::TAU;

use kgeom::aabb::Aabb3;
use kgeom::curve::{Curve, CurveDerivs};
use kgeom::param::ParamRange;
use kgeom::vec::{Point3, Vec3};

use super::fiber::{Coeffs, Fibers, Quad};
use super::num::{Iv, JV, Jet, Num};
use super::trig::{Harmonics, Trig, deflate_roots};
use crate::brep::BrepSurface;

/// Up to four tangency nodes (parameters `u_j` of double roots of `D`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nodes {
    /// Number of nodes in use.
    pub n: usize,
    /// Node parameters (host angle `u`).
    pub u: [f64; 4],
}

impl Nodes {
    /// No node.
    pub const NONE: Nodes = Nodes { n: 0, u: [0.0; 4] };

    /// The nodes in use.
    pub fn list(&self) -> &[f64] {
        &self.u[..self.n]
    }

    /// From a slice (at most four entries are kept).
    pub fn of(v: &[f64]) -> Nodes {
        let mut u = [0.0; 4];
        let n = v.len().min(4);
        u[..n].copy_from_slice(&v[..n]);
        Nodes { n, u }
    }
}

/// Which root of a line-fiber quadratic is known (and dropped).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Known {
    /// `a ≡ 0`: the root at infinity; `s = −c / b`.
    Infinity,
    /// `c ≡ 0` (cone apex on the cutter): the root `s = 0`; `s = −b / a`.
    Apex,
}

/// The algebraic branch a component follows on the fiber torus.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Branch {
    /// Winding curve `ζ = u` with signed root `sign · Π 2 sin((u−u_j)/2) √G`.
    Root {
        /// `±1`.
        sign: f64,
        /// Tangency nodes on the curve.
        nodes: Nodes,
    },
    /// Loop over `[u0, u1]` parametrized by `θ`, `u = m + h sin θ`.
    Loop {
        /// Simple root where `D` becomes positive.
        u0: f64,
        /// Next simple root, `u0 < u1 < u0 + 2π`.
        u1: f64,
        /// Tangency nodes inside `(u0, u1)`.
        nodes: Nodes,
    },
    /// Explicit fiber root `s = num(u) / den(u)` on a line fiber.
    Graph {
        /// The dropped known root.
        known: Known,
    },
}

/// Parameter domain of a component in the public parameter `t`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Domain {
    /// Closed component: `t ∈ [0, period)`, periodic.
    Periodic {
        /// Period.
        period: f64,
    },
    /// Open component running to infinity at both ends: `t ∈ (lo, hi)`.
    Open {
        /// Lower end (excluded).
        lo: f64,
        /// Upper end (excluded).
        hi: f64,
    },
}

/// One connected component of the intersection of two analytic surfaces
/// that is not a line, circle or ellipse (or is one that arose on a
/// tangency structure and was not reduced).
///
/// A plain value: two carrier surfaces, the host fibration, the branch and
/// the parameter map. Evaluation is explicit and deterministic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SsiCurve {
    pub(crate) host: BrepSurface,
    pub(crate) cutter: BrepSurface,
    pub(crate) fibers: Fibers,
    pub(crate) branch: Branch,
    /// `ζ = dir · t + off`.
    pub(crate) dir: f64,
    pub(crate) off: f64,
    pub(crate) domain: Domain,
    /// Whether `host` is the first operand of the orientation reference:
    /// `dP/dt` has the direction of `n_first × n_second`.
    pub(crate) host_first: bool,
}

/// Derived coefficients of a curve, computed once for repeated evaluation.
#[derive(Debug, Clone)]
pub struct Prepared {
    pub(crate) curve: SsiCurve,
    pub(crate) cut: Quad,
    pub(crate) cf: Coeffs<f64>,
    /// Deflated discriminant (`G` or `H`), or `num` for a graph.
    pub(crate) g: Trig<f64>,
    /// `den` for a graph.
    pub(crate) den: Trig<f64>,
}

fn lift<T: Num>(p: &Trig<f64>) -> Trig<T> {
    let mut c = [T::cst(0.0); super::trig::NC];
    for (x, y) in c.iter_mut().zip(p.c) {
        *x = T::cst(y);
    }
    Trig { c }
}

fn lift_cf<T: Num>(cf: &Coeffs<f64>) -> Coeffs<T> {
    Coeffs {
        p: lift(&cf.p),
        q: lift(&cf.q),
        w: lift(&cf.w),
        d: lift(&cf.d),
        abc: cf.abc.as_ref().map(|[a, b, c]| [lift(a), lift(b), lift(c)]),
    }
}

/// `sin x / x` as a fixed polynomial (|x| ≤ π here; truncation below 1e-40).
pub(crate) fn sinc<T: Num, const N: usize>(x: Jet<T, N>) -> Jet<T, N> {
    let x2 = x.sq();
    // Horner over Σ (−1)^j x^{2j} / (2j+1)!, j = 0..=25.
    let mut coef = [0.0f64; 26];
    let mut f = 1.0;
    for (j, c) in coef.iter_mut().enumerate() {
        if j > 0 {
            f /= ((2 * j) * (2 * j + 1)) as f64;
        }
        *c = if j % 2 == 0 { f } else { -f };
    }
    let mut acc = Jet::f(coef[25]);
    for j in (0..25).rev() {
        acc = (acc * x2).add_s(T::cst(coef[j]));
    }
    acc
}

impl SsiCurve {
    /// The two carrier surfaces in orientation order: the curve runs along
    /// `n_first × n_second` (natural normals).
    pub fn surfaces(&self) -> (BrepSurface, BrepSurface) {
        if self.host_first {
            (self.host, self.cutter)
        } else {
            (self.cutter, self.host)
        }
    }

    /// Whether every defining number is finite.
    pub fn is_finite(&self) -> bool {
        let (lo, hi) = match self.domain {
            Domain::Periodic { period } => (0.0, period),
            Domain::Open { lo, hi } => (lo, hi),
        };
        super::finite_surface(&self.host)
            && super::finite_surface(&self.cutter)
            && [self.dir, self.off, lo, hi].iter().all(|x| x.is_finite())
    }

    /// The host surface (the fibered surface the parametrization follows).
    pub fn host(&self) -> BrepSurface {
        self.host
    }

    /// The cutter surface.
    pub fn cutter(&self) -> BrepSurface {
        self.cutter
    }

    /// The branch description.
    pub fn branch(&self) -> Branch {
        self.branch
    }

    /// Parameter domain.
    pub fn domain(&self) -> Domain {
        self.domain
    }

    /// Whether the component is closed (periodic).
    pub fn is_closed(&self) -> bool {
        matches!(self.domain, Domain::Periodic { .. })
    }

    /// Period of a closed component.
    pub fn period(&self) -> Option<f64> {
        match self.domain {
            Domain::Periodic { period } => Some(period),
            Domain::Open { .. } => None,
        }
    }

    /// The same point set traversed in the opposite direction: `t ↦ −t`
    /// (a periodic domain stays `[0, P)` by shifting).
    pub fn reversed(&self) -> SsiCurve {
        let mut c = *self;
        c.dir = -self.dir;
        c.host_first = !self.host_first;
        match self.domain {
            Domain::Periodic { period } => {
                // ζ = −dir·t + off' with ζ(0) unchanged.
                c.off = self.off;
                c.domain = Domain::Periodic { period };
            }
            Domain::Open { lo, hi } => {
                c.domain = Domain::Open { lo: -hi, hi: -lo };
            }
        }
        c
    }

    /// The same curve with its parameter origin moved: the new `t = 0` is
    /// the old `t = dt`.
    pub fn shifted(&self, dt: f64) -> SsiCurve {
        let mut c = *self;
        c.off = self.off + self.dir * dt;
        if let Domain::Open { lo, hi } = self.domain {
            c.domain = Domain::Open {
                lo: lo - dt,
                hi: hi - dt,
            };
        }
        c
    }

    /// Derived coefficients for repeated evaluation.
    pub fn prepare(&self) -> Prepared {
        let cut = Quad::of(&self.cutter);
        let cf = self.fibers.coeffs::<f64>(&cut);
        let (g, den) = match self.branch {
            Branch::Root { nodes, .. } => (deflate_roots(&cf.d, nodes.list(), None), Trig::zero()),
            Branch::Loop { u0, u1, nodes } => (
                deflate_roots(&cf.d, nodes.list(), Some((u0, u1))),
                Trig::zero(),
            ),
            Branch::Graph { known } => {
                let [a, b, c] = cf.abc.unwrap_or([Trig::zero(); 3]);
                match known {
                    Known::Infinity => (c.map2(&c, |x, _| -x), b),
                    Known::Apex => (b.map2(&b, |x, _| -x), a),
                }
            }
        };
        Prepared {
            curve: *self,
            cut,
            cf,
            g,
            den,
        }
    }

    /// Position at `t`.
    pub fn eval(&self, t: f64) -> Point3 {
        self.prepare().eval(t)
    }

    /// Position and derivatives up to `order` (≤ 3).
    pub fn eval_derivs(&self, t: f64, order: usize) -> CurveDerivs {
        self.prepare().derivs(t, order)
    }

    /// Unit tangent at `t`: the normalized cross product of the natural
    /// normals of the two surfaces, oriented with the parametrization.
    pub fn tangent(&self, t: f64) -> Vec3 {
        self.prepare().tangent(t)
    }

    /// Public parameter of `ζ`.
    pub(crate) fn t_of(&self, zeta: f64) -> f64 {
        (zeta - self.off) / self.dir
    }

    /// Natural period of `ζ` for winding and loop branches.
    pub(crate) fn zeta_period(&self) -> f64 {
        match self.branch {
            Branch::Root { nodes, .. } if nodes.n % 2 == 1 => 2.0 * TAU,
            _ => TAU,
        }
    }
}

impl Prepared {
    /// The curve.
    pub fn curve(&self) -> &SsiCurve {
        &self.curve
    }

    /// Point and derivatives at a jet of `ζ`.
    pub(crate) fn point_zeta<T: Num, const N: usize>(&self, zeta: Jet<T, N>) -> JV<T, N> {
        let c = &self.curve;
        match c.branch {
            Branch::Root { sign, nodes } => {
                let cf = lift_cf::<T>(&self.cf);
                let g: Trig<T> = lift(&self.g);
                let h = Harmonics::of(zeta);
                let mut sig = g.on(&h).sqrt().scale(sign);
                for &uj in nodes.list() {
                    let (s, _) = zeta.add_s(T::cst(-uj)).scale(0.5).sincos();
                    sig = sig * s.scale(2.0);
                }
                c.fibers.point_on(&cf, zeta, &h, sig)
            }
            Branch::Loop { u0, u1, nodes } => {
                let cf = lift_cf::<T>(&self.cf);
                let h_poly: Trig<T> = lift(&self.g);
                let (m, h) = (0.5 * (u0 + u1), 0.5 * (u1 - u0));
                let (s, co) = zeta.sincos();
                let u = s.scale(h).add_s(T::cst(m));
                let one = T::cst(1.0);
                let (zp, zm) = if s.v().mid() >= 0.0 {
                    let zp = s.add_s(one);
                    (zp, co.sq().div(zp))
                } else {
                    let zm = (-s).add_s(one);
                    (co.sq().div(zm), zm)
                };
                let harmonics = Harmonics::of(u);
                let k = h_poly.on(&harmonics).scale(0.5 * h * h)
                    * sinc(zp.scale(0.5 * h))
                    * sinc(zm.scale(0.5 * h));
                let mut sig = co * k.sqrt();
                for &uj in nodes.list() {
                    let zj = (uj - m) / h;
                    let (sn, _) = s.add_s(T::cst(-zj)).scale(0.5 * h).sincos();
                    sig = sig * sn.scale(2.0);
                }
                c.fibers.point_on(&cf, u, &harmonics, sig)
            }
            Branch::Graph { .. } => {
                let num: Trig<T> = lift(&self.g);
                let den: Trig<T> = lift(&self.den);
                let h = Harmonics::of(zeta);
                let s = num.on(&h).div(den.on(&h));
                c.fibers.line_point(zeta, s)
            }
        }
    }

    /// Point and derivatives at a jet of `t`.
    pub(crate) fn point_t<T: Num, const N: usize>(&self, t: Jet<T, N>) -> JV<T, N> {
        let z = t.scale(self.curve.dir).add_s(T::cst(self.curve.off));
        self.point_zeta(z)
    }

    /// Position at `t`.
    pub fn eval(&self, t: f64) -> Point3 {
        let p = self.point_t::<f64, 1>(Jet::cst(t));
        Vec3::new(p[0].v(), p[1].v(), p[2].v())
    }

    /// Position and derivatives up to `order` (≤ 3).
    pub fn derivs(&self, t: f64, order: usize) -> CurveDerivs {
        let p = self.point_t::<f64, 4>(Jet::var(t));
        let mut d = CurveDerivs::default();
        for k in 0..=order.min(3) {
            d.d[k] = Vec3::new(p[0].d(k), p[1].d(k), p[2].d(k));
        }
        d
    }

    /// Unit tangent at `t` from the surface normals, oriented with `dP/dt`.
    pub fn tangent(&self, t: f64) -> Vec3 {
        let d = self.derivs(t, 1);
        let p = d.d[0].to_array();
        let host = Quad::of(&self.curve.host);
        let nh = host.normal(p);
        let nc = self.cut.normal(p);
        let along = d.d[1].normalized();
        match (nh, nc) {
            (Some(a), Some(b)) => match a.cross(b).normalized() {
                Some(x) => {
                    if x.dot(d.d[1]) < 0.0 {
                        -x
                    } else {
                        x
                    }
                }
                None => along.unwrap_or_default(),
            },
            _ => along.unwrap_or_default(),
        }
    }

    /// Interval enclosure of the point over a `t` cell, with derivatives up
    /// to order `N − 1` enclosed over the whole cell.
    pub fn enclose<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        self.point_t::<Iv, N>(Jet::var(t))
    }

    /// Value of `f(P(t))` and its `t`-derivatives enclosed over a cell.
    pub fn enclose_fn<const N: usize>(
        &self,
        t: Iv,
        f: &dyn Fn(&JV<Iv, N>) -> Jet<Iv, N>,
    ) -> Jet<Iv, N> {
        f(&self.enclose::<N>(t))
    }

    /// Box enclosing the arc over a `t` cell (outward rounded).
    pub fn cell_box(&self, t: Iv) -> [Iv; 3] {
        let j = self.enclose::<2>(t);
        let m = self.enclose::<1>(Iv::pt(t.mid()));
        let mut out = [Iv::WHOLE; 3];
        for i in 0..3 {
            let direct = j[i].c[0];
            let mv = m[i].c[0] + j[i].c[1] * (t - Iv::pt(t.mid()));
            out[i] = direct.meet(mv).unwrap_or(direct);
        }
        out
    }
}

impl Curve for SsiCurve {
    fn as_any(&self) -> &dyn core::any::Any {
        self
    }

    fn eval_derivs(&self, t: f64, order: usize) -> CurveDerivs {
        SsiCurve::eval_derivs(self, t, order)
    }

    fn param_range(&self) -> ParamRange {
        match self.domain {
            Domain::Periodic { period } => ParamRange::new(0.0, period),
            Domain::Open { lo, hi } => ParamRange::new(lo, hi),
        }
    }

    fn periodicity(&self) -> Option<f64> {
        self.period()
    }

    fn bounding_box(&self, range: ParamRange) -> Aabb3 {
        match super::query::arc_box(self, range.lo, range.hi) {
            Ok(b) => b,
            Err(_) => Aabb3::empty(),
        }
    }
}

/// Normalize an angle into `[base, base + period)`.
pub(crate) fn wrap(x: f64, base: f64, period: f64) -> f64 {
    let mut y = (x - base) % period;
    if y < 0.0 {
        y += period;
    }
    base + y
}

/// `asin` from the deterministic `atan2`.
pub(crate) fn asin(x: f64) -> f64 {
    let x = x.clamp(-1.0, 1.0);
    kcore::math::atan2(x, ((1.0 - x) * (1.0 + x)).sqrt())
}
