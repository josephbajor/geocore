//! Analytic surfaces as implicit functions and as fibered hosts.
//!
//! A *host* is a surface swept by a one-parameter family of simple fibers
//! indexed by an angle `u`: the straight rulings of a cylinder
//! (`A(u) + sZ`) or a cone (`K + sD(u)`), or the minor circles of a torus.
//! Restricted to one fiber, the equation of a *cutter* (plane, cylinder,
//! cone or sphere for line fibers; plane or sphere for torus fibers) is
//!
//! * a quadratic `a s² + b s + c = 0` on a line fiber, which the projective
//!   substitution `s = L tan(ψ/2)` turns into
//! * `p cos ψ + q sin ψ = w` with `p = c − aL²`, `q = bL`, `w = −(c + aL²)`,
//!   the form a plane or a sphere takes directly on a circle fiber.
//!
//! So every supported pair becomes one curve `F(u, ψ) = 0` on the torus of
//! fiber angles, whose two fiber solutions are
//! `(cos ψ, sin ψ) = (pw − σq, qw + σp) / (p² + q²)` with
//! `σ = ±√D`, `D = p² + q² − w²` — a trigonometric polynomial in `u`.
//! The escape `ψ = π` is the point at infinity of a line fiber.

use kcore::math;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use super::num::{Iv, JV, Jet, Num, jcross, jdot, jvec};
use super::trig::{Harmonics, Trig};
use crate::brep::BrepSurface;

/// One analytic surface in world coordinates, in implicit form.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Quad {
    /// `n·(x − o) = 0`.
    Plane {
        /// A point.
        o: [f64; 3],
        /// Unit normal (natural orientation).
        n: [f64; 3],
    },
    /// `|y|² − (y·w)² = r²`, `y = x − o`.
    Cyl {
        /// A point of the axis.
        o: [f64; 3],
        /// Unit axis.
        w: [f64; 3],
        /// Radius.
        r: f64,
    },
    /// `cos²β |y|² = (y·w)²`, `y = x − k` (both nappes).
    Cone {
        /// Apex.
        k: [f64; 3],
        /// Unit axis.
        w: [f64; 3],
        /// `sin β`.
        sb: f64,
        /// `cos β`.
        cb: f64,
    },
    /// `|y| = r`, `y = x − c`.
    Sphere {
        /// Center.
        c: [f64; 3],
        /// Radius.
        r: f64,
    },
    /// `(ρ − R)² + h² = r²` about the axis `(o, w)`.
    Torus {
        /// Center.
        o: [f64; 3],
        /// Unit axis.
        w: [f64; 3],
        /// Major radius.
        big: f64,
        /// Minor radius.
        small: f64,
    },
}

/// The class of a surface, for error reporting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SurfaceClass {
    /// Plane.
    Plane,
    /// Cylinder.
    Cylinder,
    /// Cone.
    Cone,
    /// Sphere.
    Sphere,
    /// Torus.
    Torus,
}

fn arr(v: Vec3) -> [f64; 3] {
    v.to_array()
}

impl Quad {
    /// Implicit form of a neutral-form surface.
    pub fn of(s: &BrepSurface) -> Quad {
        match s {
            BrepSurface::Plane(p) => Quad::Plane {
                o: arr(p.frame().origin()),
                n: arr(p.frame().z()),
            },
            BrepSurface::Cylinder(c) => Quad::Cyl {
                o: arr(c.frame().origin()),
                w: arr(c.frame().z()),
                r: c.radius(),
            },
            BrepSurface::Cone(c) => {
                let (sb, cb) = math::sincos(c.half_angle());
                Quad::Cone {
                    k: arr(c.apex()),
                    w: arr(c.frame().z()),
                    sb,
                    cb,
                }
            }
            BrepSurface::Sphere(s) => Quad::Sphere {
                c: arr(s.frame().origin()),
                r: s.radius(),
            },
            BrepSurface::Torus(t) => Quad::Torus {
                o: arr(t.frame().origin()),
                w: arr(t.frame().z()),
                big: t.major_radius(),
                small: t.minor_radius(),
            },
            // No implicit form: a plane nowhere, which `finite_surface`
            // refuses.
            BrepSurface::Spline(_) => Quad::Plane {
                o: [f64::NAN; 3],
                n: [f64::NAN; 3],
            },
        }
    }

    /// Surface class.
    pub fn class(&self) -> SurfaceClass {
        match self {
            Quad::Plane { .. } => SurfaceClass::Plane,
            Quad::Cyl { .. } => SurfaceClass::Cylinder,
            Quad::Cone { .. } => SurfaceClass::Cone,
            Quad::Sphere { .. } => SurfaceClass::Sphere,
            Quad::Torus { .. } => SurfaceClass::Torus,
        }
    }

    /// The reference point (`o`, apex or center).
    pub fn point(&self) -> [f64; 3] {
        match *self {
            Quad::Plane { o, .. } | Quad::Cyl { o, .. } | Quad::Torus { o, .. } => o,
            Quad::Cone { k, .. } => k,
            Quad::Sphere { c, .. } => c,
        }
    }

    /// The axis direction of a surface of revolution with a fixed axis
    /// (the normal for a plane), `None` for a sphere.
    pub fn axis(&self) -> Option<[f64; 3]> {
        match *self {
            Quad::Plane { n, .. } => Some(n),
            Quad::Cyl { w, .. } | Quad::Cone { w, .. } | Quad::Torus { w, .. } => Some(w),
            Quad::Sphere { .. } => None,
        }
    }

    /// A characteristic size (radius) of the surface, zero for a plane.
    pub fn size(&self) -> f64 {
        match *self {
            Quad::Plane { .. } | Quad::Cone { .. } => 0.0,
            Quad::Cyl { r, .. } | Quad::Sphere { r, .. } => r,
            Quad::Torus { big, small, .. } => big + small,
        }
    }

    /// Value of the polynomial implicit function (quadrics and planes;
    /// the torus is not used as a cutter) at a jet point.
    pub fn poly<T: Num, const N: usize>(&self, x: &JV<T, N>) -> Jet<T, N> {
        match *self {
            Quad::Plane { o, n } => {
                let y = sub_c(x, o);
                jdot(&y, &jvec(n))
            }
            Quad::Cyl { o, w, r } => {
                let y = sub_c(x, o);
                let h = jdot(&y, &jvec(w));
                jdot(&y, &y) - h.sq() - Jet::f(r * r)
            }
            Quad::Cone { k, w, cb, .. } => {
                let y = sub_c(x, k);
                let h = jdot(&y, &jvec(w));
                jdot(&y, &y).scale(cb * cb) - h.sq()
            }
            Quad::Sphere { c, r } => {
                let y = sub_c(x, c);
                jdot(&y, &y) - Jet::f(r * r)
            }
            Quad::Torus { o, w, big, small } => {
                // (|y|² + R² − r²)² − 4R²(|y|² − h²).
                let y = sub_c(x, o);
                let h = jdot(&y, &jvec(w));
                let y2 = jdot(&y, &y);
                let t = y2.add_s(T::cst(big * big - small * small));
                t.sq() - (y2 - h.sq()).scale(4.0 * big * big)
            }
        }
    }

    /// Signed Euclidean distance (positive on the natural-normal side), at
    /// a jet point; exact for planes, cylinders, spheres and tori, and for
    /// cones measured to the nearest generator of the nearer nappe.
    pub fn dist<T: Num, const N: usize>(&self, x: &JV<T, N>) -> Jet<T, N> {
        match *self {
            Quad::Plane { .. } => self.poly(x),
            Quad::Cyl { o, w, r } => radial(&sub_c(x, o), w).add_s(T::cst(-r)),
            Quad::Cone { k, w, sb, cb } => {
                let y = sub_c(x, k);
                let h = jdot(&y, &jvec(w));
                let rho = radial(&y, w);
                // |h|; an enclosure of h that straddles the apex plane goes
                // through √(h²), whose derivative enclosure is unbounded:
                // sound across the kink, and refined by subdivision.
                let ah = if h.v().straddles_zero() {
                    h.sq().sqrt()
                } else if h.v().mid() < 0.0 {
                    -h
                } else {
                    h
                };
                rho.scale(cb) - ah.scale(sb)
            }
            Quad::Sphere { c, r } => {
                let y = sub_c(x, c);
                jdot(&y, &y).sqrt().add_s(T::cst(-r))
            }
            Quad::Torus { o, w, big, small } => {
                let y = sub_c(x, o);
                let h = jdot(&y, &jvec(w));
                let rho = radial(&y, w);
                (rho.add_s(T::cst(-big)).sq() + h.sq())
                    .sqrt()
                    .add_s(T::cst(-small))
            }
        }
    }

    /// Certified signed distance enclosure at a stored point.
    pub fn dist_iv(&self, p: [f64; 3]) -> Iv {
        let x: JV<Iv, 1> = jvec(p);
        self.dist(&x).v()
    }

    /// Natural unit normal at a point (`None` where undefined: cone apex,
    /// cylinder/torus axis, sphere center).
    pub fn normal(&self, p: [f64; 3]) -> Option<Vec3> {
        let x: JV<f64, 2> = [Jet::var(p[0]), Jet::cst(p[1]), Jet::cst(p[2])];
        let gx = self.dist(&x).c[1];
        let y: JV<f64, 2> = [Jet::cst(p[0]), Jet::var(p[1]), Jet::cst(p[2])];
        let gy = self.dist(&y).c[1];
        let z: JV<f64, 2> = [Jet::cst(p[0]), Jet::cst(p[1]), Jet::var(p[2])];
        let gz = self.dist(&z).c[1];
        let g = Vec3::new(gx, gy, gz);
        if !(g.x.is_finite() && g.y.is_finite() && g.z.is_finite()) {
            return None;
        }
        g.normalized()
    }

    /// Gradient of the signed distance at a jet point (the unit natural
    /// normal), as jets.
    pub fn grad_jet<T: Num, const N: usize>(&self, x: &JV<T, N>) -> JV<T, N> {
        match *self {
            Quad::Plane { n, .. } => jvec(n),
            Quad::Cyl { o, w, .. } => {
                let y = sub_c(x, o);
                let h = jdot(&y, &jvec(w));
                let perp = sub_j(&y, &scale_v(&jvec(w), h));
                normalize(&perp)
            }
            Quad::Sphere { c, .. } => normalize(&sub_c(x, c)),
            Quad::Cone { k, w, sb, cb } => {
                let y = sub_c(x, k);
                let wj = jvec(w);
                let h = jdot(&y, &wj);
                let e = normalize(&sub_j(&y, &scale_v(&wj, h)));
                let sg = if h.v().mid() < 0.0 { -sb } else { sb };
                [
                    e[0].scale(cb) - wj[0].scale(sg),
                    e[1].scale(cb) - wj[1].scale(sg),
                    e[2].scale(cb) - wj[2].scale(sg),
                ]
            }
            Quad::Torus { o, w, big, .. } => {
                let y = sub_c(x, o);
                let wj = jvec(w);
                let h = jdot(&y, &wj);
                let e = normalize(&sub_j(&y, &scale_v(&wj, h)));
                // Offset from the spine point R·e.
                let d = sub_j(&y, &scale_v(&e, Jet::f(big)));
                normalize(&d)
            }
        }
    }
}

/// Distance `|y × w|` from the axis along the unit vector `w`. From the
/// cross product and not from `|y|² − (y·w)²`, whose rounding grows with the
/// square of the distance along the axis.
fn radial<T: Num, const N: usize>(y: &JV<T, N>, w: [f64; 3]) -> Jet<T, N> {
    let across = jcross(y, &jvec(w));
    jdot(&across, &across).sqrt()
}

/// `x − c` for a jet vector and a constant.
pub fn sub_c<T: Num, const N: usize>(x: &JV<T, N>, c: [f64; 3]) -> JV<T, N> {
    [
        x[0].add_s(T::cst(-c[0])),
        x[1].add_s(T::cst(-c[1])),
        x[2].add_s(T::cst(-c[2])),
    ]
}

/// Difference of jet vectors.
pub fn sub_j<T: Num, const N: usize>(a: &JV<T, N>, b: &JV<T, N>) -> JV<T, N> {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Sum of jet vectors.
pub fn add_j<T: Num, const N: usize>(a: &JV<T, N>, b: &JV<T, N>) -> JV<T, N> {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// Jet vector times a jet scalar.
pub fn scale_v<T: Num, const N: usize>(a: &JV<T, N>, k: Jet<T, N>) -> JV<T, N> {
    [a[0] * k, a[1] * k, a[2] * k]
}

/// Normalized jet vector.
pub fn normalize<T: Num, const N: usize>(a: &JV<T, N>) -> JV<T, N> {
    let n = jdot(a, a).sqrt();
    [a[0].div(n), a[1].div(n), a[2].div(n)]
}

/// The fiber structure of a host surface, in world coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Fibers {
    /// Rulings `A(u) + s D(u)`, `A = O + r e(u)`, `D = Z` (cylinder) or
    /// `A = K`, `D = sin α e(u) + cos α Z` (cone); `e(u) = cos u X + sin u Y`.
    Lines {
        /// Frame (`O` = axis point or apex, axes `X, Y, Z`).
        frame: Frame,
        /// Base radius (cylinder) or zero (cone).
        r: f64,
        /// `(sin α, cos α)` for a cone, `(0, 1)` for a cylinder.
        sc: (f64, f64),
        /// Projective scale `L` (a length).
        l: f64,
    },
    /// Minor circles `C(u) + r(cos ψ e(u) + sin ψ Z)`, `C = O + R e(u)`.
    Circles {
        /// Frame (`O` = center).
        frame: Frame,
        /// Major radius.
        big: f64,
        /// Minor radius.
        small: f64,
    },
}

/// Fiber coefficients as trigonometric polynomials in `u`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Coeffs<T> {
    /// `p` of `p cos ψ + q sin ψ = w`.
    pub p: Trig<T>,
    /// `q`.
    pub q: Trig<T>,
    /// `w`.
    pub w: Trig<T>,
    /// `D = p² + q² − w²`.
    pub d: Trig<T>,
    /// Line fibers: `(a, b, c)` of `a s² + b s + c`.
    pub abc: Option<[Trig<T>; 3]>,
}

fn tv<T: Num>(v: Vec3) -> [T; 3] {
    [T::cst(v.x), T::cst(v.y), T::cst(v.z)]
}

fn dot3<T: Num>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3<T: Num>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn lin<T: Num>(a: [T; 3], k: T, b: [T; 3]) -> [T; 3] {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}

/// `p − q` for stored points, in `T`.
fn diff<T: Num>(p: [f64; 3], q: [f64; 3]) -> [T; 3] {
    [
        T::cst(p[0]) - T::cst(q[0]),
        T::cst(p[1]) - T::cst(q[1]),
        T::cst(p[2]) - T::cst(q[2]),
    ]
}

impl Fibers {
    /// Host frame.
    pub fn frame(&self) -> &Frame {
        match self {
            Fibers::Lines { frame, .. } | Fibers::Circles { frame, .. } => frame,
        }
    }

    /// Point of a circle fiber at tube angle `psi` (the frame origin for
    /// line fibers).
    pub fn circle_point(&self, u: f64, psi: f64) -> Point3 {
        let Fibers::Circles { frame, big, small } = *self else {
            return self.frame().origin();
        };
        let ((su, cu), (sp, cp)) = (math::sincos(u), math::sincos(psi));
        let e = frame.x() * cu + frame.y() * su;
        frame.origin() + e * (big + small * cp) + frame.z() * (small * sp)
    }

    /// Whether the fibers are lines.
    pub fn is_lines(&self) -> bool {
        matches!(self, Fibers::Lines { .. })
    }

    /// Whether the fibers are the rulings of a cone (through its apex).
    pub fn is_cone(&self) -> bool {
        matches!(self, Fibers::Lines { r, .. } if *r == 0.0)
    }

    /// Base point and direction of the line fiber at `(cos u, sin u)`, as
    /// offsets from `refp` (the cutter's reference point) for conditioning.
    fn line_at<T: Num>(&self, c: T, s: T, refp: [f64; 3]) -> ([T; 3], [T; 3]) {
        let Fibers::Lines {
            frame,
            r,
            sc: (sa, ca),
            ..
        } = *self
        else {
            unreachable!("line_at on circle fibers")
        };
        let x = tv::<T>(frame.x());
        let y = tv::<T>(frame.y());
        let z = tv::<T>(frame.z());
        let e = [
            x[0] * c + y[0] * s,
            x[1] * c + y[1] * s,
            x[2] * c + y[2] * s,
        ];
        let a0 = diff::<T>(arr(frame.origin()), refp);
        let a = lin(a0, T::cst(r), e);
        let d = if r > 0.0 {
            z
        } else {
            [
                e[0].scale(sa) + z[0].scale(ca),
                e[1].scale(sa) + z[1].scale(ca),
                e[2].scale(sa) + z[2].scale(ca),
            ]
        };
        (a, d)
    }

    /// Fiber coefficients against a cutter (plane, cylinder, cone or sphere
    /// for line fibers; plane or sphere for circle fibers).
    pub fn coeffs<T: Num>(&self, cut: &Quad) -> Coeffs<T> {
        let refp = cut.point();
        match *self {
            Fibers::Lines { l, .. } => {
                let mut abc = [Trig::zero(), Trig::zero(), Trig::zero()];
                for (i, t) in abc.iter_mut().enumerate() {
                    *t = Trig::from_samples(|c, s| {
                        let (y0, d) = self.line_at::<T>(c, s, refp);
                        fiber_abc(cut, y0, d)[i]
                    });
                }
                let ll = T::cst(l * l);
                let [a, b, c] = abc;
                let p = c.map2(&a, |c, a| c - a * ll);
                let q = b.map2(&b, |b, _| b.scale(l));
                let w = c.map2(&a, |c, a| -(c + a * ll));
                let d = Trig::from_samples(|cu, su| {
                    let (y0, dd) = self.line_at::<T>(cu, su, refp);
                    let [a, b, c] = fiber_abc(cut, y0, dd);
                    (b * b - (a * c).scale(4.0)) * ll
                });
                Coeffs {
                    p,
                    q,
                    w,
                    d,
                    abc: Some(abc),
                }
            }
            Fibers::Circles { .. } => {
                let mut pqw = [Trig::zero(), Trig::zero(), Trig::zero()];
                for (i, t) in pqw.iter_mut().enumerate() {
                    *t = Trig::from_samples(|c, s| self.circle_pqw::<T>(cut, c, s)[i]);
                }
                let d = Trig::from_samples(|c, s| {
                    let [p, q, w] = self.circle_pqw::<T>(cut, c, s);
                    p * p + q * q - w * w
                });
                let [p, q, w] = pqw;
                Coeffs {
                    p,
                    q,
                    w,
                    d,
                    abc: None,
                }
            }
        }
    }

    fn circle_pqw<T: Num>(&self, cut: &Quad, c: T, s: T) -> [T; 3] {
        let Fibers::Circles {
            frame, big, small, ..
        } = *self
        else {
            unreachable!("circle_pqw on line fibers")
        };
        let x = tv::<T>(frame.x());
        let y = tv::<T>(frame.y());
        let z = tv::<T>(frame.z());
        let e1 = [
            x[0] * c + y[0] * s,
            x[1] * c + y[1] * s,
            x[2] * c + y[2] * s,
        ];
        let r = T::cst(small);
        match *cut {
            Quad::Plane { o, n } => {
                let nt = [T::cst(n[0]), T::cst(n[1]), T::cst(n[2])];
                // C − o = (O − o) + R e1.
                let co = lin(diff::<T>(arr(frame.origin()), o), T::cst(big), e1);
                [r * dot3(nt, e1), r * dot3(nt, z), -dot3(nt, co)]
            }
            Quad::Sphere { c: ctr, r: rho } => {
                let y0 = lin(diff::<T>(arr(frame.origin()), ctr), T::cst(big), e1);
                [
                    (r * dot3(y0, e1)).scale(2.0),
                    (r * dot3(y0, z)).scale(2.0),
                    T::cst(rho * rho) - dot3(y0, y0) - r * r,
                ]
            }
            _ => [T::cst(0.0), T::cst(0.0), T::cst(0.0)],
        }
    }

    /// World point of the fiber solution at `u` with signed root `σ`.
    pub fn point<T: Num, const N: usize>(
        &self,
        cf: &Coeffs<T>,
        u: Jet<T, N>,
        sigma: Jet<T, N>,
    ) -> JV<T, N> {
        self.point_on(cf, u, &Harmonics::of(u), sigma)
    }

    /// [`Self::point`] where the harmonics `h` of `u` are known.
    pub fn point_on<T: Num, const N: usize>(
        &self,
        cf: &Coeffs<T>,
        u: Jet<T, N>,
        h: &Harmonics<T, N>,
        sigma: Jet<T, N>,
    ) -> JV<T, N> {
        let p = cf.p.on(h);
        let q = cf.q.on(h);
        let w = cf.w.on(h);
        let nc = p * w - sigma * q;
        let ns = q * w + sigma * p;
        let (su, cu) = u.sincos();
        match *self {
            Fibers::Lines {
                frame,
                r,
                sc: (sa, ca),
                l,
            } => {
                let den = p.sq() + q.sq();
                let s = if nc.v().mid() >= 0.0 {
                    ns.div(den + nc).scale(l)
                } else {
                    (den - nc).div(ns).scale(l)
                };
                self.ruling_point(&frame, r, sa, ca, cu, su, s)
            }
            Fibers::Circles {
                frame, big, small, ..
            } => {
                // Equals `(nc, ns) / (p² + q²)` when σ² = p² + q² − w²; dividing
                // by the norm instead keeps the point on the torus under
                // rounding in σ.
                let norm = (nc.sq() + ns.sq()).sqrt();
                let cp = nc.div(norm);
                let sp = ns.div(norm);
                let rad = cp.scale(small).add_s(T::cst(big));
                let ax = sp.scale(small);
                let o = arr(frame.origin());
                let (x, y, z) = (arr(frame.x()), arr(frame.y()), arr(frame.z()));
                let mut out = [Jet::f(o[0]), Jet::f(o[1]), Jet::f(o[2])];
                for i in 0..3 {
                    let e = cu.scale(x[i]) + su.scale(y[i]);
                    out[i] = out[i] + rad * e + ax.scale(z[i]);
                }
                out
            }
        }
    }

    /// World point `A(u) + s D(u)` of a line fiber.
    #[allow(clippy::too_many_arguments)]
    pub fn ruling_point<T: Num, const N: usize>(
        &self,
        frame: &Frame,
        r: f64,
        sa: f64,
        ca: f64,
        cu: Jet<T, N>,
        su: Jet<T, N>,
        s: Jet<T, N>,
    ) -> JV<T, N> {
        let o = arr(frame.origin());
        let (x, y, z) = (arr(frame.x()), arr(frame.y()), arr(frame.z()));
        let mut out = [Jet::f(o[0]), Jet::f(o[1]), Jet::f(o[2])];
        for i in 0..3 {
            let e = cu.scale(x[i]) + su.scale(y[i]);
            if r > 0.0 {
                out[i] = out[i] + e.scale(r) + s.scale(z[i]);
            } else {
                out[i] = out[i] + s * (e.scale(sa) + Jet::f(z[i] * ca));
            }
        }
        out
    }

    /// World point of a line fiber at an explicit fiber coordinate `s`.
    pub fn line_point<T: Num, const N: usize>(&self, u: Jet<T, N>, s: Jet<T, N>) -> JV<T, N> {
        let Fibers::Lines {
            frame,
            r,
            sc: (sa, ca),
            ..
        } = *self
        else {
            unreachable!("line_point on circle fibers")
        };
        let (su, cu) = u.sincos();
        self.ruling_point(&frame, r, sa, ca, cu, su, s)
    }

    /// Fiber coordinate on the host of a world point: `(u, s)` for lines,
    /// `(u, ψ)` for circles.
    pub fn chart(&self, p: Point3) -> (f64, f64) {
        let f = self.frame();
        let l = f.to_local(p);
        let u = math::atan2(l.y, l.x);
        match *self {
            Fibers::Lines {
                r, sc: (sa, ca), ..
            } => {
                if r > 0.0 {
                    (u, l.z)
                } else {
                    let rho = (l.x * l.x + l.y * l.y).sqrt();
                    // Point = s(sin α e + cos α Z): s from the projection.
                    (u, rho * sa + l.z * ca)
                }
            }
            Fibers::Circles { big, .. } => {
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                (u, math::atan2(l.z, rho - big))
            }
        }
    }
}

/// `(a, b, c)` of the cutter equation along `y0 + s d` (`y0` relative to
/// the cutter's reference point).
fn fiber_abc<T: Num>(cut: &Quad, y0: [T; 3], d: [T; 3]) -> [T; 3] {
    match *cut {
        Quad::Plane { n, .. } => {
            let nt = [T::cst(n[0]), T::cst(n[1]), T::cst(n[2])];
            [T::cst(0.0), dot3(nt, d), dot3(nt, y0)]
        }
        Quad::Cyl { w, r, .. } => {
            // Q = |y × w|² − r² (cross products avoid the cancellation of
            // |y|² − (y·w)² for nearly axial vectors).
            let wt = [T::cst(w[0]), T::cst(w[1]), T::cst(w[2])];
            let dx = cross3(d, wt);
            let yx = cross3(y0, wt);
            [
                dot3(dx, dx),
                dot3(yx, dx).scale(2.0),
                dot3(yx, yx) - T::cst(r * r),
            ]
        }
        Quad::Cone { w, sb, cb, .. } => {
            // Q = cos²β |y × w|² − sin²β (y·w)².
            let wt = [T::cst(w[0]), T::cst(w[1]), T::cst(w[2])];
            let (c2, s2) = (T::cst(cb * cb), T::cst(sb * sb));
            let dx = cross3(d, wt);
            let yx = cross3(y0, wt);
            let dw = dot3(d, wt);
            let yw = dot3(y0, wt);
            [
                c2 * dot3(dx, dx) - s2 * dw * dw,
                (c2 * dot3(yx, dx) - s2 * yw * dw).scale(2.0),
                c2 * dot3(yx, yx) - s2 * yw * yw,
            ]
        }
        Quad::Sphere { r, .. } => [
            dot3(d, d),
            dot3(y0, d).scale(2.0),
            dot3(y0, y0) - T::cst(r * r),
        ],
        Quad::Torus { .. } => [T::cst(0.0), T::cst(0.0), T::cst(0.0)],
    }
}

/// `|∇Q|` of the polynomial implicit function of a quadric cutter at an
/// interval point (the factor converting its values into distances).
pub fn grad_scale(cut: &Quad, x: [Iv; 3]) -> Iv {
    let xs: JV<Iv, 1> = [Jet::cst(x[0]), Jet::cst(x[1]), Jet::cst(x[2])];
    match *cut {
        Quad::Plane { .. } => Iv::pt(1.0),
        Quad::Cyl { r, .. } => Iv::pt(2.0 * r),
        Quad::Sphere { r, .. } => Iv::pt(2.0 * r),
        Quad::Cone { k, sb, cb, .. } => {
            // |∇Q| = |y| sin 2β on the cone.
            let y = sub_c(&xs, k);
            jdot(&y, &y).sqrt().v() * Iv::pt(2.0 * sb * cb)
        }
        Quad::Torus { .. } => Iv::WHOLE,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_distances_match_closed_forms() {
        let cone = Quad::Cone {
            k: [0.0, 0.0, 0.0],
            w: [0.0, 0.0, 1.0],
            sb: math::sin(0.5),
            cb: math::cos(0.5),
        };
        // Point at radius 2 and height 1: distance to the generator.
        let x: JV<f64, 1> = jvec([2.0, 0.0, 1.0]);
        let expect = 2.0 * math::cos(0.5) - math::sin(0.5);
        assert!((cone.dist(&x).v() - expect).abs() < 1e-15);
        let torus = Quad::Torus {
            o: [0.0, 0.0, 0.0],
            w: [0.0, 0.0, 1.0],
            big: 2.0,
            small: 0.5,
        };
        let x: JV<f64, 1> = jvec([3.0, 0.0, 0.0]);
        assert!((torus.dist(&x).v() - 0.5).abs() < 1e-15);
        let n = torus.normal([2.0, 0.0, 0.5]).unwrap();
        assert!((n - Vec3::new(0.0, 0.0, 1.0)).norm() < 1e-14);
        let n = cone.normal([1.0, 0.0, -2.0]).unwrap();
        // Lower nappe: away from the axis is (cos β, 0, +sin β).
        assert!((n - Vec3::new(math::cos(0.5), 0.0, math::sin(0.5))).norm() < 1e-14);
    }
}
