//! Internal analytic geometry used by general modeling operations.
//!
//! [`Surface`] and [`Curve`] are plain copies of every carrier class of
//! [`crate::brep`] with the evaluations, projections, implicit equations and
//! certified distance enclosures the Boolean engine needs. Every
//! transcendental goes through `kcore::math`.

use crate::brep::{BrepCurve, BrepSurface};
use crate::numeric::{IVec3, iabs, imin, ipt, isincos, ispan, isqrt};
use kcore::interval::Interval;
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

/// A full turn.
pub const TAU: f64 = core::f64::consts::TAU;

/// Normalize an angle into `[0, 2π)`.
pub fn norm_angle(a: f64) -> f64 {
    if !a.is_finite() {
        return 0.0;
    }
    let mut r = a - TAU * (a / TAU).floor();
    if r >= TAU {
        r -= TAU;
    }
    if r < 0.0 {
        r += TAU;
    }
    r
}

/// An orthonormal frame copied out of a [`Frame`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fr {
    /// Origin.
    pub o: Vec3,
    /// Unit x axis.
    pub x: Vec3,
    /// Unit y axis.
    pub y: Vec3,
    /// Unit z axis.
    pub z: Vec3,
}

impl Fr {
    /// Copy a kernel frame.
    pub fn of(f: &Frame) -> Fr {
        Fr {
            o: f.origin(),
            x: f.x(),
            y: f.y(),
            z: f.z(),
        }
    }

    /// Local coordinates of `p`.
    pub fn local(&self, p: Vec3) -> Vec3 {
        let d = p - self.o;
        Vec3::new(d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// Local components of a direction.
    pub fn local_dir(&self, d: Vec3) -> Vec3 {
        Vec3::new(d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// This frame expressed in the local coordinates of `g`.
    pub fn in_frame(&self, g: &Fr) -> Fr {
        Fr {
            o: g.local(self.o),
            x: g.local_dir(self.x),
            y: g.local_dir(self.y),
            z: g.local_dir(self.z),
        }
    }

    /// Enclosure of the local coordinates of a box.
    pub fn ilocal(&self, p: IVec3) -> IVec3 {
        let w = p.sub(IVec3::of(self.o));
        IVec3 {
            x: w.dot(IVec3::of(self.x)),
            y: w.dot(IVec3::of(self.y)),
            z: w.dot(IVec3::of(self.z)),
        }
    }

    /// Model point at local coordinates.
    pub fn at(&self, u: f64, v: f64, w: f64) -> Vec3 {
        self.o + self.x * u + self.y * v + self.z * w
    }

    /// Angle of `p` about the frame z axis, in `[0, 2π)`.
    pub fn angle_of(&self, p: Vec3) -> f64 {
        let l = self.local(p);
        norm_angle(atan2(l.y, l.x))
    }

    /// Unit radial direction at angle `t` in the frame's xy plane.
    pub fn radial(&self, t: f64) -> Vec3 {
        let (s, c) = sincos(t);
        self.x * c + self.y * s
    }

    fn finite(&self) -> bool {
        [self.o, self.x, self.y, self.z].iter().all(|v| finite3(*v))
    }
}

/// True when every component is finite.
pub fn finite3(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// A right circular cone about its frame z axis: radius `r` at local height
/// zero, half-angle with sine `sa` and cosine `ca`. Its parameters are
/// `(u, v)` with `P = o + (r + v·sa)·radial(u) + v·ca·z`; the signed radius
/// `r + v·sa` is negative on the far nappe.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConeG {
    /// Frame (axis `z`).
    pub f: Fr,
    /// Radius at local height zero.
    pub r: f64,
    /// Sine of the half-angle.
    pub sa: f64,
    /// Cosine of the half-angle.
    pub ca: f64,
}

impl ConeG {
    /// `tan α`.
    pub fn tan(&self) -> f64 {
        self.sa / self.ca
    }

    /// Signed radius at local height `h` (negative on the far nappe).
    pub fn srad(&self, h: f64) -> f64 {
        self.r + h * self.tan()
    }

    /// Local height of the apex.
    pub fn apex_h(&self) -> f64 {
        -self.r / self.tan()
    }

    /// The apex.
    pub fn apex(&self) -> Vec3 {
        self.f.o + self.f.z * self.apex_h()
    }

    /// Parameters `(u, v)` of a point on or near the cone, `u ∈ [0, 2π)`.
    pub fn uv(&self, p: Vec3) -> (f64, f64) {
        let l = self.f.local(p);
        let mut u = atan2(l.y, l.x);
        if self.srad(l.z) < 0.0 {
            u += core::f64::consts::PI;
        }
        (norm_angle(u), l.z / self.ca)
    }

    /// Point at parameters `(u, v)`.
    pub fn eval(&self, u: f64, v: f64) -> Vec3 {
        self.f.o + self.f.radial(u) * (self.r + v * self.sa) + self.f.z * (v * self.ca)
    }
}

/// Parameters `(u, v)` of a point on or near the torus about `f` with major
/// radius `big`: `u` about the axis, `v` about the tube, both in `[0, 2π)`.
pub fn torus_uv(f: &Fr, big: f64, p: Vec3) -> (f64, f64) {
    let l = f.local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    (
        norm_angle(atan2(l.y, l.x)),
        norm_angle(atan2(l.z, rho - big)),
    )
}

/// Point of the torus about `f` at parameters `(u, v)`.
pub fn torus_eval(f: &Fr, big: f64, small: f64, u: f64, v: f64) -> Vec3 {
    let (sv, cv) = sincos(v);
    f.o + f.radial(u) * (big + small * cv) + f.z * (small * sv)
}

/// Internal surface classes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Surface {
    /// Plane through `o` with normal `z`.
    Plane(Fr),
    /// Cylinder about the frame z axis.
    Cyl(Fr, f64),
    /// Cone (both nappes).
    Cone(ConeG),
    /// Sphere about the frame origin.
    Sphere(Fr, f64),
    /// Ring torus about the frame z axis: major and minor radius.
    Torus(Fr, f64, f64),
}

impl Surface {
    /// Convert a neutral-form surface; `None` for non-finite data and for
    /// a spline, which has no internal class.
    pub fn of(s: &BrepSurface) -> Option<Surface> {
        let out = match s {
            BrepSurface::Plane(p) => Surface::Plane(Fr::of(p.frame())),
            BrepSurface::Cylinder(c) => Surface::Cyl(Fr::of(c.frame()), c.radius()),
            BrepSurface::Cone(c) => {
                let (sa, ca) = sincos(c.half_angle());
                Surface::Cone(ConeG {
                    f: Fr::of(c.frame()),
                    r: c.radius(),
                    sa,
                    ca,
                })
            }
            BrepSurface::Sphere(s) => Surface::Sphere(Fr::of(s.frame()), s.radius()),
            BrepSurface::Torus(t) => {
                Surface::Torus(Fr::of(t.frame()), t.major_radius(), t.minor_radius())
            }
            BrepSurface::Spline(_) => return None,
        };
        out.is_finite().then_some(out)
    }

    /// True when every stored number is finite and the shape is regular.
    pub fn is_finite(&self) -> bool {
        let pos = |r: f64| r.is_finite() && r > 0.0;
        match self {
            Surface::Plane(f) => f.finite(),
            Surface::Cyl(f, r) | Surface::Sphere(f, r) => f.finite() && pos(*r),
            Surface::Cone(c) => {
                c.f.finite() && pos(c.r) && pos(c.sa) && pos(c.ca) && c.tan().is_finite()
            }
            Surface::Torus(f, big, small) => f.finite() && pos(*small) && pos(*big) && big > small,
        }
    }

    /// Frame of the surface.
    pub fn frame(&self) -> &Fr {
        match self {
            Surface::Plane(f) | Surface::Cyl(f, _) | Surface::Sphere(f, _) => f,
            Surface::Torus(f, ..) => f,
            Surface::Cone(c) => &c.f,
        }
    }

    /// The closed surfaces (sphere, torus) in the local coordinates of `g`;
    /// `None` for the others.
    pub fn closed_in_frame(&self, g: &Fr) -> Option<Surface> {
        match self {
            Surface::Sphere(f, r) => Some(Surface::Sphere(f.in_frame(g), *r)),
            Surface::Torus(f, a, b) => Some(Surface::Torus(f.in_frame(g), *a, *b)),
            _ => None,
        }
    }

    /// Whether the surface is closed and bounded (sphere, torus).
    pub fn is_closed(&self) -> bool {
        matches!(self, Surface::Sphere(..) | Surface::Torus(..))
    }

    /// Exact bounding box of a closed surface.
    pub fn closed_box(&self) -> Option<(Vec3, Vec3)> {
        let ext = |f: &Fr, along: f64, across: f64| {
            let e = |k: usize| {
                let zk = f.z.to_array()[k];
                along * (1.0 - zk * zk).max(0.0).sqrt() + across
            };
            let v = Vec3::new(e(0), e(1), e(2));
            (f.o - v, f.o + v)
        };
        match self {
            Surface::Sphere(f, r) => {
                let v = Vec3::new(*r, *r, *r);
                Some((f.o - v, f.o + v))
            }
            Surface::Torus(f, big, small) => Some(ext(f, *big, *small)),
            _ => None,
        }
    }

    /// Canonical (natural) unit normal at a point on or near the surface.
    pub fn normal_at(&self, p: Vec3) -> Vec3 {
        match self {
            Surface::Plane(f) => f.z,
            Surface::Cyl(f, _) => {
                let l = f.local(p);
                let rad = f.x * l.x + f.y * l.y;
                rad.normalized().unwrap_or(f.x)
            }
            Surface::Cone(c) => {
                let l = c.f.local(p);
                let rad = (c.f.x * l.x + c.f.y * l.y).normalized().unwrap_or(c.f.x);
                let sg = if c.srad(l.z) >= 0.0 { 1.0 } else { -1.0 };
                rad * c.ca - c.f.z * (c.sa * sg)
            }
            Surface::Sphere(f, _) => (p - f.o).normalized().unwrap_or(f.z),
            Surface::Torus(f, big, _) => {
                let l = f.local(p);
                let rad = (f.x * l.x + f.y * l.y).normalized().unwrap_or(f.x);
                (p - (f.o + rad * *big)).normalized().unwrap_or(rad)
            }
        }
    }

    /// Enclosure of the signed distance of `p` from the surface along the
    /// natural normal (for the cone, from the nearer nappe's generator line,
    /// which is exact near the surface away from the apex).
    pub fn signed_dist(&self, p: Vec3) -> Interval {
        let w = |f: &Fr| f.ilocal(IVec3::of(p));
        match self {
            Surface::Plane(f) => IVec3::diff(p, f.o).dot(IVec3::of(f.z)),
            Surface::Cyl(f, r) => {
                let l = w(f);
                isqrt(l.x.square() + l.y.square()) - ipt(*r)
            }
            Surface::Cone(c) => {
                let l = w(&c.f);
                let rho = isqrt(l.x.square() + l.y.square());
                rho * ipt(c.ca) - iabs(ipt(c.r) * ipt(c.ca) + l.z * ipt(c.sa))
            }
            Surface::Sphere(f, r) => IVec3::diff(p, f.o).norm() - ipt(*r),
            Surface::Torus(f, big, small) => {
                let l = w(f);
                let rho = isqrt(l.x.square() + l.y.square());
                isqrt((rho - ipt(*big)).square() + l.z.square()) - ipt(*small)
            }
        }
    }

    /// Project a point onto the surface (nearest point).
    pub fn project(&self, p: Vec3) -> Vec3 {
        match self {
            Surface::Plane(f) => p - f.z * (p - f.o).dot(f.z),
            Surface::Cyl(f, r) => {
                let l = f.local(p);
                let t = norm_angle(atan2(l.y, l.x));
                f.o + f.radial(t) * *r + f.z * l.z
            }
            Surface::Cone(c) => {
                let l = c.f.local(p);
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                let rad = (c.f.x * l.x + c.f.y * l.y).normalized().unwrap_or(c.f.x);
                let ha = c.apex_h();
                let dh = if c.srad(l.z) >= 0.0 { c.ca } else { -c.ca };
                let t = (rho * c.sa + (l.z - ha) * dh).max(0.0);
                c.f.o + rad * (t * c.sa) + c.f.z * (ha + t * dh)
            }
            Surface::Sphere(f, r) => {
                let d = (p - f.o).normalized().unwrap_or(f.z);
                f.o + d * *r
            }
            Surface::Torus(f, big, small) => {
                let l = f.local(p);
                let rad = (f.x * l.x + f.y * l.y).normalized().unwrap_or(f.x);
                let c = f.o + rad * *big;
                c + (p - c).normalized().unwrap_or(rad) * *small
            }
        }
    }

    /// Enclosures of the implicit function `F` (zero exactly on the surface)
    /// and its gradient over a box. For the cone `F` vanishes on both
    /// nappes.
    pub fn implicit(&self, p: IVec3) -> (Interval, IVec3) {
        let two = ipt(2.0);
        match self {
            Surface::Plane(f) => (f.ilocal(p).z, IVec3::of(f.z)),
            Surface::Cyl(f, r) => {
                let l = f.ilocal(p);
                let g = IVec3::of(f.x)
                    .scale(l.x)
                    .add(IVec3::of(f.y).scale(l.y))
                    .scale(two);
                (l.x.square() + l.y.square() - ipt(*r).square(), g)
            }
            Surface::Cone(c) => {
                let l = c.f.ilocal(p);
                let t = ipt(c.tan());
                let s = ipt(c.r) + l.z * t;
                let g = IVec3::of(c.f.x)
                    .scale(l.x)
                    .add(IVec3::of(c.f.y).scale(l.y))
                    .sub(IVec3::of(c.f.z).scale(s * t))
                    .scale(two);
                (l.x.square() + l.y.square() - s.square(), g)
            }
            Surface::Sphere(f, r) => {
                let w = p.sub(IVec3::of(f.o));
                (w.norm2() - ipt(*r).square(), w.scale(two))
            }
            Surface::Torus(f, big, small) => {
                let w = p.sub(IVec3::of(f.o));
                let l = f.ilocal(p);
                let b2 = ipt(*big).square();
                let q = w.norm2() + b2 - ipt(*small).square();
                let rho2 = l.x.square() + l.y.square();
                let rad = IVec3::of(f.x).scale(l.x).add(IVec3::of(f.y).scale(l.y));
                let g = w.scale(ipt(4.0) * q).sub(rad.scale(ipt(8.0) * b2));
                (q.square() - ipt(4.0) * b2 * rho2, g)
            }
        }
    }
}

/// Internal curve classes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Curve {
    /// Line through `o` with unit direction `d`, arc-length parameter.
    Line {
        /// Point at parameter zero.
        o: Vec3,
        /// Unit direction.
        d: Vec3,
    },
    /// Circle in the frame's xy plane about its origin.
    Circle(Fr, f64),
    /// Ellipse in the frame's xy plane about its origin: major radius along
    /// x, minor radius along y; parameter `t ↦ o + a cos t·x + b sin t·y`.
    Ellipse(Fr, f64, f64),
}

impl Curve {
    /// Convert a neutral-form curve; `None` for non-finite data and for a
    /// general intersection curve, which has no internal class.
    pub fn of(c: &BrepCurve) -> Option<Curve> {
        let out = match c {
            BrepCurve::Line(l) => Curve::Line {
                o: l.origin(),
                d: l.dir(),
            },
            BrepCurve::Circle(c) => Curve::Circle(Fr::of(c.frame()), c.radius()),
            BrepCurve::Ellipse(e) => {
                Curve::Ellipse(Fr::of(e.frame()), e.major_radius(), e.minor_radius())
            }
            BrepCurve::Intersection(_) | BrepCurve::Spline(_) => return None,
        };
        let pos = |r: f64| r.is_finite() && r > 0.0;
        let ok = match &out {
            Curve::Line { o, d } => finite3(*o) && finite3(*d),
            Curve::Circle(f, r) => f.finite() && pos(*r),
            Curve::Ellipse(f, a, b) => f.finite() && pos(*a) && pos(*b) && a >= b,
        };
        ok.then_some(out)
    }

    /// True for closed curves (circles and ellipses), periodic in `2π`.
    pub fn is_closed(&self) -> bool {
        !matches!(self, Curve::Line { .. })
    }

    /// Smallest radius of a closed curve (one for lines): the scale that
    /// converts parameter tolerances to lengths.
    pub fn radius_scale(&self) -> f64 {
        match self {
            Curve::Line { .. } => 1.0,
            Curve::Circle(_, r) => *r,
            Curve::Ellipse(_, _, b) => *b,
        }
    }

    /// Point at parameter `t`.
    pub fn eval(&self, t: f64) -> Vec3 {
        match self {
            Curve::Line { o, d } => *o + *d * t,
            Curve::Circle(f, r) => f.o + f.radial(t) * *r,
            Curve::Ellipse(f, a, b) => {
                let (s, c) = sincos(t);
                f.o + f.x * (a * c) + f.y * (b * s)
            }
        }
    }

    /// The curve in the local coordinates of `g`.
    pub fn in_frame(&self, g: &Fr) -> Curve {
        match self {
            Curve::Line { o, d } => Curve::Line {
                o: g.local(*o),
                d: g.local_dir(*d),
            },
            Curve::Circle(f, r) => Curve::Circle(f.in_frame(g), *r),
            Curve::Ellipse(f, a, b) => Curve::Ellipse(f.in_frame(g), *a, *b),
        }
    }

    /// Enclosure of the curve over a parameter interval.
    pub fn ieval(&self, t: Interval) -> IVec3 {
        match self {
            Curve::Line { o, d } => IVec3::of(*o).add(IVec3::of(*d).scale(t)),
            Curve::Circle(f, r) => {
                let (s, c) = isincos(t);
                let rr = ipt(*r);
                IVec3::of(f.o)
                    .add(IVec3::of(f.x).scale(c * rr))
                    .add(IVec3::of(f.y).scale(s * rr))
            }
            Curve::Ellipse(f, a, b) => {
                let (s, c) = isincos(t);
                IVec3::of(f.o)
                    .add(IVec3::of(f.x).scale(c * ipt(*a)))
                    .add(IVec3::of(f.y).scale(s * ipt(*b)))
            }
        }
    }

    /// Enclosure of the first derivative over a parameter interval.
    pub fn ideriv(&self, t: Interval) -> IVec3 {
        match self {
            Curve::Line { d, .. } => IVec3::of(*d),
            Curve::Circle(f, r) => {
                let (s, c) = isincos(t);
                let rr = ipt(*r);
                IVec3::of(f.y)
                    .scale(c * rr)
                    .sub(IVec3::of(f.x).scale(s * rr))
            }
            Curve::Ellipse(f, a, b) => {
                let (s, c) = isincos(t);
                IVec3::of(f.y)
                    .scale(c * ipt(*b))
                    .sub(IVec3::of(f.x).scale(s * ipt(*a)))
            }
        }
    }

    /// Parameter of the point of the curve nearest `p` (closed curves:
    /// `[0, 2π)`; exact for points on an ellipse).
    pub fn param(&self, p: Vec3) -> f64 {
        match self {
            Curve::Line { o, d } => (p - *o).dot(*d),
            Curve::Circle(f, _) => f.angle_of(p),
            Curve::Ellipse(f, a, b) => {
                let l = f.local(p);
                norm_angle(atan2(l.y / b, l.x / a))
            }
        }
    }

    /// Enclosure of the distance from `p` to the complete carrier.
    pub fn dist_full(&self, p: Vec3) -> Interval {
        match self {
            Curve::Line { o, d } => {
                let w = IVec3::diff(p, *o);
                let t = w.dot(IVec3::of(*d));
                w.sub(IVec3::of(*d).scale(t)).norm()
            }
            Curve::Circle(f, r) => {
                let w = f.ilocal(IVec3::of(p));
                let rho = isqrt(w.x.square() + w.y.square());
                isqrt((rho - ipt(*r)).square() + w.z.square())
            }
            Curve::Ellipse(f, a, b) => ellipse_dist(f, *a, *b, p).0,
        }
    }

    /// Enclosure of the distance from `p` to the span `[t0, t1]` of the
    /// curve, or to the complete curve when `ring` is set.
    pub fn dist_span(&self, p: Vec3, t0: f64, t1: f64, ring: bool) -> Interval {
        let (full, foot) = match self {
            Curve::Ellipse(f, a, b) => ellipse_dist(f, *a, *b, p),
            _ => (self.dist_full(p), None),
        };
        if ring {
            return full;
        }
        let d0 = crate::numeric::point_distance(p, self.eval(t0));
        let d1 = crate::numeric::point_distance(p, self.eval(t1));
        let ends = imin(d0, d1);
        let in_span = |phi: f64| {
            let margin = 1e-9;
            let rel = norm_angle(phi - t0);
            let span = t1 - t0;
            if rel > margin && rel < span - margin {
                Some(true)
            } else if rel > span + margin && rel < TAU - margin {
                Some(false)
            } else {
                None
            }
        };
        // Whether the foot point of the full carrier lies inside the span:
        // Some(true) certainly inside, Some(false) certainly outside.
        let inside = match self {
            Curve::Line { o, d } => {
                let t = IVec3::diff(p, *o).dot(IVec3::of(*d));
                if t.lo() > t0 && t.hi() < t1 {
                    Some(true)
                } else if t.hi() < t0 || t.lo() > t1 {
                    Some(false)
                } else {
                    None
                }
            }
            Curve::Circle(f, r) => {
                let l = f.local(p);
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                if rho <= 1e-9 * r.max(1.0) {
                    None
                } else {
                    in_span(atan2(l.y, l.x))
                }
            }
            Curve::Ellipse(..) => foot.and_then(in_span),
        };
        match inside {
            Some(true) => full,
            // Away from its global minimum the distance to an ellipse may
            // have a local one, nearer than the ends.
            Some(false) if matches!(self, Curve::Ellipse(..)) => {
                let arc = crate::geom_track::arc_distance(self, p, t0, t1, None);
                if arc.hi() < ends.lo() {
                    arc
                } else {
                    ispan(arc.lo().min(ends.lo()), ends.hi())
                }
            }
            Some(false) => ends,
            None => ispan(full.lo().min(ends.lo()), ends.hi()),
        }
    }
}

/// Distance from the in-plane point `(y0, y1)`, both non-negative, to the
/// ellipse with semi-axes `e0 ≥ e1 > 0`, and the foot point.
///
/// The foot of the global minimum is the unique root of a monotone function
/// on a known bracket (Eberly's construction), found by bisection, so no
/// local minimum can be mistaken for the global one.
fn ellipse_dist2d(e0: f64, e1: f64, y0: f64, y1: f64) -> (f64, [f64; 2]) {
    let len = |a: f64, b: f64| (a * a + b * b).sqrt();
    // A `y1` so small against `e1` that the bracket's lower end `y1/e1 − 1`
    // rounds to `−1` is the `y1 = 0` case to rounding (the distance is
    // continuous in `y1`; the bisection would otherwise divide by zero).
    if y1 > 0.0 && y1 / e1 - 1.0 > -1.0 {
        if y0 > 0.0 {
            let z0 = y0 / e0;
            let z1 = y1 / e1;
            let g = z0 * z0 + z1 * z1 - 1.0;
            if g == 0.0 {
                return (0.0, [y0, y1]);
            }
            let r0 = (e0 / e1) * (e0 / e1);
            let n0 = r0 * z0;
            let mut s0 = z1 - 1.0;
            let mut s1 = if g < 0.0 { 0.0 } else { len(n0, z1) - 1.0 };
            let mut s = 0.0;
            for _ in 0..1100 {
                s = 0.5 * (s0 + s1);
                if s == s0 || s == s1 {
                    break;
                }
                let a = n0 / (s + r0);
                let b = z1 / (s + 1.0);
                let gg = a * a + b * b - 1.0;
                if gg > 0.0 {
                    s0 = s;
                } else if gg < 0.0 {
                    s1 = s;
                } else {
                    break;
                }
            }
            let x0 = r0 * y0 / (s + r0);
            let x1 = y1 / (s + 1.0);
            return (len(x0 - y0, x1 - y1), [x0, x1]);
        }
        return ((y1 - e1).abs(), [0.0, e1]);
    }
    let numer = e0 * y0;
    let denom = e0 * e0 - e1 * e1;
    if numer < denom {
        let xd = numer / denom;
        let x0 = e0 * xd;
        let x1 = e1 * (1.0 - xd * xd).max(0.0).sqrt();
        (len(x0 - y0, x1), [x0, x1])
    } else {
        ((y0 - e0).abs(), [e0, 0.0])
    }
}

/// Enclosure of the distance from `p` to an ellipse, and the parameter of
/// the foot point when it is well conditioned.
fn ellipse_dist(f: &Fr, a: f64, b: f64, p: Vec3) -> (Interval, Option<f64>) {
    let l = f.local(p);
    let (d2, foot) = ellipse_dist2d(a, b, l.x.abs(), l.y.abs());
    let d = (d2 * d2 + l.z * l.z).sqrt();
    // Rounding in the frame change, the bisection, and the final norm.
    let slack = 1e-12 * d + 1e-13 * (a + l.x.abs() + l.y.abs() + l.z.abs());
    let enc = ispan((d - slack).max(0.0), d + slack);
    let fx = if l.x < 0.0 { -foot[0] } else { foot[0] };
    let fy = if l.y < 0.0 { -foot[1] } else { foot[1] };
    // Near the center the foot is not unique; report no parameter.
    let near_center = l.x.abs() + l.y.abs() <= 1e-9 * a;
    let t = (!near_center).then(|| norm_angle(atan2(fy / b, fx / a)));
    (enc, t)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn world() -> Fr {
        Fr {
            o: Vec3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
        }
    }

    #[test]
    fn angle_normalization_stays_in_range() {
        for a in [-7.0, -TAU, -1e-300, 0.0, 3.0, TAU, 1e6] {
            let r = norm_angle(a);
            assert!((0.0..TAU).contains(&r), "{a} -> {r}");
        }
    }

    /// The nearest point of the ellipse is off the arc, yet the arc comes
    /// nearer in its interior than at its ends. Oracle: dense sampling.
    #[test]
    fn an_ellipse_arc_is_nearest_at_a_local_minimum() {
        let c = Curve::Ellipse(world(), 2.0, 1.0);
        let deg = TAU / 360.0;
        let mut inner = 0;
        for (p, t0, t1) in [
            (Vec3::new(0.5, 0.3, 0.0), 210.0, 330.0),
            (Vec3::new(0.5, 0.3, 0.4), 210.0, 330.0),
            (Vec3::new(-0.2, 0.1, 0.0), 200.0, 300.0),
            (Vec3::new(0.1, -0.2, 0.0), 20.0, 170.0),
            (Vec3::new(3.0, 1.0, 0.0), 60.0, 200.0),
            (Vec3::new(1.4, 0.1, 0.0), 45.0, 300.0),
        ] {
            let (t0, t1) = (t0 * deg, t1 * deg);
            let d = c.dist_span(p, t0, t1, false);
            let n = 20_000;
            let at = |k: i32| (c.eval(t0 + (t1 - t0) * f64::from(k) / f64::from(n)) - p).norm();
            let least = (0..=n).map(at).fold(f64::INFINITY, f64::min);
            assert!(
                d.lo() <= least + 1e-12 && d.hi() >= least - 1e-6,
                "{p:?}: {d:?} but {least}"
            );
            assert!(d.hi() - d.lo() <= 0.02 * least, "{p:?}: {d:?}");
            inner += i32::from(least < at(0).min(at(n)) - 1e-3);
        }
        assert!(inner >= 4);
    }

    #[test]
    fn span_distance_encloses_true_distance() {
        let c = Curve::Circle(world(), 1.0);
        // Quarter arc from angle 0 to π/2; point at angle π lies outside.
        let d = c.dist_span(
            Vec3::new(-2.0, 0.0, 0.0),
            0.0,
            core::f64::consts::FRAC_PI_2,
            false,
        );
        assert!(d.contains(5.0f64.sqrt()));
        let d_in = c.dist_span(
            Vec3::new(2.0, 2.0, 0.0),
            0.0,
            core::f64::consts::FRAC_PI_2,
            false,
        );
        assert!(d_in.contains(8.0f64.sqrt() - 1.0));
    }

    #[test]
    fn ellipse_distance_is_the_global_minimum() {
        let e = Curve::Ellipse(world(), 3.0, 1.0);
        // Brute-force minimum over a fine parameter grid.
        for p in [
            Vec3::new(0.2, 0.1, 0.0),
            Vec3::new(4.0, 2.0, 1.0),
            Vec3::new(-1.0, 0.3, -0.5),
            Vec3::new(0.0, -3.0, 0.0),
            Vec3::new(2.9, 0.0, 0.0),
        ] {
            let mut best = f64::INFINITY;
            for k in 0..200_000 {
                let t = TAU * f64::from(k) / 200_000.0;
                best = best.min((e.eval(t) - p).norm());
            }
            let d = e.dist_full(p);
            assert!(d.lo() <= best + 1e-12 && d.hi() >= best - 1e-9, "{p:?}");
        }
    }

    #[test]
    fn ellipse_distance_on_the_normal_through_the_centre() {
        // In-plane offsets far below the semi-axes: the nearest points are
        // the ends of the minor axis.
        let e = Curve::Ellipse(world(), 0.5656854249492381, 0.4);
        for (x, y) in [(8.3e-17, -2.1e-17), (0.0, 1e-300), (1e-17, 0.0), (0.0, 0.0)] {
            let d = e.dist_full(Vec3::new(x, y, 0.3));
            let want = (0.4f64 * 0.4 + 0.3 * 0.3).sqrt();
            assert!(
                d.lo() <= want && d.hi() >= want && d.hi() - d.lo() < 1e-11,
                "{d:?}"
            );
        }
    }

    #[test]
    fn implicit_functions_vanish_on_their_surfaces() {
        let f = world();
        let cone = ConeG {
            f,
            r: 1.0,
            sa: 0.6,
            ca: 0.8,
        };
        let surfaces = [
            (Surface::Cone(cone), cone.eval(1.0, 2.0)),
            (Surface::Cone(cone), cone.eval(4.0, -5.0)),
            (Surface::Sphere(f, 2.0), Vec3::new(0.0, 1.2, 1.6)),
            (
                Surface::Torus(f, 3.0, 1.0),
                torus_eval(&f, 3.0, 1.0, 1.0, 2.0),
            ),
        ];
        for (s, p) in surfaces {
            let f0 = s.implicit(IVec3::of(p)).0;
            assert!(f0.lo() <= 1e-9 && f0.hi() >= -1e-9, "{s:?}");
            assert!(s.signed_dist(p).lo() <= 1e-12 && s.signed_dist(p).hi() >= -1e-12);
            assert!((s.project(p) - p).norm() < 1e-12);
        }
        let (u, v) = cone.uv(cone.eval(4.0, -5.0));
        assert!((u - 4.0).abs() < 1e-12 && (v + 5.0).abs() < 1e-12);
    }
}
