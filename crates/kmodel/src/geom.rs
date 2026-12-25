//! Internal analytic geometry used by general modeling operations.
//!
//! These are plain copies of the carrier classes of [`crate::brep`] with the
//! few evaluations, projections, and certified distance enclosures the
//! Boolean engine needs. Every transcendental goes through `kcore::math`.

use crate::brep::{BrepCurve, BrepSurface};
use crate::numeric::{IVec3, imin, ipt, ispan, isqrt};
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
}

/// Internal surface classes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Surf {
    /// Plane through `o` with normal `z`.
    Plane(Fr),
    /// Cylinder about the frame z axis.
    Cyl(Fr, f64),
}

impl Surf {
    /// Convert a neutral-form surface; `None` for non-finite data and for
    /// classes the engine does not handle.
    pub fn of(s: &BrepSurface) -> Option<Surf> {
        let out = match s {
            BrepSurface::Plane(p) => Surf::Plane(Fr::of(p.frame())),
            BrepSurface::Cylinder(c) => Surf::Cyl(Fr::of(c.frame()), c.radius()),
            // Not handled by the engine yet.
            BrepSurface::Cone(_) | BrepSurface::Sphere(_) | BrepSurface::Torus(_) => return None,
        };
        out.is_finite().then_some(out)
    }

    /// True when every stored number is finite.
    pub fn is_finite(&self) -> bool {
        match self {
            Surf::Plane(f) => fr_finite(f),
            Surf::Cyl(f, r) => fr_finite(f) && r.is_finite() && *r > 0.0,
        }
    }

    /// Frame of the surface.
    pub fn frame(&self) -> &Fr {
        match self {
            Surf::Plane(f) | Surf::Cyl(f, _) => f,
        }
    }

    /// Canonical (natural) unit normal at a point on or near the surface.
    pub fn normal_at(&self, p: Vec3) -> Vec3 {
        match self {
            Surf::Plane(f) => f.z,
            Surf::Cyl(f, _) => {
                let l = f.local(p);
                let rad = f.x * l.x + f.y * l.y;
                rad.normalized().unwrap_or(f.x)
            }
        }
    }

    /// Enclosure of the signed distance of `p` from the surface along the
    /// natural normal.
    pub fn signed_dist(&self, p: Vec3) -> Interval {
        match self {
            Surf::Plane(f) => IVec3::diff(p, f.o).dot(IVec3::of(f.z)),
            Surf::Cyl(f, r) => {
                let w = IVec3::diff(p, f.o);
                let a = w.dot(IVec3::of(f.x));
                let b = w.dot(IVec3::of(f.y));
                isqrt(a.square() + b.square()) - ipt(*r)
            }
        }
    }

    /// Project a point onto the surface (nearest point).
    pub fn project(&self, p: Vec3) -> Vec3 {
        match self {
            Surf::Plane(f) => p - f.z * (p - f.o).dot(f.z),
            Surf::Cyl(f, r) => {
                let l = f.local(p);
                let t = norm_angle(atan2(l.y, l.x));
                f.o + f.radial(t) * *r + f.z * l.z
            }
        }
    }
}

fn fr_finite(f: &Fr) -> bool {
    [f.o, f.x, f.y, f.z]
        .iter()
        .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
}

/// Internal curve classes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Curv {
    /// Line through `o` with unit direction `d`, arc-length parameter.
    Line {
        /// Point at parameter zero.
        o: Vec3,
        /// Unit direction.
        d: Vec3,
    },
    /// Circle in the frame's xy plane about its origin.
    Circle(Fr, f64),
}

impl Curv {
    /// Convert a neutral-form curve; `None` for non-finite data and for
    /// classes the engine does not handle.
    pub fn of(c: &BrepCurve) -> Option<Curv> {
        let out = match c {
            BrepCurve::Line(l) => Curv::Line {
                o: l.origin(),
                d: l.dir(),
            },
            BrepCurve::Circle(c) => Curv::Circle(Fr::of(c.frame()), c.radius()),
            // Not handled by the engine yet.
            BrepCurve::Ellipse(_) => return None,
        };
        let ok = match &out {
            Curv::Line { o, d } => [o, d]
                .iter()
                .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite()),
            Curv::Circle(f, r) => fr_finite(f) && r.is_finite() && *r > 0.0,
        };
        ok.then_some(out)
    }

    /// True for circles.
    pub fn is_circle(&self) -> bool {
        matches!(self, Curv::Circle(..))
    }

    /// Point at parameter `t`.
    pub fn eval(&self, t: f64) -> Vec3 {
        match self {
            Curv::Line { o, d } => *o + *d * t,
            Curv::Circle(f, r) => f.o + f.radial(t) * *r,
        }
    }

    /// Parameter of the point of the curve nearest `p` (circles: `[0, 2π)`).
    pub fn param(&self, p: Vec3) -> f64 {
        match self {
            Curv::Line { o, d } => (p - *o).dot(*d),
            Curv::Circle(f, _) => f.angle_of(p),
        }
    }

    /// Enclosure of the distance from `p` to the complete carrier.
    pub fn dist_full(&self, p: Vec3) -> Interval {
        match self {
            Curv::Line { o, d } => {
                let w = IVec3::diff(p, *o);
                let t = w.dot(IVec3::of(*d));
                w.sub(IVec3::of(*d).scale(t)).norm()
            }
            Curv::Circle(f, r) => {
                let w = IVec3::diff(p, f.o);
                let a = w.dot(IVec3::of(f.x));
                let b = w.dot(IVec3::of(f.y));
                let z = w.dot(IVec3::of(f.z));
                let rho = isqrt(a.square() + b.square());
                isqrt((rho - ipt(*r)).square() + z.square())
            }
        }
    }

    /// Enclosure of the distance from `p` to the span `[t0, t1]` of the
    /// curve, or to the complete curve when `ring` is set.
    pub fn dist_span(&self, p: Vec3, t0: f64, t1: f64, ring: bool) -> Interval {
        let full = self.dist_full(p);
        if ring {
            return full;
        }
        let d0 = crate::numeric::point_distance(p, self.eval(t0));
        let d1 = crate::numeric::point_distance(p, self.eval(t1));
        let ends = imin(d0, d1);
        // Whether the foot point of the full carrier lies inside the span:
        // Some(true) certainly inside, Some(false) certainly outside.
        let inside = match self {
            Curv::Line { o, d } => {
                let t = IVec3::diff(p, *o).dot(IVec3::of(*d));
                if t.lo() > t0 && t.hi() < t1 {
                    Some(true)
                } else if t.hi() < t0 || t.lo() > t1 {
                    Some(false)
                } else {
                    None
                }
            }
            Curv::Circle(f, r) => {
                let l = f.local(p);
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                if rho <= 1e-9 * r.max(1.0) {
                    None
                } else {
                    let phi = norm_angle(atan2(l.y, l.x));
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
                }
            }
        };
        match inside {
            Some(true) => full,
            Some(false) => ends,
            None => ispan(full.lo().min(ends.lo()), ends.hi()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn angle_normalization_stays_in_range() {
        for a in [-7.0, -TAU, -1e-300, 0.0, 3.0, TAU, 1e6] {
            let r = norm_angle(a);
            assert!((0.0..TAU).contains(&r), "{a} -> {r}");
        }
    }

    #[test]
    fn span_distance_encloses_true_distance() {
        let c = Curv::Circle(
            Fr {
                o: Vec3::new(0.0, 0.0, 0.0),
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
                z: Vec3::new(0.0, 0.0, 1.0),
            },
            1.0,
        );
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
}
