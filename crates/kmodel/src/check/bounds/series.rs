//! Distance from a line or conic to a surface, enclosed in Taylor models.
//!
//! On a parameter cell `m ± h` a quantity is a polynomial in `s = t − m`
//! with interval coefficients plus a bound on everything beyond it. The
//! coefficients at the middle carry the cancellations of an incident
//! carrier: the squared distance of a circle from its axis is a constant
//! and nothing else, whatever the width of the cell. An enclosure of the
//! same quantity over the whole cell is as wide as the cell is long, and
//! resolving a thin surface with it takes as many cells as the carrier has
//! widths.
//!
//! The distance is formed from lengths (`|w|`, `|w × z|`, `w·z`) and not
//! from an implicit polynomial, so its rounding is that of the coordinates.

use kgeom::surface::{Cone, Cylinder, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use crate::brep::BrepSurface;
use crate::ssi::num::{Iv, Num};
use kcore::math::sincos;

use super::{Carrier, SETTLED};

/// Coefficients kept.
const TERMS: usize = 10;
/// Starting cells of a span.
const CELLS: usize = 8;
/// Cells one span may use.
const BUDGET: usize = 4096;
/// Covers the rounding of the magnitudes summed into a remainder.
const UP: f64 = 1.0 + 256.0 * f64::EPSILON;

/// `Σ c[k] s^k + δ` with `|δ| ≤ rest`, for `|s| ≤ h` (`h` is the cell's and
/// passed along).
#[derive(Debug, Clone, Copy)]
struct Series {
    c: [Iv; TERMS],
    rest: f64,
}

type Vector = [Series; 3];

impl Series {
    fn constant(value: Iv) -> Series {
        let mut c = [Iv::pt(0.0); TERMS];
        c[0] = value;
        Series { c, rest: 0.0 }
    }

    fn add(&self, other: &Series, factor: f64) -> Series {
        let mut out = *self;
        for (value, more) in out.c.iter_mut().zip(&other.c) {
            *value = *value + more.scale(factor);
        }
        out.rest = (self.rest + factor.abs() * other.rest) * UP;
        out
    }

    fn scale(&self, factor: f64) -> Series {
        Series {
            c: self.c.map(|value| value.scale(factor)),
            rest: self.rest * factor.abs() * UP,
        }
    }

    /// Bound on what the terms after the constant add.
    fn variation(&self, h: f64) -> f64 {
        let sum = self.c[1..]
            .iter()
            .rev()
            .fold(0.0, |sum, value| (sum + value.mag()) * h);
        (sum + self.rest) * UP
    }

    fn mul(&self, other: &Series, h: f64) -> Series {
        let mut out = Series::constant(Iv::pt(0.0));
        // Magnitudes of the coefficients of degrees `TERMS ..`.
        let mut beyond = [0.0; TERMS];
        for (i, a) in self.c.iter().enumerate() {
            for (j, b) in other.c.iter().enumerate() {
                match (i + j).checked_sub(TERMS) {
                    None => out.c[i + j] = out.c[i + j] + *a * *b,
                    Some(k) => beyond[k] += a.mag() * b.mag(),
                }
            }
        }
        let tail = beyond.iter().rev().fold(0.0, |sum, value| sum * h + value);
        let whole = |x: &Series| x.c[0].mag() + x.variation(h);
        out.rest =
            (tail * h.powi(TERMS as i32) + whole(self) * other.rest + whole(other) * self.rest)
                * UP;
        out
    }

    /// `None` unless certifiably positive over the cell.
    ///
    /// The polynomial `Y` with the square root's own coefficients leaves
    /// `x − Y² = e` of degree `TERMS` and up, and `√x − Y = e / (√x + Y)`.
    fn sqrt(&self, h: f64) -> Option<Series> {
        let least = self.c[0].lo() - self.variation(h);
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let mut root = Series::constant(self.c[0].sqrt());
        let twice = root.c[0].scale(2.0);
        for k in 1..TERMS {
            let mut value = self.c[k];
            for j in 1..k {
                value = value - root.c[j] * root.c[k - j];
            }
            root.c[k] = value.div(twice);
        }
        let error = root.mul(&root, h).rest + self.rest;
        let floor = least.sqrt() + root.c[0].lo() - root.variation(h);
        root.rest = error / floor * UP;
        (floor > 0.0 && root.rest.is_finite()).then_some(root)
    }
}

fn dot(a: &Vector, b: &Vector, h: f64) -> Series {
    let sum = a[0].mul(&b[0], h).add(&a[1].mul(&b[1], h), 1.0);
    sum.add(&a[2].mul(&b[2], h), 1.0)
}

fn along(w: &Vector, axis: Vec3) -> Series {
    let sum = w[0].scale(axis.x).add(&w[1], axis.y);
    sum.add(&w[2], axis.z)
}

/// `|w × axis|²`: from the cross product, whose rounding does not grow with
/// the square of the distance along the axis.
fn radial_squared(w: &Vector, axis: Vec3, h: f64) -> Series {
    let a = axis.to_array();
    let across = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| w[i].scale(a[j]).add(&w[j], -a[i]));
    dot(&across, &across, h)
}

/// `P(t) − origin` on the cell `m ± h`.
fn offset(carrier: &Carrier, origin: Point3, m: f64, h: f64) -> Option<Vector> {
    let origin = origin.to_array();
    let mut out = [Series::constant(Iv::pt(0.0)); 3];
    match *carrier {
        Carrier::Arc { .. } => return None,
        Carrier::Line {
            origin: start, dir, ..
        } => {
            let (start, dir) = (start.to_array(), dir.to_array());
            for (i, slot) in out.iter_mut().enumerate() {
                let base = Iv::pt(start[i]) - Iv::pt(origin[i]);
                slot.c[0] = base + Iv::pt(dir[i]) * Iv::pt(m);
                slot.c[1] = Iv::pt(dir[i]);
            }
        }
        Carrier::Conic { center, p, q, .. } => {
            let (sin, cos) = Iv::pt(m).sincos();
            let (center, p, q) = (center.to_array(), p.to_array(), q.to_array());
            for (i, slot) in out.iter_mut().enumerate() {
                // Derivatives cycle: value, slope, −value, −slope.
                let value = cos.scale(p[i]) + sin.scale(q[i]);
                let slope = cos.scale(q[i]) - sin.scale(p[i]);
                let mut factorial = Iv::pt(1.0);
                for k in 0..TERMS {
                    if k > 0 {
                        factorial = factorial.scale(k as f64);
                    }
                    let term = if k % 2 == 0 { value } else { slope };
                    let term = if k % 4 < 2 { term } else { -term };
                    slot.c[k] = term.div(factorial);
                }
                slot.c[0] = slot.c[0] + (Iv::pt(center[i]) - Iv::pt(origin[i]));
                let last = factorial.lo() * TERMS as f64;
                slot.rest = (value.mag() + slope.mag()) * h.powi(TERMS as i32) / last * UP;
            }
        }
    }
    Some(out)
}

/// `x − r`.
fn less(x: &Series, r: f64) -> Series {
    let mut out = *x;
    out.c[0] = out.c[0] - Iv::pt(r);
    out
}

/// Signed distance to `surface` on the cell `m ± h`; to a cone, from the
/// line of its generators on the side of the apex the cell lies on.
/// `None` where it is not smooth over the cell (or not known to be).
///
/// One function per surface class keeps the stack frames small.
fn distance(carrier: &Carrier, surface: &BrepSurface, m: f64, h: f64) -> Option<Series> {
    let origin = match surface {
        BrepSurface::Plane(plane) => plane.frame().origin(),
        BrepSurface::Cylinder(cylinder) => cylinder.frame().origin(),
        BrepSurface::Sphere(sphere) => sphere.frame().origin(),
        BrepSurface::Cone(cone) => cone.apex(),
        BrepSurface::Torus(torus) => torus.frame().origin(),
        BrepSurface::Spline(_) => return None,
    };
    let w = Box::new(offset(carrier, origin, m, h)?);
    match surface {
        BrepSurface::Plane(plane) => Some(along(&w, plane.frame().z())),
        BrepSurface::Cylinder(cylinder) => cylinder_distance(&w, cylinder, h),
        BrepSurface::Sphere(sphere) => sphere_distance(&w, sphere, h),
        BrepSurface::Cone(cone) => cone_distance(&w, cone, h),
        BrepSurface::Torus(torus) => torus_distance(&w, torus, h),
        BrepSurface::Spline(_) => None,
    }
}

/// `|w × axis|`.
fn radial(w: &Vector, axis: Vec3, h: f64) -> Option<Series> {
    radial_squared(w, axis, h).sqrt(h)
}

#[inline(never)]
fn cylinder_distance(w: &Vector, cylinder: &Cylinder, h: f64) -> Option<Series> {
    let rho = radial(w, cylinder.frame().z(), h)?;
    Some(less(&rho, cylinder.radius()))
}

#[inline(never)]
fn sphere_distance(w: &Vector, sphere: &Sphere, h: f64) -> Option<Series> {
    Some(less(&dot(w, w, h).sqrt(h)?, sphere.radius()))
}

#[inline(never)]
fn cone_distance(w: &Vector, cone: &Cone, h: f64) -> Option<Series> {
    let axis = cone.frame().z();
    let height = along(w, axis);
    let (sin, cos) = sincos(cone.half_angle());
    let side = if height.c[0].mid() < 0.0 { -sin } else { sin };
    let rho = radial(w, axis, h)?;
    // The foot of the perpendicular must lie on that side as well.
    let foot = rho.scale(sin).add(&height, cos.copysign(side));
    if foot.c[0].lo() < foot.variation(h) {
        return None;
    }
    Some(rho.scale(cos).add(&height, -side))
}

#[inline(never)]
fn torus_distance(w: &Vector, torus: &Torus, h: f64) -> Option<Series> {
    let axis = torus.frame().z();
    let height = along(w, axis);
    let rho = less(&radial(w, axis, h)?, torus.major_radius());
    let square = rho.mul(&rho, h).add(&height.mul(&height, h), 1.0);
    Some(less(&square.sqrt(h)?, torus.minor_radius()))
}

/// Certified bound on the largest distance of the carrier's span from
/// `surface`: at most a quarter above the largest distance, or `SETTLED`,
/// or the rounding of the distance at one point. `None` when it does not
/// resolve, as for a carrier through the axis of the surface.
pub(super) fn largest_distance(carrier: &Carrier, surface: &BrepSurface) -> Option<f64> {
    let (lo, hi) = carrier.span();
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    let at = |k: usize| {
        if k == CELLS {
            hi
        } else {
            lo + (hi - lo) * (k as f64 / CELLS as f64)
        }
    };
    let mut stack: Vec<(f64, f64)> = (0..CELLS).rev().map(|k| (at(k), at(k + 1))).collect();
    let (mut worst, mut seen) = (0.0_f64, 0.0_f64);
    for _ in 0..BUDGET {
        let Some((a, b)) = stack.pop() else {
            return worst.is_finite().then_some(worst);
        };
        let m = 0.5 * (a + b);
        let h = (b - m).max(m - a).next_up();
        if let Some(found) = distance(carrier, surface, m, h) {
            let (middle, more) = (found.c[0].mag(), found.variation(h));
            seen = seen.max(found.c[0].mig());
            let bound = (middle + more) * UP;
            if bound <= SETTLED || more <= 0.25 * middle || bound <= 1.25 * seen {
                worst = worst.max(bound);
                continue;
            }
        }
        if !(a < m && m < b) {
            return None;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    None
}
