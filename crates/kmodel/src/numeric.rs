//! Certified three-way comparisons shared by every general modeling decision.
//!
//! The tolerance regime is Parasolid's: geometry closer than the linear
//! resolution `ε = 1e-8 m` is *the same*. A quantity is evaluated with
//! outward-rounded [`Interval`] arithmetic so that the interval encloses the
//! true value of the stored floating-point data, and then
//!
//! * it is certified **on** (coincident) when the whole interval lies within
//!   [`EPS_ON`] of zero,
//! * it is certified **off** (separated, with a sign) when the whole interval
//!   lies beyond [`EPS_OFF`],
//! * otherwise it is **ambiguous**, and the calling operation refuses.
//!
//! The gap between [`EPS_ON`] and [`EPS_OFF`] is the guard band: inputs that
//! land inside it are neither designed coincidences nor clearly distinct
//! features, and guessing either way is how kernels build wrong topology.
//!
//! Angular questions (parallelism, tangency of directions) are converted to
//! linear deviations over the relevant extent before they reach these
//! comparisons, so a single pair of thresholds governs every decision.

use kcore::interval::Interval;
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::vec::Vec3;

/// Coincidence threshold: deviations certified within this are *the same*.
pub const EPS_ON: f64 = LINEAR_RESOLUTION;

/// Separation threshold: deviations certified beyond this are *distinct*.
///
/// The factor of ten between [`EPS_ON`] and this value is the documented
/// guard band.
pub const EPS_OFF: f64 = 10.0 * LINEAR_RESOLUTION;

/// Minimum clearance of a cell sample point from every arrangement edge.
///
/// Cells too thin to host a sample with this clearance are slivers and the
/// operation refuses rather than classifying them from an uncertain point.
pub const SLIVER_FLOOR: f64 = 2.0 * EPS_OFF;

/// Two departure directions at a vertex closer than this (radians) are
/// treated as tangent and ordered by signed curvature.
pub const ANGLE_TIE: f64 = 1e-7;

/// Two departure directions at a vertex farther apart than this (radians)
/// are certified distinct. Separations between [`ANGLE_TIE`] and this value
/// are ambiguous.
pub const ANGLE_DISTINCT: f64 = 1e-6;

/// Ray directions shorter than this cosine against a surface normal are
/// grazing; point-in-solid ray casting retries with another direction.
pub const GRAZE_COSINE: f64 = 1e-4;

/// Result of a certified three-way magnitude comparison.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mag {
    /// Certified within [`EPS_ON`].
    On,
    /// Certified beyond [`EPS_OFF`].
    Off,
    /// Inside the guard band or not certifiable.
    Ambiguous,
}

/// Result of a certified three-way signed comparison.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// Certified within [`EPS_ON`] of zero.
    On,
    /// Certified above [`EPS_OFF`].
    Pos,
    /// Certified below `-EPS_OFF`.
    Neg,
    /// Inside the guard band or not certifiable.
    Ambiguous,
}

/// Classify an enclosure of a non-negative magnitude.
pub fn mag(m: Interval) -> Mag {
    if m.hi() <= EPS_ON {
        Mag::On
    } else if m.lo() > EPS_OFF {
        Mag::Off
    } else {
        Mag::Ambiguous
    }
}

/// Classify an enclosure of a signed quantity.
pub fn side(s: Interval) -> Side {
    if s.lo() >= -EPS_ON && s.hi() <= EPS_ON {
        Side::On
    } else if s.lo() > EPS_OFF {
        Side::Pos
    } else if s.hi() < -EPS_OFF {
        Side::Neg
    } else {
        Side::Ambiguous
    }
}

/// Point interval that never panics: NaN becomes the whole line, which every
/// classifier reports as ambiguous.
pub fn ipt(x: f64) -> Interval {
    if x.is_nan() {
        Interval::new(f64::NEG_INFINITY, f64::INFINITY)
    } else {
        Interval::point(x)
    }
}

/// Interval from two bounds in either order; NaN becomes the whole line.
pub fn ispan(a: f64, b: f64) -> Interval {
    if a.is_nan() || b.is_nan() {
        Interval::new(f64::NEG_INFINITY, f64::INFINITY)
    } else if a <= b {
        Interval::new(a, b)
    } else {
        Interval::new(b, a)
    }
}

/// Enclosure of `|s|` for a signed enclosure `s`.
pub fn iabs(s: Interval) -> Interval {
    if s.lo() >= 0.0 {
        s
    } else if s.hi() <= 0.0 {
        -s
    } else {
        ispan(0.0, (-s.lo()).max(s.hi()))
    }
}

/// Enclosure of `sqrt(max(x, 0))`; the whole half-line when undefined.
pub fn isqrt(x: Interval) -> Interval {
    x.sqrt()
        .unwrap_or_else(|| Interval::new(0.0, f64::INFINITY))
}

/// Enclosure of `min(a, b)`.
pub fn imin(a: Interval, b: Interval) -> Interval {
    ispan(a.lo().min(b.lo()), a.hi().min(b.hi()))
}

/// A vector of interval components.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IVec3 {
    /// X component.
    pub x: Interval,
    /// Y component.
    pub y: Interval,
    /// Z component.
    pub z: Interval,
}

impl IVec3 {
    /// Exact enclosure of a stored vector.
    pub fn of(v: Vec3) -> IVec3 {
        IVec3 {
            x: ipt(v.x),
            y: ipt(v.y),
            z: ipt(v.z),
        }
    }

    /// Enclosure of `a - b` for stored vectors.
    pub fn diff(a: Vec3, b: Vec3) -> IVec3 {
        IVec3::of(a).sub(IVec3::of(b))
    }

    /// Component-wise sum.
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: IVec3) -> IVec3 {
        IVec3 {
            x: self.x + o.x,
            y: self.y + o.y,
            z: self.z + o.z,
        }
    }

    /// Component-wise difference.
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: IVec3) -> IVec3 {
        IVec3 {
            x: self.x - o.x,
            y: self.y - o.y,
            z: self.z - o.z,
        }
    }

    /// Scale by an interval.
    pub fn scale(self, s: Interval) -> IVec3 {
        IVec3 {
            x: self.x * s,
            y: self.y * s,
            z: self.z * s,
        }
    }

    /// Dot product enclosure.
    pub fn dot(self, o: IVec3) -> Interval {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    /// Cross product enclosure.
    pub fn cross(self, o: IVec3) -> IVec3 {
        IVec3 {
            x: self.y * o.z - self.z * o.y,
            y: self.z * o.x - self.x * o.z,
            z: self.x * o.y - self.y * o.x,
        }
    }

    /// Squared norm enclosure.
    pub fn norm2(self) -> Interval {
        self.x.square() + self.y.square() + self.z.square()
    }

    /// Norm enclosure.
    pub fn norm(self) -> Interval {
        isqrt(self.norm2())
    }
}

/// Certified distance enclosure between two stored points.
pub fn point_distance(a: Vec3, b: Vec3) -> Interval {
    IVec3::diff(a, b).norm()
}

/// Three-way comparison of two stored points.
pub fn same_point(a: Vec3, b: Vec3) -> Mag {
    mag(point_distance(a, b))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guard_band_is_three_way() {
        let o = Vec3::new(1.0, 2.0, 3.0);
        assert_eq!(same_point(o, o + Vec3::new(1e-12, 0.0, 0.0)), Mag::On);
        assert_eq!(same_point(o, o + Vec3::new(1e-6, 0.0, 0.0)), Mag::Off);
        assert_eq!(same_point(o, o + Vec3::new(3e-8, 0.0, 0.0)), Mag::Ambiguous);
        assert_eq!(side(ipt(-1e-6)), Side::Neg);
        assert_eq!(side(ipt(f64::NAN)), Side::Ambiguous);
        assert_eq!(mag(ipt(f64::NAN)), Mag::Ambiguous);
    }
}
