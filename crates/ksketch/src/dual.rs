//! Forward-mode dual numbers for exact analytic Jacobians.
//!
//! A [`Dual`] carries a value and its gradient with respect to at most
//! [`SLOTS`] local unknowns of one constraint. Every residual in
//! [`crate::residual`] is written once over `Dual`, so its Jacobian row is the
//! analytic derivative of the same expression (no finite differences).
//!
//! Non-smooth points use a documented subgradient: `sqrt` at zero and `abs`
//! at zero have zero derivative.

use core::ops::{Add, Div, Mul, Neg, Sub};

/// Maximum number of distinct unknowns one constraint row may touch.
pub(crate) const SLOTS: usize = 16;

/// A value with its gradient over local slots.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Dual {
    pub(crate) v: f64,
    pub(crate) g: [f64; SLOTS],
}

impl Dual {
    /// A constant (zero gradient).
    pub(crate) const fn constant(v: f64) -> Self {
        Self { v, g: [0.0; SLOTS] }
    }

    /// The seed variable for slot `slot`.
    pub(crate) fn variable(v: f64, slot: usize) -> Self {
        let mut g = [0.0; SLOTS];
        if let Some(entry) = g.get_mut(slot) {
            *entry = 1.0;
        }
        Self { v, g }
    }

    fn map_grad(self, scale: f64) -> [f64; SLOTS] {
        let mut g = self.g;
        for entry in &mut g {
            *entry *= scale;
        }
        g
    }

    /// Square root; the derivative at zero is taken as zero.
    pub(crate) fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        if v > 0.0 {
            Self {
                v,
                g: self.map_grad(0.5 / v),
            }
        } else {
            Self::constant(v)
        }
    }

    /// Absolute value; the derivative at zero is taken as zero.
    pub(crate) fn abs(self) -> Self {
        if self.v > 0.0 {
            self
        } else if self.v < 0.0 {
            -self
        } else {
            Self::constant(0.0)
        }
    }

    /// `atan2(self, x)` in `(-π, π]` through the kernel's deterministic
    /// `atan2`; the derivative is `(x dy - y dx) / (x² + y²)` (zero at the
    /// origin).
    pub(crate) fn atan2(self, x: Dual) -> Self {
        let v = kcore::math::atan2(self.v, x.v);
        let den = self.v * self.v + x.v * x.v;
        if den <= 0.0 {
            return Self::constant(v);
        }
        let mut g = [0.0; SLOTS];
        for ((out, dy), dx) in g.iter_mut().zip(self.g).zip(x.g) {
            *out = (x.v * dy - self.v * dx) / den;
        }
        Self { v, g }
    }

    /// Multiplication by a constant.
    pub(crate) fn scale(self, k: f64) -> Self {
        Self {
            v: self.v * k,
            g: self.map_grad(k),
        }
    }
}

impl Add for Dual {
    type Output = Dual;
    fn add(self, rhs: Dual) -> Dual {
        let mut g = self.g;
        for (a, b) in g.iter_mut().zip(rhs.g) {
            *a += b;
        }
        Dual {
            v: self.v + rhs.v,
            g,
        }
    }
}

impl Sub for Dual {
    type Output = Dual;
    fn sub(self, rhs: Dual) -> Dual {
        let mut g = self.g;
        for (a, b) in g.iter_mut().zip(rhs.g) {
            *a -= b;
        }
        Dual {
            v: self.v - rhs.v,
            g,
        }
    }
}

impl Mul for Dual {
    type Output = Dual;
    fn mul(self, rhs: Dual) -> Dual {
        let mut g = [0.0; SLOTS];
        for ((out, a), b) in g.iter_mut().zip(self.g).zip(rhs.g) {
            *out = a * rhs.v + self.v * b;
        }
        Dual {
            v: self.v * rhs.v,
            g,
        }
    }
}

impl Div for Dual {
    type Output = Dual;
    fn div(self, rhs: Dual) -> Dual {
        let v = self.v / rhs.v;
        let mut g = [0.0; SLOTS];
        for ((out, a), b) in g.iter_mut().zip(self.g).zip(rhs.g) {
            *out = (a - v * b) / rhs.v;
        }
        Dual { v, g }
    }
}

impl Neg for Dual {
    type Output = Dual;
    fn neg(self) -> Dual {
        self.scale(-1.0)
    }
}

impl Add<f64> for Dual {
    type Output = Dual;
    fn add(self, rhs: f64) -> Dual {
        Dual {
            v: self.v + rhs,
            g: self.g,
        }
    }
}

impl Sub<f64> for Dual {
    type Output = Dual;
    fn sub(self, rhs: f64) -> Dual {
        Dual {
            v: self.v - rhs,
            g: self.g,
        }
    }
}

impl Mul<f64> for Dual {
    type Output = Dual;
    fn mul(self, rhs: f64) -> Dual {
        self.scale(rhs)
    }
}

/// A 2D vector of duals.
#[derive(Debug, Clone, Copy)]
pub(crate) struct V2 {
    pub(crate) x: Dual,
    pub(crate) y: Dual,
}

impl V2 {
    pub(crate) fn sub(self, rhs: V2) -> V2 {
        V2 {
            x: self.x - rhs.x,
            y: self.y - rhs.y,
        }
    }

    pub(crate) fn add(self, rhs: V2) -> V2 {
        V2 {
            x: self.x + rhs.x,
            y: self.y + rhs.y,
        }
    }

    pub(crate) fn dot(self, rhs: V2) -> Dual {
        self.x * rhs.x + self.y * rhs.y
    }

    pub(crate) fn cross(self, rhs: V2) -> Dual {
        self.x * rhs.y - self.y * rhs.x
    }

    /// Product with a scalar.
    pub(crate) fn times(self, k: Dual) -> V2 {
        V2 {
            x: self.x * k,
            y: self.y * k,
        }
    }

    /// Product with a constant.
    pub(crate) fn scale(self, k: f64) -> V2 {
        V2 {
            x: self.x * k,
            y: self.y * k,
        }
    }

    /// Quarter turn counter-clockwise.
    pub(crate) fn turned(self) -> V2 {
        V2 {
            x: -self.y,
            y: self.x,
        }
    }

    pub(crate) fn norm(self) -> Dual {
        self.dot(self).sqrt()
    }
}
