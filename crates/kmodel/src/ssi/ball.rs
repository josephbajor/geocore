//! Midpoint–radius intervals for long certified computations.
//!
//! [`Iv`] rounds both bounds outward after every operation, which costs a
//! hundred times the operation itself. A [`Ball`] carries one value and one
//! radius that absorbs the rounding of both, in branch-free arithmetic a few
//! times the cost of plain floats. Through [`Num`] every curve formula works
//! on it unchanged. Products of wide balls are up to half again wider than
//! interval products, so it serves where enclosures are narrow.

use core::ops::{Add, Mul, Neg, Sub};

use super::num::{Iv, Num};

/// All `x` with `|x − mid| ≤ radius`; an infinite or NaN member means
/// "unknown".
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ball {
    mid: f64,
    radius: f64,
}

/// Covers the rounding of a radius formed by up to eight operations.
const UP: f64 = 1.0 + 8.0 * f64::EPSILON;
/// Covers underflow.
const TINY: f64 = 1e-300;

impl Ball {
    fn of(mid: f64, radius: f64) -> Ball {
        Ball {
            mid,
            radius: (radius + f64::EPSILON * mid.abs()) * UP + TINY,
        }
    }

    fn unknown() -> Ball {
        Ball {
            mid: 0.0,
            radius: f64::INFINITY,
        }
    }

    /// The ball about `mid` with this radius.
    pub(crate) fn about(mid: f64, radius: f64) -> Ball {
        Ball { mid, radius }
    }

    /// The smallest ball holding an interval, rounded up.
    pub(crate) fn around(i: Iv) -> Ball {
        if !i.is_finite() {
            return Ball::unknown();
        }
        let mid = i.mid();
        if i.lo() == i.hi() {
            return Ball::about(mid, 0.0);
        }
        Ball::of(mid, (i.hi() - mid).max(mid - i.lo()))
    }

    /// Whether the ball bounds anything.
    pub(crate) fn is_finite(self) -> bool {
        self.mid.is_finite() && self.radius.is_finite()
    }

    /// Largest magnitude of a member.
    pub(crate) fn mag(self) -> f64 {
        (self.mid.abs() + self.radius).next_up()
    }

    /// As an outward-rounded interval.
    pub(crate) fn interval(self) -> Iv {
        if self.is_finite() {
            Iv::new(
                (self.mid - self.radius).next_down(),
                (self.mid + self.radius).next_up(),
            )
        } else {
            Iv::WHOLE
        }
    }
}

impl Add for Ball {
    type Output = Ball;
    fn add(self, o: Ball) -> Ball {
        Ball::of(self.mid + o.mid, self.radius + o.radius)
    }
}

impl Sub for Ball {
    type Output = Ball;
    fn sub(self, o: Ball) -> Ball {
        Ball::of(self.mid - o.mid, self.radius + o.radius)
    }
}

impl Neg for Ball {
    type Output = Ball;
    fn neg(self) -> Ball {
        Ball {
            mid: -self.mid,
            radius: self.radius,
        }
    }
}

impl Mul for Ball {
    type Output = Ball;
    fn mul(self, o: Ball) -> Ball {
        Ball::of(
            self.mid * o.mid,
            self.mid.abs() * o.radius + self.radius * (o.mid.abs() + o.radius),
        )
    }
}

impl Num for Ball {
    fn cst(x: f64) -> Ball {
        Ball {
            mid: x,
            radius: 0.0,
        }
    }

    fn div(self, o: Ball) -> Ball {
        let least = (o.mid.abs() - o.radius) * (1.0 - 4.0 * f64::EPSILON);
        if least > 0.0 && self.is_finite() && o.is_finite() {
            let q = self.mid / o.mid;
            // q' − q = ((a' − a) − q (b' − b)) / b'.
            Ball::of(q, (self.radius + q.abs() * UP * o.radius) / least)
        } else {
            Ball::unknown()
        }
    }

    fn sqrt(self) -> Ball {
        if !self.is_finite() {
            return Ball::unknown();
        }
        let least = (self.mid - self.radius) * (1.0 - 4.0 * f64::EPSILON);
        if least > 0.0 {
            let root = self.mid.sqrt();
            Ball::of(
                root,
                self.radius / ((root + least.sqrt()) * (1.0 - 4.0 * f64::EPSILON)),
            )
        } else {
            let most = (self.mid + self.radius).max(0.0).sqrt();
            Ball::of(0.5 * most, 0.5 * most)
        }
    }

    fn sincos(self) -> (Ball, Ball) {
        // Also refuses NaN.
        if !(self.radius <= 1.0 && self.mid.is_finite()) {
            let any = Ball::about(0.0, 1.0);
            return (any, any);
        }
        let (s, c) = kcore::math::sincos(self.mid);
        let r = self.radius;
        let bound = |slope: f64| slope.abs() * r + 0.5 * r * r + 4.0 * f64::EPSILON;
        (Ball::of(s, bound(c)), Ball::of(c, bound(s)))
    }

    fn mid(self) -> f64 {
        self.mid
    }

    fn straddles_zero(self) -> bool {
        self.mid.abs() <= self.radius
    }

    fn turn(m: usize, n: usize) -> (Ball, Ball) {
        let t = core::f64::consts::TAU * m as f64 / n as f64;
        Ball::of(t, 4.0 * f64::EPSILON * t).sincos()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ssi::num::Jet;

    /// The same composition in balls, intervals and floats.
    fn f<T: Num>(t: Jet<T, 6>) -> Jet<T, 6> {
        let (s, c) = t.scale(3.0).sincos();
        (t.sq().add_s(T::cst(1.0))).sqrt() * s.div(c.add_s(T::cst(2.5))) - t
    }

    #[test]
    fn balls_enclose_what_intervals_and_samples_say() {
        for k in 0..60 {
            let t = -3.0 + 0.1 * f64::from(k);
            for w in [0.0, 1e-12, 1e-3, 0.05] {
                let ball = f(Jet::var(Ball::about(t, w)));
                let wide = f(Jet::var(Iv::new(t - w, t + w)));
                for u in [t - w, t - 0.3 * w, t, t + w] {
                    let x = f::<f64>(Jet::var(u));
                    let near = f(Jet::var(Iv::pt(u)));
                    for j in 0..6 {
                        let b = ball.c[j].interval();
                        // The point interval holds the true value.
                        assert!(b.lo() <= near.c[j].hi() && near.c[j].lo() <= b.hi());
                        assert!(
                            b.inflate(1e-12 * (1.0 + x.c[j].abs()))
                                .meet(Iv::pt(x.c[j]))
                                .is_some()
                        );
                    }
                }
                for j in 0..3 {
                    let (a, b) = (ball.c[j].interval().width(), wide.c[j].width());
                    assert!(a <= 3.0 * b + 1e-12, "{t} {w} {j}: {a} {b}");
                }
            }
        }
        assert!(!Ball::cst(1.0).div(Ball::about(0.1, 0.2)).is_finite());
        assert!(!Ball::cst(f64::NAN).is_finite());
        assert_eq!(Ball::cst(f64::NAN).interval(), Iv::WHOLE);
        let root = Ball::about(0.1, 0.2).sqrt().interval();
        assert!(root.lo() <= 0.0 && root.hi() >= 0.3_f64.sqrt());
    }
}
