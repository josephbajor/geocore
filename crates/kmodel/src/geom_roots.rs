//! Certified isolation of the points where a curve crosses a surface.
//!
//! The surface's implicit function `F` (zero exactly on the surface) is
//! composed with the curve's parameterization, `f(t) = F(c(t))`, and the
//! parameter range is subdivided with interval enclosures of `f` and `f'`:
//!
//! * a piece whose enclosure of `f` excludes zero holds no root (certified);
//! * a piece whose enclosure of `f'` excludes zero is strictly monotone and
//!   holds at most one root (certified);
//! * any other piece is split, down to a width floor below which the
//!   configuration is a near-double root (a tangency) and is refused.
//!
//! Adjacent monotone pieces with the same slope sign are merged (the union
//! is monotone), so a root sitting exactly on a split point is counted once.
//! A run holds a root iff the certified signs at its two ends differ; the
//! root is then refined by bisection. No root can be missed, and every
//! reported root is isolated.

use crate::geom::{Curve, Surface, TAU};
use crate::numeric::{ipt, ispan};

/// Initial number of uniform pieces.
const START: usize = 32;
/// Width floor of a piece, relative to the range.
const MIN_REL_WIDTH: f64 = 1e-11;
/// Work cap on the number of pieces examined.
const MAX_PIECES: usize = 40_000;

#[derive(Debug, Clone, Copy)]
enum Piece {
    /// No root; certified sign of `f` over the piece.
    Excluded(i8),
    /// Strictly monotone; certified sign of `f'`.
    Monotone(i8),
}

/// Certified sign of `f` at one parameter, `None` within the enclosure.
fn sign_at(c: &Curve, s: &Surface, t: f64) -> Option<i8> {
    let f = s.implicit(c.ieval(ipt(t))).0;
    if f.lo() > 0.0 {
        Some(1)
    } else if f.hi() < 0.0 {
        Some(-1)
    } else {
        None
    }
}

/// Parameters in `[t0, t1]` where `c` crosses `s`, or `None` when a root
/// cannot be isolated (a tangency or a near-double root). For closed curves
/// pass the full period; roots are then reported in `[0, 2π)`.
pub fn curve_surface_roots(c: &Curve, s: &Surface, t0: f64, t1: f64) -> Option<Vec<f64>> {
    if !t0.is_finite() || !t1.is_finite() || t1 <= t0 {
        return None;
    }
    let closed = c.is_closed() && (t1 - t0 - TAU).abs() <= 1e-12;
    let min_w = MIN_REL_WIDTH * (t1 - t0);
    let mut stack: Vec<(f64, f64)> = (0..START)
        .rev()
        .map(|k| {
            let a = t0 + (t1 - t0) * (k as f64) / (START as f64);
            let b = if k + 1 == START {
                t1
            } else {
                t0 + (t1 - t0) * ((k + 1) as f64) / (START as f64)
            };
            (a, b)
        })
        .collect();
    let mut pieces: Vec<(f64, f64, Piece)> = Vec::new();
    let mut seen = 0usize;
    while let Some((a, b)) = stack.pop() {
        seen += 1;
        if seen > MAX_PIECES {
            return None;
        }
        let t = ispan(a, b);
        let (f, g) = s.implicit(c.ieval(t));
        if f.lo() > 0.0 {
            pieces.push((a, b, Piece::Excluded(1)));
            continue;
        }
        if f.hi() < 0.0 {
            pieces.push((a, b, Piece::Excluded(-1)));
            continue;
        }
        let d = g.dot(c.ideriv(t));
        if d.lo() > 0.0 {
            pieces.push((a, b, Piece::Monotone(1)));
            continue;
        }
        if d.hi() < 0.0 {
            pieces.push((a, b, Piece::Monotone(-1)));
            continue;
        }
        if b - a <= min_w {
            return None;
        }
        let m = 0.5 * (a + b);
        // Depth-first in parameter order: push the right half first.
        stack.push((m, b));
        stack.push((a, m));
    }
    // The stack discipline emits pieces in increasing parameter order.
    let n = pieces.len();
    if n == 0 {
        return Some(Vec::new());
    }
    // Maximal runs of adjacent monotone pieces with one slope sign.
    let mut runs: Vec<(f64, f64, usize, usize)> = Vec::new(); // (a, b, first, last)
    let mut i = 0;
    while i < n {
        if let Piece::Monotone(ds) = pieces[i].2 {
            let mut j = i;
            while j + 1 < n && matches!(pieces[j + 1].2, Piece::Monotone(e) if e == ds) {
                j += 1;
            }
            runs.push((pieces[i].0, pieces[j].1, i, j));
            i = j + 1;
        } else {
            i += 1;
        }
    }
    // On a closed curve the first and last runs may be one run across the
    // parameter origin.
    let mut wrap_join = false;
    if closed && runs.len() >= 2 {
        let (first, last) = (runs[0], runs[runs.len() - 1]);
        if first.2 == 0
            && last.3 == n - 1
            && matches!((pieces[0].2, pieces[n - 1].2), (Piece::Monotone(a), Piece::Monotone(b)) if a == b)
        {
            wrap_join = true;
        }
    } else if closed && runs.len() == 1 && runs[0].2 == 0 && runs[0].3 == n - 1 {
        // Monotone over the whole period: impossible for a periodic `f`.
        return None;
    }
    if wrap_join {
        let last = runs.pop()?;
        runs[0].0 = last.0 - TAU;
        runs[0].2 = last.2;
    }
    // Sign at a run end: certified directly, or from the excluded piece on
    // the other side; a neighbouring run of opposite slope means a near
    // extremum at zero (tangency).
    let neighbour = |idx: usize, left: bool| -> Option<Piece> {
        if left {
            if idx > 0 {
                Some(pieces[idx - 1].2)
            } else if closed {
                Some(pieces[n - 1].2)
            } else {
                None
            }
        } else if idx + 1 < n {
            Some(pieces[idx + 1].2)
        } else if closed {
            Some(pieces[0].2)
        } else {
            None
        }
    };
    let end_sign = |t: f64, idx: usize, left: bool| -> Option<i8> {
        if let Some(sg) = sign_at(c, s, t) {
            return Some(sg);
        }
        match neighbour(idx, left) {
            Some(Piece::Excluded(sg)) => Some(sg),
            _ => None,
        }
    };
    let mut roots = Vec::new();
    for &(a, b, first, last) in &runs {
        let sa = end_sign(a, first, true)?;
        let sb = end_sign(b, last, false)?;
        if sa == sb {
            continue;
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if m <= lo || m >= hi {
                break;
            }
            match sign_at(c, s, m) {
                Some(sg) if sg == sa => lo = m,
                Some(_) => hi = m,
                None => {
                    lo = m;
                    hi = m;
                    break;
                }
            }
        }
        let t = 0.5 * (lo + hi);
        roots.push(if closed {
            crate::geom::norm_angle(t)
        } else {
            t
        });
    }
    roots.sort_by(f64::total_cmp);
    Some(roots)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{ConeG, Fr};
    use kgeom::vec::Vec3;

    fn world() -> Fr {
        Fr {
            o: Vec3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
        }
    }

    #[test]
    fn line_crosses_torus_four_times() {
        let t = Surface::Torus(world(), 3.0, 1.0);
        let l = Curve::Line {
            o: Vec3::new(-10.0, 0.0, 0.0),
            d: Vec3::new(1.0, 0.0, 0.0),
        };
        let r = curve_surface_roots(&l, &t, 0.0, 20.0).unwrap();
        assert_eq!(r.len(), 4);
        for (got, want) in r.iter().zip([6.0, 8.0, 12.0, 14.0]) {
            assert!((got - want).abs() < 1e-12, "{r:?}");
        }
        // A line grazing the outer equator is a near-double root: refused.
        let g = Curve::Line {
            o: Vec3::new(-10.0, 4.0, 0.0),
            d: Vec3::new(1.0, 0.0, 0.0),
        };
        assert!(curve_surface_roots(&g, &t, 0.0, 20.0).is_none());
    }

    #[test]
    fn tilted_circle_crosses_cone_and_sphere() {
        let f = world();
        let cone = Surface::Cone(ConeG {
            f,
            r: 1.0,
            sa: 0.6,
            ca: 0.8,
        });
        // A circle of radius 2 in the plane y = 0 centred at (0, 0, 1): it
        // crosses the cone where its points have ρ = 1 + 0.75 z.
        let c = Curve::Circle(
            Fr {
                o: Vec3::new(0.0, 0.0, 1.0),
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 0.0, 1.0),
                z: Vec3::new(0.0, -1.0, 0.0),
            },
            2.0,
        );
        let r = curve_surface_roots(&c, &cone, 0.0, TAU).unwrap();
        assert!(!r.is_empty() && r.len().is_multiple_of(2), "{r:?}");
        for t in &r {
            let p = c.eval(*t);
            assert!(cone.signed_dist(p).lo().abs() < 1e-12, "{p:?}");
        }
        let sphere = Surface::Sphere(f, 1.5);
        let r = curve_surface_roots(&c, &sphere, 0.0, TAU).unwrap();
        assert_eq!(r.len(), 2);
    }
}
