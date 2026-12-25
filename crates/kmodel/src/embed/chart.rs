//! Paths of edges in the parameters of a plane.
//!
//! On a plane the parameters are linear in the position, so the path of an
//! edge is read off its Taylor polynomial instead of being fitted: one
//! enclosure per panel gives both the coefficients and the deviation. The
//! general [`crate::freeform::trace`] costs some hundred times as much.

use kgeom::vec::Vec3;

use super::sheet::length;
use crate::freeform::SplineSurface;
use crate::freeform::arc::{Arc, Span};
use crate::freeform::trace::{DEGREE, Panel, Trace};
use crate::ssi::num::{Iv, Jet, Num};

/// Taylor coefficients taken of an edge.
const ORDER: usize = 9;
/// Most panels of one edge.
const PANELS: usize = 4000;

/// The path of `arc` on the surface of a plane, off by `aim` beyond what the
/// edge is off the plane; `None` when that takes too many panels or the edge
/// is farther than `tol` from the plane.
pub(super) fn follow(
    surface: &SplineSurface,
    arc: &Arc,
    range: (f64, f64),
    (tol, aim): (f64, f64),
) -> Option<Trace> {
    let domain = surface.domain();
    let corner = surface.eval_derivs(domain.map(|d| d.0), 1);
    let (a, b) = (corner.du, corner.dv);
    let n = a.cross(b);
    let area = n.norm_sq();
    if area <= 0.0 || !area.is_finite() {
        return None;
    }
    let chart = Chart {
        o: corner.p,
        axes: [a, b],
        duals: [b.cross(n) * (1.0 / area), n.cross(a) * (1.0 / area)],
        from: domain.map(|d| d.0),
        // The copy of the plane, the products, and the change of basis.
        noise: 64.0 * f64::EPSILON * surface.reach().max(1.0),
    };
    let mut panels = Vec::new();
    for span in arc.spans(range) {
        let (mut from, mut h) = (span.lo, span.hi - span.lo);
        let least = 1e-11 * (range.1 - range.0);
        while from < span.hi {
            let to = if span.hi - from <= 1.25 * h {
                span.hi
            } else {
                from + h
            };
            if let Some((panel, off)) = chart.panel(arc, &span, (from, to))
                && off <= aim
            {
                if panel.deviation > tol {
                    return None;
                }
                panels.push(panel);
                h = (to - from) * if off < 0.02 * aim { 2.0 } else { 1.1 };
                from = to;
            } else {
                h = 0.5 * (to - from);
                if h < least {
                    return None;
                }
            }
            if panels.len() > PANELS {
                return None;
            }
        }
    }
    let deviation = panels.iter().fold(0.0, |d: f64, p| d.max(p.deviation));
    (!panels.is_empty()).then_some(Trace { panels, deviation })
}

/// `o + a u + b v`, with `u, v` counted from the low corner of the domain.
struct Chart {
    o: Vec3,
    axes: [Vec3; 2],
    duals: [Vec3; 2],
    from: [f64; 2],
    noise: f64,
}

/// Bernstein coefficients of `Σ c_k x^k`, `x = 2 s − 1`: the values of the
/// polar form at `i` ones and `n − i` minus ones.
fn bernstein(c: &[f64; DEGREE + 1]) -> [f64; DEGREE + 1] {
    let mut out = [0.0; DEGREE + 1];
    for (i, o) in out.iter_mut().enumerate() {
        // Coefficients of `(1 + z)^i (1 − z)^(n − i)`: symmetric functions.
        let mut e = [0.0; DEGREE + 1];
        e[0] = 1.0;
        for j in 0..DEGREE {
            let x = if j < i { 1.0 } else { -1.0 };
            for k in (1..=j + 1).rev() {
                e[k] += x * e[k - 1];
            }
        }
        let mut choose = 1.0;
        for k in 0..=DEGREE {
            *o += c[k] * e[k] / choose;
            choose = choose * (DEGREE - k) as f64 / (k + 1) as f64;
        }
    }
    out
}

impl Chart {
    /// One panel, and how far it is off the edge within the plane.
    fn panel(&self, arc: &Arc, span: &Span, (a, b): (f64, f64)) -> Option<(Panel, f64)> {
        let m = 0.5 * (a + b);
        let low = (Iv::pt(a) - Iv::pt(m)).div(Iv::pt(b) - Iv::pt(m)).lo();
        if !(low > -1.0 - 1e-3 && low < 0.0) {
            return None;
        }
        let centre = arc.about::<ORDER>(span, m, b, Jet::var(Iv::ZERO));
        let whole = arc.about::<ORDER>(span, m, b, Jet::var(Iv::new(low, 1.0)));
        let term = |k: usize| -> [Iv; 3] {
            let from = if k + 1 == ORDER { &whole } else { &centre };
            let shift = if k == 0 { self.o } else { Vec3::default() }.to_array();
            core::array::from_fn(|i| from[i].c[k] - Iv::pt(shift[i]))
        };
        let mut power = [[0.0; DEGREE + 1]; 2];
        let (mut whole_off, mut flat_off) = (0.0, 0.0);
        for (k, c) in core::array::from_fn::<_, ORDER, _>(term).iter().enumerate() {
            let p = Vec3::new(c[0].mid(), c[1].mid(), c[2].mid());
            let uv = self.duals.map(|d| d.dot(p));
            if k > DEGREE {
                let size = length(c);
                whole_off += size;
                flat_off += size;
                continue;
            }
            power[0][k] = uv[0];
            power[1][k] = uv[1];
            let [u, v] = self.axes.map(|x| x.to_array());
            let rest: [Iv; 3] = core::array::from_fn(|i| {
                c[i] - Iv::pt(u[i]) * Iv::pt(uv[0]) - Iv::pt(v[i]) * Iv::pt(uv[1])
            });
            whole_off += length(&rest);
        }
        let mut q = power.map(|c| bernstein(&c));
        // Neighbours share their ends exactly.
        for (i, t) in [(0, a), (DEGREE, b)] {
            let p = arc.eval(t) - self.o;
            let end = self.duals.map(|d| d.dot(p));
            let change = self.axes[0] * (end[0] - q[0][i]) + self.axes[1] * (end[1] - q[1][i]);
            whole_off += change.norm();
            flat_off += change.norm();
            q[0][i] = end[0];
            q[1][i] = end[1];
        }
        for (row, from) in q.iter_mut().zip(self.from) {
            for c in row {
                *c += from;
            }
        }
        // Powers of `low` exceed one by rounding alone.
        let slack = low.min(-1.0).abs().powi(ORDER as i32) * (1.0 + 1e-9);
        let deviation = whole_off * slack + self.noise;
        let fine = deviation.is_finite() && q.iter().flatten().all(|x| x.is_finite());
        fine.then_some((
            Panel {
                a,
                b,
                cell: [0, 0],
                q,
                turns: [0.0; 2],
                poles: [None; 2],
                deviation,
            },
            flat_off,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::embed::sheet::bernstein as value;
    use crate::freeform::make;
    use kgeom::vec::Point3;

    /// An ellipse and a line in a tilted plane: the path stays within its
    /// deviation, which is small, and turns where the ellipse does.
    #[test]
    fn paths_on_a_plane_stay_within_their_deviation() {
        let (x, y) = (Vec3::new(0.8, -0.6, 0.0), Vec3::new(0.48, 0.64, -0.6));
        let o = Point3::new(3.0, -1.0, 2.0);
        let side = make::segment(o - x * 4.0 - y * 4.0, o + x * 4.0 - y * 4.0).unwrap();
        let plane = make::extrusion(&side, y * 8.0).unwrap();
        let oval = Arc::Conic {
            o: o + x * 0.3,
            x: x * 3.0,
            y: y * 1.1,
        };
        let line = Arc::Line {
            o: o - y,
            d: x * 0.7 + y * 0.2,
        };
        for (arc, range, most) in [
            (oval, (0.5, 0.5 + core::f64::consts::TAU), 100),
            (line, (0.0, 2.0), 1),
        ] {
            let path = follow(&plane, &arc, range, (1e-7, 2e-10)).unwrap();
            let count = path.panels.len();
            assert!(
                path.deviation < 4e-10 && count <= most,
                "{} {count}",
                path.deviation
            );
            assert_eq!(path.panels[0].a, range.0);
            assert_eq!(path.panels.last().unwrap().b, range.1);
            for w in path.panels.windows(2) {
                assert_eq!((w[0].b, w[0].end(true)), (w[1].a, w[1].end(false)));
            }
            for p in &path.panels {
                for k in 0..=20 {
                    let s = k as f64 / 20.0;
                    let uv = [0, 1].map(|i| value(&p.q[i], s));
                    let gap = plane.eval(uv) - arc.eval(p.a + (p.b - p.a) * s);
                    assert!(gap.norm() <= p.deviation, "{gap:?} {}", p.deviation);
                }
            }
        }
        // Out of the plane by more than the tolerance.
        let off = Arc::Line {
            o: o + x.cross(y) * 2e-7,
            d: x,
        };
        assert!(follow(&plane, &off, (0.0, 1.0), (1e-7, 2e-10)).is_none());
    }
}
