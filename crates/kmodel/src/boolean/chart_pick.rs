//! Chart choice on closed supports.
//!
//! * Sphere: the stereographic pole is the candidate (from a fixed,
//!   deterministic list) farthest from every charted carrier, so charted
//!   curves stay well conditioned and no curve passes through the pole.
//! * Torus: every carrier on a torus is a parallel (`v` constant) or a
//!   meridian (`u` constant). A chart polar about `u` needs a cut parallel
//!   that no charted meridian segment crosses and no charted parallel lies
//!   on; a chart polar about `v` needs such a cut meridian. The widest free
//!   gap decides; a set of segments that blocks both is refused.

use super::chart::Kind;
use super::model::Model;
use super::{BooleanError, internal};
use crate::geom::{Curve, Fr, TAU, norm_angle, torus_uv};
use kgeom::vec::Vec3;

/// Candidate pole directions (unit after normalization), in preference
/// order.
const POLES: [[f64; 3]; 14] = [
    [0.0, 0.0, 1.0],
    [0.0, 0.0, -1.0],
    [1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, -1.0, 0.0],
    [0.577_350_269_2, 0.577_350_269_2, 0.577_350_269_2],
    [-0.577_350_269_2, 0.577_350_269_2, 0.577_350_269_2],
    [0.577_350_269_2, -0.577_350_269_2, 0.577_350_269_2],
    [0.577_350_269_2, 0.577_350_269_2, -0.577_350_269_2],
    [-0.577_350_269_2, -0.577_350_269_2, 0.577_350_269_2],
    [-0.577_350_269_2, 0.577_350_269_2, -0.577_350_269_2],
    [0.577_350_269_2, -0.577_350_269_2, -0.577_350_269_2],
    [-0.577_350_269_2, -0.577_350_269_2, -0.577_350_269_2],
];

/// Further candidates in general position, for a sphere whose carriers run
/// through (nearly) every one of [`POLES`]: three great circles do, when the
/// sphere's frame is turned by an eighth against them.
const OBLIQUE: [[f64; 3]; 4] = [
    [0.313, 0.241, 0.919],
    [-0.871, 0.347, 0.347],
    [0.229, -0.941, -0.249],
    [-0.411, -0.283, -0.867],
];

/// Stereographic chart of a sphere suited to the given segments.
pub fn sphere_pole(m: &Model, f: &Fr, rad: f64, segs: &[usize]) -> Kind {
    let mut carriers: Vec<usize> = segs.iter().map(|&g| m.segs[g].carrier).collect();
    carriers.sort_unstable();
    carriers.dedup();
    let mut best: Option<(f64, Vec3)> = None;
    for (k, raw) in POLES.into_iter().chain(OBLIQUE).enumerate() {
        if k == POLES.len() && best.is_some_and(|(score, _)| score > 1e-3 * rad) {
            break;
        }
        let local = Vec3::from_array(raw);
        let Some(d) = (f.x * local.x + f.y * local.y + f.z * local.z).normalized() else {
            continue;
        };
        let pole = f.o + d * rad;
        let score = carriers
            .iter()
            .map(|&c| m.carriers[c].curv.dist_full(pole).lo())
            .fold(f64::INFINITY, f64::min);
        if best.is_none_or(|(b, _)| score > b) {
            best = Some((score, d));
        }
    }
    let p = best.map_or(f.z, |(_, d)| d);
    // A basis orthogonal to the pole, derived from the sphere frame.
    let hint = if p.dot(f.x).abs() < 0.9 { f.x } else { f.y };
    let e1 = (hint - p * hint.dot(p)).normalized().unwrap_or(f.x);
    let e2 = p.cross(e1);
    Kind::Stereo {
        o: f.o,
        rad,
        p,
        e1,
        e2,
    }
}

/// Merge angular arcs `(start, length)` and return the widest free gap as
/// `(width, center)`; `None` when the arcs cover the circle.
fn widest_gap(arcs: Vec<(f64, f64)>) -> Option<(f64, f64)> {
    if arcs.is_empty() {
        return Some((TAU, 0.5 * TAU));
    }
    if arcs.iter().any(|a| a.1 >= TAU) {
        return None;
    }
    // Closed intervals within [0, 2π], arcs across the origin split in two.
    let mut iv: Vec<(f64, f64)> = Vec::new();
    for (s, l) in arcs {
        let s = norm_angle(s);
        if s + l > TAU {
            iv.push((s, TAU));
            iv.push((0.0, s + l - TAU));
        } else {
            iv.push((s, s + l));
        }
    }
    iv.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (a, b) in iv {
        match merged.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => merged.push((a, b)),
        }
    }
    let n = merged.len();
    let mut best: Option<(f64, f64)> = None;
    for i in 0..n {
        let a = merged[i].1;
        let b = if i + 1 < n {
            merged[i + 1].0
        } else {
            merged[0].0 + TAU
        };
        let w = b - a;
        if w > 0.0 && best.is_none_or(|(bw, _)| w > bw) {
            best = Some((w, norm_angle(0.5 * (a + b))));
        }
    }
    best
}

/// Torus chart suited to the given segments.
pub fn torus_cut(
    m: &Model,
    s: usize,
    f: &Fr,
    big: f64,
    small: f64,
    segs: &[usize],
) -> Result<Kind, BooleanError> {
    let sp = &m.supports[s];
    // Blocked arcs for a cut parallel (v) and for a cut meridian (u).
    let mut block_v: Vec<(f64, f64)> = Vec::new();
    let mut block_u: Vec<(f64, f64)> = Vec::new();
    let uv = |v: usize| {
        let (u0, v0) = torus_uv(f, big, m.verts[v].p);
        (
            sp.vtheta.get(&v).copied().unwrap_or(u0),
            sp.vh.get(&v).copied().unwrap_or(v0),
        )
    };
    for &g in segs {
        let sg = &m.segs[g];
        let Curve::Circle(cf, r) = m.carriers[sg.carrier].curv else {
            return Err(internal("non-circular carrier on a torus"));
        };
        let parallel = cf.z.cross(f.z).norm() < 0.5;
        let sweep = sg.t1 - sg.t0;
        if parallel {
            let v = norm_angle(kcore::math::atan2(f.local(cf.o).z, r - big));
            block_v.push((v, 0.0));
            if sg.ring {
                block_u.push((0.0, TAU));
            } else {
                let (ua, _) = uv(sg.v[0]);
                let sgn = if cf.z.dot(f.z) > 0.0 { 1.0 } else { -1.0 };
                block_u.push(if sgn > 0.0 {
                    (ua, sweep)
                } else {
                    (ua - sweep, sweep)
                });
            }
        } else {
            let u = f.angle_of(cf.o);
            block_u.push((u, 0.0));
            if sg.ring {
                block_v.push((0.0, TAU));
            } else {
                let (_, va) = uv(sg.v[0]);
                let tangential = f.radial(u + core::f64::consts::FRAC_PI_2);
                let sgn = if cf.z.dot(-tangential) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                block_v.push(if sgn > 0.0 {
                    (va, sweep)
                } else {
                    (va - sweep, sweep)
                });
            }
        }
    }
    let gv = widest_gap(block_v);
    let gu = widest_gap(block_u);
    let min_gap = 1e-6;
    match (gv, gu) {
        (Some((wv, cv)), gu) if wv > min_gap && gu.is_none_or(|(wu, _)| wv >= wu) => {
            Ok(Kind::TorusU {
                f: *f,
                big,
                small,
                cut: cv,
            })
        }
        (_, Some((wu, cu))) if wu > min_gap => Ok(Kind::TorusV {
            f: *f,
            big,
            small,
            cut: cu,
        }),
        _ => Err(BooleanError::NonRepresentableIntersection {
            what: "torus region winding around both of its directions",
            at: f.o.to_array(),
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaps_wrap_around_the_origin() {
        let g = widest_gap(vec![(1.0, 0.5), (6.0, 1.0)]).unwrap();
        // Covered: [1, 1.5] and [6, 7] ≡ [6, 2π] ∪ [0, 0.717]; widest gap
        // is (1.5, 6).
        assert!((g.0 - 4.5).abs() < 1e-12 && (g.1 - 3.75).abs() < 1e-12);
        assert!(widest_gap(vec![(0.0, TAU)]).is_none());
        assert!(widest_gap(vec![(0.5, 4.0), (4.0, 3.0)]).is_none());
        let g = widest_gap(vec![(0.5, 0.1), (1.0, 0.1), (2.0, 5.0)]).unwrap();
        // Covered: [0, 0.717], [0.5, 0.6], [1, 1.1], [2, 2π]; widest gap is
        // (1.1, 2).
        assert!(
            (g.0 - 0.9).abs() < 1e-12 && (g.1 - 1.55).abs() < 1e-12,
            "{g:?}"
        );
    }

    /// Points at and beside the pole of a sphere chart lie in its unbounded
    /// part, wherever rounding leaves the pole.
    #[test]
    fn the_pole_is_charted_far_out() {
        for d in [
            [-0.2857, -0.0311, -0.9577],
            [0.0, 0.0, 1.0],
            [0.6, 0.0, 0.8],
        ] {
            let p = Vec3::from_array(d).normalized().unwrap();
            let e1 = p.cross(Vec3::new(0.3, 0.9, 0.1)).normalized().unwrap();
            let (o, rad) = (Vec3::new(0.2, 0.1, 0.5), 0.8);
            let kind = Kind::Stereo {
                o,
                rad,
                p,
                e1,
                e2: p.cross(e1),
            };
            for beside in [0.0, 1e-17, 1e-12, 1e-9, 1e-7, 1e-6, 1e-5] {
                let q = kind.map(o + (p + e1 * beside) * rad);
                let far = (q[0] * q[0] + q[1] * q[1]).sqrt();
                let exact = 2.0 * rad / f64::max(beside, 1e-8);
                assert!((far / exact - 1.0).abs() < 1e-3, "{beside}: {q:?}");
            }
        }
    }
}
