//! Periodic band faces beyond the cylinder-like `u` band.
//!
//! Three extensions of the seam-cut band case ([`super::face_case_b`]):
//!
//! * **Certified chart ranges.** A loop's coordinate range in either
//!   parameter direction is enclosed from its pcurves' authored source data
//!   ([`kgeom::curve2d::Curve2d::source_affine_range`]), shifted by each
//!   fin's whole-period chart selection. A certifier-minted inverse sphere
//!   chart pcurve ([`kgraph::SphericalCirclePcurve`]) has no affine source
//!   form; its verified chart window (checked at minting to enclose the
//!   whole pcurve) is the enclosure instead.
//! * **Bands on a doubly periodic surface** (a torus cut by planes normal to
//!   its axis). Across a periodic direction a `+1` and a `-1` winding loop
//!   always bound a band (the face runs from the `+1` loop upward to the
//!   next copy of the `-1` loop), so the only question is separation: the
//!   two certified ranges, placed on the tessellation chains' own branches,
//!   must be disjoint modulo the period. The `-1` chain is then moved by
//!   whole periods to the first copy above the `+1` chain.
//! * **Seam placement.** The band is cut along the straight chart segment
//!   from the `+1` chain's start to the `-1` chain's start. When that
//!   segment's `u` extent meets a hole's `u` extent (modulo the period) —
//!   ring starts are fixed by their carriers' parameter origins, so this
//!   happens whenever a hole sits at a ring's origin — both chains are
//!   rotated to start at existing frozen samples whose seam is clear of
//!   every hole, the clearest such pair first. The segment must not meet
//!   either chain away from its own ends (exact orientation signs decide),
//!   as it does when a boundary rises and falls beside a ring start; a
//!   default seam that does is replaced by the same search. Rotation only relabels which
//!   frozen vertex starts the closed chain; samples before the new start
//!   move by one winding period.
//! * **Bands winding in `v`** (a torus cut by planes through its axis). The
//!   chart is transposed: chains swap coordinates and reverse (restoring
//!   the material-left convention, which negates windings), the surface is
//!   evaluated through [`Transposed`], and triangle orientation flips
//!   because `∂v × ∂u = −(∂u × ∂v)`.

use core::any::Any;

use kcore::interval::Interval;
use kcore::predicates::{Orientation, orient2d};
use kgeom::aabb::Aabb3;
use kgeom::curve2d::Curve2d;
use kgeom::param::ParamRange;
use kgeom::surface::{Degeneracy, Dir, Surface, SurfaceDerivs};
use kgeom::vec::Vec2;

use super::TessellationError;
use super::{LoopSourceVerticalRange, PERIODIC_LOOP_VERTICAL_SEPARATION, Result, UvChain};
use crate::entity::FinId;
use crate::geom::{Curve2dGeom, SurfaceGeom};
use crate::store::Store;

/// Enclosure of `coordinate` (`0` = u, `1` = v) over a pcurve's active
/// range from its authored source data, or for a minted inverse sphere
/// chart from its verified chart window.
pub(super) fn source_coordinate_range(
    curve: &Curve2dGeom,
    range: ParamRange,
    coordinate: usize,
) -> Option<Interval> {
    let linear = if coordinate == 0 {
        Vec2::new(1.0, 0.0)
    } else {
        Vec2::new(0.0, 1.0)
    };
    if let Some(interval) = curve.as_curve().source_affine_range(range, linear, 0.0) {
        return Some(interval);
    }
    let Curve2dGeom::SphericalCircle(pcurve) = curve else {
        return None;
    };
    let window = pcurve.bounding_box(range);
    let (lo, hi) = if coordinate == 0 {
        (window.min.x, window.max.x)
    } else {
        (window.min.y, window.max.y)
    };
    (lo.is_finite() && hi.is_finite() && lo <= hi).then(|| Interval::new(lo, hi))
}

/// Certified range of one loop's `coordinate` in its pcurves' charts,
/// including whole-period chart shifts when `period` exists. Loops without
/// any pcurve are `Pcurveless`; partially covered loops and missing
/// enclosures are `Unavailable`.
pub(super) fn loop_chart_range(
    store: &Store,
    fins: &[FinId],
    coordinate: usize,
    period: Option<f64>,
) -> Result<LoopSourceVerticalRange> {
    let mut covered = 0_usize;
    let mut result: Option<Interval> = None;
    for &fin in fins {
        let Some(use_) = store.get(fin)?.pcurve else {
            continue;
        };
        covered += 1;
        let shift = use_.chart().period_shifts()[coordinate];
        let offset = match (shift, period) {
            (0, _) => 0.0,
            (turns, Some(period)) => f64::from(turns) * period,
            (_, None) => return Ok(LoopSourceVerticalRange::Unavailable),
        };
        let curve = store.get(use_.curve())?;
        let Some(range) = source_coordinate_range(curve, use_.range(), coordinate) else {
            return Ok(LoopSourceVerticalRange::Unavailable);
        };
        let shifted = Interval::new(range.lo() + offset, range.hi() + offset);
        result = Some(match result {
            Some(current) => Interval::new(
                current.lo().min(shifted.lo()),
                current.hi().max(shifted.hi()),
            ),
            None => shifted,
        });
    }
    if covered == 0 {
        return Ok(LoopSourceVerticalRange::Pcurveless);
    }
    if covered != fins.len() {
        return Ok(LoopSourceVerticalRange::Unavailable);
    }
    Ok(result.map_or(
        LoopSourceVerticalRange::Unavailable,
        LoopSourceVerticalRange::Certified,
    ))
}

fn unsupported() -> TessellationError {
    TessellationError::Unsupported {
        capability: PERIODIC_LOOP_VERTICAL_SEPARATION,
    }
}

/// The chain's `v` samples (including its closing point).
fn chain_v(chain: &UvChain) -> impl Iterator<Item = f64> + '_ {
    chain
        .uvs
        .iter()
        .map(|uv| uv.y)
        .chain(core::iter::once(chain.close_uv.y))
}

/// The certified `v` range of a chain on the chain's own branch: the chart
/// range moved by the whole period that puts every chain sample inside it.
fn chain_interval(chain: &UvChain, period: f64) -> Result<Interval> {
    let LoopSourceVerticalRange::Certified(range) = chain.chart_range[1] else {
        return Err(unsupported());
    };
    let count = chain.uvs.len() + 1;
    let mean = chain_v(chain).sum::<f64>() / count as f64;
    let middle = 0.5 * (range.lo() + range.hi());
    let turns = ((mean - middle) / period).round();
    if !turns.is_finite() {
        return Err(unsupported());
    }
    let shift = turns * period;
    let (lo, hi) = (range.lo() + shift, range.hi() + shift);
    let slack = 1.0e-9 * (1.0 + lo.abs().max(hi.abs()));
    if chain_v(chain).any(|v| v < lo - slack || v > hi + slack) {
        return Err(unsupported());
    }
    Ok(Interval::new(lo - slack, hi + slack))
}

/// Whole-period `v` shift that puts the `-1` (top) chain on the first copy
/// above the `+1` (bottom) chain of a band across the periodic direction of
/// period `period`. Certified ranges are required; complete pcurveless
/// loops compare sampled means (the same fallback as the non-periodic case).
pub(super) fn periodic_band_shift(bottom: &UvChain, top: &UvChain, period: f64) -> Result<f64> {
    if matches!(
        (bottom.chart_range[1], top.chart_range[1]),
        (
            LoopSourceVerticalRange::Pcurveless,
            LoopSourceVerticalRange::Pcurveless
        )
    ) {
        let mean = |chain: &UvChain| chain_v(chain).sum::<f64>() / (chain.uvs.len() + 1) as f64;
        let (b, t) = (mean(bottom), mean(top));
        let turns = ((b - t) / period).floor() + 1.0;
        return Ok(turns * period);
    }
    let low = chain_interval(bottom, period)?;
    let high = chain_interval(top, period)?;
    if low.width() + high.width() >= period {
        return Err(unsupported());
    }
    let turns = ((low.hi() - high.lo()) / period).floor() + 1.0;
    let shift = turns * period;
    if !(high.lo() + shift > low.hi() && high.hi() + shift < low.lo() + period) {
        return Err(unsupported());
    }
    Ok(shift)
}

/// Whether `[a, b]` meets `[c, d]` shifted by some whole period.
fn circular_overlap((a, b): (f64, f64), (c, d): (f64, f64), period: f64) -> bool {
    let first = ((a - d) / period).floor();
    let last = ((b - c) / period).ceil();
    if !(first.is_finite() && last.is_finite()) || last - first > 4.0 {
        return true;
    }
    let mut k = first;
    while k <= last {
        if c + k * period <= b && d + k * period >= a {
            return true;
        }
        k += 1.0;
    }
    false
}

/// Least circular distance between `[a, b]` and `[c, d]`.
fn circular_gap((a, b): (f64, f64), (c, d): (f64, f64), period: f64) -> f64 {
    if circular_overlap((a, b), (c, d), period) {
        return 0.0;
    }
    let below = (a - d).rem_euclid(period);
    let above = (c - b).rem_euclid(period);
    below.min(above)
}

fn u_extent(chain: &UvChain) -> (f64, f64) {
    chain
        .uvs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), uv| {
            (lo.min(uv.x), hi.max(uv.x))
        })
}

/// Restart a closed chain winding `[w, 0]` at sample `start`.
fn rotate(chain: &mut UvChain, start: usize, period: f64) {
    if start == 0 || start >= chain.uvs.len() {
        return;
    }
    let lift = Vec2::new(chain.winding[0] as f64 * period, 0.0);
    let mut uvs = Vec::with_capacity(chain.uvs.len());
    uvs.extend_from_slice(&chain.uvs[start..]);
    uvs.extend(chain.uvs[..start].iter().map(|&uv| uv + lift));
    let mut ids = Vec::with_capacity(chain.ids.len());
    ids.extend_from_slice(&chain.ids[start..]);
    ids.extend_from_slice(&chain.ids[..start]);
    chain.close_uv = chain.uvs[start] + lift;
    chain.uvs = uvs;
    chain.ids = ids;
}

/// Rotate the band's chains so the seam from the `+1` chain's start to the
/// `-1` chain's start clears every hole in `u` and meets neither chain on
/// its way (see the module docs). The chains are left unchanged when the
/// default seam already does or no pair of samples gives such a seam.
pub(super) fn clear_seam(bottom: &mut UvChain, top: &mut UvChain, holes: &[UvChain], period: f64) {
    let spans: Vec<(f64, f64)> = holes
        .iter()
        .map(u_extent)
        .filter(|(lo, hi)| hi - lo < period)
        .collect();
    if bottom.uvs.is_empty() || top.uvs.is_empty() {
        return;
    }
    let seam = |ub: f64, ut: f64| {
        let ut = ut + period * ((ub - ut) / period).round();
        (ub.min(ut), ub.max(ut))
    };
    let clearance = |segment: (f64, f64)| {
        spans
            .iter()
            .map(|&span| circular_gap(segment, span, period))
            .fold(f64::INFINITY, f64::min)
    };
    if clearance(seam(bottom.uvs[0].x, top.uvs[0].x)) > 0.0
        && !seam_meets_chains(bottom, top, [0, 0], period)
    {
        return;
    }
    let offset = |b: Vec2, t: Vec2| {
        let du = t.x - b.x;
        Vec2::new(du - period * (du / period).round(), t.y - b.y)
    };
    // The partner nearest in `u` keeps the seam narrow between holes; the
    // nearest one in the chart is in sight where a chain folds over itself.
    let measures: [fn(Vec2) -> f64; 2] = [|offset| offset.x.abs(), |offset| offset.dot(offset)];
    for measure in measures {
        let mut candidates = Vec::with_capacity(bottom.uvs.len());
        for (kb, &b) in bottom.uvs.iter().enumerate() {
            let nearest = top
                .uvs
                .iter()
                .enumerate()
                .map(|(kt, &t)| (measure(offset(b, t)), kt))
                .min_by(|p, q| p.0.total_cmp(&q.0));
            let Some((_, kt)) = nearest else { continue };
            let score = clearance(seam(b.x, top.uvs[kt].x));
            if score > 0.0 {
                let length = offset(b, top.uvs[kt]);
                let length = if spans.is_empty() {
                    length.dot(length)
                } else {
                    0.0
                };
                candidates.push((score, length, [kb, kt]));
            }
        }
        candidates.sort_by(|p, q| q.0.total_cmp(&p.0).then(p.1.total_cmp(&q.1)));
        let clear = candidates
            .iter()
            .find(|(.., starts)| !seam_meets_chains(bottom, top, *starts, period));
        if let Some(&(.., [kb, kt])) = clear {
            rotate(bottom, kb, period);
            rotate(top, kt, period);
            return;
        }
    }
}

/// Whether the seam between two samples meets either chain, or a copy of it
/// some periods away, anywhere but at the sample it starts from.
fn seam_meets_chains(bottom: &UvChain, top: &UvChain, starts: [usize; 2], period: f64) -> bool {
    let at = |uv: Vec2, periods: f64| Vec2::new(uv.x + periods * period, uv.y);
    let (from, to) = (bottom.uvs[starts[0]], top.uvs[starts[1]]);
    // The branch on which the band places the end of the `-1` chain.
    let to = at(to, ((from.x - (to.x - period)) / period).round() - 1.0);
    let (lo, hi) = (from.x.min(to.x), from.x.max(to.x));
    [bottom, top].into_iter().any(|chain| {
        let count = chain.uvs.len();
        (0..count).any(|index| {
            // The closing segment ends at the first sample, one winding on.
            let next = (index + 1) % count;
            let lift = if next == 0 {
                chain.winding[0] as f64
            } else {
                0.0
            };
            let (p, q) = (chain.uvs[index], chain.uvs[next]);
            let end = q.x + lift * period;
            let first = ((lo - p.x.max(end)) / period).floor();
            let last = ((hi - p.x.min(end)) / period).ceil();
            let mut copy = first;
            while copy <= last {
                if segment_blocks(from, to, at(p, copy), at(q, copy + lift)) {
                    return true;
                }
                copy += 1.0;
            }
            false
        })
    })
}

/// Whether the chain segment `p q` meets the seam `from to` other than in a
/// shared end point.
fn segment_blocks(from: Vec2, to: Vec2, p: Vec2, q: Vec2) -> bool {
    let side = |a: Vec2, b: Vec2, c: Vec2| orient2d([a.x, a.y], [b.x, b.y], [c.x, c.y]);
    for (end, other) in [(p, q), (q, p)] {
        if end == from || end == to {
            let along = if end == from { to - from } else { from - to };
            return side(from, to, other) == Orientation::Zero && (other - end).dot(along) > 0.0;
        }
    }
    let (p_side, q_side) = (side(from, to, p), side(from, to, q));
    if p_side == Orientation::Zero && q_side == Orientation::Zero {
        let along = to - from;
        let (p, q, end) = (
            (p - from).dot(along),
            (q - from).dot(along),
            along.dot(along),
        );
        return p.max(q) >= 0.0 && p.min(q) <= end;
    }
    p_side != q_side && side(p, q, from) != side(p, q, to)
}

/// Whether every winding loop winds in `v` only (and at least one winds).
pub(super) fn winds_in_v_only(chains: &[UvChain]) -> bool {
    chains.iter().any(|chain| chain.winding[1] != 0)
        && chains.iter().all(|chain| chain.winding[0] == 0)
}

/// Swap a chain's coordinates and reverse its traversal, so the material
/// stays on the left in the transposed chart.
fn transpose(chain: UvChain) -> UvChain {
    let swap = |uv: Vec2| Vec2::new(uv.y, uv.x);
    let count = chain.uvs.len();
    let mut uvs = Vec::with_capacity(count);
    let mut ids = Vec::with_capacity(count);
    uvs.push(swap(chain.close_uv));
    ids.push(chain.ids[0]);
    for index in (1..count).rev() {
        uvs.push(swap(chain.uvs[index]));
        ids.push(chain.ids[index]);
    }
    UvChain {
        ids,
        uvs,
        close_uv: swap(chain.uvs[0]),
        winding: [-chain.winding[1], -chain.winding[0]],
        source_v: chain.chart_range[0],
        chart_range: [chain.chart_range[1], chain.chart_range[0]],
    }
}

/// Transpose every chain (see the module docs).
pub(super) fn transpose_chains(chains: Vec<UvChain>) -> Vec<UvChain> {
    chains
        .into_iter()
        .filter(|chain| !chain.uvs.is_empty())
        .map(transpose)
        .collect()
}

/// A leaf surface evaluated with its parameters swapped:
/// `S'(a, b) = S(b, a)`.
pub(super) struct Transposed {
    surface: Box<dyn Surface>,
}

impl Transposed {
    /// Wrap an analytic or NURBS leaf surface; other classes are refused.
    pub(super) fn new(surface: &SurfaceGeom) -> Option<Self> {
        let surface: Box<dyn Surface> = match surface {
            SurfaceGeom::Plane(s) => Box::new(*s),
            SurfaceGeom::Cylinder(s) => Box::new(*s),
            SurfaceGeom::Cone(s) => Box::new(*s),
            SurfaceGeom::Sphere(s) => Box::new(*s),
            SurfaceGeom::Torus(s) => Box::new(*s),
            SurfaceGeom::Nurbs(s) => Box::new(s.clone()),
            _ => return None,
        };
        Some(Self { surface })
    }

    fn inner(&self) -> &dyn Surface {
        self.surface.as_ref()
    }
}

impl Surface for Transposed {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn eval_derivs(&self, uv: [f64; 2], order: usize) -> SurfaceDerivs {
        let d = self.inner().eval_derivs([uv[1], uv[0]], order);
        SurfaceDerivs {
            p: d.p,
            du: d.dv,
            dv: d.du,
            duu: d.dvv,
            duv: d.duv,
            dvv: d.duu,
        }
    }

    fn param_range(&self) -> [ParamRange; 2] {
        let [u, v] = self.inner().param_range();
        [v, u]
    }

    fn periodicity(&self) -> [Option<f64>; 2] {
        let [u, v] = self.inner().periodicity();
        [v, u]
    }

    fn degeneracies(&self) -> Vec<Degeneracy> {
        self.inner()
            .degeneracies()
            .into_iter()
            .map(|d| Degeneracy {
                dir: match d.dir {
                    Dir::U => Dir::V,
                    Dir::V => Dir::U,
                },
                at: d.at,
            })
            .collect()
    }

    fn bounding_box(&self, range: [ParamRange; 2]) -> Aabb3 {
        self.inner().bounding_box([range[1], range[0]])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::frame::Frame;
    use kgeom::surface::Torus;

    fn chain(points: &[(f64, f64)], close: (f64, f64), winding: [i64; 2]) -> UvChain {
        let uvs: Vec<Vec2> = points.iter().map(|&(u, v)| Vec2::new(u, v)).collect();
        UvChain {
            ids: (0..uvs.len()).map(|i| u32::try_from(i).unwrap()).collect(),
            uvs,
            close_uv: Vec2::new(close.0, close.1),
            winding,
            source_v: LoopSourceVerticalRange::Pcurveless,
            chart_range: [LoopSourceVerticalRange::Pcurveless; 2],
        }
    }

    #[test]
    fn seam_moves_off_a_hole_at_the_ring_origin() {
        let tau = core::f64::consts::TAU;
        let ring = |v: f64, w: i64| {
            let count = 16;
            let points: Vec<(f64, f64)> = (0..count)
                .map(|i| (w as f64 * tau * i as f64 / count as f64, v))
                .collect();
            chain(&points, (w as f64 * tau, v), [w, 0])
        };
        let mut bottom = ring(-1.0, 1);
        let mut top = ring(1.0, -1);
        let hole = chain(
            &[(-0.3, 0.0), (0.0, -0.3), (0.3, 0.0), (0.0, 0.3)],
            (-0.3, 0.0),
            [0, 0],
        );
        clear_seam(&mut bottom, &mut top, &[hole], tau);
        let u = bottom.uvs[0].x.rem_euclid(tau);
        assert!(u > 0.3 && u < tau - 0.3, "{u}");
        assert!((bottom.close_uv.x - bottom.uvs[0].x - tau).abs() < 1.0e-12);
        assert!((top.close_uv.x - top.uvs[0].x + tau).abs() < 1.0e-12);
        let ut = top.uvs[0].x;
        assert!(((ut - u) / tau - ((ut - u) / tau).round()).abs() < 0.1);
        // A clear default seam is kept.
        let mut clear = ring(-1.0, 1);
        let far = chain(&[(2.0, 0.0), (2.5, -0.3), (3.0, 0.0)], (2.0, 0.0), [0, 0]);
        clear_seam(&mut clear, &mut ring(1.0, -1), &[far], tau);
        assert_eq!(clear.uvs[0].x, 0.0);
    }

    /// A lower boundary that steps up and down over its own ring start: the
    /// default seam runs through or along it, and the one chosen does not.
    #[test]
    fn seam_moves_off_the_bands_own_boundary() {
        let tau = core::f64::consts::TAU;
        let low = |points: &[(f64, f64)]| {
            let (u, v) = points[0];
            chain(points, (u + tau, v), [1, 0])
        };
        let folded = [(0.0, 0.0), (0.4, 0.0), (0.4, 0.5), (-0.4, 0.5), (-0.4, 0.8)];
        let mut over = folded.to_vec();
        over.extend([(1.0, 0.8), (2.0, 0.0), (4.0, 0.0), (5.0, 0.0)]);
        let step = [
            (0.0, 0.0),
            (0.0, 0.7),
            (1.0, 0.7),
            (1.0, 0.0),
            (3.0, 0.0),
            (5.0, 0.0),
        ];
        for points in [&over[..], &step[..]] {
            for branch in [-3.0, 0.0, 2.0] {
                let mut bottom = low(points);
                let high =
                    [(0.0, 1.0), (-2.0, 1.0), (-4.0, 1.0)].map(|(u, v)| (u + branch * tau, v));
                let mut top = chain(&high, (high[0].0 - tau, 1.0), [-1, 0]);
                assert!(seam_meets_chains(&bottom, &top, [0, 0], tau));
                clear_seam(&mut bottom, &mut top, &[], tau);
                assert!(!seam_meets_chains(&bottom, &top, [0, 0], tau));
                assert_eq!(bottom.uvs.len(), points.len());
                assert!((bottom.close_uv.x - bottom.uvs[0].x - tau).abs() < 1.0e-12);
            }
        }
        // Touching the seam in its own first sample does not block it.
        let mut plain = low(&[(0.0, 0.0), (2.0, 0.5), (4.0, 0.0)]);
        let mut top = chain(&[(0.5, 1.0), (-2.0, 1.0)], (0.5 - tau, 1.0), [-1, 0]);
        clear_seam(&mut plain, &mut top, &[], tau);
        assert_eq!((plain.uvs[0].x, top.uvs[0].x), (0.0, 0.5));
    }

    #[test]
    fn transposition_swaps_reverses_and_negates_winding() {
        let tau = core::f64::consts::TAU;
        let original = chain(&[(1.0, 0.0), (1.0, 2.0), (1.0, 4.0)], (1.0, tau), [0, 1]);
        let [t] = &transpose_chains(vec![original])[..] else {
            panic!("one chain");
        };
        assert_eq!(t.winding, [-1, 0]);
        assert_eq!(t.uvs[0], Vec2::new(tau, 1.0));
        assert_eq!(t.uvs[1], Vec2::new(4.0, 1.0));
        assert_eq!(t.close_uv, Vec2::new(0.0, 1.0));
        assert_eq!(t.ids, vec![0, 2, 1]);
    }

    #[test]
    fn transposed_surface_swaps_parameters_and_normal() {
        let torus = SurfaceGeom::Torus(Torus::new(Frame::world(), 3.0, 1.0).unwrap());
        let wrapped = Transposed::new(&torus).unwrap();
        let leaf = torus.as_leaf_surface().unwrap();
        let (a, b) = (0.4, 1.3);
        let direct = leaf.eval_derivs([a, b], 1);
        let swapped = wrapped.eval_derivs([b, a], 1);
        assert_eq!(direct.p, swapped.p);
        assert_eq!(direct.du, swapped.dv);
        let n = direct.du.cross(direct.dv);
        let m = swapped.du.cross(swapped.dv);
        assert!((n + m).norm() <= 1.0e-12 * n.norm());
        assert_eq!(wrapped.periodicity(), leaf.periodicity());
    }

    #[test]
    fn periodic_band_shift_lifts_the_top_loop_and_refuses_overlap() {
        let tau = core::f64::consts::TAU;
        let mut bottom = chain(&[(0.0, 0.3), (3.0, 0.3)], (tau, 0.3), [1, 0]);
        let mut top = chain(
            &[(tau, 2.8 - tau), (3.0, 2.8 - tau)],
            (0.0, 2.8 - tau),
            [-1, 0],
        );
        bottom.chart_range[1] = LoopSourceVerticalRange::Certified(Interval::point(0.3));
        top.chart_range[1] = LoopSourceVerticalRange::Certified(Interval::point(2.8));
        let shift = periodic_band_shift(&bottom, &top, tau).unwrap();
        assert!((2.8 - tau + shift - 2.8).abs() < 1.0e-12);
        top.chart_range[1] = LoopSourceVerticalRange::Certified(Interval::new(0.2, 2.8));
        assert!(periodic_band_shift(&bottom, &top, tau).is_err());
        top.chart_range[1] = LoopSourceVerticalRange::Unavailable;
        assert!(periodic_band_shift(&bottom, &top, tau).is_err());
    }
}
