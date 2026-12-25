//! Offsets that cross themselves, trimmed.
//!
//! Every segment of the chain gets its parallel, lengthened to the corner
//! where the offset opens a gap. All of them are cut where they meet each
//! other ([`crate::intersect`]), and what is nearer to the chain than the
//! distance, or inside such a corner, is dropped. The rest must join end to
//! start, each end to one start (two parallels that lengthen into one
//! straight line across a narrow opening count as one): anything else
//! (contacts, overlaps, a passage blocked by an open end) is refused rather
//! than guessed. The parts are then built and dimensioned like any offset ([`crate::derive`]).

use crate::derive::{Carrier, OffsetChain, Plan, Travel, meet};
use crate::error::SketchError;
use crate::intersect::{Chain, INTERSECTION_TOLERANCE, meetings};
use crate::profile::ProfileSource;
use crate::profile::free::{Piece, conic_pieces};
use crate::profile::geom::{Pt, cross, dist, dot, sub};
use crate::sketch::Sketch;
use kcore::math::atan2;

/// One connected part of a trimmed offset.
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetLoop {
    /// The segment of the original chain each segment is the partner of (a
    /// segment may have partners in several parts).
    pub sources: Vec<ProfileSource>,
    /// The part, for [`Sketch::set_chain_offset`].
    pub chain: OffsetChain,
}

/// A stretch of one leg's parallel that stays.
#[derive(Debug, Clone, Copy)]
struct Part {
    leg: usize,
    /// The leg whose end it reaches (another one when two parallels are one
    /// line).
    last: usize,
    span: [f64; 2],
    ends: [Pt; 2],
}

const REFUSED: SketchError = SketchError::NoDerivedGeometry;

/// The parallel of a leg between two of its points.
fn stretch(leg: &Travel, carrier: Carrier, from: Pt, to: Pt) -> Chain {
    match carrier {
        Carrier::Line { .. } => Chain::new(vec![Piece::Line(from, to)], false),
        Carrier::Circle {
            center,
            radius,
            turn,
        } => {
            let v = sub(from, center);
            let sweep = turn * leg.progress(from, to);
            let (a, b) = ([radius, 0.0], [0.0, radius]);
            Chain::new(conic_pieces(center, a, b, atan2(v[1], v[0]), sweep), false)
        }
    }
}

impl Sketch {
    /// Offsets a chain like [`Self::offset_chain`], but where the result
    /// crosses itself or loses segments, trims it to the parts at the full
    /// distance from the chain: none, one, or several chains, in the order
    /// of their first segments.
    ///
    /// Refused when nothing is left, and when what is left does not join up
    /// unambiguously.
    pub fn offset_loops(
        &mut self,
        chain: &[ProfileSource],
        distance: f64,
    ) -> Result<Vec<OffsetLoop>, SketchError> {
        if distance == 0.0 || !distance.is_finite() {
            return Err(SketchError::InvalidValue { value: distance });
        }
        let plan = self.plan(chain)?;
        let scale = self.size().max(distance.abs());
        let tol = 100.0 * INTERSECTION_TOLERANCE * scale;
        let parts = self.parts_at_distance(&plan, distance, scale, tol)?;
        let mut next = self.clone();
        let mut out = Vec::new();
        for run in joined(&plan, &parts, tol)? {
            let (sub_plan, at) = plan.part(&run);
            let built = next.build_offset(&sub_plan, &at, distance)?;
            out.push(OffsetLoop {
                sources: sub_plan.legs.iter().map(|l| l.source).collect(),
                chain: built,
            });
        }
        if out.is_empty() {
            return Err(REFUSED);
        }
        *self = next;
        Ok(out)
    }

    /// The corner of the offset before leg `i`, if the joint there leaves a
    /// gap between the two parallels.
    fn mitre(&self, plan: &Plan, i: usize, distance: f64) -> Result<Option<Pt>, SketchError> {
        let n = plan.legs.len();
        if (i == 0 && !plan.closed) || plan.smooth.get(i) != Some(&false) {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (plan.legs.get((i + n - 1) % n), plan.legs.get(i)) else {
            return Err(REFUSED);
        };
        let p = self.xy(b.from)?;
        let (u, v) = a
            .carrier
            .direction(p)
            .zip(b.carrier.direction(p))
            .ok_or(REFUSED)?;
        if cross(u, v) * distance > 0.0 {
            return Ok(None);
        }
        let pair = a.carrier.offset(distance).zip(b.carrier.offset(distance));
        let Some((a, b)) = pair else {
            return Ok(None);
        };
        let at = meet(a, b, p).ok_or(REFUSED)?;
        // Ahead on the one and behind on the other, not round the back.
        let r = sub(at, p);
        if dot(r, u) >= 0.0 && dot(r, v) <= 0.0 {
            Ok(Some(at))
        } else {
            Err(REFUSED)
        }
    }

    /// The stretches of every leg's parallel that are at the full distance
    /// from the chain, cut where the parallels meet.
    fn parts_at_distance(
        &self,
        plan: &Plan,
        distance: f64,
        scale: f64,
        tol: f64,
    ) -> Result<Vec<Part>, SketchError> {
        let n = plan.legs.len();
        let originals: Vec<Chain> = plan
            .legs
            .iter()
            .map(|l| self.chain(l.source))
            .collect::<Result<_, _>>()?;
        let clear = |p: Pt| {
            let gap = |c: &Chain| dist(c.point(c.nearest(p)), p);
            originals.iter().all(|c| gap(c) >= distance.abs() - tol)
        };
        let corner = |i: usize| self.mitre(plan, i, distance);
        // The mitred corners: what is between the two parallels there is as
        // near as what is beside a segment.
        let mut mitres = Vec::new();
        for i in 0..n {
            let (Some(tip), Some(a), Some(b)) =
                (corner(i)?, plan.legs.get((i + n - 1) % n), plan.legs.get(i))
            else {
                continue;
            };
            mitres.push((a.carrier, b.carrier, self.xy(b.from)?, tip));
        }
        let mitred = |p: Pt| {
            mitres.iter().any(|(a, b, v, tip)| {
                let r = sub(p, *v);
                let within = |c: &Carrier| {
                    let s = c.left_of(p) * distance.signum();
                    s > tol && s < distance.abs() - tol
                };
                let between = a.direction(*v).zip(b.direction(*v));
                between.is_some_and(|(u, w)| dot(r, u) > 0.0 && dot(r, w) < 0.0)
                    && within(a)
                    && within(b)
                    && dist(p, *v) < dist(*tip, *v)
            })
        };
        let mut raw: Vec<Option<Chain>> = Vec::with_capacity(n);
        for (i, leg) in plan.legs.iter().enumerate() {
            let Some(carrier) = leg.carrier.offset(distance) else {
                raw.push(None);
                continue;
            };
            let after = if i + 1 < n {
                corner(i + 1)?
            } else if plan.closed {
                corner(0)?
            } else {
                None
            };
            let beside = |p| carrier.foot(p).ok_or(REFUSED);
            let from = corner(i)?.map_or_else(|| beside(self.xy(leg.from)?), Ok)?;
            let to = after.map_or_else(|| beside(self.xy(leg.to)?), Ok)?;
            raw.push(Some(stretch(leg, carrier, from, to)));
        }
        let last = merge_aligned(plan, &mut raw, tol);
        let mut cuts: Vec<Vec<f64>> = vec![vec![0.0, 1.0]; n];
        for (i, a) in raw.iter().enumerate() {
            for (j, b) in raw.iter().enumerate().skip(i + 1) {
                let Some((a, b)) = a.as_ref().zip(b.as_ref()) else {
                    continue;
                };
                let ambiguous = |near| {
                    let source = |k: usize| plan.legs.get(k).map(|l| l.source);
                    match source(i).zip(source(j)) {
                        Some((first, second)) => SketchError::AmbiguousIntersection {
                            first,
                            second,
                            near,
                        },
                        None => REFUSED,
                    }
                };
                for hit in meetings(a, b, scale).map_err(ambiguous)? {
                    for (k, chain, at) in [(i, a, 0), (j, b, 1)] {
                        if let (None, Some(list)) = (hit.ends[at], cuts.get_mut(k)) {
                            list.push(chain.parameter(hit.places[at]));
                        }
                    }
                }
            }
        }
        let mut parts: Vec<Part> = Vec::new();
        for (leg, (chain, mut cuts)) in raw.iter().zip(cuts).enumerate() {
            let Some(chain) = chain else { continue };
            cuts.sort_by(f64::total_cmp);
            let at = |t: f64| chain.point(chain.place(t));
            for w in cuts.windows(2) {
                let (Some(&t0), Some(&t1)) = (w.first(), w.last()) else {
                    continue;
                };
                let ends = [at(t0), at(t1)];
                let mid = at(0.5 * (t0 + t1));
                if dist(ends[0], mid) + dist(mid, ends[1]) <= tol || !clear(mid) || mitred(mid) {
                    continue;
                }
                parts.push(Part {
                    leg,
                    last: last.get(leg).copied().unwrap_or(leg),
                    span: [t0, t1],
                    ends,
                });
            }
        }
        // The chain's own ends and corners are where the distance changes
        // without two parallels meeting.
        for leg in &plan.legs {
            for v in [self.xy(leg.from)?, self.xy(leg.to)?] {
                for p in &parts {
                    let Some(Some(chain)) = raw.get(p.leg) else {
                        continue;
                    };
                    let t = chain.parameter(chain.nearest(v));
                    let q = chain.point(chain.place(t.clamp(p.span[0], p.span[1])));
                    if dist(q, v) < distance.abs() - tol {
                        return Err(REFUSED);
                    }
                }
            }
        }
        Ok(parts)
    }
}

/// Makes one stretch, the partner of the first leg, of straight ones that
/// overlap in one direction on one line. Returns the leg each one ends with.
fn merge_aligned(plan: &Plan, raw: &mut [Option<Chain>], tol: f64) -> Vec<usize> {
    let n = raw.len();
    let mut last: Vec<usize> = (0..n).collect();
    let line = |raw: &[Option<Chain>], i: usize| match raw.get(i)?.as_ref()?.pieces[..] {
        [Piece::Line(a, b)] => Some((a, b)),
        _ => None,
    };
    for i in 0..n {
        for j in i + 1..n {
            let Some(((a, b), (c, d))) = line(raw, i).zip(line(raw, j)) else {
                continue;
            };
            let (u, l) = (sub(b, a), dist(a, b));
            let along = |p: Pt| dot(sub(p, a), u) / l;
            let off = |p: Pt| (cross(u, sub(p, a)) / l).abs();
            // The later leg's joints must be corners: a tangent joint needs
            // its own partner.
            let corners = [j, (j + 1) % n].map(|k| plan.smooth.get(k) == Some(&false));
            let aligned = off(c) <= tol && off(d) <= tol && dot(u, sub(d, c)) > 0.0;
            let overlap = along(c) < l - tol && along(d) > tol;
            if !(aligned && overlap && corners == [true; 2]) {
                continue;
            }
            // The one that starts first stays, up to the end of the other.
            let (keep, gone, line) = if along(c) < 0.0 {
                (j, i, Piece::Line(c, b))
            } else {
                (i, j, Piece::Line(a, d))
            };
            let within = if keep == i {
                along(d) < l
            } else {
                along(d) > l
            };
            if within {
                continue;
            }
            if let Some(slot) = raw.get_mut(keep) {
                *slot = Some(Chain::new(vec![line], false));
            }
            if let Some(slot) = raw.get_mut(gone) {
                *slot = None;
            }
            let end = last.get(gone).copied().unwrap_or(gone);
            if let Some(slot) = last.get_mut(keep) {
                *slot = end;
            }
        }
    }
    last
}

/// Chains of parts, each part's end at the next one's start, and whether
/// they close.
fn joined(plan: &Plan, parts: &[Part], tol: f64) -> Result<Vec<(Vec<Part>, bool)>, SketchError> {
    let n = plan.legs.len();
    let mut next = Vec::with_capacity(parts.len());
    let mut entered = vec![0_usize; parts.len()];
    for p in parts {
        let mut to = parts
            .iter()
            .enumerate()
            .filter(|(_, q)| dist(q.ends[0], p.ends[1]) <= tol)
            .map(|(k, _)| k);
        let first = to.next();
        let open_end = !plan.closed && p.last + 1 == n && p.span[1] == 1.0;
        if to.next().is_some() || first.is_some() == open_end {
            return Err(REFUSED);
        }
        if let Some(slot) = first.and_then(|k| entered.get_mut(k)) {
            *slot += 1;
        }
        next.push(first);
    }
    for (p, &count) in parts.iter().zip(&entered) {
        let open_start = !plan.closed && p.leg == 0 && p.span[0] == 0.0;
        if count != usize::from(!open_start) {
            return Err(REFUSED);
        }
    }
    // Open runs from their start; then what is left closes.
    let mut seen = vec![false; parts.len()];
    let mut out = Vec::new();
    for open in [true, false] {
        for k in 0..parts.len() {
            if seen.get(k) != Some(&false) || (open && entered.get(k) != Some(&0)) {
                continue;
            }
            let mut run: Vec<Part> = Vec::new();
            let mut at = Some(k);
            while let Some(i) = at.filter(|&i| seen.get(i) == Some(&false)) {
                if let (Some(slot), Some(part)) = (seen.get_mut(i), parts.get(i)) {
                    *slot = true;
                    match run.last_mut() {
                        // Cut only by something that was dropped.
                        Some(p) if p.leg == part.leg && p.span[1] == part.span[0] => {
                            (p.span[1], p.ends[1]) = (part.span[1], part.ends[1]);
                        }
                        _ => run.push(*part),
                    }
                }
                at = next.get(i).copied().flatten();
            }
            // A closed run may have begun in the middle of a leg.
            if let [first, .., last] = run[..]
                && !open
                && first.leg == last.leg
                && last.span[1] == first.span[0]
            {
                if let Some(slot) = run.first_mut() {
                    (slot.span[0], slot.ends[0]) = (last.span[0], last.ends[0]);
                }
                run.pop();
            }
            out.push((run, !open));
        }
    }
    out.sort_by_key(|(run, _)| run.first().map(|p| p.leg));
    Ok(out)
}

impl Plan {
    /// The plan of one run of parts, and its joints.
    fn part(&self, (run, closed): &(Vec<Part>, bool)) -> (Self, Vec<Pt>) {
        let n = self.legs.len();
        let whole = |p: &Part| p.span == [0.0, 1.0];
        let mut smooth = Vec::new();
        for (k, p) in run.iter().enumerate() {
            let before = if k > 0 {
                run.get(k - 1)
            } else {
                run.last().filter(|_| *closed)
            };
            // A tangent joint of the chain stays one where both parts still
            // reach it.
            smooth.push(before.is_some_and(|b| {
                (b.last + 1) % n == p.leg
                    && b.span[1] == 1.0
                    && p.span[0] == 0.0
                    && self.smooth.get(p.leg) == Some(&true)
            }));
        }
        let mut at: Vec<Pt> = run.iter().map(|p| p.ends[0]).collect();
        if !closed {
            at.extend(run.last().map(|p| p.ends[1]));
        }
        let complete = run.len() == n && run.iter().all(whole);
        let legs = run.iter().filter_map(|p| {
            let to = self.legs.get(p.last)?.to;
            self.legs.get(p.leg).map(|leg| {
                let mut leg = *leg;
                leg.to = to;
                leg
            })
        });
        let plan = Self {
            legs: legs.collect(),
            closed: *closed,
            smooth,
            slack: self.slack.filter(|_| complete),
        };
        (plan, at)
    }
}
