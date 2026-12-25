//! Offsets of outlines in their plane, trimmed, and what is built on them:
//! strokes about an open path and walls along an outline.
//!
//! [`offset_profile`] grows a region by a disc of the given radius, or
//! erodes it by one: the result is bounded by the points at exactly that
//! distance from the outline, on the requested side. Corners that open are
//! therefore joined by arcs about the corner; corners that close are
//! trimmed at the crossing of their neighbours, segments too short to
//! survive disappear, and the region may split, or its holes join each
//! other or the outside.
//!
//! The method is the pairwise trim: shift every segment, add the arcs of
//! opening corners, cut all of these curves at their mutual crossings, and
//! keep the pieces that are nowhere closer to the outline than the offset
//! distance. The kept pieces must chain into closed loops, which are nested
//! and validated as profiles.
//!
//! Certification: a piece is kept only when a certified lower bound of its
//! distance to every segment of the outline reaches the offset distance (to
//! twice the resolution) over its whole length, so a crossing that was
//! missed cannot leave a wrong piece in place; it is dropped only when its
//! middle is certified closer; the ends of kept pieces must pair up
//! uniquely, coinciding within the resolution and apart from all others by
//! the guard band. Anything else is refused as
//! [`BuildError::OffsetUndecided`]: offsets at which features just touch,
//! coincide, or have just vanished.

use kcore::interval::Interval;
use kgeom::frame::Frame;
use kgeom::vec::Point2;

use super::draft::{Extrusion, extrude_traced, outward};
use super::lineage::LoopOrder;
use super::planar::{along, apart, doubled_area, gap, point_gap};
use super::profile::{
    Outline, Seg, angle_of, encloses, loops_touch, outlines, parse_chain, parse_loop, to_segment,
};
use super::{BuildError, FaceSource, Generated, Profile, ProfileSegment};
use crate::check::FULL_TURN;
use crate::numeric::{EPS_OFF, EPS_ON};

/// What a segment of an offset outline was made from, in the caller's
/// indices: loop `0` is the outer loop and `1 + k` hole `k`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum OffsetOrigin {
    /// The shifted segment.
    Segment {
        /// Loop of the outline.
        loop_index: usize,
        /// Segment of the loop.
        segment: usize,
    },
    /// The arc about a corner.
    Vertex {
        /// Loop of the outline.
        loop_index: usize,
        /// Vertex of the loop: the start of the segment of that index. The
        /// end of an open path is one past its last segment.
        vertex: usize,
    },
}

/// One connected region bounded by offsets.
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetRegion {
    /// The region.
    pub profile: Profile,
    /// Origins of every segment of every loop, the outer loop first.
    pub origins: Vec<Vec<Vec<OffsetOrigin>>>,
    /// Signed offset distance of every loop, outward from the original
    /// region when positive.
    pub offsets: Vec<f64>,
}

/// A closed loop of offset pieces with the material on its left.
#[derive(Debug, Clone)]
struct Boundary {
    segments: Vec<ProfileSegment>,
    origins: Vec<Vec<OffsetOrigin>>,
    offset: f64,
}

/// A curve at the offset distance from one feature of the outline.
#[derive(Debug, Clone, Copy)]
struct Raw {
    seg: Seg,
    origin: OffsetOrigin,
}

/// A piece of a raw curve.
#[derive(Debug, Clone)]
struct Piece {
    seg: Seg,
    origins: Vec<OffsetOrigin>,
    /// Nodes at its start and end; `usize::MAX` for an uncut circle.
    ends: [usize; 2],
}

/// Grow (`distance > 0`) or erode (`distance < 0`) `profile`.
///
/// Returns the connected regions of the result in the order of the outline
/// features they start from. See the module documentation for the shape of
/// corners and for what is refused.
pub fn offset_profile(profile: &Profile, distance: f64) -> Result<Vec<OffsetRegion>, BuildError> {
    let loops = outlines(profile)?;
    regions(offset_loops(&loops, distance)?)
}

/// The region within `half_width` of an open path of lines and arcs from
/// `start`: a slot or a rib with round ends.
pub fn stroke_profile(
    start: Point2,
    path: &[ProfileSegment],
    half_width: f64,
) -> Result<Vec<OffsetRegion>, BuildError> {
    if !(half_width.is_finite() && half_width > EPS_OFF) {
        return Err(BuildError::InvalidDimension("stroke half width"));
    }
    let chain = parse_chain(start, path)?;
    let count = chain.len();
    let mut raws = Vec::new();
    let vertex = |vertex| OffsetOrigin::Vertex {
        loop_index: 0,
        vertex,
    };
    // Out along the path and back: a loop around nothing whose two ends
    // turn by a half turn.
    let mut around: Vec<(Seg, usize)> = chain.iter().copied().zip(0..).collect();
    let back: Vec<_> = around
        .iter()
        .rev()
        .map(|&(seg, k)| (seg.reversed(), k))
        .collect();
    around.extend(back);
    for (index, &(seg, k)) in around.iter().enumerate() {
        let (previous, _) = around[(index + around.len() - 1) % around.len()];
        let corner = if index <= count {
            index
        } else {
            2 * count - index
        };
        raise(
            previous,
            seg,
            half_width,
            [
                vertex(corner),
                OffsetOrigin::Segment {
                    loop_index: 0,
                    segment: k,
                },
            ],
            &mut raws,
        )?;
    }
    regions(trim(&raws, &chain, half_width, half_width)?)
}

/// The region between the offsets of the outline of `profile` by `outward`
/// and by `inward` to its other side: a wall along every loop, one region
/// for each unless walls meet.
///
/// The offsets' corners are those of [`offset_profile`]. A region too thin
/// to have an inner offset is refused as [`BuildError::OffsetVanishes`].
pub fn wall_profiles(
    profile: &Profile,
    outward: f64,
    inward: f64,
) -> Result<Vec<OffsetRegion>, BuildError> {
    let valid = |width: f64| width.is_finite() && width >= 0.0;
    if !(valid(outward) && valid(inward) && outward + inward > EPS_OFF) {
        return Err(BuildError::InvalidDimension("wall thickness"));
    }
    let loops = outlines(profile)?;
    let mut all = offset_loops(&loops, outward)?;
    for inner in offset_loops(&loops, -inward)? {
        let count = inner.segments.len();
        let turned: Vec<ProfileSegment> = parse_loop(&inner.segments, 0)?
            .into_iter()
            .rev()
            .map(|seg| to_segment(seg.reversed()))
            .collect();
        debug_assert_eq!(turned.len(), count);
        all.push(Boundary {
            segments: turned,
            origins: inner.origins.into_iter().rev().collect(),
            offset: inner.offset,
        });
    }
    regions(all)
}

/// A wall of [`wall_profiles`] extruded, one solid for each region, with the
/// sources of the faces ([`FaceSource::Wall`] for the sides).
pub fn extrude_wall_traced(
    frame: &Frame,
    profile: &Profile,
    outward: f64,
    inward: f64,
    extrusion: &Extrusion,
) -> Result<Vec<Generated>, BuildError> {
    wall_profiles(profile, outward, inward)?
        .iter()
        .map(|region| {
            let mut solid = extrude_traced(frame, &region.profile, extrusion)?;
            solid.lineage.faces = solid
                .lineage
                .faces
                .into_iter()
                .map(|sources| region.wall_sources(&sources))
                .collect();
            solid.lineage.edges.iter_mut().for_each(Vec::clear);
            Ok(solid)
        })
        .collect()
}

impl OffsetRegion {
    /// Face sources over this region's profile, in terms of the outline it
    /// was offset from.
    fn wall_sources(&self, sources: &[FaceSource]) -> Vec<FaceSource> {
        let mut out = Vec::with_capacity(sources.len());
        for source in sources {
            match *source {
                FaceSource::Side {
                    loop_index,
                    segment,
                    piece,
                } => {
                    let inner = self.offsets.get(loop_index).is_some_and(|&d| d < 0.0);
                    let origins = self.origins.get(loop_index).and_then(|l| l.get(segment));
                    out.extend(
                        origins
                            .into_iter()
                            .flatten()
                            .map(|&origin| FaceSource::Wall {
                                // The original outline is the inner side of a wall
                                // built outward only.
                                inner: inner || self.is_inner_original(loop_index),
                                origin,
                                piece,
                            }),
                    );
                }
                cap => out.push(cap),
            }
        }
        out.sort_unstable();
        out
    }

    /// Whether the loop is the unshifted outline and the wall is outside
    /// it.
    fn is_inner_original(&self, loop_index: usize) -> bool {
        self.offsets.get(loop_index) == Some(&0.0) && self.offsets.iter().any(|&d| d > 0.0)
    }
}

/// Boundary loops of the offset region.
fn offset_loops(loops: &[Outline], distance: f64) -> Result<Vec<Boundary>, BuildError> {
    if !distance.is_finite() {
        return Err(BuildError::InvalidDimension("offset distance"));
    }
    let orders = LoopOrder::of(loops, false);
    if distance == 0.0 {
        return Ok(loops
            .iter()
            .zip(&orders)
            .map(|(outline, order)| Boundary {
                segments: outline.segs.iter().map(|seg| to_segment(*seg)).collect(),
                origins: (0..outline.segs.len())
                    .map(|index| vec![order.shifted(index)])
                    .collect(),
                offset: 0.0,
            })
            .collect());
    }
    if distance.abs() <= EPS_OFF {
        return Err(BuildError::InvalidDimension("offset distance"));
    }
    let mut raws = Vec::new();
    for (outline, order) in loops.iter().zip(&orders) {
        let count = outline.segs.len();
        for (index, seg) in outline.segs.iter().enumerate() {
            let previous = outline.segs[(index + count - 1) % count];
            let origins = [order.corner(index), order.shifted(index)];
            raise(previous, *seg, distance, origins, &mut raws)?;
        }
    }
    let original: Vec<Seg> = loops
        .iter()
        .flat_map(|outline| &outline.segs)
        .copied()
        .collect();
    trim(&raws, &original, distance.abs(), distance)
}

/// Add the raw curves of `seg` and of the corner where it follows
/// `previous`.
fn raise(
    previous: Seg,
    seg: Seg,
    distance: f64,
    [corner, shifted]: [OffsetOrigin; 2],
    raws: &mut Vec<Raw>,
) -> Result<(), BuildError> {
    if let Some((joint, _)) = seg.ends() {
        let (n, m) = (outward(previous, joint), outward(seg, joint));
        let turn = n.cross(m);
        let opens = turn * distance.signum() > 0.0 || n.dot(m) < 0.0 && turn.abs() <= EPS_ON;
        let spread = (m - n).norm() * distance.abs();
        if opens && spread > EPS_ON {
            if spread <= EPS_OFF {
                return Err(BuildError::OffsetUndecided);
            }
            let (from, to) = (joint + n * distance, joint + m * distance);
            let start = angle_of(from - joint);
            let end = angle_of(to - joint);
            let ccw = distance > 0.0;
            let sweep = if ccw { end - start } else { start - end };
            raws.push(Raw {
                seg: Seg::Arc {
                    a: from,
                    b: to,
                    center: joint,
                    radius: distance.abs(),
                    ccw,
                    start,
                    sweep: sweep.rem_euclid(FULL_TURN),
                },
                origin: corner,
            });
        }
    }
    let grown = |radius: f64, ccw: bool| {
        if ccw {
            radius + distance
        } else {
            radius - distance
        }
    };
    let shifted_seg = match seg {
        Seg::Line { a, b } => {
            let shift = outward(seg, a) * distance;
            Some(Seg::Line {
                a: a + shift,
                b: b + shift,
            })
        }
        Seg::Arc {
            a,
            b,
            center,
            radius,
            ccw,
            start,
            sweep,
        } => {
            let grown = grown(radius, ccw);
            if grown > EPS_ON && grown <= EPS_OFF {
                return Err(BuildError::OffsetUndecided);
            }
            // An arc shifted to its centre or past it is everywhere closer
            // to the arc than the distance, but for its ends.
            (grown > EPS_ON).then(|| Seg::Arc {
                a: a + outward(seg, a) * distance,
                b: b + outward(seg, b) * distance,
                center,
                radius: grown,
                ccw,
                start,
                sweep,
            })
        }
        Seg::Circle {
            center,
            radius,
            ccw,
        } => {
            let radius = grown(radius, ccw);
            if radius.abs() <= EPS_OFF {
                return Err(BuildError::OffsetUndecided);
            }
            (radius > 0.0).then_some(Seg::Circle {
                center,
                radius,
                ccw,
            })
        }
    };
    raws.extend(shifted_seg.map(|seg| Raw {
        seg,
        origin: shifted,
    }));
    Ok(())
}

/// Fraction of a segment at a point of its carrier.
fn fraction(seg: Seg, p: Point2) -> f64 {
    match seg {
        Seg::Line { a, b } => (p - a).dot(b - a) / (b - a).norm_sq(),
        Seg::Arc {
            center,
            ccw,
            start,
            sweep,
            ..
        } => {
            let angle = angle_of(p - center);
            let turned = if ccw { angle - start } else { start - angle }.rem_euclid(FULL_TURN);
            // Points before the start come out negative.
            let slack = 0.5 * (FULL_TURN - sweep);
            (if turned > sweep + slack {
                turned - FULL_TURN
            } else {
                turned
            }) / sweep
        }
        Seg::Circle { center, .. } => angle_of(p - center) / FULL_TURN,
    }
}

fn length(seg: Seg) -> f64 {
    match seg {
        Seg::Line { a, b } => (b - a).norm(),
        Seg::Arc { radius, sweep, .. } => radius * sweep,
        Seg::Circle { radius, .. } => radius * FULL_TURN,
    }
}

fn round(seg: Seg) -> Option<(Point2, f64)> {
    match seg {
        Seg::Arc { center, radius, .. } | Seg::Circle { center, radius, .. } => {
            Some((center, radius))
        }
        Seg::Line { .. } => None,
    }
}

/// Crossings of two carriers, tangencies included, to rounding.
fn crossings(s: Seg, t: Seg) -> Vec<Point2> {
    match (round(s), round(t)) {
        (None, None) => {
            let (Some((a, b)), Some((c, d))) = (s.ends(), t.ends()) else {
                return Vec::new();
            };
            let (r, q) = (b - a, d - c);
            let across = r.cross(q);
            if across.abs() <= 1.0e-12 * r.norm() * q.norm() {
                return Vec::new();
            }
            vec![a + r * ((c - a).cross(q) / across)]
        }
        (None, Some(circle)) => cut_line(s, circle),
        (Some(circle), None) => cut_line(t, circle),
        (Some((c1, r1)), Some((c2, r2))) => {
            let shift = c2 - c1;
            let offset = shift.norm();
            if offset <= EPS_ON {
                return Vec::new();
            }
            let unit = shift / offset;
            let run = 0.5 * ((r1 - r2) * (r1 + r2) / offset + offset);
            let half_sq = (r1 - run) * (r1 + run);
            if half_sq < -4.0 * EPS_ON * r1 {
                return Vec::new();
            }
            let half = half_sq.max(0.0).sqrt();
            [half, -half]
                .map(|half| c1 + unit * run + unit.perp() * half)
                .to_vec()
        }
    }
}

fn cut_line(line: Seg, (center, radius): (Point2, f64)) -> Vec<Point2> {
    let Some((a, b)) = line.ends() else {
        return Vec::new();
    };
    let unit = (b - a) / (b - a).norm();
    let run = (center - a).dot(unit);
    let height = (center - a).cross(unit);
    let half_sq = (radius - height) * (radius + height);
    if half_sq < -4.0 * EPS_ON * radius {
        return Vec::new();
    }
    let half = half_sq.max(0.0).sqrt();
    [run - half, run + half].map(|t| a + unit * t).to_vec()
}

/// Points of coinciding ends, numbered.
#[derive(Default)]
struct Nodes {
    points: Vec<Point2>,
}

impl Nodes {
    fn at(&mut self, p: Point2) -> usize {
        let near = |q: &Point2| (*q - p).norm() <= EPS_ON;
        match self.points.iter().position(near) {
            Some(index) => index,
            None => {
                self.points.push(p);
                self.points.len() - 1
            }
        }
    }
}

/// Cut the raw curves at their crossings, keep what lies at `distance` from
/// the outline, and chain it into loops.
fn trim(
    raws: &[Raw],
    outline: &[Seg],
    distance: f64,
    offset: f64,
) -> Result<Vec<Boundary>, BuildError> {
    let mut nodes = Nodes::default();
    let mut cuts: Vec<Vec<(f64, usize)>> = Vec::with_capacity(raws.len());
    for raw in raws {
        cuts.push(match raw.seg.ends() {
            Some((a, b)) => vec![(0.0, nodes.at(a)), (1.0, nodes.at(b))],
            None => Vec::new(),
        });
    }
    for i in 0..raws.len() {
        for j in i + 1..raws.len() {
            let (s, t) = (raws[i].seg, raws[j].seg);
            if apart(s, t, EPS_OFF) {
                continue;
            }
            // Curves on one carrier overlap between their own ends.
            let ends = [s, t].into_iter().filter_map(Seg::ends);
            let candidates = crossings(s, t)
                .into_iter()
                .chain(ends.flat_map(|(a, b)| [a, b]));
            for p in candidates {
                let on = |seg: Seg| point_gap(p, seg).hi() <= EPS_ON;
                if on(s) && on(t) {
                    let node = nodes.at(p);
                    cuts[i].push((fraction(s, p), node));
                    cuts[j].push((fraction(t, p), node));
                }
            }
        }
    }
    let mut kept = Vec::new();
    for (raw, cuts) in raws.iter().zip(&mut cuts) {
        for piece in pieces(*raw, cuts) {
            if survives(&piece, outline, distance)? {
                kept.push(piece);
            }
        }
    }
    if kept.is_empty() {
        return Err(BuildError::OffsetVanishes);
    }
    chain(kept, &nodes, offset)
}

/// The pieces of `raw` between its cuts.
fn pieces(raw: Raw, cuts: &mut [(f64, usize)]) -> Vec<Piece> {
    let origins = vec![raw.origin];
    if cuts.is_empty() {
        return vec![Piece {
            seg: raw.seg,
            origins,
            ends: [usize::MAX; 2],
        }];
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut stops: Vec<(f64, usize)> = Vec::with_capacity(cuts.len() + 1);
    for &(f, node) in cuts.iter() {
        if stops.last().is_none_or(|last| last.1 != node) {
            stops.push((f, node));
        }
    }
    if raw.seg.ends().is_none() {
        if stops.len() > 1 && stops[0].1 == stops[stops.len() - 1].1 {
            stops.pop();
        }
        let first = stops[0];
        stops.push((first.0 + 1.0, first.1));
    }
    // Fractions of a circle run counter-clockwise whatever its direction.
    let backwards = matches!(raw.seg, Seg::Circle { ccw: false, .. });
    stops
        .windows(2)
        .map(|pair| {
            let (from, to) = (pair[0], pair[1]);
            Piece {
                seg: part(raw.seg, from.0, to.0),
                origins: origins.clone(),
                ends: if backwards {
                    [to.1, from.1]
                } else {
                    [from.1, to.1]
                },
            }
        })
        .collect()
}

/// The part of a segment between two fractions.
fn part(seg: Seg, from: f64, to: f64) -> Seg {
    match seg {
        Seg::Line { .. } => Seg::Line {
            a: along(seg, from),
            b: along(seg, to),
        },
        Seg::Arc {
            center,
            radius,
            ccw,
            start,
            sweep,
            ..
        } => {
            let turned = from * sweep;
            Seg::Arc {
                a: along(seg, from),
                b: along(seg, to),
                center,
                radius,
                ccw,
                start: (if ccw { start + turned } else { start - turned }).rem_euclid(FULL_TURN),
                sweep: (to - from) * sweep,
            }
        }
        Seg::Circle {
            center,
            radius,
            ccw,
        } => {
            if to - from >= 1.0 {
                return seg;
            }
            let (a, b) = (along(seg, from), along(seg, to));
            let sweep = (to - from) * FULL_TURN;
            let arc = Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw: true,
                start: (from * FULL_TURN).rem_euclid(FULL_TURN),
                sweep,
            };
            if ccw { arc } else { arc.reversed() }
        }
    }
}

/// Whether a piece is at least `distance` from the whole outline.
fn survives(piece: &Piece, outline: &[Seg], distance: f64) -> Result<bool, BuildError> {
    if piece.ends[0] == piece.ends[1] && piece.ends[0] != usize::MAX && length(piece.seg) <= EPS_OFF
    {
        return Ok(false);
    }
    let middle = along(piece.seg, 0.5);
    let near = |bound: Interval| bound.hi() < distance - EPS_ON;
    if outline.iter().any(|seg| near(point_gap(middle, *seg))) {
        return Ok(false);
    }
    // The band of two resolutions covers the rounding of the cuts.
    let clear = |seg: &Seg| gap(piece.seg, *seg).lo() >= distance - 2.0 * EPS_ON;
    if outline.iter().all(clear) {
        Ok(true)
    } else {
        Err(BuildError::OffsetUndecided)
    }
}

/// Chain kept pieces into loops through their shared nodes.
fn chain(kept: Vec<Piece>, nodes: &Nodes, offset: f64) -> Result<Vec<Boundary>, BuildError> {
    let mut leaving: Vec<Option<usize>> = vec![None; nodes.points.len()];
    let mut used: Vec<usize> = Vec::new();
    for (index, piece) in kept.iter().enumerate() {
        if piece.ends[0] == usize::MAX {
            continue;
        }
        if leaving[piece.ends[0]].replace(index).is_some() {
            return Err(BuildError::OffsetUndecided);
        }
        used.push(piece.ends[0]);
    }
    for (k, &a) in used.iter().enumerate() {
        for &b in &used[k + 1..] {
            if (nodes.points[a] - nodes.points[b]).norm() <= EPS_OFF {
                return Err(BuildError::OffsetUndecided);
            }
        }
    }
    let mut done = vec![false; kept.len()];
    let mut out = Vec::new();
    for first in 0..kept.len() {
        if done[first] {
            continue;
        }
        let mut run = Vec::new();
        let mut index = first;
        loop {
            if core::mem::replace(&mut done[index], true) {
                return Err(BuildError::OffsetUndecided);
            }
            let piece = &kept[index];
            run.push(piece.clone());
            if piece.ends[1] == kept[first].ends[0] {
                break;
            }
            index = leaving[piece.ends[1]].ok_or(BuildError::OffsetUndecided)?;
        }
        out.push(boundary(join(run), nodes, offset));
    }
    Ok(out)
}

/// Join neighbours of a closed chain that lie on one carrier.
fn join(mut run: Vec<Piece>) -> Vec<Piece> {
    let mut index = 0;
    while run.len() > 1 && index < run.len() {
        let next = (index + 1) % run.len();
        let Some(seg) = joined(run[index].seg, run[next].seg) else {
            index += 1;
            continue;
        };
        let mut origins = core::mem::take(&mut run[next].origins);
        origins.extend(core::mem::take(&mut run[index].origins));
        origins.sort_unstable();
        origins.dedup();
        let ends = [run[index].ends[0], run[next].ends[1]];
        run[index] = Piece { seg, origins, ends };
        run.remove(next);
        index = index.min(run.len() - 1);
    }
    run
}

/// The single segment covering `s` followed by `t`.
fn joined(s: Seg, t: Seg) -> Option<Seg> {
    match (s, t) {
        (Seg::Line { a, b }, Seg::Line { b: c, .. }) => {
            let straight =
                (b - a).dot(c - b) > 0.0 && point_gap(b, Seg::Line { a, b: c }).hi() <= EPS_ON;
            straight.then_some(Seg::Line { a, b: c })
        }
        (
            Seg::Arc {
                a,
                center: c1,
                radius: r1,
                ccw: w1,
                start,
                sweep: s1,
                ..
            },
            Seg::Arc {
                b,
                center: c2,
                radius: r2,
                ccw: w2,
                sweep: s2,
                ..
            },
        ) => {
            let same = (c1 - c2).norm() <= EPS_ON && (r1 - r2).abs() <= EPS_ON && w1 == w2;
            if !same || s1 + s2 > FULL_TURN + EPS_ON {
                return None;
            }
            Some(if (s1 + s2 - FULL_TURN).abs() * r1 <= EPS_OFF {
                Seg::Circle {
                    center: c1,
                    radius: r1,
                    ccw: w1,
                }
            } else {
                Seg::Arc {
                    a,
                    b,
                    center: c1,
                    radius: r1,
                    ccw: w1,
                    start,
                    sweep: s1 + s2,
                }
            })
        }
        _ => None,
    }
}

fn boundary(run: Vec<Piece>, nodes: &Nodes, offset: f64) -> Boundary {
    let mut segments = Vec::with_capacity(run.len());
    let mut origins = Vec::with_capacity(run.len());
    for piece in run {
        // Neighbours share the node's point.
        let to = nodes.points.get(piece.ends[1]).copied();
        segments.push(match (piece.seg, to) {
            (Seg::Line { .. }, Some(to)) => ProfileSegment::Line { to },
            (Seg::Arc { center, ccw, .. }, Some(to)) => ProfileSegment::Arc { to, center, ccw },
            (seg, _) => to_segment(seg),
        });
        origins.push(piece.origins);
    }
    Boundary {
        segments,
        origins,
        offset,
    }
}

/// Nest boundary loops into regions and validate each.
fn regions(loops: Vec<Boundary>) -> Result<Vec<OffsetRegion>, BuildError> {
    let undecided = |_| BuildError::OffsetUndecided;
    let mut parsed = Vec::with_capacity(loops.len());
    for boundary in &loops {
        parsed.push(parse_loop(&boundary.segments, 0).map_err(undecided)?);
    }
    // Twice the enclosed area, negative around a hole. A circle's caller
    // form has no direction, so its role comes from its depth below.
    let areas: Vec<Option<Interval>> = parsed
        .iter()
        .map(|segs| segs[0].ends().is_some().then(|| doubled_area(segs)))
        .collect();
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); parsed.len()];
    for i in 0..parsed.len() {
        for j in 0..parsed.len() {
            if i == j {
                continue;
            }
            if i < j && loops_touch(&parsed[i], &parsed[j]) {
                return Err(BuildError::OffsetUndecided);
            }
            if encloses(&parsed[j], &parsed[i]).ok_or(BuildError::OffsetUndecided)? {
                around[i].push(j);
            }
        }
    }
    let mut out = Vec::new();
    for (i, outside) in around.iter().enumerate() {
        let is_hole = outside.len() % 2 == 1;
        if let Some(area) = areas[i]
            && area.sign() != Some(if is_hole { -1 } else { 1 })
        {
            return Err(BuildError::OffsetUndecided);
        }
        if is_hole {
            continue;
        }
        let inside = (0..loops.len())
            .filter(|&j| around[j].len() == outside.len() + 1 && around[j].contains(&i));
        let members: Vec<&Boundary> = core::iter::once(i)
            .chain(inside)
            .map(|k| &loops[k])
            .collect();
        let profile = Profile {
            outer: members[0].segments.clone(),
            holes: members[1..].iter().map(|b| b.segments.clone()).collect(),
        };
        outlines(&profile).map_err(undecided)?;
        out.push(OffsetRegion {
            profile,
            origins: members.iter().map(|b| b.origins.clone()).collect(),
            offsets: members.iter().map(|b| b.offset).collect(),
        });
    }
    Ok(out)
}
