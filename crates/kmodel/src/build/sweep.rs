//! Sweep of a planar profile along a tangent-continuous path of straight
//! lines and circular arcs.
//!
//! The path is intrinsic: it starts at the frame origin heading along the
//! frame `z`, and each [`PathPiece`] continues from where the previous one
//! ends, so the path is tangent-continuous by construction. A line
//! translates the profile; an arc turns it rigidly about an axis that lies
//! in the current profile plane, at `radius` from the path in direction
//! `toward`. Every piece is therefore exactly an extrusion
//! ([`super::extrude_profile`]) or a partial revolve
//! ([`super::revolve_profile`]) of the profile placed at the piece's start,
//! and the moving frame is the rotation-minimizing one.
//!
//! The pieces are assembled into one solid directly: the coincident
//! junction cross-sections are removed and their edges shared, and faces
//! of consecutive pieces that lie on one carrier surface (the flat side of
//! a bar bent in its own plane, a sphere swept by two pieces about axes
//! through its centre) are joined into one face. The two ends are planar
//! caps; a path that returns to its start with the same frame closes the
//! sweep with no cap, and each hole of the profile is then a cavity.
//!
//! The path is normalized first: consecutive lines (always collinear) and
//! consecutive arcs about the same axis are merged, and on a closed path
//! the last and first piece are merged when they continue each other.
//!
//! # Refusals
//!
//! Invalid input is refused with a typed [`BuildError`]: an empty path,
//! non-finite or degenerate pieces, an arc (after merging) of a full turn
//! or more, a profile that reaches or crosses an arc's axis
//! ([`BuildError::ProfileReachesAxis`]), and the cases
//! [`super::revolve_profile`] refuses for one piece (a profile arc whose
//! circle reaches the axis: [`BuildError::SpindleTorus`]). A path that
//! comes back to within `1e-6` (relative) of its start without matching
//! the start frame is refused as [`BuildError::ClosureMismatch`].
//!
//! # Self-intersection
//!
//! Local self-intersection (the profile reaching an arc's axis) is always
//! refused. Global self-intersection is refused only when it is certified:
//! a few points strictly inside the profile (with a known clearance) are
//! carried along every piece at a spacing of half their clearance, and a
//! carried point that lies strictly inside another piece (by a margin of
//! `1e-9` relative to the model size) proves two pieces overlap in volume
//! ([`BuildError::SweepSelfIntersection`]), which names the two pieces.
//! What none of the carried points enters (thin or grazing overlaps,
//! pieces or caps that touch) is left to [`crate::embed`], which certifies
//! the finished boundary: [`BuildError::NotEmbedded`] when it meets itself,
//! [`BuildError::EmbeddingUndecided`] when that cannot be decided.

use kcore::math::{atan2, sincos};
use kcore::tolerance::{LINEAR_RESOLUTION, Tolerances};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::entity::Sense;

use super::planar::winding;
use super::profile::angle_of;
use super::{
    BuildError, EdgeSource, FaceSource, Generated, Lineage, Profile, RevolveAxis, RevolveSweep,
    Seg, extrude_straight, profile, revolve_traced,
};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::{FULL_TURN, check_brep, directed_ends, eval_curve};
use crate::embed::Unfit;
use crate::numeric::{EPS_OFF, EPS_ON};

/// Smallest arc angle, and smallest gap an arc leaves to a full turn.
const MIN_ANGLE: f64 = 1.0e-9;
/// Relative distance within which two computed copies of one point (a
/// junction vertex, a closing frame) are the same point.
const MATCH: f64 = 1.0e-11;
/// Relative distance within which a path end that misses its start frame
/// is refused rather than capped.
const CLOSURE_WINDOW: f64 = 1.0e-6;
/// Relative margin by which a carried interior point must lie inside
/// another piece to certify a self-intersection.
const MARGIN: f64 = 1.0e-9;
/// Most interior points carried along the path.
const PROBES: usize = 4;
/// Fewest and most carried positions per piece and interior point.
const SAMPLES: (f64, f64) = (4.0, 256.0);

/// One piece of a sweep path, continuing tangentially from the previous
/// piece (the first starts at the frame origin heading along frame `z`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PathPiece {
    /// Straight run of `length` along the current heading.
    Line {
        /// Positive length.
        length: f64,
    },
    /// Circular arc of `radius` through `angle` radians, bending toward
    /// `toward`.
    Arc {
        /// Positive radius of the path arc.
        radius: f64,
        /// Positive turned angle, below a full turn.
        angle: f64,
        /// Direction from the path to the arc's centre, in the current
        /// profile plane's `(x, y)` coordinates; any finite non-zero
        /// length.
        toward: Vec2,
    },
}

/// A validated, normalized piece: `toward` is a unit vector.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Step {
    Line {
        length: f64,
    },
    Arc {
        radius: f64,
        angle: f64,
        toward: Vec2,
    },
}

/// A normalized piece and the caller pieces it covers: `count` of them from
/// `index` on, going round on a closed path.
#[derive(Debug, Clone, Copy)]
struct Piece {
    step: Step,
    index: usize,
    count: usize,
}

/// The moving frame: origin on the path, profile axes `u`, `v`, heading `t`.
#[derive(Debug, Clone, Copy)]
struct Station {
    o: Point3,
    u: Vec3,
    v: Vec3,
    t: Vec3,
}

impl Station {
    fn of(frame: &Frame) -> Station {
        Station {
            o: frame.origin(),
            u: frame.x(),
            v: frame.y(),
            t: frame.z(),
        }
    }

    fn frame(&self) -> Result<Frame, BuildError> {
        Frame::new(self.o, self.t, self.u)
            .map_err(|_| BuildError::Geometry("degenerate sweep frame"))
    }

    /// Model point of profile point `p` in this station's plane.
    fn at(&self, p: Point2) -> Point3 {
        self.o + self.u * p.x + self.v * p.y
    }

    fn lift(&self, d: Vec2) -> Vec3 {
        self.u * d.x + self.v * d.y
    }

    /// Axis point and unit direction of an arc bending toward `toward`.
    fn arc_axis(&self, radius: f64, toward: Vec2) -> (Point3, Vec3) {
        let w = self.lift(toward);
        (self.o + w * radius, self.t.cross(w))
    }

    /// The station after a fraction `f` of `step`.
    fn advance(&self, step: Step, f: f64) -> Station {
        match step {
            Step::Line { length } => Station {
                o: self.o + self.t * (length * f),
                ..*self
            },
            Step::Arc {
                radius,
                angle,
                toward,
            } => {
                let (center, axis) = self.arc_axis(radius, toward);
                let turn = Turn::new(axis, angle * f);
                Station {
                    o: center + turn.apply(self.o - center),
                    u: turn.apply(self.u),
                    v: turn.apply(self.v),
                    t: turn.apply(self.t),
                }
            }
        }
    }
}

/// A rotation about a unit axis (Rodrigues).
struct Turn {
    axis: Vec3,
    sin: f64,
    cos: f64,
}

impl Turn {
    fn new(axis: Vec3, angle: f64) -> Turn {
        let (sin, cos) = sincos(angle);
        Turn { axis, sin, cos }
    }

    fn apply(&self, x: Vec3) -> Vec3 {
        x * self.cos
            + self.axis.cross(x) * self.sin
            + self.axis * (self.axis.dot(x) * (1.0 - self.cos))
    }
}

/// Sweep `profile`, given in `frame`'s `(x, y)` coordinates, along `path`
/// into one solid. See the module documentation for the faces produced and
/// the inputs refused.
pub fn sweep_profile(
    frame: &Frame,
    profile: &Profile,
    path: &[PathPiece],
) -> Result<Brep, BuildError> {
    Ok(sweep_traced(frame, profile, path)?.brep)
}

/// [`sweep_profile`] with the sources of the faces and edges, by the
/// caller's own path pieces: a face joined across junctions, or swept by
/// several consecutive pieces on one carrier, has a source for each.
pub fn sweep_traced(
    frame: &Frame,
    profile: &Profile,
    path: &[PathPiece],
) -> Result<Generated, BuildError> {
    if !crate::check::finite_point(frame.origin())
        || !crate::check::finite_point(frame.x())
        || !crate::check::finite_point(frame.z())
    {
        return Err(BuildError::InvalidFrame);
    }
    let loops = profile::normalize(profile)?;
    let mut pieces = normalize_path(path)?;
    let extent = profile_extent(&loops);
    let reach: f64 = pieces
        .iter()
        .map(|piece| match piece.step {
            Step::Line { length } => length,
            Step::Arc { radius, angle, .. } => radius * (1.0 + angle),
        })
        .sum();
    let scale = 1.0_f64.max(extent).max(reach);
    let mut start = Station::of(frame);
    let mut stations = stations(start, &pieces);
    let closed = match closure(&stations, scale) {
        Closure::Open => false,
        Closure::Mismatch => return Err(BuildError::ClosureMismatch),
        Closure::Closed => {
            // Start the loop where the last piece begins, merged with the
            // first when the two continue each other.
            if pieces.len() > 1
                && let (Some(last), Some(first)) = (pieces.last(), pieces.first())
                && let Some(step) = merged(last.step, first.step)
            {
                let index = last.index;
                let count = last.count + first.count;
                check_turn(step, index)?;
                start = stations[pieces.len() - 1];
                pieces[0] = Piece { step, index, count };
                pieces.pop();
                stations = self::stations(start, &pieces);
            }
            true
        }
    };
    for piece in &pieces {
        if let Step::Arc { radius, toward, .. } = piece.step {
            let tolerance = MATCH * radius.max(extent);
            if extent_along(&loops, toward) >= radius - tolerance {
                return Err(BuildError::ProfileReachesAxis { piece: piece.index });
            }
        }
    }
    let mut parts = Vec::with_capacity(pieces.len());
    for (k, piece) in pieces.iter().enumerate() {
        let frame = stations[k].frame()?;
        parts.push(match piece.step {
            Step::Line { length } => extrude_straight(&frame, profile, length)?,
            Step::Arc {
                radius,
                angle,
                toward,
            } => revolve_traced(
                &frame,
                profile,
                RevolveAxis {
                    origin: toward * radius,
                    direction: toward.perp(),
                },
                RevolveSweep::Angle(angle),
            )?,
        });
    }
    for (k, (part, piece)) in parts.iter_mut().zip(&pieces).enumerate() {
        let first = !closed && k == 0;
        let last = !closed && k + 1 == pieces.len();
        let next = pieces[(k + 1) % pieces.len()].index;
        place_lineage(&mut part.lineage, piece, path.len(), [!first, !last], next);
    }
    if parts.len() == 1 && !closed {
        return parts.pop().ok_or(BuildError::Geometry("empty sweep"));
    }
    check_overlaps(&loops, &pieces, &stations, scale)?;
    let swept = Glue::assemble(&parts, &loops, &stations, closed, scale)?;
    check_brep(&swept.brep, Tolerances::default())
        .map_err(|_| BuildError::Geometry("swept boundary violates the neutral form"))?;
    crate::embed::certify(&swept.brep).map_err(|unfit| {
        let pieces = |p| pieces_at(&loops, &pieces, &stations, closed, p);
        match unfit {
            Unfit::Meets { kind, at, .. } => BuildError::NotEmbedded {
                kind,
                pieces: pieces(at),
                at: at.to_array(),
            },
            Unfit::Undecided { what, near, .. } => BuildError::EmbeddingUndecided {
                what,
                pieces: near.and_then(pieces),
                near: near.map(|p| p.to_array()),
            },
        }
    })?;
    Ok(swept)
}

/// The first and the last of the caller's path pieces whose closed solid
/// holds `p`, within a hundred resolutions; of the later ones one not
/// joined to the first is preferred.
fn pieces_at(
    loops: &[Vec<Seg>],
    pieces: &[Piece],
    stations: &[Station],
    closed: bool,
    p: Point3,
) -> Option<[usize; 2]> {
    let margin = 10.0 * EPS_OFF;
    let holds = |k: &usize| {
        let (q, depth) = placed(&stations[*k], pieces[*k].step, p);
        depth >= -margin
            && (clearance(loops, q).is_some()
                || (loops.iter().flatten()).any(|seg| distance_to(*seg, q) <= margin))
    };
    let held: Vec<usize> = (0..pieces.len()).filter(holds).collect();
    let (&first, rest) = held.split_first()?;
    let n = pieces.len();
    let joined = |k: usize| k == first + 1 || (closed && (k + 1) % n == first);
    let second = rest.iter().rev().find(|&&k| !joined(k)).or(rest.last())?;
    let named = [first, *second].map(|k| pieces[k].index);
    Some([named[0].min(named[1]), named[0].max(named[1])])
}

/// Rewrite the lineage of one part in terms of the caller's path: `joined`
/// says whether the part's start and end sections are junctions, and
/// `next` is the piece beginning at its end.
fn place_lineage(
    lineage: &mut Lineage,
    piece: &Piece,
    path_len: usize,
    joined: [bool; 2],
    next: usize,
) {
    let covered = || (0..piece.count).map(|k| (piece.index + k) % path_len.max(1));
    for sources in &mut lineage.faces {
        *sources = sources
            .iter()
            .flat_map(|source| match *source {
                FaceSource::Side {
                    loop_index,
                    segment,
                    ..
                } => covered()
                    .map(|piece| FaceSource::Side {
                        loop_index,
                        segment,
                        piece,
                    })
                    .collect(),
                cap => vec![cap],
            })
            .collect();
        sources.sort_unstable();
    }
    for sources in &mut lineage.edges {
        *sources = sources
            .iter()
            .flat_map(|source| match *source {
                EdgeSource::Lateral {
                    loop_index, vertex, ..
                } => covered()
                    .map(|piece| EdgeSource::Lateral {
                        loop_index,
                        vertex,
                        piece,
                    })
                    .collect(),
                EdgeSource::Start {
                    loop_index,
                    segment,
                } if joined[0] => vec![EdgeSource::Junction {
                    loop_index,
                    segment,
                    piece: piece.index,
                }],
                EdgeSource::End {
                    loop_index,
                    segment,
                } if joined[1] => vec![EdgeSource::Junction {
                    loop_index,
                    segment,
                    piece: next,
                }],
                other => vec![other],
            })
            .collect();
        sources.sort_unstable();
    }
}

/// Sorted union of two source lists.
fn join_sources<T: Ord>(into: &mut Vec<T>, more: Vec<T>) {
    into.extend(more);
    into.sort_unstable();
    into.dedup();
}

/// Stations at the start of every piece and at the path's end.
fn stations(start: Station, pieces: &[Piece]) -> Vec<Station> {
    let mut out = Vec::with_capacity(pieces.len() + 1);
    out.push(start);
    let mut current = start;
    for piece in pieces {
        current = current.advance(piece.step, 1.0);
        out.push(current);
    }
    out
}

fn finite2(v: Vec2) -> bool {
    v.x.is_finite() && v.y.is_finite()
}

fn check_turn(step: Step, piece: usize) -> Result<(), BuildError> {
    match step {
        Step::Arc { angle, .. } if angle >= FULL_TURN - MIN_ANGLE => {
            Err(BuildError::FullTurnArc { piece })
        }
        _ => Ok(()),
    }
}

/// The single piece equivalent to `first` followed by `second`, when they
/// lie on one carrier: two lines, or two arcs about one axis.
fn merged(first: Step, second: Step) -> Option<Step> {
    match (first, second) {
        (Step::Line { length: a }, Step::Line { length: b }) => Some(Step::Line { length: a + b }),
        (
            Step::Arc {
                radius: r1,
                angle: a1,
                toward: d1,
            },
            Step::Arc {
                radius: r2,
                angle: a2,
                toward: d2,
            },
        ) if (r1 - r2).abs() <= LINEAR_RESOLUTION
            && r1.max(r2) * (d1 - d2).norm() <= LINEAR_RESOLUTION =>
        {
            Some(Step::Arc {
                radius: r1,
                angle: a1 + a2,
                toward: d1,
            })
        }
        _ => None,
    }
}

/// Validate the caller's pieces and merge consecutive pieces on one
/// carrier.
fn normalize_path(path: &[PathPiece]) -> Result<Vec<Piece>, BuildError> {
    if path.is_empty() {
        return Err(BuildError::EmptyPath);
    }
    let mut out: Vec<Piece> = Vec::with_capacity(path.len());
    for (index, piece) in path.iter().enumerate() {
        let step = match *piece {
            PathPiece::Line { length } => {
                if !length.is_finite() {
                    return Err(BuildError::PathNonFinite { piece: index });
                }
                if length <= LINEAR_RESOLUTION {
                    return Err(BuildError::DegeneratePathPiece { piece: index });
                }
                Step::Line { length }
            }
            PathPiece::Arc {
                radius,
                angle,
                toward,
            } => {
                let size = toward.norm();
                if !(radius.is_finite() && angle.is_finite() && finite2(toward) && size.is_finite())
                {
                    return Err(BuildError::PathNonFinite { piece: index });
                }
                if radius <= LINEAR_RESOLUTION || angle <= MIN_ANGLE || size <= 0.0 {
                    return Err(BuildError::DegeneratePathPiece { piece: index });
                }
                let step = Step::Arc {
                    radius,
                    angle,
                    toward: toward / size,
                };
                check_turn(step, index)?;
                step
            }
        };
        if let Some(previous) = out.last_mut()
            && let Some(step) = merged(previous.step, step)
        {
            check_turn(step, index)?;
            previous.step = step;
            previous.count += 1;
            continue;
        }
        out.push(Piece {
            step,
            index,
            count: 1,
        });
    }
    Ok(out)
}

enum Closure {
    Open,
    Closed,
    Mismatch,
}

fn closure(stations: &[Station], scale: f64) -> Closure {
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return Closure::Open;
    };
    let gap = (last.o - first.o).norm();
    if gap > CLOSURE_WINDOW * scale {
        return Closure::Open;
    }
    let turned = (last.u - first.u)
        .norm()
        .max((last.v - first.v).norm())
        .max((last.t - first.t).norm());
    if gap <= MATCH * scale && turned <= MATCH {
        Closure::Closed
    } else {
        Closure::Mismatch
    }
}

/// Largest absolute profile coordinate.
fn profile_extent(loops: &[Vec<Seg>]) -> f64 {
    let mut extent: f64 = 0.0;
    for direction in [
        Vec2::new(1.0, 0.0),
        Vec2::new(-1.0, 0.0),
        Vec2::new(0.0, 1.0),
        Vec2::new(0.0, -1.0),
    ] {
        extent = extent.max(extent_along(loops, direction).abs());
    }
    extent
}

/// Whether an arc segment (or a whole circle) passes through polar angle
/// `angle` about its centre, its end points included.
fn passes(seg: Seg, angle: f64) -> bool {
    match seg {
        Seg::Arc {
            ccw, start, sweep, ..
        } => {
            let turned = if ccw { angle - start } else { start - angle };
            turned.rem_euclid(FULL_TURN) <= sweep
        }
        Seg::Circle { .. } => true,
        Seg::Line { .. } => false,
    }
}

/// Largest value of `p · d` over the profile, for a unit `d`.
fn extent_along(loops: &[Vec<Seg>], d: Vec2) -> f64 {
    let mut most = f64::NEG_INFINITY;
    for seg in loops.iter().flatten() {
        if let Some((a, b)) = seg.ends() {
            most = most.max(a.dot(d)).max(b.dot(d));
        }
        if let Seg::Arc { center, radius, .. } | Seg::Circle { center, radius, .. } = *seg
            && passes(*seg, angle_of(d))
        {
            most = most.max(center.dot(d) + radius);
        }
    }
    most
}

/// Distance from `p` to one segment.
fn distance_to(seg: Seg, p: Point2) -> f64 {
    match seg {
        Seg::Line { a, b } => {
            let d = b - a;
            let s = ((p - a).dot(d) / d.norm_sq()).clamp(0.0, 1.0);
            (p - (a + d * s)).norm()
        }
        Seg::Arc {
            a,
            b,
            center,
            radius,
            ..
        } => {
            if passes(seg, angle_of(p - center)) {
                ((p - center).norm() - radius).abs()
            } else {
                (p - a).norm().min((p - b).norm())
            }
        }
        Seg::Circle { center, radius, .. } => ((p - center).norm() - radius).abs(),
    }
}

/// Distance from `p` to the boundary when `p` lies strictly inside the
/// profile.
fn clearance(loops: &[Vec<Seg>], p: Point2) -> Option<f64> {
    let distance = loops
        .iter()
        .flatten()
        .map(|seg| distance_to(*seg, p))
        .fold(f64::INFINITY, f64::min);
    (distance > EPS_ON
        && distance.is_finite()
        && winding(loops.iter().flatten(), p, 0.5 * distance) == Some(1))
    .then_some(distance)
}

/// A few points strictly inside the profile with their clearances, best
/// first: midpoints between consecutive boundary crossings of horizontal
/// scan lines.
fn probes(loops: &[Vec<Seg>]) -> Vec<(Point2, f64)> {
    let low = -extent_along(loops, Vec2::new(0.0, -1.0));
    let high = extent_along(loops, Vec2::new(0.0, 1.0));
    let mut found: Vec<(Point2, f64)> = Vec::new();
    for fraction in [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875] {
        let y = low + (high - low) * fraction;
        let mut xs = Vec::new();
        for seg in loops.iter().flatten() {
            match *seg {
                Seg::Line { a, b } => {
                    if (a.y - y) * (b.y - y) < 0.0 {
                        xs.push(a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y));
                    }
                }
                Seg::Arc { center, radius, .. } | Seg::Circle { center, radius, .. } => {
                    let dy = y - center.y;
                    let half = radius * radius - dy * dy;
                    if half > 0.0 {
                        let half = half.sqrt();
                        for x in [center.x - half, center.x + half] {
                            if passes(*seg, angle_of(Point2::new(x, y) - center)) {
                                xs.push(x);
                            }
                        }
                    }
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        for pair in xs.windows(2) {
            let p = Point2::new(0.5 * (pair[0] + pair[1]), y);
            if let Some(room) = clearance(loops, p) {
                found.push((p, room));
            }
        }
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1));
    found.truncate(PROBES);
    found
}

/// Profile coordinates of `p` seen from piece `step` placed at `station`,
/// and its depth behind the nearer end of the piece (negative beyond it).
fn placed(station: &Station, step: Step, p: Point3) -> (Point2, f64) {
    match step {
        Step::Line { length } => {
            let d = p - station.o;
            let h = d.dot(station.t);
            (
                Point2::new(d.dot(station.u), d.dot(station.v)),
                h.min(length - h),
            )
        }
        Step::Arc {
            radius,
            angle,
            toward,
        } => {
            let (center, axis) = station.arc_axis(radius, toward);
            let w = station.lift(toward);
            let r = p - center;
            let along = r.dot(axis);
            let radial = r - axis * along;
            let rho = radial.norm();
            let phi = atan2(radial.dot(station.t), -radial.dot(w)).rem_euclid(FULL_TURN);
            // Past the end, the way back to the start may be the shorter.
            let ahead = phi.min(angle - phi).max(phi - FULL_TURN);
            (toward * (radius - rho) + toward.perp() * along, rho * ahead)
        }
    }
}

/// Whether model point `p` lies strictly inside piece `step` placed at
/// `station`, by at least `margin`.
fn inside_piece(loops: &[Vec<Seg>], station: &Station, step: Step, p: Point3, margin: f64) -> bool {
    let (q, depth) = placed(station, step, p);
    depth > margin && clearance(loops, q).is_some_and(|room| room > margin)
}

/// Refuse a certified overlap between two pieces: an interior point of
/// the profile, carried along one piece, strictly inside another.
fn check_overlaps(
    loops: &[Vec<Seg>],
    pieces: &[Piece],
    stations: &[Station],
    scale: f64,
) -> Result<(), BuildError> {
    let margin = MARGIN * scale;
    let probes = probes(loops);
    for (j, piece) in pieces.iter().enumerate() {
        for &(q, room) in &probes {
            let travel = match piece.step {
                Step::Line { length } => length,
                Step::Arc {
                    radius,
                    angle,
                    toward,
                } => angle * (radius - q.dot(toward)),
            };
            let count = (travel / (0.5 * room)).ceil().clamp(SAMPLES.0, SAMPLES.1) as usize;
            for sample in 0..count {
                let f = (sample as f64 + 0.5) / count as f64;
                let p = stations[j].advance(piece.step, f).at(q);
                for (i, other) in pieces.iter().enumerate() {
                    if i != j && inside_piece(loops, &stations[i], other.step, p, margin) {
                        let (a, b) = (piece.index.min(other.index), piece.index.max(other.index));
                        return Err(BuildError::SweepSelfIntersection {
                            first: a,
                            second: b,
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Assembly of the pieces' boundaries into one solid.
struct Glue {
    brep: Brep,
    lineage: Lineage,
    alive: Vec<bool>,
    tolerance: f64,
}

/// Junction: the end cap of one piece and the start cap of the next.
struct Junction {
    end: FaceIx,
    start: FaceIx,
}

impl Glue {
    fn assemble(
        parts: &[Generated],
        loops: &[Vec<Seg>],
        stations: &[Station],
        closed: bool,
        scale: f64,
    ) -> Result<Generated, BuildError> {
        let mut glue = Glue {
            brep: Brep::default(),
            lineage: Lineage::default(),
            alive: Vec::new(),
            tolerance: MATCH * scale,
        };
        let mut ranges = Vec::with_capacity(parts.len());
        for part in parts {
            let first = glue.brep.faces.len();
            glue.brep.append(&part.brep);
            glue.lineage
                .faces
                .extend(part.lineage.faces.iter().cloned());
            glue.lineage
                .edges
                .extend(part.lineage.edges.iter().cloned());
            ranges.push(first..glue.brep.faces.len());
        }
        glue.alive = vec![true; glue.brep.faces.len()];
        let count = parts.len();
        let joints = if closed { count } else { count - 1 };
        let mut junctions = Vec::with_capacity(joints);
        for k in 0..joints {
            let next = (k + 1) % count;
            let station = &stations[k + 1];
            let end = glue.cap(ranges[k].clone(), loops, station, 1.0)?;
            let start = glue.cap(ranges[next].clone(), loops, station, -1.0)?;
            junctions.push(Junction { end, start });
        }
        let mut shared = Vec::new();
        for (k, junction) in junctions.iter().enumerate() {
            let edges = glue.join(junction)?;
            glue.align_rings(&edges, &stations[k + 1])?;
            shared.extend(edges);
        }
        if !closed {
            let first = glue.cap(ranges[0].clone(), loops, &stations[0], -1.0)?;
            let last = glue.cap(ranges[count - 1].clone(), loops, &stations[count], 1.0)?;
            glue.align_rings(&glue.cap_edges(first), &stations[0])?;
            glue.align_rings(&glue.cap_edges(last), &stations[count])?;
        }
        for edge in shared {
            glue.merge_across(edge)?;
        }
        Ok(glue.compact(closed))
    }

    /// The planar cap among `faces` at `station` whose outward normal is
    /// `sign · t` and whose boundary is the profile placed there.
    fn cap(
        &self,
        faces: core::ops::Range<usize>,
        loops: &[Vec<Seg>],
        station: &Station,
        sign: f64,
    ) -> Result<FaceIx, BuildError> {
        let anchors: Vec<Point3> = loops
            .iter()
            .flatten()
            .map(|seg| match *seg {
                Seg::Line { a, .. } | Seg::Arc { a, .. } => station.at(a),
                Seg::Circle { center, .. } => station.at(center),
            })
            .collect();
        let mut found = None;
        for index in faces {
            let face = &self.brep.faces[index];
            let BrepSurface::Plane(plane) = self.brep.surfaces[face.surface.0] else {
                continue;
            };
            let normal = plane.frame().z()
                * match face.sense {
                    Sense::Forward => 1.0,
                    Sense::Reversed => -1.0,
                };
            let offset = (station.o - plane.frame().origin()).dot(plane.frame().z());
            if normal.dot(station.t) * sign < 1.0 - 1.0e-9 || offset.abs() > self.tolerance {
                continue;
            }
            let on_profile = face.loops.iter().all(|boundary| {
                self.anchor(boundary)
                    .is_some_and(|p| anchors.iter().any(|a| (*a - p).norm() <= self.tolerance))
            });
            if on_profile && found.replace(FaceIx(index)).is_some() {
                return Err(BuildError::Geometry("ambiguous junction cap"));
            }
        }
        found.ok_or(BuildError::Geometry("missing junction cap"))
    }

    /// A point identifying a cap loop: its first vertex, or a ring's centre.
    fn anchor(&self, boundary: &BrepLoop) -> Option<Point3> {
        let first = boundary.uses.first()?;
        match directed_ends(&self.brep, first.edge, first.sense) {
            Some([start, _]) => Some(self.brep.vertices.get(start.0)?.point),
            None => match self
                .brep
                .curves
                .get(self.brep.edges.get(first.edge.0)?.curve.0)?
            {
                BrepCurve::Circle(circle) => Some(circle.frame().origin()),
                _ => None,
            },
        }
    }

    fn cap_edges(&self, face: FaceIx) -> Vec<EdgeIx> {
        self.brep.faces[face.0]
            .loops
            .iter()
            .flat_map(|boundary| boundary.uses.iter().map(|u| u.edge))
            .collect()
    }

    fn point(&self, vertex: VertexIx) -> Point3 {
        self.brep.vertices[vertex.0].point
    }

    /// Whether edges `a` and `b` are one curve span, and if so whether
    /// they run the same way.
    fn same_edge(&self, a: EdgeIx, b: EdgeIx) -> Option<bool> {
        let (ea, eb) = (&self.brep.edges[a.0], &self.brep.edges[b.0]);
        let (ca, cb) = (&self.brep.curves[ea.curve.0], &self.brep.curves[eb.curve.0]);
        let close = |p: Point3, q: Point3| (p - q).norm() <= self.tolerance;
        match (ea.span, eb.span) {
            (
                EdgeSpan::Bounded {
                    range: ra,
                    vertices: va,
                },
                EdgeSpan::Bounded {
                    range: rb,
                    vertices: vb,
                },
            ) => {
                if core::mem::discriminant(ca) != core::mem::discriminant(cb) {
                    return None;
                }
                let middle = |c: &BrepCurve, r: (f64, f64)| eval_curve(c, 0.5 * (r.0 + r.1));
                if !close(middle(ca, ra), middle(cb, rb)) {
                    return None;
                }
                let (a0, a1) = (self.point(va[0]), self.point(va[1]));
                let (b0, b1) = (self.point(vb[0]), self.point(vb[1]));
                if close(a0, b0) && close(a1, b1) {
                    Some(true)
                } else if close(a0, b1) && close(a1, b0) {
                    Some(false)
                } else {
                    None
                }
            }
            (EdgeSpan::Ring, EdgeSpan::Ring) => {
                let (BrepCurve::Circle(p), BrepCurve::Circle(q)) = (ca, cb) else {
                    return None;
                };
                let tilt = p.frame().z().cross(q.frame().z()).norm();
                (close(p.frame().origin(), q.frame().origin())
                    && (p.radius() - q.radius()).abs() <= self.tolerance
                    && tilt <= MATCH)
                    .then(|| p.frame().z().dot(q.frame().z()) > 0.0)
            }
            _ => None,
        }
    }

    /// Remove the two caps of a junction and make the faces beside the
    /// start cap use the end cap's edges and vertices. Returns the shared
    /// edges.
    fn join(&mut self, junction: &Junction) -> Result<Vec<EdgeIx>, BuildError> {
        let ends = self.cap_edges(junction.end);
        let starts = self.cap_edges(junction.start);
        if ends.len() != starts.len() {
            return Err(BuildError::Geometry("junction caps differ"));
        }
        // Start-cap edge → (end-cap edge, same direction).
        let mut edge_map: Vec<(EdgeIx, EdgeIx, bool)> = Vec::with_capacity(starts.len());
        let mut vertex_map: Vec<(VertexIx, VertexIx)> = Vec::new();
        for &start in &starts {
            let mut found = None;
            for &end in &ends {
                if let Some(same) = self.same_edge(end, start) {
                    found = Some((end, same));
                    break;
                }
            }
            let (end, same) = found.ok_or(BuildError::Geometry("unmatched junction edge"))?;
            if let (
                EdgeSpan::Bounded { vertices: vs, .. },
                EdgeSpan::Bounded { vertices: ve, .. },
            ) = (self.brep.edges[start.0].span, self.brep.edges[end.0].span)
            {
                let ve = if same { ve } else { [ve[1], ve[0]] };
                vertex_map.push((vs[0], ve[0]));
                vertex_map.push((vs[1], ve[1]));
            }
            edge_map.push((start, end, same));
        }
        for &(start, end, _) in &edge_map {
            let more = core::mem::take(&mut self.lineage.edges[start.0]);
            join_sources(&mut self.lineage.edges[end.0], more);
        }
        self.alive[junction.end.0] = false;
        self.alive[junction.start.0] = false;
        for (index, face) in self.brep.faces.iter_mut().enumerate() {
            if !self.alive[index] {
                continue;
            }
            for edge_use in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if let Some(&(_, end, same)) =
                    edge_map.iter().find(|(start, ..)| *start == edge_use.edge)
                {
                    edge_use.edge = end;
                    if !same {
                        edge_use.sense = edge_use.sense.flipped();
                    }
                }
            }
        }
        for edge in &mut self.brep.edges {
            if let EdgeSpan::Bounded { vertices, .. } = &mut edge.span {
                for vertex in vertices.iter_mut() {
                    if let Some(&(_, to)) = vertex_map.iter().find(|(from, _)| from == vertex) {
                        *vertex = to;
                    }
                }
            }
        }
        Ok(edge_map.into_iter().map(|(_, end, _)| end).collect())
    }

    /// Give every ring among `edges` (a cross-section's circles) the
    /// station's frame: normal along the path, parameter origin along the
    /// profile's `x`. Consecutive pieces then agree on the rings' parameter
    /// origins whichever generator built them; uses are flipped where the
    /// normal turns over.
    fn align_rings(&mut self, edges: &[EdgeIx], station: &Station) -> Result<(), BuildError> {
        for &edge in edges {
            let record = &self.brep.edges[edge.0];
            let (EdgeSpan::Ring, BrepCurve::Circle(circle)) =
                (record.span, self.brep.curves[record.curve.0])
            else {
                continue;
            };
            let frame = Frame::new(circle.frame().origin(), station.t, station.u)
                .map_err(|_| BuildError::Geometry("degenerate junction ring frame"))?;
            let aligned = kgeom::curve::Circle::new(frame, circle.radius())
                .map_err(|_| BuildError::Geometry("degenerate junction ring"))?;
            self.brep.curves[record.curve.0] = BrepCurve::Circle(aligned);
            if circle.frame().z().dot(station.t) < 0.0 {
                for face in &mut self.brep.faces {
                    for edge_use in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                        if edge_use.edge == edge {
                            edge_use.sense = edge_use.sense.flipped();
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Every live use of `edge` as `(face, loop, position)`.
    fn uses_of(&self, edge: EdgeIx) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for (f, face) in self.brep.faces.iter().enumerate() {
            if !self.alive[f] {
                continue;
            }
            for (l, boundary) in face.loops.iter().enumerate() {
                for (p, edge_use) in boundary.uses.iter().enumerate() {
                    if edge_use.edge == edge {
                        out.push((f, l, p));
                    }
                }
            }
        }
        out
    }

    /// Join the two faces beside a shared junction edge into one when they
    /// lie on one carrier surface with one outward side.
    fn merge_across(&mut self, edge: EdgeIx) -> Result<(), BuildError> {
        let [(fa, la, pa), (fb, lb, pb)] = self.uses_of(edge)[..] else {
            return Err(BuildError::Geometry(
                "junction edge not shared by two faces",
            ));
        };
        let (a, b) = (&self.brep.faces[fa], &self.brep.faces[fb]);
        if !same_side(
            &self.brep.surfaces[a.surface.0],
            a.sense,
            &self.brep.surfaces[b.surface.0],
            b.sense,
            self.tolerance,
        ) {
            return Ok(());
        }
        // Each loop rotated to start just after the shared edge.
        let rest = |uses: &[EdgeUse], at: usize| -> Vec<EdgeUse> {
            uses.iter()
                .cycle()
                .skip(at + 1)
                .take(uses.len() - 1)
                .copied()
                .collect()
        };
        if fa == fb && la == lb {
            // The face meets itself: the loop splits in two.
            let uses = self.brep.faces[fa].loops[la].uses.clone();
            let tail = rest(&uses, pa);
            let cut = (pb + uses.len() - pa - 1) % uses.len();
            let (first, second) = tail.split_at(cut);
            let second = second.get(1..).unwrap_or_default();
            let face = &mut self.brep.faces[fa];
            face.loops.remove(la);
            for part in [first, second] {
                if !part.is_empty() {
                    face.loops.push(BrepLoop {
                        uses: part.to_vec(),
                    });
                }
            }
            return Ok(());
        }
        let joined: Vec<EdgeUse> = rest(&self.brep.faces[fa].loops[la].uses, pa)
            .into_iter()
            .chain(rest(&self.brep.faces[fb].loops[lb].uses, pb))
            .collect();
        if fa == fb {
            let face = &mut self.brep.faces[fa];
            let (high, low) = (la.max(lb), la.min(lb));
            face.loops.remove(high);
            face.loops.remove(low);
            if !joined.is_empty() {
                face.loops.push(BrepLoop { uses: joined });
            }
            return Ok(());
        }
        let mut other = core::mem::take(&mut self.brep.faces[fb].loops);
        other.remove(lb);
        self.alive[fb] = false;
        let more = core::mem::take(&mut self.lineage.faces[fb]);
        join_sources(&mut self.lineage.faces[fa], more);
        let face = &mut self.brep.faces[fa];
        face.loops.remove(la);
        face.loops.extend(other);
        if !joined.is_empty() {
            face.loops.push(BrepLoop { uses: joined });
        }
        Ok(())
    }

    /// The live faces and the entities they use, renumbered in order, as
    /// one solid. On a closed path nothing joins the walls of the profile's
    /// loops, so each hole bounds a cavity of its own.
    fn compact(self, closed: bool) -> Generated {
        let brep = self.brep;
        let mut out = Brep::default();
        let mut lineage = Lineage::default();
        let mut surfaces = vec![None; brep.surfaces.len()];
        let mut edges = vec![None; brep.edges.len()];
        let mut curves = vec![None; brep.curves.len()];
        let mut vertices = vec![None; brep.vertices.len()];
        let mut faces = Vec::new();
        for (index, face) in brep.faces.iter().enumerate() {
            if !self.alive[index] {
                continue;
            }
            let surface = *surfaces[face.surface.0].get_or_insert_with(|| {
                out.surfaces.push(brep.surfaces[face.surface.0]);
                SurfaceIx(out.surfaces.len() - 1)
            });
            let mut loops = Vec::with_capacity(face.loops.len());
            for boundary in &face.loops {
                let mut uses = Vec::with_capacity(boundary.uses.len());
                for edge_use in &boundary.uses {
                    let edge = &brep.edges[edge_use.edge.0];
                    let new_edge = match edges[edge_use.edge.0] {
                        Some(new_edge) => new_edge,
                        None => {
                            let curve = *curves[edge.curve.0].get_or_insert_with(|| {
                                out.curves.push(brep.curves[edge.curve.0]);
                                CurveIx(out.curves.len() - 1)
                            });
                            let span = match edge.span {
                                EdgeSpan::Bounded { range, vertices: v } => {
                                    let mut map = |vertex: VertexIx| {
                                        *vertices[vertex.0].get_or_insert_with(|| {
                                            out.vertices.push(BrepVertex {
                                                point: brep.vertices[vertex.0].point,
                                                source: None,
                                            });
                                            VertexIx(out.vertices.len() - 1)
                                        })
                                    };
                                    EdgeSpan::Bounded {
                                        range,
                                        vertices: [map(v[0]), map(v[1])],
                                    }
                                }
                                EdgeSpan::Ring => EdgeSpan::Ring,
                            };
                            out.edges.push(BrepEdge {
                                curve,
                                span,
                                sources: Vec::new(),
                            });
                            lineage
                                .edges
                                .push(self.lineage.edges[edge_use.edge.0].clone());
                            let new_edge = EdgeIx(out.edges.len() - 1);
                            edges[edge_use.edge.0] = Some(new_edge);
                            new_edge
                        }
                    };
                    uses.push(EdgeUse {
                        edge: new_edge,
                        sense: edge_use.sense,
                    });
                }
                loops.push(BrepLoop { uses });
            }
            out.faces.push(BrepFace {
                surface,
                sense: face.sense,
                loops,
                sources: Vec::new(),
            });
            lineage.faces.push(self.lineage.faces[index].clone());
            faces.push(FaceIx(out.faces.len() - 1));
        }
        let mut shells: Vec<Vec<FaceIx>> = Vec::new();
        for face in faces {
            let shell = match lineage.faces[face.0].first() {
                Some(FaceSource::Side { loop_index, .. }) if closed => *loop_index,
                _ => 0,
            };
            if shells.len() <= shell {
                shells.resize(shell + 1, Vec::new());
            }
            shells[shell].push(face);
        }
        let mut shells = shells.into_iter().map(|faces| BrepShell { faces });
        out.solids.push(BrepSolid {
            outer: shells.next().unwrap_or(BrepShell { faces: Vec::new() }),
            cavities: shells.collect(),
        });
        Generated { brep: out, lineage }
    }
}

fn sign(sense: Sense) -> f64 {
    match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    }
}

/// Whether two faces lie on one carrier surface (within `tolerance`) with
/// their outward normals on the same side of it.
fn same_side(a: &BrepSurface, sa: Sense, b: &BrepSurface, sb: Sense, tolerance: f64) -> bool {
    let parallel = |p: Vec3, q: Vec3| p.cross(q).norm() <= MATCH;
    let close = |p: Point3, q: Point3| (p - q).norm() <= tolerance;
    let near = |x: f64, y: f64| (x - y).abs() <= tolerance;
    // Distance of `p` from the line through `o` along unit `z`.
    let off_axis = |p: Point3, o: Point3, z: Vec3| {
        let d = p - o;
        (d - z * d.dot(z)).norm()
    };
    match (a, b) {
        (BrepSurface::Plane(p), BrepSurface::Plane(q)) => {
            let (fp, fq) = (p.frame(), q.frame());
            parallel(fp.z(), fq.z())
                && (fq.origin() - fp.origin()).dot(fp.z()).abs() <= tolerance
                && fp.z().dot(fq.z()) * sign(sa) * sign(sb) > 0.0
        }
        (BrepSurface::Cylinder(p), BrepSurface::Cylinder(q)) => {
            let (fp, fq) = (p.frame(), q.frame());
            sa == sb
                && parallel(fp.z(), fq.z())
                && off_axis(fq.origin(), fp.origin(), fp.z()) <= tolerance
                && near(p.radius(), q.radius())
        }
        (BrepSurface::Cone(p), BrepSurface::Cone(q)) => {
            sa == sb
                && parallel(p.frame().z(), q.frame().z())
                && close(p.apex(), q.apex())
                && (p.half_angle() - q.half_angle()).abs() <= MATCH
        }
        (BrepSurface::Sphere(p), BrepSurface::Sphere(q)) => {
            sa == sb
                && close(p.frame().origin(), q.frame().origin())
                && near(p.radius(), q.radius())
        }
        (BrepSurface::Torus(p), BrepSurface::Torus(q)) => {
            sa == sb
                && parallel(p.frame().z(), q.frame().z())
                && close(p.frame().origin(), q.frame().origin())
                && near(p.major_radius(), q.major_radius())
                && near(p.minor_radius(), q.minor_radius())
        }
        _ => false,
    }
}
