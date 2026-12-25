//! Derived geometry: fillets, chamfers, and offset chains.
//!
//! Each operation adds ordinary entities and constraints, so the result is
//! solved, diagnosed, dimensioned, and removed like anything drawn by hand,
//! and it removes exactly as many degrees of freedom as it adds. New
//! geometry is placed where the constraints already hold. Operations are
//! atomic: a refusal leaves the sketch unchanged.
//!
//! **Corners.** A fillet or chamfer keeps the two segments (and so their
//! names in profiles and features) and gives them new end points; the old
//! corner point stays, held on both carriers. Constraints on the corner
//! keep their meaning, and constraints that measure a segment to its end
//! (length, midpoint, arc length, sweep, point on segment or arc) move to a
//! construction segment that still reaches the corner, under the same
//! constraint ids.
//!
//! **Offsets.** Every line gets a parallel, every arc a concentric partner.
//! A distance is dimensioned once per run of tangent joints; within a run
//! the partners' tangency carries it on, which is what keeps the equations
//! independent. Joints that are tangent when the chain is offset are taken
//! to be tangent by design. Whether the result crosses other geometry is
//! for profile extraction to decide.

use kcore::math::{atan2, sincos};

use crate::constraint::{AnyConstraint, Constraint, ExtendedConstraint, TangencyKind};
use crate::entity::Arc;
use crate::error::SketchError;
use crate::id::{ArcId, ConstraintId, LineId, PointId};
use crate::incidence::Incidence;
use crate::profile::ProfileSource;
use crate::sketch::Sketch;

type Pt = [f64; 2];

/// Directions closer than this (sine) make a joint tangent.
const SMOOTH: f64 = 1e-6;

/// A corner rounded by [`Sketch::fillet`].
#[derive(Debug, Clone, PartialEq)]
pub struct Fillet {
    /// The two trimmed segments, in [`Sketch::corner`] order.
    pub segments: [ProfileSource; 2],
    /// Their new end points, where the arc touches them.
    pub contacts: [PointId; 2],
    /// The arc.
    pub arc: ArcId,
    /// Its center.
    pub center: PointId,
    /// The radius dimension.
    pub radius: ConstraintId,
}

/// A corner cut by [`Sketch::chamfer`].
#[derive(Debug, Clone, PartialEq)]
pub struct Chamfer {
    /// The two trimmed segments, in [`Sketch::corner`] order.
    pub segments: [ProfileSource; 2],
    /// Their new end points.
    pub contacts: [PointId; 2],
    /// The cut.
    pub line: LineId,
    /// The setback dimensions (corner to contact), one per segment.
    pub setbacks: [ConstraintId; 2],
}

/// The result of [`Sketch::offset_chain`].
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetChain {
    /// The partner of every segment, in chain order.
    pub segments: Vec<ProfileSource>,
    /// The new joints in chain order; for an open chain with both ends.
    pub points: Vec<PointId>,
    /// Every dimension carrying the distance, and the sign it has there
    /// ([`Sketch::set_chain_offset`]).
    pub dimensions: Vec<(ConstraintId, f64)>,
}

fn add(a: Pt, k: f64, b: Pt) -> Pt {
    [a[0] + k * b[0], a[1] + k * b[1]]
}

fn sub(a: Pt, b: Pt) -> Pt {
    add(a, -1.0, b)
}

fn dot(a: Pt, b: Pt) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: Pt, b: Pt) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn norm(a: Pt) -> f64 {
    dot(a, a).sqrt()
}

fn left(a: Pt) -> Pt {
    [-a[1], a[0]]
}

fn unit(a: Pt) -> Option<Pt> {
    let n = norm(a);
    (n > 0.0 && n.is_finite()).then(|| [a[0] / n, a[1] / n])
}

/// A line or circle carrier with a direction of travel.
#[derive(Debug, Clone, Copy)]
enum Carrier {
    Line {
        at: Pt,
        dir: Pt,
    },
    /// `turn` is `1` counter-clockwise, `-1` clockwise.
    Circle {
        center: Pt,
        radius: f64,
        turn: f64,
    },
}

impl Carrier {
    /// The parallel carrier at `distance` to the left.
    fn offset(self, distance: f64) -> Option<Self> {
        match self {
            Self::Line { at, dir } => Some(Self::Line {
                at: add(at, distance, left(dir)),
                dir,
            }),
            Self::Circle {
                center,
                radius,
                turn,
            } => {
                let radius = radius - turn * distance;
                (radius > 0.0).then_some(Self::Circle {
                    center,
                    radius,
                    turn,
                })
            }
        }
    }

    /// Unit direction of travel at a point of the carrier.
    fn direction(self, p: Pt) -> Option<Pt> {
        match self {
            Self::Line { dir, .. } => Some(dir),
            Self::Circle { center, turn, .. } => {
                let u = unit(sub(p, center))?;
                Some([turn * left(u)[0], turn * left(u)[1]])
            }
        }
    }

    /// The closest point of the carrier.
    fn foot(self, p: Pt) -> Option<Pt> {
        match self {
            Self::Line { at, dir } => Some(add(at, dot(sub(p, at), dir), dir)),
            Self::Circle { center, radius, .. } => Some(add(center, radius, unit(sub(p, center))?)),
        }
    }
}

/// The common point of two carriers nearest to `near`.
fn meet(a: Carrier, b: Carrier, near: Pt) -> Option<Pt> {
    let nearer = |p: Pt, q: Pt| {
        if norm(sub(p, near)) <= norm(sub(q, near)) {
            p
        } else {
            q
        }
    };
    match (a, b) {
        (Carrier::Line { at, dir }, Carrier::Line { at: q, dir: e }) => {
            let k = cross(dir, e);
            (k != 0.0).then(|| add(at, cross(sub(q, at), e) / k, dir))
        }
        (Carrier::Line { at, dir }, Carrier::Circle { center, radius, .. })
        | (Carrier::Circle { center, radius, .. }, Carrier::Line { at, dir }) => {
            let foot = add(at, dot(sub(center, at), dir), dir);
            let h = norm(sub(foot, center));
            let half = (radius - h) * (radius + h);
            (half > 0.0).then(|| {
                let k = half.sqrt();
                nearer(add(foot, k, dir), add(foot, -k, dir))
            })
        }
        (
            Carrier::Circle { center, radius, .. },
            Carrier::Circle {
                center: c2,
                radius: r2,
                ..
            },
        ) => {
            let d = norm(sub(c2, center));
            let u = unit(sub(c2, center))?;
            let x = 0.5 * (d + (radius - r2) * (radius + r2) / d);
            let half = (radius - x) * (radius + x);
            (half > 0.0).then(|| {
                let (m, k) = (add(center, x, u), half.sqrt());
                nearer(add(m, k, left(u)), add(m, -k, left(u)))
            })
        }
    }
}

/// A line or arc traveled from `from` to `to`.
#[derive(Debug, Clone, Copy)]
struct Travel {
    source: ProfileSource,
    from: PointId,
    to: PointId,
    /// Traveled against its own direction.
    reversed: bool,
    carrier: Carrier,
    /// Center point of an arc.
    center: Option<PointId>,
}

impl Travel {
    fn sign(&self) -> f64 {
        if self.reversed { -1.0 } else { 1.0 }
    }

    /// Distance traveled from `p` to `q` on the carrier: a length on a
    /// line, an angle in `[0, 2π)` on an arc.
    fn progress(&self, p: Pt, q: Pt) -> f64 {
        match self.carrier {
            Carrier::Line { dir, .. } => dot(sub(q, p), dir),
            Carrier::Circle { center, turn, .. } => {
                let (u, v) = (sub(p, center), sub(q, center));
                let a = turn * atan2(cross(u, v), dot(u, v));
                if a < 0.0 {
                    a + 2.0 * core::f64::consts::PI
                } else {
                    a
                }
            }
        }
    }
}

const REFUSED: SketchError = SketchError::NoDerivedGeometry;

impl Sketch {
    fn xy(&self, p: PointId) -> Result<Pt, SketchError> {
        self.point(p).map(|p| [p.x, p.y])
    }

    /// A line or arc and how it is traveled when starting at `first`
    /// (`None`: in its own direction).
    fn travel(
        &self,
        source: ProfileSource,
        starts: impl Fn(PointId) -> bool,
    ) -> Result<Travel, SketchError> {
        let (start, end, center) = match source {
            ProfileSource::Line(id) => {
                let l = self.line(id)?;
                (l.start, l.end, None)
            }
            ProfileSource::Arc(id) => {
                let a = self.arc(id)?;
                (a.start, a.end, Some(a.center))
            }
            other => return Err(SketchError::UnsupportedEntity(other)),
        };
        let reversed = !starts(start) && starts(end);
        let (from, to) = if reversed { (end, start) } else { (start, end) };
        let (p, q) = (self.xy(from)?, self.xy(to)?);
        let carrier = match center {
            None => Carrier::Line {
                at: p,
                dir: unit(sub(q, p)).ok_or(REFUSED)?,
            },
            Some(c) => {
                let center = self.xy(c)?;
                Carrier::Circle {
                    center,
                    radius: norm(sub(p, center)),
                    turn: if reversed { -1.0 } else { 1.0 },
                }
            }
        };
        Ok(Travel {
            source,
            from,
            to,
            reversed,
            carrier,
            center,
        })
    }

    /// The two profile segments that meet at `point` (or at points
    /// coincident with it), lines before arcs, then by id. Refused unless
    /// there are exactly two, and for anything but lines and arcs.
    pub fn corner(&self, point: PointId) -> Result<[ProfileSource; 2], SketchError> {
        self.point(point)?;
        let incidence = Incidence::build(self);
        let ends = |points: &[Option<&PointId>]| {
            let n = points.iter().flatten();
            n.filter(|p| incidence.same(***p, point)).count()
        };
        let mut found = Vec::new();
        let mut take = |source, n| {
            for _ in 0..n {
                found.push(source);
            }
        };
        for (id, l) in self.lines().filter(|(_, l)| !l.construction) {
            take(
                ProfileSource::Line(id),
                ends(&[Some(&l.start), Some(&l.end)]),
            );
        }
        for (id, a) in self.arcs().filter(|(_, a)| !a.construction) {
            take(
                ProfileSource::Arc(id),
                ends(&[Some(&a.start), Some(&a.end)]),
            );
        }
        for (id, a) in self.elliptic_arcs().filter(|(_, a)| !a.construction) {
            take(
                ProfileSource::EllipticArc(id),
                ends(&[Some(&a.start), Some(&a.end)]),
            );
        }
        for (id, s) in self.splines().filter(|(_, s)| !s.construction) {
            take(
                ProfileSource::Spline(id),
                ends(&[s.points.first(), s.points.last()]),
            );
        }
        match found[..] {
            [a, b] if a != b => {
                let bad = |s: &ProfileSource| {
                    !matches!(s, ProfileSource::Line(_) | ProfileSource::Arc(_))
                };
                match [a, b].into_iter().find(bad) {
                    Some(source) => Err(SketchError::UnsupportedEntity(source)),
                    None => Ok([a, b]),
                }
            }
            _ => Err(REFUSED),
        }
    }

    /// Both segments at a corner, traveled away from it.
    fn wedge(&self, corner: PointId) -> Result<[Travel; 2], SketchError> {
        let incidence = Incidence::build(self);
        let [a, b] = self.corner(corner)?;
        let leave = |source| self.travel(source, |p| incidence.same(p, corner));
        Ok([leave(a)?, leave(b)?])
    }

    /// Rounds the corner at `corner` with an arc of `radius` tangent to
    /// both segments ([`Self::corner`]). Refused when the segments are
    /// tangent there or the arc would not leave some of each segment.
    pub fn fillet(&mut self, corner: PointId, radius: f64) -> Result<Fillet, SketchError> {
        if !(radius > 0.0 && radius.is_finite()) {
            return Err(SketchError::InvalidValue { value: radius });
        }
        let legs = self.wedge(corner)?;
        let p = self.xy(corner)?;
        let dirs = [
            legs[0].carrier.direction(p).ok_or(REFUSED)?,
            legs[1].carrier.direction(p).ok_or(REFUSED)?,
        ];
        let turn = cross(dirs[0], dirs[1]);
        if turn.is_nan() || turn.abs() <= SMOOTH {
            return Err(REFUSED);
        }
        // Between the legs: left of the first one if the second is there.
        let side = turn.signum() * radius;
        let inner = |k: usize, d: f64| legs.get(k).and_then(|l| l.carrier.offset(d));
        let center = inner(0, side)
            .zip(inner(1, -side))
            .and_then(|(a, b)| meet(a, b, p))
            .ok_or(REFUSED)?;
        let mut touch = [[0.0; 2]; 2];
        for (slot, leg) in touch.iter_mut().zip(&legs) {
            *slot = leg.carrier.foot(center).ok_or(REFUSED)?;
        }
        let mut next = self.clone();
        let contacts = next.trim(&legs, touch)?;
        let c = next.add_point(center[0], center[1])?;
        let (start, end) = if turn > 0.0 {
            (contacts[1], contacts[0])
        } else {
            (contacts[0], contacts[1])
        };
        let arc = next.add_arc(c, start, end, false)?;
        for leg in &legs {
            // An arc and the fillet touch from inside when the fillet's
            // center is on the arc's own side of it.
            let kind = match leg.carrier {
                Carrier::Circle {
                    center: c, radius, ..
                } if norm(sub(center, c)) > radius => TangencyKind::External,
                _ => TangencyKind::Internal,
            };
            next.add_tangency(leg.source, ProfileSource::Arc(arc), kind)?;
        }
        let radius = next.add_constraint(Constraint::Radius {
            curve: arc.into(),
            value: radius,
        })?;
        *self = next;
        Ok(Fillet {
            segments: legs.map(|l| l.source),
            contacts,
            arc,
            center: c,
            radius,
        })
    }

    /// Cuts the corner at `corner` by a line whose ends are `setbacks` away
    /// from it on the two segments ([`Self::corner`] gives their order).
    pub fn chamfer(&mut self, corner: PointId, setbacks: [f64; 2]) -> Result<Chamfer, SketchError> {
        for value in setbacks {
            if !(value > 0.0 && value.is_finite()) {
                return Err(SketchError::InvalidValue { value });
            }
        }
        let legs = self.wedge(corner)?;
        let p = self.xy(corner)?;
        let mut touch = [[0.0; 2]; 2];
        for ((slot, leg), d) in touch.iter_mut().zip(&legs).zip(setbacks) {
            *slot = match leg.carrier {
                Carrier::Line { dir, .. } => add(p, d, dir),
                Carrier::Circle {
                    center,
                    radius,
                    turn,
                } => {
                    if d >= 2.0 * radius {
                        return Err(REFUSED);
                    }
                    // Half the chord over the radius is the half angle's sine.
                    let half = d / (2.0 * radius);
                    let turned = 2.0 * atan2(half, ((1.0 - half) * (1.0 + half)).sqrt());
                    let (s, c) = sincos(turn * turned);
                    let v = sub(p, center);
                    add(add(center, c, v), s, left(v))
                }
            };
        }
        let mut next = self.clone();
        let contacts = next.trim(&legs, touch)?;
        let line = next.add_line(contacts[0], contacts[1], false)?;
        let mut dims = Vec::new();
        for ((leg, contact), value) in legs.iter().zip(contacts).zip(setbacks) {
            dims.push(next.add_constraint(Constraint::Distance {
                a: leg.from,
                b: contact,
                value,
            })?);
        }
        let [a, b] = dims[..] else {
            return Err(REFUSED);
        };
        *self = next;
        Ok(Chamfer {
            segments: legs.map(|l| l.source),
            contacts,
            line,
            setbacks: [a, b],
        })
    }

    /// Gives both legs a new end at `touch`, keeps the old one on their
    /// carriers, and moves constraints that measure to it.
    fn trim(&mut self, legs: &[Travel; 2], touch: [Pt; 2]) -> Result<[PointId; 2], SketchError> {
        let mut contacts = Vec::new();
        for (leg, at) in legs.iter().zip(touch) {
            let (from, to) = (self.xy(leg.from)?, self.xy(leg.to)?);
            let (cut, whole) = (leg.progress(from, at), leg.progress(from, to));
            // Also refuses non-finite data.
            if !(cut > 0.0 && cut < whole * (1.0 - SMOOTH)) {
                return Err(REFUSED);
            }
            let contact = self.add_point(at[0], at[1])?;
            let reach = self.keep_extent(leg)?;
            match leg.source {
                ProfileSource::Line(id) => {
                    if let Some(l) = self.lines.get_mut(id) {
                        *(if leg.reversed {
                            &mut l.end
                        } else {
                            &mut l.start
                        }) = contact;
                    }
                    self.add_constraint(Constraint::PointOnLine {
                        point: leg.from,
                        line: id,
                    })?;
                }
                ProfileSource::Arc(id) => {
                    if let Some(a) = self.arcs.get_mut(id) {
                        *(if leg.reversed {
                            &mut a.end
                        } else {
                            &mut a.start
                        }) = contact;
                    }
                    // A construction arc to the corner holds it already.
                    if !reach {
                        self.add_constraint(Constraint::PointOnCurve {
                            point: leg.from,
                            curve: id.into(),
                        })?;
                    }
                }
                other => return Err(SketchError::UnsupportedEntity(other)),
            }
            contacts.push(contact);
        }
        match contacts[..] {
            [a, b] => Ok([a, b]),
            _ => Err(REFUSED),
        }
    }

    /// Moves every constraint that depends on a segment's ends to a new
    /// construction segment with the present ends; whether there was any.
    fn keep_extent(&mut self, leg: &Travel) -> Result<bool, SketchError> {
        let measures = |c: &AnyConstraint| c.on_extent_of(leg.source, leg.source).is_some();
        let any = self.constraints.values_mut().any(|c| measures(c))
            || self.driven.values_mut().any(|c| measures(c));
        if !any {
            return Ok(false);
        }
        let stand_in = match leg.source {
            ProfileSource::Line(id) => {
                let l = self.line(id)?;
                ProfileSource::Line(self.add_line(l.start, l.end, true)?)
            }
            ProfileSource::Arc(id) => {
                let Arc {
                    center, start, end, ..
                } = self.arc(id)?;
                ProfileSource::Arc(self.add_arc(center, start, end, true)?)
            }
            other => return Err(SketchError::UnsupportedEntity(other)),
        };
        for arena in [&mut self.constraints, &mut self.driven] {
            for c in arena.values_mut() {
                if let Some(moved) = c.on_extent_of(leg.source, stand_in) {
                    *c = moved;
                }
            }
        }
        Ok(true)
    }

    /// Tangency of two segments with a shared end.
    fn add_tangency(
        &mut self,
        a: ProfileSource,
        b: ProfileSource,
        kind: TangencyKind,
    ) -> Result<ConstraintId, SketchError> {
        self.add_constraint(match (a, b) {
            (ProfileSource::Line(line), ProfileSource::Arc(arc))
            | (ProfileSource::Arc(arc), ProfileSource::Line(line)) => {
                Constraint::TangentLineCurve {
                    line,
                    curve: arc.into(),
                }
            }
            (ProfileSource::Arc(a), ProfileSource::Arc(b)) => Constraint::TangentCurves {
                a: a.into(),
                b: b.into(),
                kind,
            },
            (other, _) => return Err(SketchError::UnsupportedEntity(other)),
        })
    }
}

impl AnyConstraint {
    /// The constraint with `to` for `from` if it depends on where the
    /// segment `from` ends (and not only on its carrier).
    fn on_extent_of(&self, from: ProfileSource, to: ProfileSource) -> Option<Self> {
        use Constraint as K;
        use ExtendedConstraint as X;
        let mut out = *self;
        let hit = match (&mut out, from, to) {
            (
                Self::Base(K::Length { line, .. } | K::Midpoint { line, .. })
                | Self::Extended(X::PointOnSegment { line, .. }),
                ProfileSource::Line(from),
                ProfileSource::Line(to),
            ) => replace(line, from, to),
            (
                Self::Base(K::EqualLength { a, b }),
                ProfileSource::Line(from),
                ProfileSource::Line(to),
            ) => {
                let first = replace(a, from, to);
                replace(b, from, to) || first
            }
            (
                Self::Extended(
                    X::ArcLength { arc, .. } | X::ArcSweep { arc, .. } | X::PointOnArc { arc, .. },
                ),
                ProfileSource::Arc(from),
                ProfileSource::Arc(to),
            ) => replace(arc, from, to),
            _ => false,
        };
        hit.then_some(out)
    }
}

fn replace<T: PartialEq>(slot: &mut T, from: T, to: T) -> bool {
    let hit = *slot == from;
    if hit {
        *slot = to;
    }
    hit
}

/// How an offset chain treats its joints and segments.
struct Plan {
    legs: Vec<Travel>,
    closed: bool,
    /// Whether the joint before each leg is tangent (the first leg's only
    /// in a closed chain).
    smooth: Vec<bool>,
    /// Leg whose own shape follows from tangency at both ends (a closed
    /// chain without corners has one condition too many).
    slack: Option<usize>,
}

impl Plan {
    /// Leg indices that carry the distance: the first line, else the first
    /// leg, of every run of tangent joints.
    fn carriers(&self) -> Vec<usize> {
        let n = self.legs.len();
        let first = (0..n)
            .find(|&i| self.smooth.get(i) != Some(&true))
            .unwrap_or(0);
        let mut runs: Vec<Vec<usize>> = Vec::new();
        for k in 0..n {
            let i = (first + k) % n;
            match runs.last_mut() {
                Some(run) if self.smooth.get(i) == Some(&true) => run.push(i),
                _ => runs.push(vec![i]),
            }
        }
        let is_line = |i: &&usize| self.legs.get(**i).is_some_and(|l| l.center.is_none());
        let mut out: Vec<usize> = runs
            .iter()
            .filter_map(|run| {
                let mut free = run.iter().filter(|i| Some(**i) != self.slack);
                let line = free.clone().find(is_line);
                line.or_else(|| free.next()).copied()
            })
            .collect();
        // An arc with its own center keeps its radius difference too.
        out.extend(self.slack.filter(|&i| {
            let leg = self.legs.get(i);
            leg.is_some_and(|l| l.center.is_some())
        }));
        out
    }
}

impl Sketch {
    /// Offsets a chain of lines and arcs, given in order, by `distance` to
    /// the left of the direction of travel (negative: to the right). A
    /// single segment is traveled from its start to its end. A chain that
    /// returns to its first segment is closed.
    ///
    /// Refused when a segment would vanish or turn around.
    pub fn offset_chain(
        &mut self,
        chain: &[ProfileSource],
        distance: f64,
    ) -> Result<OffsetChain, SketchError> {
        if distance == 0.0 || !distance.is_finite() {
            return Err(SketchError::InvalidValue { value: distance });
        }
        let plan = self.plan(chain)?;
        let at = self.offset_joints(&plan, distance)?;
        let mut next = self.clone();
        let out = next.build_offset(&plan, &at, distance)?;
        *self = next;
        Ok(out)
    }

    /// Changes the distance of an offset chain; solve afterwards. Atomic.
    pub fn set_chain_offset(
        &mut self,
        chain: &OffsetChain,
        distance: f64,
    ) -> Result<(), SketchError> {
        if distance == 0.0 || !distance.is_finite() {
            return Err(SketchError::InvalidValue { value: distance });
        }
        for (id, _) in &chain.dimensions {
            self.any_constraint(*id)?;
        }
        for (id, sign) in &chain.dimensions {
            self.set_dimension(*id, sign * distance)?;
        }
        Ok(())
    }

    fn plan(&self, chain: &[ProfileSource]) -> Result<Plan, SketchError> {
        let incidence = Incidence::build(self);
        let ends = |source: ProfileSource| self.travel(source, |_| true).map(|t| [t.from, t.to]);
        let mut seen = chain.to_vec();
        seen.sort_unstable();
        seen.dedup();
        if seen.len() != chain.len() {
            return Err(SketchError::DegenerateReference);
        }
        let mut legs: Vec<Travel> = Vec::with_capacity(chain.len());
        for (i, &source) in chain.iter().enumerate() {
            let own = ends(source)?;
            let leg = match (legs.last(), chain.get(i + 1)) {
                (Some(last), _) => {
                    let to = last.to;
                    self.travel(source, |p| incidence.same(p, to))?
                }
                (None, Some(&following)) => {
                    // Start at the end that the next segment does not share;
                    // of two that both share it, at the segment's start.
                    let next = ends(following)?;
                    let shared = |p: PointId| next.iter().any(|&q| incidence.same(p, q));
                    let turned = shared(own[0]) && !shared(own[1]);
                    self.travel(source, |p| p == own[usize::from(turned)])?
                }
                (None, None) => self.travel(source, |_| true)?,
            };
            if let Some(last) = legs.last()
                && !incidence.same(last.to, leg.from)
            {
                return Err(REFUSED);
            }
            legs.push(leg);
        }
        let (Some(first), Some(last)) = (legs.first(), legs.last()) else {
            return Err(REFUSED);
        };
        let closed = legs.len() > 1 && incidence.same(last.to, first.from);
        let n = legs.len();
        let mut smooth = vec![false; n];
        for i in usize::from(!closed)..n {
            let (Some(a), Some(b)) = (legs.get((i + n - 1) % n), legs.get(i)) else {
                continue;
            };
            let p = self.xy(b.from)?;
            let (u, v) = (a.carrier.direction(p), b.carrier.direction(p));
            let (u, v) = u.zip(v).ok_or(REFUSED)?;
            if let Some(slot) = smooth.get_mut(i) {
                *slot = cross(u, v).abs() <= SMOOTH && dot(u, v) > 0.0;
            }
        }
        let slack = if smooth.iter().all(|&s| s) {
            Some(self.slack_leg(&legs).ok_or(REFUSED)?)
        } else {
            None
        };
        Ok(Plan {
            legs,
            closed,
            smooth,
            slack,
        })
    }

    /// In a closed chain of tangent joints: a line between two arcs, or
    /// else the arc whose ends' normals differ most.
    fn slack_leg(&self, legs: &[Travel]) -> Option<usize> {
        let n = legs.len();
        let arc = |i: usize| legs.get(i % n).is_some_and(|l| l.center.is_some());
        if let Some(i) = (0..n).find(|&i| !arc(i) && arc(i + 1) && arc(i + n - 1)) {
            return Some(i);
        }
        let mut best = (SMOOTH, None);
        for (i, leg) in legs.iter().enumerate().filter(|(i, _)| arc(*i)) {
            let (p, q) = (self.xy(leg.from).ok()?, self.xy(leg.to).ok()?);
            let normals = leg.carrier.direction(p).zip(leg.carrier.direction(q));
            let spread = normals.map_or(0.0, |(u, v)| cross(u, v).abs());
            if spread > best.0 {
                best = (spread, Some(i));
            }
        }
        best.1
    }

    /// Where the joints of the offset chain are (one per leg's start, and
    /// the end of an open chain).
    fn offset_joints(&self, plan: &Plan, distance: f64) -> Result<Vec<Pt>, SketchError> {
        let n = plan.legs.len();
        let mut at = Vec::with_capacity(n + 1);
        let beside = |leg: &Travel, p: Pt| {
            let dir = leg.carrier.direction(p)?;
            Some(add(p, distance, left(dir)))
        };
        for (i, leg) in plan.legs.iter().enumerate() {
            let p = self.xy(leg.from)?;
            let corner = i > 0 || plan.closed;
            at.push(if corner && plan.smooth.get(i) == Some(&false) {
                let before = plan.legs.get((i + n - 1) % n).ok_or(REFUSED)?;
                before
                    .carrier
                    .offset(distance)
                    .zip(leg.carrier.offset(distance))
                    .and_then(|(a, b)| meet(a, b, p))
                    .ok_or(REFUSED)?
            } else {
                beside(leg, p).ok_or(REFUSED)?
            });
        }
        if let Some(last) = plan.legs.last().filter(|_| !plan.closed) {
            at.push(beside(last, self.xy(last.to)?).ok_or(REFUSED)?);
        }
        for (i, leg) in plan.legs.iter().enumerate() {
            let next = if i + 1 < at.len() { i + 1 } else { 0 };
            let (Some(&p), Some(&q)) = (at.get(i), at.get(next)) else {
                return Err(REFUSED);
            };
            let old = leg.progress(self.xy(leg.from)?, self.xy(leg.to)?);
            let new = leg.progress(p, q);
            let kept = match leg.carrier {
                Carrier::Line { .. } => new > SMOOTH * old,
                Carrier::Circle { .. } => {
                    leg.carrier.offset(distance).is_some()
                        && (new - old).abs() < core::f64::consts::PI
                }
            };
            if !kept {
                return Err(REFUSED);
            }
        }
        Ok(at)
    }

    fn build_offset(
        &mut self,
        plan: &Plan,
        at: &[Pt],
        distance: f64,
    ) -> Result<OffsetChain, SketchError> {
        let points = at
            .iter()
            .map(|p| self.add_point(p[0], p[1]))
            .collect::<Result<Vec<_>, _>>()?;
        let mut segments = Vec::with_capacity(plan.legs.len());
        for (i, leg) in plan.legs.iter().enumerate() {
            let end = points.get(i + 1).or(points.first());
            let (Some(&from), Some(&to)) = (points.get(i), end) else {
                return Err(REFUSED);
            };
            let (start, end) = if leg.reversed { (to, from) } else { (from, to) };
            segments.push(match leg.center {
                None => ProfileSource::Line(self.add_line(start, end, false)?),
                Some(mut center) => {
                    if plan.slack == Some(i) {
                        let c = self.xy(center)?;
                        center = self.add_point(c[0], c[1])?;
                    }
                    ProfileSource::Arc(self.add_arc(center, start, end, false)?)
                }
            });
        }
        let carriers = plan.carriers();
        let mut dimensions = Vec::new();
        for (i, (leg, &new)) in plan.legs.iter().zip(&segments).enumerate() {
            let carries = carriers.contains(&i);
            match (leg.source, new) {
                (ProfileSource::Line(a), ProfileSource::Line(b)) if carries => {
                    let value = leg.sign() * distance;
                    let c = ExtendedConstraint::ParallelOffset { a, b, value };
                    dimensions.push((self.add_extended_constraint(c)?, leg.sign()));
                }
                (ProfileSource::Line(a), ProfileSource::Line(b)) if plan.slack != Some(i) => {
                    self.add_constraint(Constraint::Parallel { a, b })?;
                }
                (ProfileSource::Arc(a), ProfileSource::Arc(b)) if carries => {
                    let value = -leg.sign() * distance;
                    let c = ExtendedConstraint::RadiusOffset {
                        a: a.into(),
                        b: b.into(),
                        value,
                    };
                    dimensions.push((self.add_extended_constraint(c)?, -leg.sign()));
                }
                _ => {}
            }
        }
        for (i, leg) in plan.legs.iter().enumerate() {
            let n = plan.legs.len();
            let open = i == 0 && !plan.closed;
            let (Some(&joint), Some(&new)) = (points.get(i), segments.get(i)) else {
                continue;
            };
            if open {
                self.square_off(leg, leg.from, joint)?;
            } else if plan.smooth.get(i) == Some(&true) {
                let before = (i + n - 1) % n;
                let (Some(old), Some(&last)) = (plan.legs.get(before), segments.get(before)) else {
                    continue;
                };
                if old.center.is_none() && leg.center.is_none() {
                    self.square_off(leg, leg.from, joint)?;
                } else {
                    let kind = same_side(old, leg);
                    self.add_tangency(last, new, kind)?;
                }
            }
        }
        if let (false, Some(leg), Some(&end)) = (plan.closed, plan.legs.last(), points.last()) {
            self.square_off(leg, leg.to, end)?;
        }
        Ok(OffsetChain {
            segments,
            points,
            dimensions,
        })
    }

    /// Holds `new` on the normal of a segment at its point `old`.
    fn square_off(&mut self, leg: &Travel, old: PointId, new: PointId) -> Result<(), SketchError> {
        match (leg.source, leg.center) {
            (ProfileSource::Line(line), _) => {
                let normal = self.add_line(old, new, true)?;
                self.add_constraint(Constraint::Perpendicular { a: line, b: normal })?;
            }
            (_, Some(center)) => {
                let line = self.add_line(center, old, true)?;
                self.add_constraint(Constraint::PointOnLine { point: new, line })?;
            }
            (other, None) => return Err(SketchError::UnsupportedEntity(other)),
        }
        Ok(())
    }
}

/// Tangent arcs traveled the same way round touch from inside.
fn same_side(a: &Travel, b: &Travel) -> TangencyKind {
    if a.reversed == b.reversed {
        TangencyKind::Internal
    } else {
        TangencyKind::External
    }
}
