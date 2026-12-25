//! Faces and edges that vanish under a carrier substitution.
//!
//! [`settle`] solves the new geometry on the source topology and, where
//! that is certified impossible, takes out what has vanished and solves
//! again, until every edge has a certified positive length. Nothing here
//! knows what a face is for: every decision is one of the following
//! predicates on the *new* carriers.
//!
//! # What has vanished
//!
//! * **A carrier shrunk onto its spine** (a cylinder onto its axis, a
//!   sphere onto its centre, a torus tube onto its centre circle: the
//!   offset's certified non-positive radius). Edges that run along the
//!   spine are the sides of the face; every other edge shrank to a point.
//! * **A face turned inside out**: every edge of the face is certified to
//!   have zero length or reversed ends, or every edge but two, and neither
//!   of those lies inside the other (a chord and an arc may still bound a
//!   region between them; two straight sides do not). The region its
//!   neighbours leave for it is empty.
//! * **A band turned inside out**: a face between two rings about one axis
//!   whose rings have met or passed each other.
//! * **Two faces that met back to back**: neighbours on parallel layers of
//!   one carrier family (parallel planes, coaxial cylinders, …) facing
//!   opposite ways whose certified gap closed or changed sign; the wall or
//!   the slot between them is gone, and both faces with it.
//! * **A boundary between coincident faces**: neighbours that came to lie
//!   on one carrier facing the same way become one face.
//! * **An edge** of zero length between faces that both persist: its ends
//!   become one vertex, certified on every face around it. When its ends
//!   have passed each other, the edge is replaced by one between the two
//!   faces at its ends, provided that cuts every edge ending there short.
//! * **Closed edges that ran together or came apart, a face whose carrier
//!   left those it was cut from, an edge passed by the face it ended on**:
//!   see [`super::rings`].
//!
//! # What takes its place
//!
//! The gap a vanished region leaves is zipped along its two sides (see
//! [`super::weave`]): faces facing each other across it become neighbours
//! along the meeting curve of their new carriers. New edges must run the
//! way of the edges they replace, and turn the way both did where they
//! agree (a wall and a top meet in a ridge once the chamfer between them is
//! gone); they are solved, certified and gated like every other. So does an
//! edge that stays: faces that fold the other way along it have passed
//! through tangency, and the order in which they bound the solid is no
//! longer the source's. Whatever has no such outcome is refused with the first
//! refusal the source topology met: the vanishing face or edge.

use kgeom::curve::{Curve, Line};
use kgeom::vec::Vec3;

use super::carrier::{advance, ambiguous, curve_eval, decide, is_zero, perp, project};
use super::rings::Rings;
use super::vertex::{self, Extent, Solving};
use super::weave::{Shortened, Weave};
use super::{
    FaceChange, Hint, ResurfaceError, edge_curve, edge_params, meet, orient, outward_new,
    ring_carrier, sense_sign,
};
use crate::brep::{
    Brep, BrepCurve, BrepSurface, BrepVertex, EdgeIx, EdgeSpan, EdgeUse, FaceIx, VertexIx,
};
use crate::numeric::{ANGLE_DISTINCT, Side};

/// Solved geometry of a weave, one entry per slot (dead slots keep stale
/// entries).
pub(super) struct Settled {
    pub(super) weave: Weave,
    pub(super) users: Vec<[FaceIx; 2]>,
    pub(super) curves: Vec<BrepCurve>,
    pub(super) spans: Vec<EdgeSpan>,
    pub(super) vertices: Vec<BrepVertex>,
    /// The first refusal met, when the topology had to change.
    pub(super) first: Option<ResurfaceError>,
}

/// What the new carriers make of one edge.
pub(super) enum Meeting {
    Curve(Box<BrepCurve>),
    /// Both faces lie on one carrier, facing the same way.
    Coincide,
    /// The faces met back to back.
    Closed,
    Refused(ResurfaceError),
}

/// One attempt at the geometry of the current topology.
pub(super) struct Attempt {
    pub(super) users: Vec<[FaceIx; 2]>,
    pub(super) meetings: Vec<Option<Meeting>>,
    pub(super) curves: Vec<Option<BrepCurve>>,
    pub(super) vertices: Vec<Option<Result<BrepVertex, ResurfaceError>>>,
    pub(super) extents: Vec<Option<Extent>>,
    /// Bands whose rings met or passed each other.
    bands: Vec<FaceIx>,
    /// Pairs of faces whose closed edges change in number.
    rings: Vec<Rings>,
}

impl Attempt {
    /// The first obstacle: a curve, then a vertex, then a span, then a band.
    pub(super) fn obstacle(&self) -> Option<ResurfaceError> {
        let curve = self.meetings.iter().enumerate().find_map(|(e, m)| {
            let edge = EdgeIx(e);
            match m {
                Some(Meeting::Refused(refusal)) => Some(refusal.clone()),
                Some(Meeting::Coincide | Meeting::Closed) => {
                    Some(ResurfaceError::NonRepresentableMeeting {
                        edge,
                        what: "the carriers of the two faces coincide",
                    })
                }
                _ => None,
            }
        });
        let vertex = || {
            self.vertices.iter().find_map(|v| match v {
                Some(Err(refusal)) => Some(refusal.clone()),
                _ => None,
            })
        };
        let span = || {
            self.extents.iter().enumerate().find_map(|(e, x)| {
                let edge = EdgeIx(e);
                match x {
                    Some(Extent::Zero) => Some(ResurfaceError::EdgeCollapses { edge }),
                    Some(Extent::Reversed) => Some(ResurfaceError::EdgeReverses { edge }),
                    _ => None,
                }
            })
        };
        let band = || {
            let face = *self.bands.first()?;
            Some(ResurfaceError::FaceInverted { face })
        };
        curve.or_else(vertex).or_else(span).or_else(band)
    }
}

/// Inputs shared by every attempt.
pub(super) struct Settling<'a> {
    pub(super) changes: &'a [FaceChange],
    pub(super) hint: &'a Hint,
    pub(super) scale: f64,
}

/// Solve the substitution, removing what vanishes. `collapsed` lists the
/// faces whose carriers shrank onto their spines; their entries in
/// `changes` are ignored.
pub(super) fn settle(
    source: &Brep,
    changes: &[FaceChange],
    collapsed: &[FaceIx],
    hint: &Hint,
    scale: f64,
) -> Result<Settled, ResurfaceError> {
    let s = Settling {
        changes,
        hint,
        scale,
    };
    let mut weave = Weave::of(source);
    let mut first = None;
    if let Some(&face) = collapsed.first() {
        let refusal = ResurfaceError::SurfaceCollapses { face };
        s.shrink(&mut weave, collapsed, &refusal)?;
        first = Some(refusal);
    }
    // Every round removes a face or an edge, flips an edge that was not
    // flipped before, or regroups the closed edges of a pair of faces once.
    let mut cuts: Vec<(Shortened, Vec3)> = Vec::new();
    for _ in 0..=2 * source.edges.len() + source.faces.len() {
        let attempt = s.attempt(&weave)?;
        if !s.shortened(&attempt, &cuts)? {
            break;
        }
        cuts.clear();
        let Some(obstacle) = attempt.obstacle() else {
            return s.settled(weave, attempt, first);
        };
        let first = first.get_or_insert(obstacle).clone();
        match s.advance(&mut weave, &attempt) {
            Some(cut) => cuts = cut,
            None => return Err(first),
        }
    }
    Err(first.unwrap_or(ResurfaceError::VolumeNotPositive))
}

impl Settling<'_> {
    /// Remove the faces whose carriers shrank onto their spines.
    fn shrink(
        &self,
        weave: &mut Weave,
        collapsed: &[FaceIx],
        refusal: &ResurfaceError,
    ) -> Result<(), ResurfaceError> {
        let mut gone = vec![false; weave.brep.faces.len()];
        let mut points = Vec::new();
        for &face in collapsed {
            gone[face.0] = true;
            for u in weave.brep.faces[face.0].loops.iter().flat_map(|l| &l.uses) {
                let curve = &weave.brep.curves[u.edge.0];
                if !along_spine(&self.changes[face.0].old, curve, self.scale)? {
                    points.push(u.edge);
                }
            }
        }
        points.sort();
        points.dedup();
        let mut poles: Vec<VertexIx> = Vec::new();
        for edge in points {
            poles.extend(weave.contract(edge));
        }
        let closed = weave.retire(&gone, &poles).and_then(|()| weave.tidy());
        closed.map_err(|_| refusal.clone())
    }

    /// Solve curves, vertices and spans on the current topology. Undecided
    /// geometry refuses at once.
    pub(super) fn attempt(&self, weave: &Weave) -> Result<Attempt, ResurfaceError> {
        let users = weave.users();
        let mut meetings = Vec::with_capacity(users.len());
        for (index, &[a, b]) in users.iter().enumerate() {
            meetings.push(if weave.edges[index] {
                Some(self.meeting(weave, EdgeIx(index), [a, b])?)
            } else {
                None
            });
        }
        let rings = self.regroup(weave, &users, &mut meetings);
        let mut curves: Vec<Option<BrepCurve>> = meetings
            .iter()
            .map(|m| match m {
                Some(Meeting::Curve(curve)) => Some(**curve),
                _ => None,
            })
            .collect();
        let solving = Solving {
            weave,
            users: &users,
            changes: self.changes,
            curves: &curves,
            hint: self.hint,
            scale: self.scale,
        };
        let vertices = vertex::vertices(&solving)?;
        let mut extents = vec![None; users.len()];
        let mut turned = Vec::new();
        for (index, edge) in weave.brep.edges.iter().enumerate() {
            let (true, Some(curve)) = (weave.edges[index], &curves[index]) else {
                continue;
            };
            let mut extent = vertex::span(&solving, index, edge, curve, &vertices)?;
            if weave.flipped[index]
                && extent == Some(Extent::Reversed)
                && let BrepCurve::Line(line) = curve
            {
                // A flipped edge runs from its start to its end.
                let back = Line::new(line.origin(), -line.dir()).map(BrepCurve::Line);
                let back = back.map_err(|_| ambiguous("direction of a new edge", line.origin()))?;
                extent = vertex::span(&solving, index, edge, &back, &vertices)?;
                turned.push((index, back));
            }
            extents[index] = extent;
        }
        for (index, curve) in turned {
            curves[index] = Some(curve);
        }
        let mut bands = Vec::new();
        for face in (0..weave.faces.len()).map(FaceIx) {
            if weave.faces[face.0] && self.passed_band(weave, &users, face, &curves)? {
                bands.push(face);
            }
        }
        Ok(Attempt {
            users,
            meetings,
            curves,
            vertices,
            extents,
            bands,
            rings,
        })
    }

    /// The meeting of an edge's two new carriers.
    fn meeting(
        &self,
        weave: &Weave,
        edge: EdgeIx,
        faces: [FaceIx; 2],
    ) -> Result<Meeting, ResurfaceError> {
        let changes = faces.map(|f| &self.changes[f.0]);
        let record = &weave.brep.edges[edge.0];
        let old = weave.brep.curves[edge.0];
        let decided = |found: Result<Meeting, ResurfaceError>| match found {
            Err(refusal @ ResurfaceError::AmbiguousGeometry { .. }) => Err(refusal),
            Err(refusal) => Ok(Meeting::Refused(refusal)),
            Ok(meeting) => Ok(meeting),
        };
        if !weave.fresh[edge.0] {
            if !changes[0].changed && !changes[1].changed {
                return Ok(Meeting::Curve(Box::new(old)));
            }
            let pair = [(faces[0], changes[0]), (faces[1], changes[1])];
            let curve = edge_curve(edge, &weave.brep, record, pair, self.hint, self.scale);
            let middle = curve_eval(&old, edge_params(&old, record)[1]).0;
            let at = self.hint.carried(middle, changes);
            let curve = curve.and_then(|c| self.turned(weave, edge, pair, c, at));
            return decided(curve.map(|c| Meeting::Curve(Box::new(c))));
        }
        let (old_point, old_tangent) = curve_eval(&old, edge_params(&old, record)[1]);
        // The expected place, and the direction there.
        let (at, old_tangent) = if weave.placed[edge.0] {
            (old_point, old_tangent)
        } else {
            (
                self.hint.carried(old_point, changes),
                self.hint.vector(old_tangent),
            )
        };
        if let Some(gap) = layer(&changes[0].new, &changes[1].new, self.scale, at)? {
            let alike = changes[0].sign * changes[1].sign * gap.agree > 0.0;
            let side = decide(gap.distance, self.scale);
            let apart = Ok(Meeting::Refused(ResurfaceError::FacesNoLongerMeet { edge }));
            return match (alike, side) {
                (_, Side::Ambiguous) => {
                    Err(ambiguous("coincidence of faces that became neighbours", at))
                }
                (true, Side::On) => Ok(Meeting::Coincide),
                (false, Side::On) => Ok(Meeting::Closed),
                (true, _) => apart,
                (false, side) => {
                    let before = layer(&changes[0].old, &changes[1].old, self.scale, at)?;
                    let before = before.map(|gap| decide(gap.distance, self.scale));
                    match (before, side) {
                        (Some(Side::Pos), Side::Neg) | (Some(Side::Neg), Side::Pos) => {
                            Ok(Meeting::Closed)
                        }
                        _ => apart,
                    }
                }
            };
        }
        let pair = [(faces[0], changes[0]), (faces[1], changes[1])];
        decided(self.fresh_curve(weave, edge, pair, at, old_tangent))
    }

    /// The meeting curve of two faces that became neighbours, running the
    /// way of the edge it replaces.
    fn fresh_curve(
        &self,
        weave: &Weave,
        edge: EdgeIx,
        faces: [(FaceIx, &FaceChange); 2],
        at: Vec3,
        old_tangent: Vec3,
    ) -> Result<Meeting, ResurfaceError> {
        let changes = faces.map(|(_, change)| change);
        let found = meet::on_faces(edge, faces, self.scale, at)?;
        let chosen = meet::choose(edge, found, self.scale, at)?;
        let crossed = chosen.crossed;
        let curve = chosen.curve?;
        let near = curve_eval(&curve, project(&curve, at)).0;
        let normals = (
            outward_new(changes[0], near)?,
            outward_new(changes[1], near)?,
        );
        if (normals.0 + normals.1).norm() < ANGLE_DISTINCT {
            return Err(ResurfaceError::NonRepresentableMeeting {
                edge,
                what: "the faces fold back onto each other",
            });
        }
        if weave.brep.edges[edge.0].span == EdgeSpan::Ring {
            ring_carrier(edge, &curve, crossed)?;
        }
        if weave.flipped[edge.0] {
            // Its direction is read off its ends, which only a line allows.
            return match curve {
                BrepCurve::Line(_) => Ok(Meeting::Curve(Box::new(curve))),
                _ => Err(ResurfaceError::EdgeReverses { edge }),
            };
        }
        let curve = orient(edge, curve, old_tangent, at)?;
        let curve = self.turned(weave, edge, faces, curve, at)?;
        Ok(Meeting::Curve(Box::new(curve)))
    }

    /// `curve`, unless its faces make a hollow along it where the solid had a
    /// ridge or the reverse. Between the two they were tangent, and what was
    /// on one side of the edge is on the other: whichever face ends there
    /// now, it is not the one that did.
    fn turned(
        &self,
        weave: &Weave,
        edge: EdgeIx,
        faces: [(FaceIx, &FaceChange); 2],
        curve: BrepCurve,
        at: Vec3,
    ) -> Result<BrepCurve, ResurfaceError> {
        let Some(before) = weave.turns[edge.0] else {
            return Ok(curve);
        };
        let (near, along) = curve_eval(&curve, project(&curve, at));
        // The first face uses the edge forward, and lies to its left.
        let normals = [
            outward_new(faces[0].1, near)?,
            outward_new(faces[1].1, near)?,
        ];
        let [one, two] = normals;
        let rise = one.cross(along.normalized().unwrap_or_default()).dot(two);
        if rise.abs() >= ANGLE_DISTINCT && -rise * before < 0.0 {
            // A plane given the other way round folds every edge of its face.
            for ((face, change), now) in faces.into_iter().zip(normals) {
                if let (true, BrepSurface::Plane(old)) = (change.changed, &change.old)
                    && self.hint.vector(old.frame().z()).dot(now) * change.sign < 0.0
                {
                    return Err(ResurfaceError::FaceInverted { face });
                }
            }
            return Err(ResurfaceError::TangencyGained { edge });
        }
        Ok(curve)
    }

    /// Whether a face between two rings about one axis has lost its width:
    /// the rings, in the order of the source, met or passed each other.
    fn passed_band(
        &self,
        weave: &Weave,
        users: &[[FaceIx; 2]],
        face: FaceIx,
        curves: &[Option<BrepCurve>],
    ) -> Result<bool, ResurfaceError> {
        let record = &weave.brep.faces[face.0];
        let [one, two] = &record.loops[..] else {
            return Ok(false);
        };
        let ([one], [two]) = (&one.uses[..], &two.uses[..]) else {
            return Ok(false);
        };
        let moved =
            |e: EdgeIx| weave.fresh[e.0] || users[e.0].iter().any(|f| self.changes[f.0].changed);
        let ring = |e: EdgeIx| weave.brep.edges[e.0].span == EdgeSpan::Ring;
        if !(moved(one.edge) || moved(two.edge)) || !ring(one.edge) || !ring(two.edge) {
            return Ok(false);
        }
        let change = &self.changes[face.0];
        let width = |surface: &BrepSurface, a: &BrepCurve, b: &BrepCurve| {
            let (BrepCurve::Circle(a), BrepCurve::Circle(b)) = (a, b) else {
                return None;
            };
            let z = a.frame().z();
            let between = b.frame().origin() - a.frame().origin();
            match surface {
                BrepSurface::Plane(_) => Some(b.radius() - a.radius()),
                BrepSurface::Cylinder(_) | BrepSurface::Cone(_) => Some(between.dot(z)),
                _ => None,
            }
        };
        let old = |e: EdgeIx| &weave.brep.curves[e.0];
        let (Some(new_one), Some(new_two)) = (&curves[one.edge.0], &curves[two.edge.0]) else {
            return Ok(false);
        };
        // Rings solved on one axis keep its direction (`orient`), so the
        // two widths are measured the same way.
        let (Some(before), Some(after)) = (
            width(&change.old, old(one.edge), old(two.edge)),
            width(&change.new, new_one, new_two),
        ) else {
            return Ok(false);
        };
        let at = curve_eval(new_one, 0.0).0;
        match (decide(before, self.scale), decide(after, self.scale)) {
            (Side::Ambiguous, _) | (_, Side::Ambiguous) => {
                Err(ambiguous("width of a band between two rings", at))
            }
            (Side::On, _) => Ok(false),
            (before, after) => Ok(before != after),
        }
    }

    /// Whether the last flip cut every edge it touched short of the place
    /// where it ended before (`true` without a flip).
    fn shortened(
        &self,
        attempt: &Attempt,
        cuts: &[(Shortened, Vec3)],
    ) -> Result<bool, ResurfaceError> {
        for (cut, was) in cuts {
            let Some(curve) = &attempt.curves[cut.edge.0] else {
                return Ok(false);
            };
            let Some(Extent::Span(EdgeSpan::Bounded { range, .. })) = attempt.extents[cut.edge.0]
            else {
                // Judged with the obstacle it is.
                continue;
            };
            let (now, inward) = if cut.end == 0 {
                (range.0, 1.0)
            } else {
                (range.1, -1.0)
            };
            let was_at = project(curve, *was);
            let mut from = was_at;
            if let Some(turn) = curve.period() {
                from += turn * ((now - was_at) / turn).round();
            }
            let gain = advance(curve, from, now) * inward;
            match decide(gain, self.scale) {
                Side::Pos => {}
                Side::Ambiguous => return Err(ambiguous("place of a new vertex", *was)),
                Side::On | Side::Neg => return Ok(false),
            }
        }
        Ok(true)
    }

    /// Take out one thing that has vanished; `None` when nothing is
    /// certified to have, otherwise the edges a flip must have shortened.
    fn advance(&self, weave: &mut Weave, attempt: &Attempt) -> Option<Vec<(Shortened, Vec3)>> {
        let find = |keep: fn(&Meeting) -> bool| {
            let mut meetings = attempt.meetings.iter();
            meetings
                .position(|m| m.as_ref().is_some_and(keep))
                .map(EdgeIx)
        };
        let done = Some(Vec::new());
        if let Some(edge) = find(|m| matches!(m, Meeting::Coincide)) {
            weave.fuse(edge).ok()?;
            weave.tidy().ok()?;
            return done;
        }
        if let Some(edge) = find(|m| matches!(m, Meeting::Closed)) {
            let mut gone = vec![false; weave.faces.len()];
            for face in attempt.users[edge.0] {
                gone[face.0] = true;
            }
            weave.retire(&gone, &[]).ok()?;
            weave.tidy().ok()?;
            return done;
        }
        if let Some(rings) = attempt.rings.first() {
            weave
                .regroup(rings.faces, &rings.edges, &rings.curves)
                .ok()?;
            return done;
        }
        if let Some(out) = self.dissolved(weave, attempt) {
            *weave = out;
            return done;
        }
        let (gone, shrunk) = self.empty_faces(weave, attempt);
        if gone.contains(&true) {
            let mut poles = Vec::new();
            for edge in shrunk {
                poles.extend(weave.contract(edge));
            }
            weave.retire(&gone, &poles).ok()?;
            weave.tidy().ok()?;
            return done;
        }
        let lost = |x: &Option<Extent>, kind| *x == Some(kind);
        if let Some(edge) = attempt.extents.iter().position(|x| lost(x, Extent::Zero)) {
            weave.contract(EdgeIx(edge));
            weave.tidy().ok()?;
            return done;
        }
        if let Some(out) = self.pinched(weave, attempt) {
            *weave = out;
            return done;
        }
        for (index, extent) in attempt.extents.iter().enumerate() {
            if !lost(extent, Extent::Reversed) || weave.flipped[index] {
                continue;
            }
            let mut trial = weave.clone();
            let Ok(moved) = trial.flip(EdgeIx(index)) else {
                continue;
            };
            let place = |s: &Shortened| match &attempt.vertices[s.was] {
                Some(Ok(vertex)) => Some((*s, vertex.point)),
                _ => None,
            };
            let cuts: Option<Vec<_>> = moved.iter().map(place).collect();
            if let Some(cuts) = cuts {
                *weave = trial;
                return Some(cuts);
            }
        }
        None
    }

    /// Faces certified empty, and their edges that shrank to points.
    fn empty_faces(&self, weave: &Weave, attempt: &Attempt) -> (Vec<bool>, Vec<EdgeIx>) {
        let mut gone = vec![false; weave.faces.len()];
        let mut shrunk = Vec::new();
        for (index, face) in weave.brep.faces.iter().enumerate() {
            if !weave.faces[index] {
                continue;
            }
            if attempt.bands.contains(&FaceIx(index)) {
                gone[index] = true;
                continue;
            }
            let [boundary] = &face.loops[..] else {
                continue;
            };
            let (mut sides, mut lost, mut open) = (Vec::new(), Vec::new(), false);
            for u in &boundary.uses {
                match attempt.extents[u.edge.0] {
                    Some(Extent::Zero | Extent::Reversed) => lost.push(u.edge),
                    Some(Extent::Span(span)) => sides.push((*u, span)),
                    None => open = true,
                }
            }
            let empty = match sides[..] {
                [] => true,
                [one, two] => {
                    let face = &self.changes[index];
                    !self.encloses(attempt, face, one, two)
                        && !self.encloses(attempt, face, two, one)
                }
                _ => false,
            };
            if open || lost.is_empty() || !empty {
                continue;
            }
            gone[index] = true;
            shrunk.extend(lost);
        }
        shrunk.sort();
        shrunk.dedup();
        (gone, shrunk)
    }

    /// Whether the middle of the side `two` lies clearly on the inner side of
    /// the side `one` of a face. Two straight sides bound nothing, but a
    /// chord and an arc do, though every other edge of the face is gone.
    fn encloses(
        &self,
        attempt: &Attempt,
        face: &FaceChange,
        one: (EdgeUse, EdgeSpan),
        two: (EdgeUse, EdgeSpan),
    ) -> bool {
        let curve = |(u, _): (EdgeUse, EdgeSpan)| attempt.curves[u.edge.0];
        let ((Some(a), Some(b)), EdgeSpan::Bounded { range, .. }) =
            ((curve(one), curve(two)), two.1)
        else {
            return false;
        };
        let middle = curve_eval(&b, 0.5 * (range.0 + range.1)).0;
        let (foot, along) = curve_eval(&a, project(&a, middle));
        let apart = middle - foot;
        match decide(apart.norm(), self.scale) {
            Side::On => return false,
            // Not proved empty.
            Side::Ambiguous => return true,
            Side::Pos | Side::Neg => {}
        }
        // Without a normal the carrier has shrunk onto its spine.
        let (Ok(normal), Some(along)) = (outward_new(face, foot), along.normalized()) else {
            return false;
        };
        apart.dot(normal.cross(along * sense_sign(one.0.sense))) > 0.0
    }

    /// The finished attempt, once nothing stands in its way.
    pub(super) fn settled(
        &self,
        weave: Weave,
        attempt: Attempt,
        first: Option<ResurfaceError>,
    ) -> Result<Settled, ResurfaceError> {
        let brep = &weave.brep;
        let curves = attempt.curves.iter().zip(&brep.curves);
        let curves = curves.map(|(new, old)| new.unwrap_or(*old)).collect();
        let spans = attempt.extents.iter().zip(&brep.edges);
        let spans = spans.map(|(new, old)| match new {
            Some(Extent::Span(span)) => *span,
            _ => old.span,
        });
        let spans = spans.collect();
        let vertices = attempt.vertices.into_iter().zip(&brep.vertices);
        let vertices = vertices.map(|(new, old)| match new {
            Some(Ok(vertex)) => vertex,
            _ => old.clone(),
        });
        let vertices = vertices.collect();
        Ok(Settled {
            users: attempt.users,
            curves,
            spans,
            vertices,
            weave,
            first,
        })
    }
}

/// Whether an edge of a face runs along the spine its carrier shrinks onto
/// (and so stays a side of the face) rather than across it.
pub(super) fn along_spine(
    surface: &BrepSurface,
    curve: &BrepCurve,
    scale: f64,
) -> Result<bool, ResurfaceError> {
    match (surface, curve) {
        (BrepSurface::Cylinder(_), BrepCurve::Line(_)) => Ok(true),
        (BrepSurface::Torus(torus), BrepCurve::Circle(circle)) => {
            let (o, z) = (torus.frame().origin(), torus.frame().z());
            let off = perp(circle.frame().origin() - o, z).norm();
            let tilt = circle.frame().z().cross(z).norm() * scale;
            let at = circle.eval(0.0);
            is_zero(off + tilt, scale, "circle along a torus's spine", at)
        }
        _ => Ok(false),
    }
}

/// Two carriers of one family of parallel layers.
pub(crate) struct Layers {
    /// Signed distance of the first from the second along the second's
    /// natural normal.
    pub(crate) distance: f64,
    /// `+1` when their natural normals agree, `-1` when they oppose.
    pub(crate) agree: f64,
}

/// How far apart two carriers are when each is an offset of the other.
pub(crate) fn layer(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Layers>, ResurfaceError> {
    let what = "parallelism of faces that became neighbours";
    let same = |deviation: f64| is_zero(deviation, scale, what, at);
    let coaxial = |f: &kgeom::frame::Frame, g: &kgeom::frame::Frame| {
        let tilt = f.z().cross(g.z()).norm() * scale;
        tilt + perp(g.origin() - f.origin(), f.z()).norm()
    };
    let rings = |distance: f64| Layers {
        distance,
        agree: 1.0,
    };
    Ok(match (a, b) {
        (BrepSurface::Plane(p), BrepSurface::Plane(q)) => {
            let (m, n) = (p.frame().z(), q.frame().z());
            same(m.cross(n).norm() * scale)?.then(|| Layers {
                distance: (p.frame().origin() - q.frame().origin()).dot(n),
                agree: m.dot(n).signum(),
            })
        }
        (BrepSurface::Cylinder(c), BrepSurface::Cylinder(d)) => {
            same(coaxial(c.frame(), d.frame()))?.then(|| rings(c.radius() - d.radius()))
        }
        (BrepSurface::Sphere(c), BrepSurface::Sphere(d)) => {
            same(c.frame().origin().dist(d.frame().origin()))?
                .then(|| rings(c.radius() - d.radius()))
        }
        (BrepSurface::Torus(c), BrepSurface::Torus(d)) => {
            let off = c.frame().origin().dist(d.frame().origin())
                + c.frame().z().cross(d.frame().z()).norm() * scale
                + (c.major_radius() - d.major_radius()).abs();
            same(off)?.then(|| rings(c.minor_radius() - d.minor_radius()))
        }
        (BrepSurface::Cone(c), BrepSurface::Cone(d)) => {
            // Layers of one cone share the axis and the half-angle; which
            // nappe the faces use tells the sign, so only coincidence of
            // two such cones is decided here.
            let off =
                coaxial(c.frame(), d.frame()) + (c.half_angle() - d.half_angle()).abs() * scale;
            if same(off)? && same(c.apex().dist(d.apex()))? {
                Some(rings(0.0))
            } else {
                None
            }
        }
        _ => None,
    })
}
