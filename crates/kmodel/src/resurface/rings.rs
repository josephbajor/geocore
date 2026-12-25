//! Closed meeting curves that are gained or lost, and faces cut off by it.
//!
//! Two faces that meet in closed edges follow the meeting of their two
//! carriers as a whole, not one curve at a time. While the carriers move,
//! closed components of that meeting run together (a cross hole breaking out
//! of its shaft's side), come apart, or shrink to a point and are gone (a
//! hole the shaft was turned down past). Three certified facts decide what
//! the solid does then; none of them knows what the faces are for.
//!
//! * **Complete pairs.** If every component of the old carriers' meeting was
//!   an edge of the two faces, no other face hides any part of it, and that
//!   stays so while the new components keep clear of the faces' other edges
//!   (a gate on the result, see [`super::embed`]). The faces then meet in
//!   *every* component of the new meeting ([`Rings::regrouped`]).
//! * **Excluded carriers.** Along an edge each face lies on one known side of
//!   the other. If the new carriers do not meet at all, each lies on one side
//!   of the other as a whole; a face whose carrier is wholly on the side it
//!   must not be on is empty ([`Settling::dissolved`]).
//! * **Edges passed by.** An edge with both ends on one face, whose new curve
//!   no longer meets that face's carrier and lies on the side away from it,
//!   is gone; the edges on either side of it become one
//!   ([`Settling::pinched`]).

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::carrier::{curve_eval, decide, distance, project};
use super::roots::continuation;
use super::vanish::{Attempt, Meeting, Settling};
use super::weave::Weave;
use super::{FaceChange, ResurfaceError, general, outward, sample_parameters};
use crate::brep::{BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::numeric::{ANGLE_DISTINCT, Side};
use crate::ssi;

/// The closed edges between two faces, and the curves that replace them.
#[derive(Debug, Clone)]
pub(super) struct Rings {
    pub(super) faces: [FaceIx; 2],
    pub(super) edges: Vec<EdgeIx>,
    /// Running the way `edges[0]` runs along its faces.
    pub(super) curves: Vec<BrepCurve>,
}

/// Whether two carriers of closed edges are one curve.
fn same_curve(a: &BrepCurve, b: &BrepCurve) -> bool {
    match (a, b) {
        (BrepCurve::Intersection(a), BrepCurve::Intersection(b)) => {
            !matches!(ssi::canon::compare(a, b), ssi::canon::Relation::Different)
        }
        _ => false,
    }
}

fn lost(meeting: &Option<Meeting>) -> bool {
    matches!(
        meeting,
        Some(Meeting::Refused(
            ResurfaceError::FacesNoLongerMeet { .. } | ResurfaceError::ApexInFace { .. }
        ))
    )
}

/// `t · (a × b)` of an edge's tangent and its faces' outward normals.
fn way(curve: &BrepCurve, at: Vec3, faces: [&FaceChange; 2], new: bool) -> Option<f64> {
    let t = curve_eval(curve, project(curve, at)).1.normalized()?;
    let normal = |f: &FaceChange| {
        let surface = if new { &f.new } else { &f.old };
        Some(distance(surface, at)?.1 * f.sign)
    };
    let value = t.dot(normal(faces[0])?.cross(normal(faces[1])?));
    (value.abs() >= ANGLE_DISTINCT).then_some(value)
}

impl Settling<'_> {
    /// Pairs of faces meeting in closed edges whose number changes, and
    /// edges that would lie on one curve. The meetings of the edges
    /// concerned are replaced by their refusal.
    pub(super) fn regroup(
        &self,
        weave: &Weave,
        users: &[[FaceIx; 2]],
        meetings: &mut [Option<Meeting>],
    ) -> Vec<Rings> {
        let ring = |e: usize| {
            weave.edges[e]
                && !weave.fresh[e]
                && weave.brep.edges[e].span == EdgeSpan::Ring
                && users[e].iter().any(|f| self.changes[f.0].changed)
        };
        let is_general = |curve: &BrepCurve| matches!(curve, BrepCurve::Intersection(_));
        let pair = |e: usize| {
            let [a, b] = users[e];
            (a.min(b), a.max(b))
        };
        let mut found = Vec::new();
        let mut seen: Vec<(FaceIx, FaceIx)> = Vec::new();
        for first in 0..users.len() {
            if !ring(first) || seen.contains(&pair(first)) {
                continue;
            }
            seen.push(pair(first));
            let edges: Vec<usize> = (0..users.len())
                .filter(|&e| weave.edges[e] && pair(e) == pair(first))
                .collect();
            let concerned = edges.iter().any(|&e| {
                is_general(&weave.brep.curves[e])
                    || lost(&meetings[e])
                    || matches!(&meetings[e], Some(Meeting::Curve(c)) if is_general(c))
            });
            if !concerned || !edges.iter().all(|&e| ring(e)) {
                continue;
            }
            if let Some(rings) = self.regrouped(weave, users[first], &edges)
                && rings.curves.len() != edges.len()
                && !rings.curves.is_empty()
            {
                let what = if rings.curves.len() < edges.len() {
                    "closed edges of the two faces run together"
                } else {
                    "a closed edge of the two faces falls into several"
                };
                for &e in &edges {
                    let edge = EdgeIx(e);
                    let refusal = ResurfaceError::NonRepresentableMeeting { edge, what };
                    meetings[e] = Some(Meeting::Refused(refusal));
                }
                found.push(rings);
            }
        }
        // Edges of different faces that would share a curve.
        for e in (0..users.len()).filter(|&e| ring(e)) {
            for f in (0..e).filter(|&f| ring(f)) {
                let carriers = |e: usize| users[e].map(|f| self.changes[f.0].new);
                let ([a, b], [c, d]) = (carriers(e), carriers(f));
                if !((a == c && b == d) || (a == d && b == c)) {
                    continue;
                }
                if let (Some(Meeting::Curve(one)), Some(Meeting::Curve(two))) =
                    (&meetings[e], &meetings[f])
                    && same_curve(one, two)
                {
                    meetings[e] = Some(Meeting::Refused(ResurfaceError::NonRepresentableMeeting {
                        edge: EdgeIx(e),
                        what: "closed edges of the two faces run together",
                    }));
                }
            }
        }
        found
    }

    /// The new meeting of two faces whose closed edges are the whole meeting
    /// of their old carriers; `None` when they are not, or when a new
    /// component is open, crossed by another or not resolved.
    fn regrouped(&self, weave: &Weave, faces: [FaceIx; 2], edges: &[usize]) -> Option<Rings> {
        let changes = faces.map(|f| &self.changes[f.0]);
        let before = ssi::components(&changes[0].old, &changes[1].old).ok()?;
        if before.components.len() != edges.len() || !before.is_transversal() {
            return None;
        }
        let first = edges[0];
        let old = &weave.brep.curves[first];
        let start = curve_eval(old, sample_parameters(old, &weave.brep.edges[first])[1]).0;
        let run = way(old, start, changes, false)?;
        let after = ssi::components(&changes[0].new, &changes[1].new).ok()?;
        if !after.is_transversal() {
            return None;
        }
        let mut curves = Vec::new();
        for component in &after.components {
            let curve = general::carrier(component);
            curve.period()?;
            let at = curve_eval(&curve, 0.0).0;
            let heights = changes.map(|c| c.nappe_height(at));
            match heights.into_iter().flatten().fold(f64::INFINITY, f64::min) {
                h if decide(h.min(1.0), self.scale) == Side::Pos => {}
                h if decide(h.max(-1.0), self.scale) == Side::Neg => continue,
                _ => return None,
            }
            let same = way(&curve, at, changes, true)? * run > 0.0;
            curves.push(if same {
                curve
            } else {
                let back = -curve_eval(&curve, 0.0).1;
                super::orient(EdgeIx(first), curve, back, at).ok()?
            });
        }
        Some(Rings {
            faces,
            edges: edges.iter().map(|&e| EdgeIx(e)).collect(),
            curves,
        })
    }

    /// Which side of `other`'s outward normal face `face` lies on along
    /// their edge in the source (`±1`).
    fn side(&self, weave: &Weave, edge: EdgeIx, [face, other]: [FaceIx; 2]) -> Option<f64> {
        let curve = &weave.brep.curves[edge.0];
        let (p, t) = curve_eval(
            curve,
            sample_parameters(curve, &weave.brep.edges[edge.0])[1],
        );
        let (own, across) = (&self.changes[face.0], &self.changes[other.0]);
        let mut uses = weave.brep.faces[face.0].loops.iter().flat_map(|l| &l.uses);
        let along = match uses.find(|u| u.edge == edge)?.sense {
            Sense::Forward => 1.0,
            Sense::Reversed => -1.0,
        };
        // The face lies to the left of its edges, seen from outside.
        let into = outward(own, p).ok()?.cross(t.normalized()? * along);
        let cosine = into.dot(outward(across, p).ok()?);
        (cosine.abs() >= ANGLE_DISTINCT).then(|| cosine.signum())
    }

    /// Whether `face`, whose new carrier does not meet that of `other`, lies
    /// wholly on the side of it where it has no points.
    fn excluded(&self, weave: &Weave, edge: EdgeIx, faces: [FaceIx; 2]) -> Option<bool> {
        let side = self.side(weave, edge, faces)?;
        let (own, across) = (&self.changes[faces[0].0], &self.changes[faces[1].0]);
        let curve = &weave.brep.curves[edge.0];
        let at = self.hint.point(curve_eval(curve, 0.0).0);
        let p = point_on(own, at)?;
        let mut d = distance(&across.new, p)?.0;
        if across.nappe_height(p).is_some_and(|h| h < 0.0) {
            // Beyond the apex every point is outside the cone face.
            d = d.abs();
        }
        match decide(d * across.sign * side, self.scale) {
            Side::Neg => Some(true),
            Side::Pos => Some(false),
            Side::On | Side::Ambiguous => None,
        }
    }

    /// The weave without a face certified empty because its carrier left
    /// those it was cut from, and without the faces only it bounded.
    pub(super) fn dissolved(&self, weave: &Weave, attempt: &Attempt) -> Option<Weave> {
        for (index, meeting) in attempt.meetings.iter().enumerate() {
            let ring = weave.brep.edges[index].span == EdgeSpan::Ring;
            if !lost(meeting) || !ring || weave.fresh[index] {
                continue;
            }
            let [a, b] = attempt.users[index];
            for faces in [[a, b], [b, a]] {
                if self.excluded(weave, EdgeIx(index), faces) == Some(true)
                    && let Some(out) = self.without(weave, attempt, faces[0])
                {
                    return Some(out);
                }
            }
        }
        None
    }

    /// The weave without `face`, all of whose edges are closed.
    fn without(&self, weave: &Weave, attempt: &Attempt, face: FaceIx) -> Option<Weave> {
        let edges_of = |f: FaceIx| {
            let uses = weave.brep.faces[f.0].loops.iter().flat_map(|l| &l.uses);
            uses.map(|u| u.edge).collect::<Vec<_>>()
        };
        let own = edges_of(face);
        let mut gone = vec![face];
        for &edge in &own {
            if weave.fresh[edge.0] || weave.brep.edges[edge.0].span != EdgeSpan::Ring {
                return None;
            }
            let other = *attempt.users[edge.0].iter().find(|&&f| f != face)?;
            let stays =
                lost(&attempt.meetings[edge.0]) && !self.excluded(weave, edge, [other, face])?;
            if !stays {
                // Nothing of it is left either: it must have been bounded by
                // the empty face alone.
                if !edges_of(other).iter().all(|e| own.contains(e)) {
                    return None;
                }
                gone.push(other);
            }
        }
        let mut out = weave.clone();
        out.drop_faces(&gone, &own).ok()?;
        Some(out)
    }

    /// The weave without an edge whose curve passed by the face both its
    /// ends were on.
    pub(super) fn pinched(&self, weave: &Weave, attempt: &Attempt) -> Option<Weave> {
        let unresolved = |v: usize| {
            matches!(
                attempt.vertices[v],
                Some(Err(ResurfaceError::VertexUnresolved { .. }))
            )
        };
        for (index, edge) in weave.brep.edges.iter().enumerate() {
            let (true, EdgeSpan::Bounded { vertices, range }) = (weave.edges[index], edge.span)
            else {
                continue;
            };
            let [start, end] = vertices.map(|v| v.0);
            let Some(curve) = &attempt.curves[index] else {
                continue;
            };
            if weave.fresh[index] || start == end || !unresolved(start) || !unresolved(end) {
                continue;
            }
            // The one other face at each end.
            let third = |v: usize| {
                let mut faces: Vec<FaceIx> = weave
                    .brep
                    .edges
                    .iter()
                    .enumerate()
                    .filter(|(e, edge)| match edge.span {
                        EdgeSpan::Bounded { vertices, .. } => {
                            weave.edges[*e] && vertices.iter().any(|w| w.0 == v)
                        }
                        EdgeSpan::Ring => false,
                    })
                    .flat_map(|(e, _)| attempt.users[e])
                    .filter(|f| !attempt.users[index].contains(f))
                    .collect();
                faces.sort();
                faces.dedup();
                match faces[..] {
                    [face] => Some(face),
                    _ => None,
                }
            };
            let Some(face) = third(start).filter(|&f| third(end) == Some(f)) else {
                continue;
            };
            let old = &weave.brep.curves[index];
            let change = &self.changes[face.0];
            let (p, t) = curve_eval(old, range.0);
            let Ok(normal) = outward(change, p) else {
                continue;
            };
            // Which side of the face the edge ran on.
            let inward = t.dot(normal);
            let middle = self
                .hint
                .point(curve_eval(old, 0.5 * (range.0 + range.1)).0);
            let misses = matches!(
                continuation(curve, &change.new, middle, None, self.scale),
                Ok(None)
            );
            let near = curve_eval(curve, project(curve, middle)).0;
            let Some((d, _)) = distance(&change.new, near) else {
                continue;
            };
            let away = decide(d * change.sign * inward.signum(), self.scale) == Side::Neg;
            if inward.abs() < ANGLE_DISTINCT || !misses || !away {
                continue;
            }
            let mut out = weave.clone();
            if out.pinch(EdgeIx(index), attempt.users[index]).is_ok() {
                return Some(out);
            }
        }
        None
    }
}

/// A point of the part of a face's new carrier the face may lie on.
fn point_on(change: &FaceChange, near: Vec3) -> Option<Vec3> {
    if let (BrepSurface::Cone(cone), Some(nappe)) = (&change.new, change.nappe) {
        let up = cone.frame().z() * nappe;
        let across = super::carrier::perp(near - cone.apex(), up)
            .normalized()
            .unwrap_or(cone.frame().x());
        let (sin, cos) = kcore::math::sincos(cone.half_angle());
        let reach = near.dist(cone.apex()).max(1.0);
        return Some(cone.apex() + (up * cos + across * sin) * reach);
    }
    let (d, n) = distance(&change.new, near)?;
    Some(near - n * d)
}
