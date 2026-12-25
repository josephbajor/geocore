//! Fillets that follow the faces they blend.
//!
//! A face left where it was while a neighbour across a tangent edge moves
//! loses that tangency. For one family of faces the new place is determined
//! all the same: the track of a ball rolling in contact with two others. The
//! rule is one, whatever moved the supports (an offset, a draft, a motion, a
//! replacement) and whatever they are:
//!
//! * **What rolls.** A face nobody asked to change, on a pipe of radius `r`
//!   (a cylinder, a torus's tube), tangent along edges that run along its
//!   spine to exactly two carriers, its *supports*, which are not parallel
//!   there. (The round end of a slot has two parallel flanks: no ball between
//!   them has a determined place, and the face stays.)
//! * **Where it goes.** The ball's centre keeps the distance `r` from both
//!   supports, on the side it was on: the new spine is the meeting curve of
//!   the two new supports, each offset by `r` towards the ball, nearest the
//!   old spine. The new carrier is the pipe of radius `r` about it. A spine
//!   that is no line or circle has no carrier class, and the face stays.
//! * **Corners.** A sphere of radius `r` tangent to such pipes is the ball at
//!   rest where they join: its centre is the common point of their new
//!   spines.
//! * **Order.** A support may itself roll (the fillet of a rim runs along the
//!   fillet of a corner): a face follows once all its supports are settled.
//!   Faces that support each other in a ring stay.
//!
//! A face that stays though a support moved is refused by the tangency rule
//! of [`super::edge_curve`], as is every junction that is not tangent after
//! all. Whether the ball still fits is decided like for any other change, by
//! what becomes of the edges.

use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane, Sphere, Torus};
use kgeom::vec::Vec3;

use super::carrier::{curve_distance, curve_eval, decide, distance, perp};
use super::roots::continuation;
use super::vanish::along_spine;
use super::{
    FaceChange, Hint, edge_samples, edge_users, face_changes, meet, model_scale, tangent_junction,
};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, FaceIx};
use crate::numeric::{ANGLE_DISTINCT, Side};
use crate::offset::carrier::{Moved, move_surface};
use crate::transform::Transform;

/// A face the rolling ball leaves, and what holds it.
enum Rolling {
    /// Radius, and per support a face on it with a contact point.
    Pipe(f64, [Contact; 2]),
    /// Radius and centre, and the pipes it joins.
    Ball(f64, Vec3, Vec<FaceIx>),
}

/// Where a ball touches a support.
struct Contact {
    faces: Vec<FaceIx>,
    edge: EdgeIx,
    /// The ball's centre.
    centre: Vec3,
    /// `±1`: the centre's side of the support, along its natural normal.
    side: f64,
}

/// The point of a pipe's spine nearest `p`, and the pipe's radius.
fn spine_foot(surface: &BrepSurface, p: Vec3) -> Option<(Vec3, f64)> {
    let r = match surface {
        BrepSurface::Cylinder(c) => c.radius(),
        BrepSurface::Torus(t) => t.minor_radius(),
        _ => return None,
    };
    let (d, n) = distance(surface, p)?;
    Some((p - n * (d + r), r))
}

/// The spine of a pipe as a curve.
fn spine(surface: &BrepSurface) -> Option<(BrepCurve, f64)> {
    match surface {
        BrepSurface::Cylinder(c) => {
            let line = kgeom::curve::Line::new(c.frame().origin(), c.frame().z()).ok()?;
            Some((BrepCurve::Line(line), c.radius()))
        }
        BrepSurface::Torus(t) => {
            let circle = kgeom::curve::Circle::new(*t.frame(), t.major_radius()).ok()?;
            Some((BrepCurve::Circle(circle), t.minor_radius()))
        }
        _ => None,
    }
}

/// How far a ball carried the points next to `p` of a face it leaves.
pub(super) fn shift(change: &FaceChange, hint: &Hint, p: Vec3) -> Option<Vec3> {
    if let (BrepSurface::Sphere(old), BrepSurface::Sphere(new)) = (&change.old, &change.new) {
        return Some(new.frame().origin() - hint.point(old.frame().origin()));
    }
    let (centre, _) = spine_foot(&change.old, p)?;
    let (curve, _) = spine(&change.new)?;
    let from = hint.point(centre);
    Some(curve_eval(&curve, super::project(&curve, from)).0 - from)
}

struct Follow<'a> {
    brep: &'a Brep,
    users: Vec<[FaceIx; 2]>,
    hint: Hint,
    scale: f64,
}

impl Follow<'_> {
    fn old(&self, face: FaceIx) -> &BrepSurface {
        &self.brep.surfaces[self.brep.faces[face.0].surface.0]
    }

    /// The neighbours of a face across tangent edges.
    fn tangent(&self, face: FaceIx) -> Vec<(EdgeIx, FaceIx)> {
        let changes = face_changes(self.brep, &vec![None; self.brep.faces.len()], None);
        let uses = self.brep.faces[face.0].loops.iter().flat_map(|l| &l.uses);
        uses.filter_map(|u| {
            let other = *self.users[u.edge.0].iter().find(|&&f| f != face)?;
            let samples = edge_samples(self.brep, &self.brep.edges[u.edge.0]);
            let faces = [&changes[face.0], &changes[other.0]];
            matches!(tangent_junction(u.edge, &samples, faces), Ok(true)).then_some((u.edge, other))
        })
        .collect()
    }

    fn rolling(&self, face: FaceIx) -> Option<Rolling> {
        let own = self.old(face);
        let equal = |a: f64, b: f64| decide(a - b, self.scale) == Side::On;
        if let BrepSurface::Sphere(ball) = own {
            let mut pipes: Vec<FaceIx> = Vec::new();
            for (_, other) in self.tangent(face) {
                let (_, r) = spine(self.old(other))?;
                if !equal(r, ball.radius()) {
                    return None;
                }
                pipes.push(other);
            }
            pipes.sort();
            pipes.dedup();
            let ball = Rolling::Ball(ball.radius(), ball.frame().origin(), pipes);
            return Some(ball);
        }
        spine(own)?;
        let mut supports: Vec<(BrepSurface, Contact, Vec3)> = Vec::new();
        let mut radius = 0.0;
        for (edge, other) in self.tangent(face) {
            let curve = &self.brep.curves[self.brep.edges[edge.0].curve.0];
            if !along_spine(own, curve, self.scale).ok()? {
                continue;
            }
            let p = edge_samples(self.brep, &self.brep.edges[edge.0])[1];
            let (centre, r) = spine_foot(own, p)?;
            radius = r;
            let carrier = *self.old(other);
            let (_, n) = distance(&carrier, p)?;
            match supports.iter_mut().find(|(known, ..)| *known == carrier) {
                Some((_, contact, _)) => contact.faces.push(other),
                None => {
                    let side = (centre - p).dot(n).signum();
                    let contact = Contact {
                        faces: vec![other],
                        edge,
                        centre,
                        side,
                    };
                    supports.push((carrier, contact, (p - centre) / r));
                }
            }
        }
        let [(_, one, a), (_, two, b)] = <[_; 2]>::try_from(supports).ok()?;
        // Compared about one centre: along a spine circle the contact
        // directions turn with it.
        let b = match own {
            BrepSurface::Torus(torus) => {
                let (o, z) = (torus.frame().origin(), torus.frame().z());
                let at = |c: Vec3| perp(c - o, z).normalized();
                let (from, to) = (at(two.centre)?, at(one.centre)?);
                to * b.dot(from) + z * b.dot(z)
            }
            _ => b,
        };
        (a.cross(b).norm() >= ANGLE_DISTINCT).then_some(Rolling::Pipe(radius, [one, two]))
    }

    /// The carrier common to a support's faces: `None` when they part.
    fn support(&self, contact: &Contact, new: &[Option<BrepSurface>]) -> Option<BrepSurface> {
        let carrier = |f: &FaceIx| new[f.0].unwrap_or(*self.old(*f));
        let first = carrier(contact.faces.first()?);
        contact
            .faces
            .iter()
            .all(|f| carrier(f) == first)
            .then_some(first)
    }

    fn pipe(
        &self,
        face: FaceIx,
        radius: f64,
        contacts: &[Contact; 2],
        new: &[Option<BrepSurface>],
    ) -> Option<BrepSurface> {
        let changes = face_changes(self.brep, new, self.hint.0.as_ref());
        let mut layers = Vec::new();
        for contact in contacts {
            let support = self.support(contact, new)?;
            let nappe = match support {
                BrepSurface::Cone(cone) => {
                    let place = self.hint.point(contact.centre);
                    let height = (place - cone.apex()).dot(cone.frame().z());
                    let known = changes[contact.faces[0].0].nappe;
                    known.or(match decide(height, self.scale) {
                        Side::Pos => Some(1.0),
                        Side::Neg => Some(-1.0),
                        _ => None,
                    })?
                }
                _ => 1.0,
            };
            match move_surface(&support, contact.side * radius, nappe, self.scale) {
                Moved::Surface(surface) => layers.push(surface),
                _ => return None,
            }
        }
        let [one, two] = <[_; 2]>::try_from(layers).ok()?;
        let old = self.old(face);
        let at = self.hint.point(contacts[0].centre);
        let edge = contacts[0].edge;
        let found = meet::candidates(edge, &one, &two, self.scale, at).ok()?;
        let chosen = meet::choose(edge, found, self.scale, at).ok()?;
        if chosen.touching {
            return None;
        }
        let frame = match old {
            BrepSurface::Cylinder(c) => c.frame(),
            BrepSurface::Torus(t) => t.frame(),
            _ => return None,
        };
        let (x, z) = (self.hint.vector(frame.x()), self.hint.vector(frame.z()));
        let oriented = |origin: Vec3, axis: Vec3| {
            let axis = if axis.dot(z) < 0.0 { -axis } else { axis };
            Frame::new(origin, axis, x)
                .or_else(|_| Frame::from_z(origin, axis))
                .ok()
        };
        match chosen.curve.ok()? {
            BrepCurve::Line(line) => {
                let origin = line.origin() + line.dir() * (at - line.origin()).dot(line.dir());
                let pipe = Cylinder::new(oriented(origin, line.dir())?, radius).ok()?;
                Some(BrepSurface::Cylinder(pipe))
            }
            BrepCurve::Circle(circle) => {
                if decide(circle.radius() - radius, self.scale) != Side::Pos {
                    return None;
                }
                let frame = oriented(circle.frame().origin(), circle.frame().z())?;
                let pipe = Torus::new(frame, circle.radius(), radius).ok()?;
                Some(BrepSurface::Torus(pipe))
            }
            _ => None,
        }
    }

    fn ball(
        &self,
        face: FaceIx,
        (radius, centre): (f64, Vec3),
        pipes: &[FaceIx],
        new: &[Option<BrepSurface>],
    ) -> Option<BrepSurface> {
        let start = self.hint.point(centre);
        let mut spines = Vec::new();
        for pipe in pipes {
            spines.push(spine(&new[pipe.0].unwrap_or(*self.old(*pipe)))?.0);
        }
        // Two spines that cross fix the centre; the others must hold it.
        let mut found = None;
        for (i, one) in spines.iter().enumerate() {
            for two in &spines[i + 1..] {
                let plane = match two {
                    BrepCurve::Circle(c) => Plane::new(*c.frame()),
                    BrepCurve::Line(line) => {
                        let t = curve_eval(one, super::project(one, start)).1.normalized()?;
                        let Some(n) = perp(t, line.dir()).normalized() else {
                            continue;
                        };
                        Plane::new(Frame::from_z(line.origin(), n).ok()?)
                    }
                    _ => continue,
                };
                let t = curve_eval(one, super::project(one, start)).1.normalized()?;
                if t.dot(plane.frame().z()).abs() < ANGLE_DISTINCT {
                    continue;
                }
                let plane = BrepSurface::Plane(plane);
                if let Ok(Some(p)) = continuation(one, &plane, start, None, self.scale) {
                    found = Some(p);
                }
            }
        }
        let p = found?;
        let holds = |c: &BrepCurve| decide(curve_distance(c, p), self.scale) == Side::On;
        if !spines.iter().all(holds) {
            return None;
        }
        let BrepSurface::Sphere(old) = self.old(face) else {
            return None;
        };
        let sphere = Sphere::new(old.frame().with_origin(p), radius).ok()?;
        Some(BrepSurface::Sphere(sphere))
    }
}

/// `new`, with a carrier for every unlisted face that rolls along a changed
/// support. `collapsed` lists faces whose carrier shrank to nothing.
pub(crate) fn follow(
    brep: &Brep,
    new: &[Option<BrepSurface>],
    collapsed: &[FaceIx],
    motion: Option<&Transform>,
) -> Vec<Option<BrepSurface>> {
    let mut out = new.to_vec();
    let listed = |f: FaceIx| new[f.0].is_some() || collapsed.contains(&f);
    let round = |s: &BrepSurface| {
        matches!(
            s,
            BrepSurface::Cylinder(_) | BrepSurface::Torus(_) | BrepSurface::Sphere(_)
        )
    };
    if new.iter().all(Option::is_none) {
        return out;
    }
    let world = Follow {
        brep,
        users: edge_users(brep),
        hint: Hint(motion.copied()),
        scale: model_scale(brep),
    };
    let faces = (0..brep.faces.len()).map(FaceIx);
    let mut open: Vec<(FaceIx, Rolling)> = faces
        .filter(|&f| !listed(f) && round(world.old(f)))
        .filter_map(|f| Some((f, world.rolling(f)?)))
        .collect();
    loop {
        let waiting: Vec<FaceIx> = open.iter().map(|(f, _)| *f).collect();
        let held = |rolling: &Rolling| -> Vec<FaceIx> {
            match rolling {
                Rolling::Pipe(_, contacts) => {
                    contacts.iter().flat_map(|c| c.faces.clone()).collect()
                }
                Rolling::Ball(_, _, pipes) => pipes.clone(),
            }
        };
        let ready = open.iter().position(|(_, rolling)| {
            let supports = held(rolling);
            supports
                .iter()
                .all(|f| !waiting.contains(f) && !collapsed.contains(f))
        });
        let Some(ready) = ready else {
            return out;
        };
        let (face, rolling) = open.remove(ready);
        if held(&rolling).iter().all(|f| out[f.0].is_none()) {
            continue;
        }
        out[face.0] = match &rolling {
            Rolling::Pipe(radius, contacts) => world.pipe(face, *radius, contacts, &out),
            Rolling::Ball(radius, centre, pipes) => {
                world.ball(face, (*radius, *centre), pipes, &out)
            }
        };
    }
}
