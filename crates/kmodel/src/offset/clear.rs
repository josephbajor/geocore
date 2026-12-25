//! Certified clearance between the two sides of a wall.
//!
//! [`clear`] proves that no face of one set meets a face of another. A pair
//! is separated when their exact boxes are, in the frame of either carrier.
//! Otherwise the parameter rectangle of one face is divided until every
//! patch, enclosed in interval arithmetic, either misses that face's own
//! box or lies off it (clear of every edge, with its middle outside the
//! loops), misses the other face's box, or keeps off the other
//! face's carrier. A pair that no such division certifies within the work
//! cap is not clear. The proof can fail for faces that are in fact apart;
//! it never succeeds for faces that meet. A wall ending on a rim shares an
//! edge with it and is certified to keep to one side of the rim's plane; a
//! curved rim is not certified.

use kcore::interval::Interval;
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use crate::brep::{Brep, EdgeSpan, FaceIx};
use crate::geom::{Curve, Fr, Surface};
use crate::geom_roots::curve_surface_roots;
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Side, iabs, ipt, isincos, ispan, isqrt};
use crate::query::bounds::loose_bounds_in;
use crate::query::{Bounds, bounds_in};
use crate::resurface::carrier::decide;
use crate::resurface::{layer, model_scale, winding};

/// Most patches examined for one pair of faces, in rounds: either face may
/// be the one that is easily divided, so both are tried before more work is
/// spent on one.
const PATCHES: [usize; 3] = [300, 3_000, 20_000];

/// One face alone: its carrier and a form to bound it by.
struct Single {
    surface: Surface,
    form: Brep,
    /// Its box in its carrier's frame.
    own: Bounds,
    /// Enclosures of its edges, piece by piece, in its carrier's frame.
    edges: Vec<IVec3>,
}

/// Pieces an edge is enclosed in.
const PIECES: u32 = 64;

fn single(brep: &Brep, face: FaceIx) -> Option<Single> {
    let record = brep.faces.get(face.0)?;
    let carrier = brep.surfaces.get(record.surface.0)?;
    let form = Brep {
        faces: vec![record.clone()],
        solids: Vec::new(),
        ..brep.clone()
    };
    let surface = Surface::of(carrier)?;
    let own = box_in(&form, surface.frame())?;
    let mut edges = Vec::new();
    {
        let frame = surface.frame();
        for u in record.loops.iter().flat_map(|l| &l.uses) {
            let edge = brep.edges.get(u.edge.0)?;
            let curve = Curve::of(brep.curves.get(edge.curve.0)?)?.in_frame(frame);
            let (a, b) = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, core::f64::consts::TAU),
            };
            let at = |k: u32| a + (b - a) * f64::from(k) / f64::from(PIECES);
            edges.extend((0..PIECES).map(|k| curve.ieval(ispan(at(k), at(k + 1)))));
        }
    }
    Some(Single {
        surface,
        form,
        own,
        edges,
    })
}

/// Which side of a face's boundary the patch `p` around the parameters
/// `(u, v)` of its carrier is certified to lie on: `true` on the face,
/// `false` off it, `None` across the boundary or undecided.
fn within(s: &Single, p: &IVec3, (u, v): (f64, f64)) -> Option<bool> {
    let apart = |a: Interval, b: Interval| a.lo() > b.hi() + EPS_OFF || b.lo() > a.hi() + EPS_OFF;
    let clear = |e: &IVec3| apart(e.x, p.x) || apart(e.y, p.y) || apart(e.z, p.z);
    if s.edges.iter().all(clear) {
        on_face(s, u, v)
    } else {
        None
    }
}

/// Whether the carrier point with parameters `(u, v)`, clear of every edge,
/// lies on the face; `None` when undecided.
///
/// Off a plane a parameter line through the point is followed to the next
/// edge: the face lies to the left of its edges, so the way that edge
/// passes tells which side the point is on. The line runs along the axis
/// first; on a closed carrier, where it may meet no edge, all of that line
/// is on one side, and the line around the axis is followed from the height
/// of an edge.
fn on_face(s: &Single, u: f64, v: f64) -> Option<bool> {
    let frame = s.surface.frame();
    if let Surface::Plane(_) = s.surface {
        return winding(&s.form, FaceIx(0), frame.at(u, v, 0.0)).map(|turns| turns != 0.0);
    }
    if let Some(on) = next_edge(s, (u, v), true)? {
        return Some(on);
    }
    if !s.surface.is_closed() {
        // The face ends above every point of it.
        return Some(false);
    }
    let heights = s.form.faces[0].loops.iter().flat_map(|l| &l.uses);
    for used in heights {
        let edge = &s.form.edges[used.edge.0];
        let curve = Curve::of(&s.form.curves[edge.curve.0])?;
        let middle = match edge.span {
            EdgeSpan::Bounded { range, .. } => 0.5 * (range.0 + range.1),
            EdgeSpan::Ring => 1.0,
        };
        let (_, v) = parameters(&s.surface, curve.eval(middle));
        if let Some(Some(on)) = next_edge(s, (u, v), false) {
            return Some(on);
        }
    }
    None
}

/// Angle about the axis and height (on a sphere or torus, the angle from
/// the outer equator) of a point near a carrier.
fn parameters(surface: &Surface, p: Vec3) -> (f64, f64) {
    let l = surface.frame().local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    let height = match surface {
        Surface::Sphere(..) => atan2(l.z, rho),
        Surface::Torus(_, big, _) => atan2(l.z, rho - big),
        _ => l.z,
    };
    (atan2(l.y, l.x), height)
}

/// Follow the parameter line from `(u, v)` upwards in `v` (`along`) or in
/// `u` to the nearest edge and report whether the point is on the face's
/// side of it: `None` undecided, `Some(None)` when the line meets no edge.
fn next_edge(s: &Single, (u, v): (f64, f64), along: bool) -> Option<Option<bool>> {
    use core::f64::consts::TAU;
    let frame = s.surface.frame();
    let cut = if along {
        // The half plane at angle `u`.
        let out = frame.radial(u);
        Fr {
            o: frame.o,
            x: out,
            y: frame.z,
            z: frame.z.cross(out),
        }
    } else {
        let at = patch(&s.surface, ipt(u), ipt(v));
        Fr {
            o: frame.o + frame.z * at.z.lo(),
            ..*frame
        }
    };
    let record = &s.form.faces[0];
    let mut next: Option<(f64, bool)> = None;
    for used in record.loops.iter().flat_map(|l| &l.uses) {
        let edge = &s.form.edges[used.edge.0];
        let curve = Curve::of(&s.form.curves[edge.curve.0])?;
        let (a, b) = match edge.span {
            EdgeSpan::Bounded { range, .. } => range,
            EdgeSpan::Ring => (0.0, TAU),
        };
        for t in curve_surface_roots(&curve, &Surface::Plane(cut), a, b)? {
            let (angle, height) = parameters(&s.surface, curve.eval(t));
            let wrap = |a: f64| a - TAU * (a / TAU).round();
            // The plane cuts the carrier in a second line, on its far side.
            let (off, mut ahead) = if along {
                (wrap(angle - u), height - v)
            } else {
                (wrap(height - v), angle - u)
            };
            if off.abs() > 1e-6 {
                continue;
            }
            if !along || matches!(s.surface, Surface::Torus(..)) {
                ahead -= TAU * (ahead / TAU).floor();
            }
            if ahead <= 0.0 || next.is_some_and(|(nearest, _)| nearest <= ahead) {
                continue;
            }
            // How the edge passes the line: with growing `u`, or `v`.
            let e = frame.radial(angle);
            let (sin, cos) = sincos(height);
            let way = if along {
                frame.z.cross(e)
            } else {
                frame.z * cos - e * sin
            };
            let d = curve.ideriv(ipt(t)).dot(IVec3::of(way));
            let grows = if d.lo() > 0.0 {
                true
            } else if d.hi() < 0.0 {
                false
            } else {
                return None;
            };
            // In `(u, v)` seen from outside, the face is above an edge
            // running with `u` and before one running with `v`.
            let with =
                grows == ((used.sense == Sense::Forward) == (record.sense == Sense::Forward));
            next = Some((ahead, with != along));
        }
    }
    Some(next.map(|(_, on)| on))
}

/// A box around a face: exact, or with the whole of a closed carrier where
/// a point deciding the exact one is too close to the face's boundary.
fn box_in(form: &Brep, fr: &Fr) -> Option<Bounds> {
    let frame = kgeom::frame::Frame::new(fr.o, fr.z, fr.x).ok()?;
    let exact = bounds_in(form, &frame);
    exact.or_else(|_| loose_bounds_in(form, fr)).ok()
}

/// Whether an enclosure stays out of a box by more than the guard.
fn misses(p: &IVec3, b: &Bounds) -> bool {
    let axis = |i: Interval, lo: f64, hi: f64| i.hi() < lo - EPS_OFF || i.lo() > hi + EPS_OFF;
    axis(p.x, b.min.x, b.max.x) || axis(p.y, b.min.y, b.max.y) || axis(p.z, b.min.z, b.max.z)
}

/// Enclosure of a patch of a carrier in its own frame.
fn patch(surface: &Surface, u: Interval, v: Interval) -> IVec3 {
    let ring = |r: Interval, h: Interval| {
        let (s, c) = isincos(u);
        IVec3 {
            x: r * c,
            y: r * s,
            z: h,
        }
    };
    match surface {
        Surface::Plane(_) => IVec3 {
            x: u,
            y: v,
            z: ipt(0.0),
        },
        Surface::Cyl(_, r) => ring(ipt(*r), v),
        Surface::Cone(c) => ring(ipt(c.r) + v * ipt(c.tan()), v),
        Surface::Sphere(_, r) => {
            let (s, c) = isincos(v);
            ring(ipt(*r) * c, ipt(*r) * s)
        }
        Surface::Torus(_, big, small) => {
            let (s, c) = isincos(v);
            ring(ipt(*big) + ipt(*small) * c, ipt(*small) * s)
        }
    }
}

/// Enclosure of a function of points in a carrier's frame that is zero
/// exactly on the carrier: the signed distance, or for a cone a multiple of
/// it on either nappe.
fn height(surface: &Surface, p: &IVec3) -> Interval {
    let rho = isqrt(p.x.square() + p.y.square());
    match surface {
        Surface::Plane(_) => p.z,
        Surface::Cyl(_, r) => rho - ipt(*r),
        Surface::Cone(c) => {
            let reach = ipt(c.r) + p.z * ipt(c.tan());
            rho - iabs(reach)
        }
        Surface::Sphere(_, r) => p.norm() - ipt(*r),
        Surface::Torus(_, big, small) => {
            isqrt((rho - ipt(*big)).square() + p.z.square()) - ipt(*small)
        }
    }
}

/// Parameter rectangle of a carrier holding a face with the given box.
fn domain(s: &Single) -> [(f64, f64); 2] {
    const PI: f64 = core::f64::consts::PI;
    // The box is exact to rounding; the guard covers that.
    let (lo, hi) = (s.own.min, s.own.max);
    let wide = |a: f64, b: f64| (a - EPS_OFF, b + EPS_OFF);
    match s.surface {
        Surface::Plane(_) => [wide(lo.x, hi.x), wide(lo.y, hi.y)],
        Surface::Cyl(..) | Surface::Cone(_) => [(-PI, PI), wide(lo.z, hi.z)],
        Surface::Sphere(..) => [(-PI, PI), (-0.5 * PI, 0.5 * PI)],
        Surface::Torus(..) => [(-PI, PI), (-PI, PI)],
    }
}

/// Whether division of `g` into at most `most` patches certifies it off `f`.
fn divided(f: &Single, g: &Single, most: usize) -> bool {
    let frame = f.surface.frame();
    let seen = g.surface.frame().in_frame(frame);
    let [us, vs] = domain(g);
    // Largest speed along either parameter.
    let speed = match g.surface {
        Surface::Plane(_) => (1.0, 1.0),
        Surface::Cyl(_, r) => (r, 1.0),
        Surface::Cone(c) => {
            let radius = |z: f64| (c.r + z * c.tan()).abs();
            (radius(vs.0).max(radius(vs.1)), 1.0 / c.ca)
        }
        Surface::Sphere(_, r) => (r, r),
        Surface::Torus(_, big, small) => (big + small, small),
    };
    let mut stack = Vec::new();
    for i in 0..8 {
        let at = |k: f64| us.0 + (us.1 - us.0) * k / 8.0;
        stack.push(((at(f64::from(i)), at(f64::from(i + 1))), vs, false));
    }
    let mut work = 0;
    while let Some((u, v, inside)) = stack.pop() {
        work += 1;
        if work > most {
            return false;
        }
        let local = patch(&g.surface, ispan(u.0, u.1), ispan(v.0, v.1));
        if misses(&local, &g.own) {
            continue;
        }
        let there = IVec3::of(seen.o)
            .add(IVec3::of(seen.x).scale(local.x))
            .add(IVec3::of(seen.y).scale(local.y))
            .add(IVec3::of(seen.z).scale(local.z));
        if misses(&there, &f.own) {
            continue;
        }
        let side = height(&f.surface, &there);
        if side.lo() > 0.0 || side.hi() < 0.0 {
            continue;
        }
        // Parts of a patch on the face are on it too.
        let middle = (0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
        let side = if inside {
            Some(true)
        } else {
            within(g, &local, middle)
        };
        if side == Some(false) {
            continue;
        }
        let inside = side == Some(true);
        // Halve the direction in which the patch is longer.
        if (u.1 - u.0) * speed.0 >= (v.1 - v.0) * speed.1 {
            let m = 0.5 * (u.0 + u.1);
            stack.extend([((u.0, m), v, inside), ((m, u.1), v, inside)]);
        } else {
            let m = 0.5 * (v.0 + v.1);
            stack.extend([(u, (v.0, m), inside), (u, (m, v.1), inside)]);
        }
    }
    true
}

/// Whether two carriers are parallel layers a certified distance apart.
fn layered(f: &Single, g: &Single) -> bool {
    let carrier = |s: &Single| s.form.surfaces[s.form.faces[0].surface.0];
    let scale = model_scale(&f.form);
    let gap = layer(&carrier(f), &carrier(g), scale, f.surface.frame().o);
    let side = |gap: f64| decide(gap, scale);
    matches!(gap, Ok(Some(gap)) if matches!(side(gap.distance), Side::Pos | Side::Neg))
}

/// Whether two faces are certified to have no common point.
fn apart(f: &Single, g: &Single) -> bool {
    let gap = |one: &Single, other: &Single| {
        let Some(there) = box_in(&other.form, one.surface.frame()) else {
            return false;
        };
        let (a, b) = (one.own, there);
        let axes = [
            (a.min.x - b.max.x).max(b.min.x - a.max.x),
            (a.min.y - b.max.y).max(b.min.y - a.max.y),
            (a.min.z - b.max.z).max(b.min.z - a.max.z),
        ];
        axes.iter().any(|&gap| gap > EPS_OFF)
    };
    let divide = |most: &usize| divided(f, g, *most) || divided(g, f, *most);
    layered(f, g) || gap(f, g) || gap(g, f) || PATCHES.iter().any(divide)
}

/// Whether a wall `g` that ends on the planar rim `f` stays on one side of
/// the rim's plane, so that it does not come through the rim elsewhere.
fn one_sided(f: &Single, g: &Single) -> bool {
    let Surface::Plane(frame) = &f.surface else {
        return false;
    };
    box_in(&g.form, frame).is_some_and(|b| b.min.z >= -EPS_ON || b.max.z <= EPS_ON)
}

/// Whether every face before `split` is certified clear of every face from
/// it on; those that share an edge need only keep to one side of it.
pub(super) fn clear(brep: &Brep, split: usize) -> bool {
    let singles: Option<Vec<Single>> = (0..brep.faces.len())
        .map(|f| single(brep, FaceIx(f)))
        .collect();
    let Some(singles) = singles else {
        return false;
    };
    let joined = |a: usize, b: usize| {
        let uses = |f: usize| brep.faces[f].loops.iter().flat_map(|l| &l.uses);
        uses(a).any(|u| uses(b).any(|w| w.edge == u.edge))
    };
    let (outer, inner) = singles.split_at(split);
    outer.iter().enumerate().all(|(a, f)| {
        inner
            .iter()
            .enumerate()
            .all(|(b, g)| match joined(a, split + b) {
                true => one_sided(f, g),
                false => apart(f, g),
            })
    })
}
