//! Edge meetings: an edge against another edge of the same carrier surface,
//! and an edge against a face that does not use it.
//!
//! Both reduce to the certified crossings of one conic with one surface.
//! For two edges of a surface the second edge is replaced by a *wall*: any
//! surface that contains it and not the first. Their common points are
//! common to the first edge and the wall, so a wall whose crossings are all
//! certified decides the pair. A tangential contact at a shared vertex is a
//! double root for every wall; it is certified there by a contact core
//! ([`crate::geom_meet::curve_meet_at`]).
//!
//! An edge on an intersection curve has no such root isolation here: against
//! another edge it is decided by [`super::arcs`], against a face by
//! [`super::thread`].

use kgeom::vec::Vec3;

use super::apart::edge_apart;
use super::scene::{Scene, clip, extent};
use super::track::Edge;
use super::track::Track;
use super::{Unsure, ViolationKind, arcs, thread};
use crate::boolean::locate::Loc;
use crate::boolean::model::box_union;
use crate::geom::{Curve, Fr, Surface};
use crate::geom_meet::{
    CurveMeet, Rel, curve_in_surface, curve_meet_at, curve_meet_in, same_curve,
};
use crate::geom_roots::Cell;
use crate::numeric::{
    EPS_OFF, EPS_ON, GRAZE_COSINE, IVec3, Mag, Side, iabs, mag, same_point, side,
};
use crate::ssi::num::Iv;

/// A certified meeting away from shared topology.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Hit {
    pub kind: ViolationKind,
    pub at: Vec3,
    /// The vertex involved, when the meeting is at one.
    pub vertex: Option<usize>,
    /// The edge certainly passes from one side of the face to the other.
    pub through: bool,
}

/// Work cap of the first root isolation. Transversal crossings take far
/// fewer pieces; what exceeds it is a contact, for which better arguments
/// are tried before more work.
const FIRST_PIECES: usize = 400;

/// Whether the crossings of the pair have a closed form, tangencies
/// included.
fn closed_form(curve: &Curve, surf: &Surface) -> bool {
    matches!(
        (curve, surf),
        (_, Surface::Plane(_)) | (Curve::Line { .. }, Surface::Cyl(..) | Surface::Sphere(..))
    )
}

/// Judge the crossings of an edge's carrier with a surface. `judge` returns
/// whether the crossing is harmless, a finding, or undecided. Closed forms
/// and quick isolation come first; what they leave open is retried with the
/// contacts at `known` points taken out by certified cores. `apart` may show
/// the edge clear by other means; it is asked before any root isolation.
fn crossings<T>(
    curve: &Curve,
    surf: &Surface,
    reach: (Vec3, Vec3),
    cells: &[Cell],
    known: &[Vec3],
    apart: impl Fn() -> bool,
    mut judge: impl FnMut(Vec3) -> Result<Option<T>, Unsure>,
) -> Result<Option<T>, Unsure> {
    let ext = extent(reach);
    let mut verdict = |meet: CurveMeet| -> Result<Option<T>, Unsure> {
        let points = match meet {
            CurveMeet::Points(p) => p,
            CurveMeet::Ambiguous(what) => {
                return Err(Unsure::at(what, ext.center));
            }
        };
        let mut open = None;
        for (p, _) in points {
            match judge(p) {
                Ok(None) => {}
                Ok(found) => return Ok(found),
                Err(e) => {
                    open.get_or_insert(e);
                }
            }
        }
        open.map_or(Ok(None), Err)
    };
    let closed = closed_form(curve, surf);
    if !closed && apart() {
        return Ok(None);
    }
    let quick = verdict(curve_meet_in(curve, surf, &ext, cells, FIRST_PIECES));
    if matches!(quick, Ok(None)) {
        return quick;
    }
    if closed && quick.is_err() && apart() {
        return Ok(None);
    }
    let known: Vec<Vec3> = known
        .iter()
        .copied()
        .filter(|&p| {
            mag(curve.dist_full(p)) == Mag::On && mag(iabs(surf.signed_dist(p))) == Mag::On
        })
        .collect();
    if known.is_empty() && quick.is_ok() {
        return quick;
    }
    verdict(curve_meet_at(curve, surf, &ext, &known, cells))
}

/// A frame about a line: origin on it, z along it.
fn along(o: Vec3, d: Vec3, n: Vec3) -> Option<Fr> {
    let x = (n - d * n.dot(d)).normalized()?;
    Some(Fr {
        o,
        x,
        y: d.cross(x),
        z: d,
    })
}

/// Surfaces containing edge `g` of the surface `on`, in the order tried.
fn walls(scene: &Scene<'_>, g: &Edge, curve: &Curve, on: &Surface) -> Vec<Surface> {
    let mut out = Vec::new();
    match *curve {
        Curve::Line { o, d } => {
            let n = on.normal_at(g.mid());
            if let Some(f) = along(o, d, n) {
                // The planes through the line normal to the surface, and
                // turned from it to both sides.
                let turned = |a: f64, b: f64| {
                    (f.y * a + f.x * b).normalized().map(|z| {
                        Surface::Plane(Fr {
                            o,
                            x: d,
                            y: z.cross(d),
                            z,
                        })
                    })
                };
                out.extend(turned(1.0, 0.0));
                out.extend(turned(1.0, 1.0));
                out.extend(turned(1.0, -1.0));
            }
        }
        Curve::Circle(f, r) => {
            out.push(Surface::Plane(f));
            out.push(Surface::Cyl(f, r));
            out.push(Surface::Sphere(f, r));
        }
        Curve::Ellipse(f, ..) => out.push(Surface::Plane(f)),
    }
    out.extend(g.faces.iter().filter_map(|&f| scene.faces[f].surf().ok()));
    out
}

/// Whether two lines certainly have no common point but `p`: they pass it so
/// closely, for their angle, that they can cross only there.
fn lines_part_at(a: &Curve, b: &Curve, p: Vec3) -> bool {
    let (Curve::Line { d: da, .. }, Curve::Line { d: db, .. }) = (a, b) else {
        return false;
    };
    let miss = a.dist_full(p).hi() + b.dist_full(p).hi();
    let angle = da.cross(*db).norm();
    angle > 1e-6 && 2.0 * miss <= EPS_ON * angle
}

/// Meeting of two different edges of one face, away from the vertices they
/// share; `on` is the face's surface when it has a closed form.
pub(super) fn edge_edge(
    scene: &Scene<'_>,
    e: usize,
    g: usize,
    on: Option<&Surface>,
) -> Result<Option<Hit>, Unsure> {
    let (ex, gx) = (&scene.edges[e], &scene.edges[g]);
    let Some(common) = clip(ex.bx, gx.bx, EPS_OFF) else {
        return Ok(None);
    };
    let shared: Vec<usize> = ex
        .verts
        .into_iter()
        .flatten()
        .filter(|&v| gx.has_vertex(v))
        .collect();
    let hit = |at, vertex| {
        Some(Hit {
            kind: ViolationKind::EdgeMeetsBoundary,
            at,
            vertex,
            through: false,
        })
    };
    // Vertices of one edge on the other.
    for (a, b) in [(ex, gx), (gx, ex)] {
        for v in a.verts.into_iter().flatten() {
            if shared.contains(&v) {
                continue;
            }
            let p = scene.points[v];
            match b.near(p) {
                Mag::On => return Ok(hit(p, Some(v))),
                Mag::Off => {}
                Mag::Ambiguous => return Err(Unsure::at("vertex near an edge", p)),
            }
        }
    }
    let (Track::Plain(ec), Track::Plain(gc), Some(on)) = (&ex.curve, &gx.curve, on) else {
        return Ok(arcs::meeting(scene, ex, gx, &shared)?.and_then(|p| hit(p, None)));
    };
    if let [v] = shared[..]
        && lines_part_at(ec, gc, scene.points[v])
    {
        return Ok(None);
    }
    let reach = box_union(ex.bx, gx.bx);
    if same_curve(ec, gc, &extent(reach)) == Rel::Yes {
        // Spans of one carrier whose free ends lie off each other are
        // disjoint, complementary, or equal; a midpoint tells.
        return match ex.near(gx.mid()) {
            Mag::On => Ok(hit(gx.mid(), None)),
            Mag::Off => Ok(None),
            Mag::Ambiguous => Err(Unsure::at("edges on one carrier", gx.mid())),
        };
    }
    let known: Vec<Vec3> = shared.iter().map(|&v| scene.points[v]).collect();
    let cells = [vec![(None, common)]];
    let mut open = Unsure::at("edges of one surface near each other", ex.mid());
    for ((x, xc), (y, yc)) in [((ex, ec), (gx, gc)), ((gx, gc), (ex, ec))] {
        for wall in walls(scene, y, yc, on) {
            if curve_in_surface(xc, &wall, &extent(x.bx)) != Rel::No {
                continue;
            }
            let found = crossings(
                xc,
                &wall,
                reach,
                &cells,
                &known,
                || false,
                |p| match (x.near(p), y.near(p)) {
                    (Mag::Off, _) | (_, Mag::Off) => Ok(None),
                    (Mag::On, Mag::On) => match scene.among(&shared, p) {
                        Mag::On => Ok(None),
                        Mag::Off => Ok(hit(p, None)),
                        Mag::Ambiguous => Err(Unsure::at("edges meet near a shared vertex", p)),
                    },
                    _ => Err(Unsure::at("edges of one surface near each other", p)),
                },
            );
            match found {
                Ok(f) => return Ok(f),
                Err(e) => open = e,
            }
        }
    }
    // Two ellipses of one plane, for instance: no wall of either is known.
    arcs::meeting(scene, ex, gx, &shared)
        .map(|found| found.and_then(|p| hit(p, None)))
        .map_err(|_| open)
}

/// Meeting of edge `e` with face `f`, which does not use it, away from the
/// vertices they share.
pub(super) fn edge_face(scene: &Scene<'_>, e: usize, f: usize) -> Result<Option<Hit>, Unsure> {
    let (ex, face) = (&scene.edges[e], &scene.faces[f]);
    let surf = face.surf()?;
    let Some(world) = clip(ex.bx, face.bx, EPS_OFF) else {
        return Ok(None);
    };
    let frame = *surf.frame();
    let Some(own) = clip(ex.box_in(&frame), face.own, EPS_OFF) else {
        return Ok(None);
    };
    let ends = ex.verts.map_or(Vec::new(), |v| v.to_vec());
    let (shared, free): (Vec<usize>, Vec<usize>) =
        ends.into_iter().partition(|&v| face.has_vertex(v));
    for v in free {
        let p = scene.points[v];
        let near = side(surf.signed_dist(p));
        if !matches!(near, Side::On | Side::Ambiguous) {
            continue;
        }
        let kind = match scene.locate(f, surf.project(p))? {
            Loc::Outside => continue,
            Loc::Interior => ViolationKind::VertexOnFace,
            Loc::Boundary => ViolationKind::EdgeMeetsBoundary,
        };
        if near == Side::Ambiguous {
            return Err(Unsure::at("vertex near a face", p));
        }
        return Ok(Some(Hit {
            kind,
            at: p,
            vertex: Some(v),
            through: false,
        }));
    }
    let curve = match &ex.curve {
        Track::Plain(c) => c,
        Track::Section(m) if m.follows(face.quad()?) => return edge_on_carrier(scene, e, f),
        Track::Section(_) => return thread::decide(scene, e, f, world, &shared),
    };
    match curve_in_surface(curve, surf, &extent(ex.bx)) {
        Rel::Yes => return edge_on_carrier(scene, e, f),
        Rel::No => {}
        Rel::Ambiguous(_) => return thread::decide(scene, e, f, world, &shared),
    }
    let cells = [vec![(None, world), (Some(frame), own)]];
    let known: Vec<Vec3> = shared.iter().map(|&v| scene.points[v]).collect();
    let found = crossings(
        curve,
        surf,
        ex.bx,
        &cells,
        &known,
        || edge_apart(scene, e, f),
        |p| {
            let on = ex.near(p);
            if on == Mag::Off {
                return Ok(None);
            }
            match scene.among(&shared, p) {
                Mag::On => return Ok(None),
                Mag::Off => {}
                Mag::Ambiguous => {
                    return Err(Unsure::at("edge meets a face near a shared vertex", p));
                }
            }
            let kind = match scene.locate(f, p)? {
                Loc::Outside => return Ok(None),
                Loc::Interior => ViolationKind::EdgeMeetsFace,
                Loc::Boundary => ViolationKind::EdgeMeetsBoundary,
            };
            if on == Mag::Ambiguous {
                return Err(Unsure::at("edge ends near a face", p));
            }
            let away = ex
                .verts
                .into_iter()
                .flatten()
                .all(|v| same_point(scene.points[v], p) == Mag::Off);
            Ok(Some(Hit {
                kind,
                at: p,
                vertex: None,
                through: away && kind == ViolationKind::EdgeMeetsFace && crosses(ex, surf, p),
            }))
        },
    );
    found.or_else(|_| thread::decide(scene, e, f, world, &shared))
}

/// Whether the edge certainly crosses the surface transversally at `p`.
pub(super) fn crosses(e: &Edge, s: &Surface, p: Vec3) -> bool {
    let d = e.jets::<2>(Iv::pt(e.foot(p)));
    let d = d.map(|x| x.c[1].to_interval());
    let d = IVec3 {
        x: d[0],
        y: d[1],
        z: d[2],
    };
    let (along, speed) = (iabs(d.dot(IVec3::of(s.normal_at(p)))), d.norm());
    along.lo() > GRAZE_COSINE * speed.hi()
}

/// An edge lying in the face's carrier: it must miss the face's boundary
/// except at shared vertices, and then lies inside or outside as a whole.
fn edge_on_carrier(scene: &Scene<'_>, e: usize, f: usize) -> Result<Option<Hit>, Unsure> {
    let face = &scene.faces[f];
    let surf = face.surf()?;
    let mut open = None;
    for &g in &face.edges {
        match edge_edge(scene, e, g, Some(surf)) {
            Ok(None) => {}
            Ok(found) => return Ok(found),
            Err(u) => {
                open.get_or_insert(u);
            }
        }
    }
    if let Some(u) = open {
        return Err(u);
    }
    let p = scene.edges[e].mid();
    match scene.locate(f, p)? {
        Loc::Outside => Ok(None),
        Loc::Interior => Ok(Some(Hit {
            kind: ViolationKind::EdgeMeetsFace,
            at: p,
            vertex: None,
            through: false,
        })),
        Loc::Boundary => Err(Unsure::at("edge near a face boundary", p)),
    }
}
