//! An edge against a face it does not use, by subdivision of the edge.
//!
//! Used for every edge on an intersection curve, and for the others where
//! the crossings of the edge's curve with the face's carrier are not
//! isolated: the curve touches the carrier (in a double root, to any solver)
//! although the point is no point of the face, or is a vertex the two share.
//! A piece of the edge is dropped for the reasons for which [`super::sift`]
//! drops a cell: it is certified off the carrier or outside the face, or a
//! plane through a shared vertex keeps the two apart near it. A piece that
//! starts in a shared vertex is dropped, too, when it certainly runs away
//! from the carrier from there on ([`leaves_carrier`]).

use kgeom::vec::Vec3;

use super::meet::{Hit, crosses};
use super::scene::{Bx, Scene, clip};
use super::site::{Place, Site, Stock, lean, near, spokes};
use super::track::Edge;
use super::{Unsure, ViolationKind};
use crate::numeric::{ANGLE_TIE, EPS_OFF, EPS_ON, Mag, Side, iabs, mag, side};
use crate::ssi::fiber::Quad;
use crate::ssi::num::Iv;

/// Most pieces of an edge examined against one face.
const MAX_PIECES: usize = 20_000;
/// Newton steps toward a crossing.
const STEPS: usize = 8;

/// A piece `mid ± half` of the edge.
struct Piece {
    mid: f64,
    half: f64,
    stock: Stock,
}

/// Meeting of edge `e` with face `f` away from the vertices in `shared`,
/// at which the caller has certified that both end.
pub(super) fn decide(
    scene: &Scene<'_>,
    e: usize,
    f: usize,
    world: Bx,
    shared: &[usize],
) -> Result<Option<Hit>, Unsure> {
    let edge = &scene.edges[e];
    let site = Site::new(scene, f)?;
    let face = site.face();
    let (surf, quad) = (site.surf, face.quad()?);
    let frame = *surf.frame();
    let size = world.0.norm().max(world.1.norm()) + (face.bx.1 - face.bx.0).norm();
    let noise = 64.0 * f64::EPSILON * size;
    let planes = planes(scene, e, f, shared);
    let starts: Vec<(f64, f64)> = shared.iter().flat_map(|&v| edge.leaves(v)).collect();
    let hit = |at: Vec3, through: bool| {
        Some(Hit {
            kind: ViolationKind::EdgeMeetsFace,
            at,
            vertex: None,
            through,
        })
    };
    let mut stack = vec![Piece {
        mid: 0.5 * (edge.t0 + edge.t1),
        half: 0.5 * (edge.t1 - edge.t0),
        stock: site.stock(),
    }];
    let mut count = 0;
    while let Some(mut piece) = stack.pop() {
        count += 1;
        let c = edge.eval(piece.mid);
        if count > MAX_PIECES {
            return Err(Unsure::at("distance of edge and face: too many pieces", c));
        }
        let h = piece.half;
        let (speed, bow) = edge.rates(piece.mid, h);
        let reach = speed * h + noise;
        if clip((c, c), world, reach + EPS_OFF).is_none()
            || clip((frame.local(c), frame.local(c)), face.own, reach + EPS_OFF).is_none()
        {
            continue;
        }
        let gap = surf.signed_dist(c);
        let around = near(surf, c, reach);
        let slope = edge.slope(piece.mid);
        let mut sway = reach;
        if let Some(n) = &around {
            let first = surf.normal_at(c).dot(slope).abs() * h;
            let second = 0.5 * bow * h * h + 0.5 * n.curvature * reach * reach;
            sway = sway.min(first + second + noise);
        }
        if iabs(gap).lo() > sway + EPS_OFF {
            continue;
        }
        if let Some(n) = &around
            && site.place(&mut piece.stock, surf.project(c), n.patch + reach) == Place::Outside
        {
            continue;
        }
        let span = (piece.mid - h, piece.mid + h);
        let from = starts
            .iter()
            .find(|(t, _)| (piece.mid - t).abs() <= h * (1.0 + 1e-9));
        if let Some(&start) = from
            && leaves_carrier(edge, quad, span, start)
        {
            continue;
        }
        let parted = planes.iter().any(|&(v, way, n)| {
            // The edge rises from the vertex all along the piece, the face
            // stays below it.
            (c - v).norm() <= 2.0 * reach
                && way * slope.dot(n) > bow * h
                && edge.span_lowest(span, n) - v.dot(n) >= -EPS_ON
                && site.keeps(&piece.stock, c, reach, v, n * -1.0)
        });
        if parted {
            continue;
        }
        // A certified crossing inside the face?
        let mut t = piece.mid;
        for _ in 0..STEPS {
            let p = edge.eval(t);
            let g = surf.signed_dist(p);
            let m = 0.5 * (g.lo() + g.hi());
            if m.abs() <= 1e-3 * EPS_ON + noise {
                if mag(iabs(g)) == Mag::On && site.holds(p) {
                    let beside = |s: f64| side(surf.signed_dist(edge.eval(t + s)));
                    let across = (0..20).any(|k| {
                        let s = h * 0.5_f64.powi(k);
                        matches!(
                            (beside(s), beside(-s)),
                            (Side::Pos, Side::Neg) | (Side::Neg, Side::Pos)
                        )
                    });
                    if across {
                        return Ok(hit(p, crosses(edge, surf, p)));
                    }
                }
                break;
            }
            t -= m / surf.normal_at(p).dot(edge.slope(t));
            if !t.is_finite() || (t - piece.mid).abs() > h {
                break;
            }
        }
        if sway <= 0.25 * EPS_ON {
            if mag(iabs(gap)) == Mag::On && site.holds(c) {
                return Ok(hit(c, false));
            }
            return Err(Unsure::at("edge near a face", c));
        }
        for way in [1.0, -1.0] {
            stack.push(Piece {
                mid: piece.mid + way * 0.5 * h,
                half: 0.5 * h,
                stock: piece.stock.clone(),
            });
        }
    }
    Ok(None)
}

/// Whether the edge, on the carrier in the end `(t, way)` of the piece
/// `span`, certainly has no other point of the piece on it: the distance to
/// the carrier is monotone over the piece, or starts level and is bent one
/// way all along.
///
/// The end is on the carrier within `EPS_ON`, so the curve may meet the
/// carrier again so close by that all between is within `EPS_ON` of it: the
/// same meeting at the tolerance.
fn leaves_carrier(edge: &Edge, carrier: &Quad, span: (f64, f64), (t, way): (f64, f64)) -> bool {
    let away = |x: Iv| x.lo() > 0.0 || x.hi() < 0.0;
    let over = carrier.dist(&edge.jets::<3>(Iv::new(span.0, span.1)));
    if away(over.c[1]) {
        return true;
    }
    if !away(over.c[2]) {
        return false;
    }
    let first = carrier.dist(&edge.jets::<2>(Iv::pt(t))).c[1] * Iv::pt(way);
    let level = ANGLE_TIE * edge.slope(t).norm();
    if over.c[2].lo() > 0.0 {
        first.lo() >= -level
    } else {
        first.hi() <= level
    }
}

/// Planes tried around the shared vertices: a point, the sense in which the
/// edge leaves it, and the normal, toward the edge. The normals are the
/// difference of the directions in which edge and face leave, and those of
/// the planes of the face's conic edges there.
fn planes(scene: &Scene<'_>, e: usize, f: usize, shared: &[usize]) -> Vec<(Vec3, f64, Vec3)> {
    let edge = &scene.edges[e];
    let mut out = Vec::new();
    let ends = shared
        .iter()
        .flat_map(|&v| edge.leaves(v).map(move |end| (v, end)));
    for (v, (t, way)) in ends {
        let p = scene.points[v];
        let Some(d) = edge.heading(t).map(|d| d * way) else {
            continue;
        };
        let mut add = |n: Vec3| out.push((p, way, if n.dot(d) < 0.0 { n * -1.0 } else { n }));
        lean(scene, f, p)
            .and_then(|l| (d - l).normalized())
            .into_iter()
            .for_each(&mut add);
        for (g, _) in spokes(scene, f, p) {
            scene.edges[g].plane().into_iter().for_each(&mut add);
        }
    }
    out
}
