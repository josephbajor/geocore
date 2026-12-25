//! Inquiries on solids whose edges lie on intersection curves.
//!
//! The solids are the hand-built fixtures of [`crate::ssi::solids`]. What
//! they are is known without the kernel: each is a set of points given by a
//! few inequalities ([`margin`]), and its mass properties come from
//! quadrature. Membership, nearest points, rays and sections are judged by
//! those inequalities, lengths and areas by quadrature and closed forms.

use super::entity::{CurveKind, SurfaceKind};
use super::index::Inquiry;
use super::nearest::PointClass;
use super::section::{Outline, OutlinePiece};
use super::tests_zoo::Random;
use super::{Aperture, Clearance, Crossing, Entity, bounds_in};
use crate::brep::{BrepCurve, EdgeIx, EdgeSpan, FaceIx};
use crate::build;
use crate::ssi::solids::{self, BORES, CUT_CONES, Solid};
use crate::transform::{Transform, transform};
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec3};
use std::sync::OnceLock;

const PI: f64 = core::f64::consts::PI;

/// Largest of the fixture's defining functions at a point in its own
/// coordinates: negative inside, zero on the boundary, each a distance from
/// one surface near it.
pub(super) fn margin(name: &str, p: Vec3) -> f64 {
    let rho = (p.x * p.x + p.y * p.y).sqrt();
    if let Some((_, b)) = BORES.iter().find(|b| b.0 == name) {
        let (s, c) = sincos(b.tilt);
        let (y, z) = (p.y - b.offset, p.z * c - p.x * s);
        let hole = b.radius - (y * y + z * z).sqrt();
        return (rho - b.shaft).max(p.z.abs() - b.half).max(hole);
    }
    if let Some((_, k)) = CUT_CONES.iter().find(|k| k.0 == name) {
        let (s, c) = sincos(k.lean);
        let side = (rho - 2.0 + 0.5 * p.z) / 1.25_f64.sqrt();
        let cut = p.x * c + p.z * s - k.distance;
        return side.max(-p.z).max(p.z - k.height).max(cut);
    }
    let ball = |r: f64, off: f64| {
        let hole = r - ((p.x - off) * (p.x - off) + p.y * p.y).sqrt();
        (p.norm() - 1.5).max(hole)
    };
    let tube = ((rho - 2.0) * (rho - 2.0) + p.z * p.z).sqrt() - 0.6;
    match name {
        "drilled ball" => ball(0.4, 0.7),
        "notched ball" => ball(0.6, 1.2),
        "sliced torus" => {
            let (s, c) = sincos(0.2);
            tube.max(p.z * c - p.x * s - 0.1)
        }
        "parted torus" => {
            let (s, c) = sincos(0.25);
            tube.max(p.x * c + p.z * s - 0.4)
        }
        _ => panic!("no such fixture: {name}"),
    }
}

/// Every fixture in every placement, prepared once for all tests.
fn ready() -> &'static [(Frame, Solid, Inquiry)] {
    static READY: OnceLock<Vec<(Frame, Solid, Inquiry)>> = OnceLock::new();
    READY.get_or_init(|| {
        let mut out = Vec::new();
        for place in solids::placements() {
            for solid in solids::all(&place) {
                let inquiry = Inquiry::new(&solid.brep).unwrap();
                out.push((place, solid, inquiry));
            }
        }
        out
    })
}

fn each(mut check: impl FnMut(&str, &Frame, &Solid, &Inquiry)) {
    for (place, solid, inquiry) in ready() {
        check(solid.name, place, solid, inquiry);
    }
}

#[test]
fn points_are_classified_by_the_defining_inequalities() {
    let mut random = Random::new(41);
    let mut inside = 0;
    each(|name, place, _, solid| {
        for _ in 0..60 {
            let p = random.point(Vec3::new(0.0, 0.0, 0.0), 2.2);
            let m = margin(name, p);
            let found = solid.classify(place.point_at(p.x, p.y, p.z)).unwrap();
            let want = if m < 0.0 {
                PointClass::Inside
            } else {
                PointClass::Outside
            };
            assert_eq!(found, want, "{name} {p:?} {m}");
            inside += usize::from(m < 0.0);
        }
    });
    assert!(inside > 300, "{inside}");
}

/// The nearest point lies on the boundary, and nothing of the boundary is
/// nearer: every point of a ball just smaller has the side of its centre.
#[test]
fn nearest_points_bound_a_ball_clear_of_the_boundary() {
    let mut random = Random::new(7);
    let mut on_curve = 0;
    each(|name, place, solid, inquiry| {
        for _ in 0..25 {
            let p = random.point(Vec3::new(0.0, 0.0, 0.0), 2.6);
            let world = place.point_at(p.x, p.y, p.z);
            let near = inquiry.signed_distance(world).unwrap();
            let foot = place.to_local(near.nearest.point);
            assert!(margin(name, foot).abs() < 1e-12, "{name} {p:?} {foot:?}");
            assert!((foot.dist(p) - near.nearest.distance).abs() < 1e-13);
            assert!(near.nearest.tolerance <= 2e-8);
            let side = margin(name, p) < 0.0;
            assert_eq!(near.value() < 0.0, side, "{name} {p:?}");
            for _ in 0..40 {
                let q = p + random.direction() * (near.nearest.distance * (1.0 - 1e-9));
                assert_eq!(margin(name, q) < 0.0, side, "{name} {p:?} {q:?}");
            }
            if let Entity::Edge(e) = near.nearest.entity {
                let carrier = &solid.brep.curves[solid.brep.edges[e.0].curve.0];
                on_curve += usize::from(matches!(carrier, BrepCurve::Intersection(_)));
            }
        }
    });
    assert!(on_curve > 60, "{on_curve}");
}

/// Every hit lies on the boundary, and between consecutive hits the ray is
/// inside or outside as the inequalities say.
#[test]
fn rays_alternate_as_the_inequalities_say() {
    let mut random = Random::new(23);
    let mut hits = 0;
    each(|name, place, _, solid| {
        for _ in 0..40 {
            let o = random.point(Vec3::new(0.0, 0.0, 0.0), 2.8);
            let d = random.point(Vec3::new(0.0, 0.0, 0.0), 1.2) - o;
            let d = d * (1.0 / d.norm());
            let origin = place.point_at(o.x, o.y, o.z);
            let far = place.point_at(o.x + d.x, o.y + d.y, o.z + d.z);
            let found = solid.ray_cast(origin, far - origin).unwrap();
            let mut inside = margin(name, o) < 0.0;
            let mut last = 0.0;
            for hit in &found {
                let at = o + d * hit.parameter;
                assert!(margin(name, at).abs() < 1e-11, "{name} {o:?} {d:?} {hit:?}");
                let middle = margin(name, o + d * (0.5 * (last + hit.parameter)));
                assert_eq!(middle < 0.0, inside, "{name} {o:?} {d:?}");
                assert_eq!(hit.crossing == Crossing::Enter, !inside);
                assert_eq!(hit.crossing == Crossing::Leave, inside);
                inside = !inside;
                last = hit.parameter;
                hits += 1;
            }
            assert!(!inside);
            for k in 0..200 {
                let t = last + 1e-9 + 0.03 * f64::from(k);
                assert!(margin(name, o + d * t) > 0.0, "{name} missed a hit");
            }
        }
    });
    assert!(hits > 2000, "{hits}");
}

/// A ray through a point of an intersection edge reports that edge once,
/// and enters, leaves or grazes as the inequalities say just beside it.
#[test]
fn rays_through_intersection_edges_name_the_edge() {
    let mut random = Random::new(3);
    each(|name, place, solid, inquiry| {
        for (e, edge) in solid.brep.edges.iter().enumerate() {
            let BrepCurve::Intersection(c) = &solid.brep.curves[edge.curve.0] else {
                continue;
            };
            let range = match edge.span {
                EdgeSpan::Ring => (0.0, c.period().unwrap()),
                EdgeSpan::Bounded { range, .. } => range,
            };
            for _ in 0..4 {
                let p = c.eval(range.0 + random.unit() * (range.1 - range.0));
                let d = random.direction();
                let found = inquiry.ray_cast(p - d * 7.0, d).unwrap();
                let mine: Vec<_> = found
                    .iter()
                    .filter(|h| h.entity == Entity::Edge(EdgeIx(e)))
                    .filter(|h| (h.parameter - 7.0).abs() < 1e-6)
                    .collect();
                assert_eq!(mine.len(), 1, "{name} {found:?}");
                let beside = |s: f64| margin(name, place.to_local(p + d * s)) < 0.0;
                let want = match (beside(-1e-6), beside(1e-6)) {
                    (false, true) => Crossing::Enter,
                    (true, false) => Crossing::Leave,
                    _ => Crossing::Graze,
                };
                assert_eq!(mine[0].crossing, want, "{name}");
                assert_eq!(
                    inquiry.classify(p).unwrap(),
                    PointClass::OnBoundary(Entity::Edge(EdgeIx(e)))
                );
            }
        }
    });
}

/// The box holds every boundary point and each of its sides is reached.
#[test]
fn boxes_are_tight() {
    each(|name, place, solid, inquiry| {
        let found = inquiry.bounds_in(place).unwrap();
        if place.origin().norm() == 0.0 {
            assert_eq!(bounds_in(&solid.brep, place).unwrap(), found);
        }
        // Supporting points: nearest to a far point is the extreme point up
        // to the curvature of the far sphere, so compare heights instead.
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        let mut add = |p: Vec3| {
            for (k, x) in p.to_array().into_iter().enumerate() {
                low[k] = low[k].min(x);
                high[k] = high[k].max(x);
            }
        };
        for e in 0..solid.brep.edges.len() {
            let range = inquiry.edge_info(EdgeIx(e)).unwrap().range;
            for k in 0..=1000 {
                let t = range.0 + (range.1 - range.0) * f64::from(k) / 1000.0;
                let p = inquiry.edge_at(EdgeIx(e), t).unwrap().point;
                add(place.to_local(p));
            }
        }
        // Extremes inside spherical and toroidal faces.
        for p in [
            [1.5, 0.0, 0.0],
            [0.0, 1.5, 0.0],
            [0.0, 0.0, 1.5],
            [2.6, 0.0, 0.0],
            [0.0, 2.6, 0.0],
            [0.0, 2.0, 0.6],
            [-2.0, 0.0, 0.6],
        ] {
            for s in [1.0, -1.0] {
                let p = Vec3::from_array(p) * s;
                if margin(name, p).abs() < 1e-12 {
                    add(p);
                }
            }
        }
        let (min, max) = (found.min.to_array(), found.max.to_array());
        for k in 0..3 {
            let (a, b) = (low[k] - min[k], max[k] - high[k]);
            assert!((-1e-14..4e-5).contains(&a), "{name} {k} low {a:e}");
            assert!((-1e-14..4e-5).contains(&b), "{name} {k} high {b:e}");
        }
    });
}

/// Polygon through `n` points per piece.
fn polygon(outline: &Outline, n: u32) -> Vec<Point2> {
    outline
        .pieces
        .iter()
        .flat_map(|p| (0..n).map(move |k| p.point_at(f64::from(k) / f64::from(n))))
        .collect()
}

fn winding(polygon: &[Point2], p: Point2) -> bool {
    let mut odd = false;
    for (k, a) in polygon.iter().enumerate() {
        let b = polygon[(k + 1) % polygon.len()];
        if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
            odd = !odd;
        }
    }
    odd
}

/// Outlines close, turn the right way, lie on the boundary, and hold
/// exactly the plane's points inside the solid.
#[test]
fn sections_hold_the_points_the_inequalities_say() {
    let mut random = Random::new(17);
    let (mut curved, mut regions) = (0, 0);
    each(|name, place, _, inquiry| {
        for _ in 0..3 {
            let o = random.point(Vec3::new(0.0, 0.0, 0.0), 0.8);
            let n = random.direction();
            let hint = if n.x.abs() < 0.6 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let local = Frame::new(o, n, hint).unwrap();
            let world = |v: Vec3| place.point_at(v.x, v.y, v.z) - place.origin();
            let plane = Frame::new(place.point_at(o.x, o.y, o.z), world(n), world(hint)).unwrap();
            let found = inquiry.section(&plane).unwrap();
            let mut outlines = Vec::new();
            for region in &found.regions {
                regions += 1;
                assert!(region.outer.signed_area() > 0.0);
                assert!(region.holes.iter().all(|h| h.signed_area() < 0.0));
                for outline in core::iter::once(&region.outer).chain(&region.holes) {
                    let count = outline.pieces.len();
                    for (k, piece) in outline.pieces.iter().enumerate() {
                        let next = outline.pieces[(k + 1) % count].point_at(0.0);
                        assert!(piece.point_at(1.0).dist(next) < 1e-10, "{name}");
                        curved += usize::from(matches!(piece, OutlinePiece::Intersection { .. }));
                        for s in [0.2, 0.5, 0.9] {
                            let q = piece.point_at(s);
                            let m = margin(name, local.point_at(q.x, q.y, 0.0));
                            assert!(m.abs() < 1e-11, "{name} {m:e}");
                        }
                    }
                    outlines.push(polygon(outline, 100));
                }
            }
            for _ in 0..200 {
                let q = random.point(Vec3::new(0.0, 0.0, 0.0), 2.6);
                let m = margin(name, local.point_at(q.x, q.y, 0.0));
                if m.abs() < 1e-3 {
                    continue;
                }
                let q = Point2::new(q.x, q.y);
                let inside = outlines.iter().filter(|o| winding(o, q)).count() % 2 == 1;
                assert_eq!(inside, m < 0.0, "{name} {q:?}");
            }
        }
    });
    assert!(curved > 45 && regions > 90, "{curved} {regions}");
}

/// Sections across the axis: discs less strips, segments and discs.
#[test]
fn level_sections_match_closed_forms() {
    let segment = |r: f64, x: f64| {
        // Area of the disc on the side below `x`.
        let x = x.clamp(-r, r);
        0.5 * PI * r * r + x * (r * r - x * x).sqrt() + r * r * atan2(x, (r * r - x * x).sqrt())
    };
    let mut worst = 0.0_f64;
    each(|name, place, _, inquiry| {
        for z in [0.17, 0.31, 0.44, 1.2] {
            let want = if let Some((_, b)) = BORES.iter().find(|b| b.0 == name) {
                if b.tilt != 0.0 {
                    continue;
                }
                // The bore removes a strip `|y − e| < w`.
                let w = (b.radius * b.radius - z * z).max(0.0).sqrt();
                PI - (segment(1.0, b.offset + w) - segment(1.0, b.offset - w))
            } else if let Some((_, k)) = CUT_CONES.iter().find(|k| k.0 == name) {
                let (s, c) = sincos(k.lean);
                segment(2.0 - 0.5 * z, (k.distance - z * s) / c)
            } else if name == "drilled ball" && z < 1.0 {
                PI * (1.5 * 1.5 - z * z) - PI * 0.16
            } else {
                continue;
            };
            let plane = place.with_origin(place.point_at(0.0, 0.0, z));
            let found = inquiry.section(&plane).unwrap();
            worst = worst.max((found.area - want).abs());
        }
    });
    assert!(worst < 2e-12, "{worst:e}");
}

/// Lengths against the chord sum with Richardson extrapolation, tangents
/// and curvatures against central differences of the curve itself.
#[test]
fn intersection_edges_have_their_length_tangent_and_curvature() {
    each(|name, _, solid, inquiry| {
        for (e, edge) in solid.brep.edges.iter().enumerate() {
            let BrepCurve::Intersection(c) = &solid.brep.curves[edge.curve.0] else {
                continue;
            };
            let info = inquiry.edge_info(EdgeIx(e)).unwrap();
            let c = c.prepare();
            let CurveKind::Intersection { surfaces } = info.curve else {
                panic!("{name}: {:?}", info.curve);
            };
            assert!(
                surfaces
                    .iter()
                    .any(|s| !matches!(s, SurfaceKind::Plane { .. }))
            );
            let (a, b) = info.range;
            let chords = |n: u32| -> f64 {
                let at = |k: u32| c.eval(a + (b - a) * f64::from(k) / f64::from(n));
                (0..n).map(|k| at(k).dist(at(k + 1))).sum()
            };
            let (l0, l1, l2) = (chords(100), chords(200), chords(400));
            let (r0, r1) = ((4.0 * l1 - l0) / 3.0, (4.0 * l2 - l1) / 3.0);
            let want = (16.0 * r1 - r0) / 15.0;
            assert!((info.length - want).abs() < 1e-8 * want, "{name}");
            for s in [0.1, 0.45, 0.8] {
                let t = a + (b - a) * s;
                let at = inquiry.edge_at(EdgeIx(e), t).unwrap();
                let h = 1e-4;
                let (p, q, r) = (c.eval(t - h), c.eval(t), c.eval(t + h));
                assert!(at.point.dist(q) < 1e-13);
                let v = (r - p) * (0.5 / h);
                assert!(at.tangent.cross(v).norm() < 1e-6 * v.norm() && at.tangent.dot(v) > 0.0);
                // Circle through three points.
                let k = 2.0 * (q - p).cross(r - p).norm()
                    / ((q - p).norm() * (r - q).norm() * (r - p).norm());
                assert!((at.curvature - k).abs() < 1e-4 * (1.0 + k), "{name} {k}");
            }
            let half = inquiry.edge_at_fraction(EdgeIx(e), 0.5).unwrap();
            let m = half.parameter;
            let part = |n: u32| -> f64 {
                let at = |k: u32| c.eval(a + (m - a) * f64::from(k) / f64::from(n));
                (0..n).map(|k| at(k).dist(at(k + 1))).sum()
            };
            let first = (4.0 * part(400) - part(200)) / 3.0;
            assert!((first - 0.5 * want).abs() < 1e-7, "{name}");
        }
    });
}

/// Face areas add up to the quadrature's, perimeters count every edge
/// twice, and the chart extents hold the boundary and are attained.
#[test]
fn faces_have_their_area_perimeter_and_extent() {
    each(|name, _, solid, inquiry| {
        let (mut area, mut perimeter) = (0.0, 0.0);
        for f in 0..solid.brep.faces.len() {
            let info = inquiry.face_info(FaceIx(f)).unwrap();
            area += info.area;
            perimeter += info.perimeter;
            if matches!(info.surface, SurfaceKind::Plane { .. }) {
                continue;
            }
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for u in solid.brep.faces[f].loops.iter().flat_map(|l| &l.uses) {
                let (a, b) = inquiry.edge_info(u.edge).unwrap().range;
                for k in 0..=300 {
                    let t = a + (b - a) * f64::from(k) / 300.0;
                    let p = inquiry.edge_at(u.edge, t).unwrap().point;
                    let Ok(at) = inquiry.face_at(FaceIx(f), p) else {
                        continue;
                    };
                    let lift = info.u.0 + crate::geom::norm_angle(at.uv[0] - info.u.0 + 1e-9);
                    low = low.min(lift);
                    high = high.max(lift);
                    assert!(lift <= info.u.1 + 2e-9, "{name} {f}: {lift} {:?}", info.u);
                }
            }
            if info.u.1 - info.u.0 < 2.0 * PI - 1e-3 {
                assert!(low - info.u.0 < 5e-4, "{name} {f} {low} {:?}", info.u);
                assert!(info.u.1 - high < 5e-4, "{name} {f} {high} {:?}", info.u);
            }
        }
        assert!((area - solid.mass.area).abs() < 1e-11, "{name} {area}");
        let edges: f64 = (0..solid.brep.edges.len())
            .map(|e| inquiry.edge_info(EdgeIx(e)).unwrap().length)
            .sum();
        assert!((perimeter - 2.0 * edges).abs() < 1e-12 * edges, "{name}");
    });
}

/// The clearance of a ball is the distance of its centre less its radius;
/// between two fixtures it is symmetric and no pair of points is nearer.
#[test]
fn clearances_agree_with_point_distances() {
    let mut random = Random::new(29);
    each(|name, place, _, solid| {
        for _ in 0..3 {
            let p = random.direction() * (2.4 + 1.5 * random.unit());
            let far = margin(name, p);
            if far < 0.3 {
                continue;
            }
            let world = place.point_at(p.x, p.y, p.z);
            let gap = solid.closest_point(world).unwrap().distance;
            let ball = build::sphere(&place.with_origin(world), 0.25).unwrap();
            let found = solid.distance(&Inquiry::new(&ball).unwrap()).unwrap();
            let Clearance::Apart { distance, .. } = found else {
                panic!("{name} {found:?}");
            };
            assert!(
                (distance - (gap - 0.25)).abs() < 1e-11,
                "{name} {distance} {gap}"
            );
        }
    });
}

#[test]
fn fixtures_apart_from_each_other_have_a_certified_gap() {
    let here = solids::placements()[1];
    let there = Frame::new(
        here.point_at(3.4, 1.9, 2.2),
        here.x() * 0.4 + here.y() * 0.7 - here.z() * 0.3,
        here.z(),
    )
    .unwrap();
    let first = &ready()[13..26];
    let second = solids::all(&there);
    let mut random = Random::new(5);
    let mut apart = 0;
    for (i, (_, a, qa)) in first.iter().enumerate() {
        let b = &second[(5 * i + 3) % second.len()];
        let qb = Inquiry::new(&b.brep).unwrap();
        let found = qa.distance(&qb).unwrap();
        let back = qb.distance(qa).unwrap();
        assert!((found.distance() - back.distance()).abs() < 1e-10);
        let Clearance::Apart {
            distance, witness, ..
        } = found
        else {
            continue;
        };
        apart += 1;
        let [x, y] = witness.map(|w| w.point);
        assert!(margin(a.name, here.to_local(x)).abs() < 1e-11);
        assert!(margin(b.name, there.to_local(y)).abs() < 1e-11);
        assert!((x.dist(y) - distance).abs() < 1e-12);
        // Alternating projections from random starts never get below it.
        for _ in 0..12 {
            let mut p = random.point((x + y) * 0.5, 1.5);
            let mut gap = f64::INFINITY;
            for _ in 0..12 {
                let u = qa.closest_point(p).unwrap().point;
                let near = qb.closest_point(u).unwrap();
                (gap, p) = (near.distance, near.point);
            }
            assert!(
                gap >= distance - 1e-9,
                "{} {}: {gap} {distance}",
                a.name,
                b.name
            );
        }
    }
    assert!(apart >= 9, "{apart}");
}

/// Largest differences from OpenCascade in the full comparison (see
/// `scripts/oracle/occt/query_reference.py`): distances, ray parameters,
/// section areas, clearances. OpenCascade's section edges are B-splines, and
/// its iterations stop short, both at about these levels.
const AGREED: [f64; 4] = [5e-8, 1e-12, 5e-7, 1e-7];

/// OpenCascade's points, rays, planes and pairs on the fixtures in the world
/// placement; the pinned file is a sample.
#[test]
fn curved_answers_agree_with_opencascade() {
    let path = std::env::var("GEOCORE_CURVED_REFERENCE");
    let text = path.map_or_else(
        |_| include_str!("curved_reference.tsv").to_owned(),
        |p| std::fs::read_to_string(p).unwrap(),
    );
    // The world placement comes first.
    let ready = ready();
    let mut worst = [(); 4].map(|()| (0.0_f64, String::new()));
    let (mut count, mut refused, mut short) = ([0; 4], Vec::new(), 0);
    for line in text.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let number = |k: usize| -> f64 { fields[k].parse().unwrap() };
        let vector = |k: usize| Vec3::new(number(k), number(k + 1), number(k + 2));
        let solid: usize = fields[1].parse().unwrap();
        let mine = &ready[solid].2;
        let (kind, found) = match fields[0] {
            "point" => {
                let d = mine
                    .signed_distance(vector(2))
                    .map(|d| (d.value() - number(5)).abs());
                (0, d)
            }
            "ray" => {
                let want: Vec<f64> = (8..fields.len()).map(number).collect();
                let hits = mine.ray_cast(vector(2), vector(5));
                (
                    1,
                    hits.map(|hits| {
                        assert_eq!(hits.len(), want.len(), "{line}: {hits:?}");
                        let gaps = hits.iter().zip(&want).map(|(h, w)| (h.parameter - w).abs());
                        gaps.fold(0.0, f64::max)
                    }),
                )
            }
            "plane" => {
                let n = vector(5);
                let hint = if n.x.abs() < 0.6 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let plane = Frame::new(vector(2), n, hint).unwrap();
                (2, mine.section(&plane).map(|s| (s.area - number(8)).abs()))
            }
            "pair" => {
                let other: usize = fields[2].parse().unwrap();
                let origin = Vec3::new(0.0, 0.0, 0.0);
                let turn = Transform::rotation(origin, vector(6), number(9));
                let there = turn
                    .unwrap()
                    .then(&Transform::translation(vector(3)).unwrap())
                    .unwrap();
                let moved = transform(&ready[other].1.brep, &there).unwrap();
                let found = mine.distance(&Inquiry::new(&moved).unwrap());
                let turn = Transform::rotation(origin, vector(6), -number(9)).unwrap();
                // Defining functions of both solids at a point.
                let margins = |p: Vec3| {
                    let local = turn.point(p - vector(3));
                    [
                        margin(ready[solid].1.name, p),
                        margin(ready[other].1.name, local),
                    ]
                };
                (
                    3,
                    found.map(|f| match f {
                        Clearance::Apart {
                            distance, witness, ..
                        } if fields[10] != "overlap" => {
                            let [x, y] = witness.map(|w| w.point);
                            assert!(margins(x)[0].abs().max(margins(y)[1].abs()) < 1e-11);
                            assert!((x.dist(y) - distance).abs() < 1e-13);
                            let gap = distance - number(10);
                            // The boundary points above come nearer than its
                            // local search found.
                            if gap < -1e-6 {
                                println!("short of the minimum by {:e}: {line}", -gap);
                                short += 1;
                                return 0.0;
                            }
                            gap.abs()
                        }
                        Clearance::Interfering { at } if fields[10] == "overlap" => {
                            assert!(margins(at).iter().all(|m| *m < 1e-11), "{line}: {at:?}");
                            0.0
                        }
                        _ => panic!("{line}: {f:?}"),
                    }),
                )
            }
            _ => panic!("{line}"),
        };
        count[kind] += 1;
        match found {
            Ok(gap) if gap > worst[kind].0 => worst[kind] = (gap, line.to_owned()),
            Ok(_) => {}
            Err(why) => refused.push(format!("{why:?} at {line}")),
        }
    }
    println!("{count:?}, {} refused, {short} short", refused.len());
    for w in &worst {
        println!("{:.2e} {}", w.0, w.1);
    }
    assert!(refused.is_empty(), "{refused:#?}");
    assert!(count.iter().all(|n| *n >= 26));
    for (w, agreed) in worst.iter().zip(AGREED) {
        assert!(w.0 <= agreed, "{w:?}");
    }
}

/// Beside an intersection edge an aperture picks the edge, with the depth
/// and offset of its point nearest to the ray.
#[test]
fn intersection_edges_are_picked_within_the_aperture() {
    let mut picked = 0;
    for (_, solid, inquiry) in &ready()[26..] {
        for (e, edge) in solid.brep.edges.iter().enumerate() {
            let BrepCurve::Intersection(c) = &solid.brep.curves[edge.curve.0] else {
                continue;
            };
            let (a, b) = inquiry.edge_info(EdgeIx(e)).unwrap().range;
            for s in [0.21, 0.57, 0.83] {
                let t = a + s * (b - a);
                let p = c.eval(t);
                // From outside, along the sum of the two outward normals.
                let out = solid
                    .brep
                    .faces
                    .iter()
                    .enumerate()
                    .filter(|(_, f)| f.loops.iter().flat_map(|l| &l.uses).any(|u| u.edge.0 == e))
                    .fold(Vec3::new(0.0, 0.0, 0.0), |sum, (f, _)| {
                        sum + inquiry.face_at(FaceIx(f), p).unwrap().normal
                    });
                let out = out.normalized().unwrap();
                // Aside by 1e-3, square to the edge.
                let aside = c.tangent(t).cross(out).normalized().unwrap() * 1e-3;
                let from = p + out * 0.2 + aside;
                let found = inquiry.pick(from, -out, Aperture::radius(2e-3)).unwrap();
                let found = found.expect("something is in front");
                assert_eq!(found.entity, Entity::Edge(EdgeIx(e)), "{}", solid.name);
                assert!((found.offset - 1e-3).abs() < 1e-7, "{found:?}");
                assert!((found.depth - 0.2).abs() < 1e-5, "{found:?}");
                picked += 1;
            }
        }
    }
    assert!(picked >= 60, "{picked}");
}
