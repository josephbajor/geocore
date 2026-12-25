//! Contacts of first order: faces that run on smoothly into each other on
//! carriers whose intersection is not available, with no plane between the
//! faces, and edges that leave a shared vertex in one direction. Clearances
//! are closed forms or distances of centre lines.

use core::f64::consts::{PI, TAU};

use super::random::Lcg;
use super::sections::drilled;
use super::*;
use crate::brep::{
    BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepVertex, CurveIx, EdgeSpan, EdgeUse, SurfaceIx,
};
use crate::build::{BuildError, sweep_profile};
use crate::ssi::query::param_of;
use kcore::math::{atan2, sincos};
use kgeom::curve::{Circle, Line};
use kgeom::surface::Plane;
use ktopo::entity::Sense;

fn disc(r: f64) -> Profile {
    profile(circle(0.0, 0.0, r), vec![])
}

/// A rod of radius `r` runs straight for 5 and turns about `(2, 5)` in the
/// `(x, z)` plane until its end comes back over the straight part. The tube
/// wall is a torus that leaves the cylinder smoothly and passes the plane of
/// their common circle again. Its end nearest to the cylinder is at
/// `x = 2 - (2 + r) cos(angle)`.
#[test]
fn a_bent_rod_that_comes_back_over_itself_is_decided() {
    let mut rng = Lcg::new(77);
    for i in 0..12 {
        let r = rng.within(0.2, 0.5);
        let size = rng.size();
        let gap = if i % 2 == 0 { size } else { -size };
        let cos: f64 = (2.0 - r - gap) / (2.0 + r);
        let angle = TAU - atan2((1.0 - cos * cos).sqrt(), cos);
        let path = [
            PathPiece::Line { length: 5.0 },
            PathPiece::Arc {
                radius: 2.0,
                angle,
                toward: Vec2::new(1.0, 0.0),
            },
        ];
        let frame = [Frame::world(), tilted()][i / 2 % 2];
        let place = Transform::placement(&frame).unwrap().inverse().unwrap();
        match sweep_profile(&frame, &disc(r), &path) {
            Ok(rod) => {
                assert!(gap > 0.0, "{i} {gap:e}: accepted");
                check(&rod).unwrap();
            }
            Err(BuildError::NotEmbedded { at, .. }) => {
                assert!(gap < 0.0, "{i} {gap:e}: refused");
                let p = place.point(Vec3::from_array(at));
                let axis = (p.x * p.x + p.y * p.y).sqrt();
                let (x, z) = (p.x - 2.0, p.z - 5.0);
                let ring = (x * x + z * z).sqrt() - 2.0;
                let tube = (ring * ring + p.y * p.y).sqrt();
                assert!(axis < r + 1e-7 && tube < r + 1e-7, "{i} {gap:e}: {p:?}");
            }
            Err(e) => panic!("{i} {gap:e}: {e:?}"),
        }
    }
}

/// Two turns in different planes, one after the other: two tori in general
/// position that run on smoothly into each other, each past the plane of
/// the common circle.
#[test]
fn two_bends_in_different_planes_are_certified() {
    let mut rng = Lcg::new(78);
    let mut clear = 0;
    for i in 0..12 {
        let radii = [rng.within(1.0, 2.0), rng.within(1.0, 2.0)];
        let angles = [
            rng.within(1.1 * PI, 1.7 * PI),
            rng.within(1.1 * PI, 1.7 * PI),
        ];
        let r = rng.within(0.2, 0.4);
        // Centre line: a circle in the `(x, z)` plane, then one in the plane
        // of the tangent and `y`.
        let on = |k: usize, a: f64| {
            let (s, c) = sincos(a);
            if k == 0 {
                return v3(radii[0] * (1.0 - c), 0.0, radii[0] * s);
            }
            let (t, n) = sincos(angles[0]);
            let end = v3(radii[0] * (1.0 - n), 0.0, radii[0] * t);
            end + v3(t, 0.0, n) * (radii[1] * s) + v3(0.0, radii[1] * (1.0 - c), 0.0)
        };
        // Least distance of places at least half a turn apart on the way.
        let count = 400;
        let line = |k: usize| -> Vec<Vec3> {
            (0..=count)
                .map(|j| on(k, angles[k] * j as f64 / count as f64))
                .collect()
        };
        let (a, b) = (line(0), line(1));
        let mut least = f64::INFINITY;
        for (j, p) in a.iter().enumerate() {
            for (l, q) in b.iter().enumerate() {
                let way = angles[0] * (1.0 - j as f64 / count as f64)
                    + angles[1] * l as f64 / count as f64;
                if way > 0.5 * PI {
                    least = least.min((*p - *q).norm());
                }
            }
        }
        // Between, only the ends of the rod decide.
        let sure = 0.02;
        if (least - 2.0 * r).abs() < sure {
            continue;
        }
        let path = [0, 1].map(|k| PathPiece::Arc {
            radius: radii[k],
            angle: angles[k],
            toward: [Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)][k],
        });
        assert!(least > 2.0 * r, "{i}: the bends keep apart");
        let rod = sweep_profile(&Frame::world(), &disc(r), &path).unwrap();
        check(&rod).unwrap();
        clear += 1;
    }
    assert!(clear > 5, "{clear}");
}

/// A shaft of radius 1 with a groove along `x` whose section lies between
/// the line `z = r` and the circle `y² + z² = r²` that touch at `y = 0`, up
/// to `y = w`. The solid fills the round side.
fn cusped(r: f64, w: f64) -> Brep {
    let mut out = drilled(&Frame::world(), 2.0, r, 0.0, 0.0);
    let low = f64::sqrt(r * r - w * w);
    let front = f64::sqrt(1.0 - w * w);
    // `a` where the outlines touch, `b` on the circle, `c` on the line.
    let spots = [
        v3(1.0, 0.0, r),
        v3(front, w, low),
        v3(front, w, r),
        v3(-1.0, 0.0, r),
        v3(-front, w, low),
        v3(-front, w, r),
    ];
    let vertices = spots.map(|point| {
        out.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(out.vertices.len() - 1)
    });
    let rings = [0, 1].map(|e: usize| out.curves[out.edges[e].curve.0]);
    let mut bounded = |curve: BrepCurve, params: [f64; 2], ends: [usize; 2]| -> EdgeIx {
        let ([mut s, mut t], [mut i, mut j]) = (params, ends);
        if s > t {
            (s, t, i, j) = (t, s, j, i);
        }
        if let (Some(p), true) = (curve.period(), t - s > 0.5 * curve.period().unwrap_or(TAU)) {
            (s, t, i, j) = (t, s + p, j, i);
        }
        out.curves.push(curve);
        out.edges.push(BrepEdge {
            curve: CurveIx(out.curves.len() - 1),
            span: EdgeSpan::Bounded {
                range: (s, t),
                vertices: [vertices[i], vertices[j]],
            },
            sources: Vec::new(),
        });
        EdgeIx(out.edges.len() - 1)
    };
    let line = |i: usize, j: usize| {
        let d = spots[j] - spots[i];
        let line = Line::new(spots[i], d).unwrap();
        (BrepCurve::Line(line), [0.0, d.norm()], [i, j])
    };
    let rim = Circle::new(Frame::world().with_origin(v3(0.0, 0.0, r)), 1.0).unwrap();
    let mut edges = Vec::new();
    for first in [0, 3] {
        let ring = rings
            .into_iter()
            .find(|c| c.eval(0.0).x * spots[first].x > 0.0)
            .unwrap();
        let BrepCurve::Intersection(curve) = ring else {
            panic!("a bore without intersection curves");
        };
        let at = |i: usize| param_of(&curve, spots[i]).unwrap();
        let angle = |i: usize| atan2(spots[i].y, spots[i].x).rem_euclid(TAU);
        let [a, b, c] = [first, first + 1, first + 2];
        edges.push((a, b, ring, [at(a), at(b)]));
        let (l, range, _) = line(b, c);
        edges.push((b, c, l, range));
        edges.push((c, a, BrepCurve::Circle(rim), [angle(c), angle(a)]));
    }
    for i in 0..3 {
        let (l, range, _) = line(i, i + 3);
        edges.push((i, i + 3, l, range));
    }
    let made: Vec<([usize; 2], EdgeIx)> = edges
        .into_iter()
        .map(|(i, j, curve, params)| ([i, j], bounded(curve, params, [i, j])))
        .collect();
    let around = |way: [usize; 4], count: usize, out: &Brep| BrepLoop {
        uses: (0..count)
            .map(|k| {
                let (i, j) = (way[k], way[(k + 1) % count]);
                let edge = made
                    .iter()
                    .find(|(e, _)| *e == [i, j] || *e == [j, i])
                    .unwrap()
                    .1;
                let EdgeSpan::Bounded { vertices: v, .. } = out.edges[edge.0].span else {
                    panic!("ring");
                };
                let sense = if v[0] == vertices[i] {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                EdgeUse { edge, sense }
            })
            .collect(),
    };
    // Seen from outside the groove runs `a, b, c` counter-clockwise at
    // `x > 0` and clockwise at `x < 0`; the side lies around it.
    let side = [around([0, 2, 1, 0], 3, &out), around([3, 4, 5, 3], 3, &out)];
    let bar = around([0, 1, 4, 3], 4, &out);
    let flat = around([2, 0, 3, 5], 4, &out);
    let end = around([1, 2, 5, 4], 4, &out);
    out.faces[0].loops.truncate(2);
    out.faces[0].loops.extend(side);
    out.faces[3].sense = Sense::Forward;
    out.faces[3].loops = vec![bar];
    let x = v3(1.0, 0.0, 0.0);
    for (o, n, l) in [
        (v3(0.0, 0.0, r), v3(0.0, 0.0, -1.0), flat),
        (v3(0.0, w, 0.0), v3(0.0, -1.0, 0.0), end),
    ] {
        out.surfaces
            .push(BrepSurface::Plane(Plane::new(Frame::new(o, n, x).unwrap())));
        out.faces.push(BrepFace {
            surface: SurfaceIx(out.surfaces.len() - 1),
            sense: Sense::Forward,
            loops: vec![l],
            sources: Vec::new(),
        });
        out.solids[0].outer.faces.push(FaceIx(out.faces.len() - 1));
    }
    // The two rings of the bore are in no face any more.
    out.edges.drain(..2);
    for u in out
        .faces
        .iter_mut()
        .flat_map(|f| &mut f.loops)
        .flat_map(|l| &mut l.uses)
    {
        u.edge.0 -= 2;
    }
    out
}

/// On the shaft an arc of a circle and the curve of the round side leave
/// their common vertex in one direction.
#[test]
fn a_groove_that_ends_in_a_cusp_is_certified() {
    for (r, w) in [(0.4, 0.25), (0.4, 0.05), (0.7, 0.3)] {
        for place in placements() {
            let cut = transform(&cusped(r, w), &place).unwrap();
            assert_eq!(check(&cut), Ok(()), "{r} {w}");
        }
    }
}
