//! Section oracles.
//!
//! Expected areas, perimeters and centroids are closed forms of the cut
//! (parallelograms and triangles of a block, discs, ellipses of tilted
//! cylinder and cone cuts, rectangles along an axis, annuli of tori and
//! hollow bodies); ellipse perimeters come from the arithmetic–geometric
//! mean, independent of the quadrature under test. Planes through vertices
//! and edges are compared with the Boolean of the solid and a block. Every
//! outline must close up, lie in the plane, and run counter-clockwise (holes clockwise).

use super::section::{OutlinePiece, Section, section};
use super::tests_zoo::{Random, zoo};
use super::{CurveKind, Inquiry, QueryError, SurfaceKind};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, FaceIx};
use crate::build::{self, Profile, ProfileSegment};
use crate::measure::tests::frames;
use kcore::math::sincos;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

const PI: f64 = core::f64::consts::PI;

/// Perimeter of an ellipse by the arithmetic–geometric mean.
fn ellipse_perimeter(a: f64, b: f64) -> f64 {
    let (mut an, mut bn) = (a, b);
    let mut sum = 0.5 * (a * a - b * b);
    let mut power = 1.0;
    for _ in 0..40 {
        if (an - bn).abs() <= 1e-16 * an {
            break;
        }
        let c = 0.5 * (an - bn);
        (an, bn) = (0.5 * (an + bn), (an * bn).sqrt());
        power *= 2.0;
        sum += power * 0.5 * c * c;
    }
    2.0 * PI * (a * a - sum) / an
}

/// Plane frame at local point `o` of `base` with local normal `n`.
fn plane(base: &Frame, o: [f64; 3], n: [f64; 3]) -> Frame {
    let dir = |v: [f64; 3]| base.x() * v[0] + base.y() * v[1] + base.z() * v[2];
    let hint = if n[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    Frame::new(base.point_at(o[0], o[1], o[2]), dir(n), dir(hint)).unwrap()
}

/// The point `p` in the plane's `(x, y)` coordinates.
fn chart(cut: &Frame, p: Point3) -> Point2 {
    let l = cut.to_local(p);
    Point2::new(l.x, l.y)
}

/// Check the outlines and compare the totals with closed forms.
fn expect_section(
    what: &str,
    found: &Section,
    regions: usize,
    holes: usize,
    area: f64,
    perimeter: f64,
    centroid: Point2,
) {
    assert_eq!(found.regions.len(), regions, "{what}: regions");
    assert_eq!(
        found.regions.iter().map(|r| r.holes.len()).sum::<usize>(),
        holes,
        "{what}: holes"
    );
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
    assert!(
        close(found.area, area),
        "{what}: area {} vs {area}",
        found.area
    );
    assert!(
        close(found.perimeter, perimeter),
        "{what}: perimeter {} vs {perimeter}",
        found.perimeter
    );
    let at = found.centroid.expect("non-empty");
    assert!(
        at.dist(centroid) <= 1e-12 * (1.0 + area.sqrt()),
        "{what}: centroid {at:?} vs {centroid:?}"
    );
    for region in &found.regions {
        assert!(region.outer.signed_area() > 0.0, "{what}: outer runs ccw");
        assert!(region.holes.iter().all(|h| h.signed_area() < 0.0));
        for outline in core::iter::once(&region.outer).chain(&region.holes) {
            let n = outline.pieces.len();
            for (k, piece) in outline.pieces.iter().enumerate() {
                let next = &outline.pieces[(k + 1) % n];
                let gap = piece.point_at(1.0).dist(next.point_at(0.0));
                assert!(gap <= 1e-9, "{what}: outline open by {gap}");
            }
        }
    }
}

#[test]
fn block_sections_are_parallelograms_and_triangles() {
    for base in frames() {
        let (a, b, c) = (2.0, 3.0, 4.0);
        let block = build::block(&base, [a, b, c]).unwrap();
        // A plane crossing only the four side faces: a parallelogram of
        // area ab/|n_z| centred on the axis.
        let n: [f64; 3] = [0.3, -0.2, 0.9];
        let length = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let n = n.map(|v| v / length);
        let cut = plane(&base, [0.0, 0.0, 0.5], n);
        let found = section(&block, &cut).unwrap();
        let slope = |m: f64| (1.0 + (m / n[2]) * (m / n[2])).sqrt();
        expect_section(
            "block parallelogram",
            &found,
            1,
            0,
            a * b / n[2],
            2.0 * b * slope(n[1]) + 2.0 * a * slope(n[0]),
            chart(&cut, base.point_at(0.0, 0.0, 0.5)),
        );
        assert_eq!(found.regions[0].outer.pieces.len(), 4);

        // A plane cutting off one corner through points at distances
        // `p, q, s` along its three edges: a triangle.
        let corner = [0.5 * a, 0.5 * b, 0.5 * c];
        let (p, q, s) = (0.7, 1.1, 0.9);
        let tips = [
            [corner[0] - p, corner[1], corner[2]],
            [corner[0], corner[1] - q, corner[2]],
            [corner[0], corner[1], corner[2] - s],
        ];
        let normal = [1.0 / p, 1.0 / q, 1.0 / s];
        let cut = plane(&base, tips[0], normal);
        let found = section(&block, &cut).unwrap();
        let points = tips.map(|t| base.point_at(t[0], t[1], t[2]));
        let area = 0.5 * (points[1] - points[0]).cross(points[2] - points[0]).norm();
        let perimeter =
            points[0].dist(points[1]) + points[1].dist(points[2]) + points[2].dist(points[0]);
        let mean = (points[0] + points[1] + points[2]) * (1.0 / 3.0);
        expect_section(
            "block corner",
            &found,
            1,
            0,
            area,
            perimeter,
            chart(&cut, mean),
        );
        assert_eq!(found.regions[0].outer.pieces.len(), 3);
    }
}

#[test]
fn cylinder_cone_and_sphere_sections_match_conic_closed_forms() {
    for base in frames() {
        let (r, h) = (1.1, 4.0);
        let cylinder = build::cylinder(&base, r, h).unwrap();
        for degrees in [0.0_f64, 25.0, 50.0] {
            let (sn, cs) = sincos(degrees.to_radians());
            let cut = plane(&base, [0.0, 0.0, 2.0], [sn, 0.0, cs]);
            let found = section(&cylinder, &cut).unwrap();
            expect_section(
                &format!("cylinder at {degrees}°"),
                &found,
                1,
                0,
                PI * r * r / cs,
                ellipse_perimeter(r / cs, r),
                chart(&cut, base.point_at(0.0, 0.0, 2.0)),
            );
            let piece = found.regions[0].outer.pieces[0].clone();
            match piece {
                OutlinePiece::Arc { radius, sweep, .. } if degrees == 0.0 => {
                    assert!((radius - r).abs() < 1e-14 && (sweep - 2.0 * PI).abs() < 1e-14);
                }
                OutlinePiece::EllipseArc {
                    major_radius,
                    minor_radius,
                    ..
                } => {
                    assert!((major_radius - r / cs).abs() < 1e-12);
                    assert!((minor_radius - r).abs() < 1e-12);
                }
                other => panic!("cylinder at {degrees}°: {other:?}"),
            }
        }
        // Along the axis at offset `e`: a rectangle.
        let e = 0.4;
        let cut = plane(&base, [0.0, e, 0.0], [0.0, 1.0, 0.0]);
        let width = 2.0 * (r * r - e * e).sqrt();
        let found = section(&cylinder, &cut).unwrap();
        expect_section(
            "cylinder along its axis",
            &found,
            1,
            0,
            width * h,
            2.0 * (width + h),
            chart(&cut, base.point_at(0.0, e, 0.5 * h)),
        );

        // Widening frustum `ρ = rb + k z`: a disc across, an ellipse when
        // tilted (semi-axes from the two cuts of the tilt plane).
        let (rb, rt, h) = (0.8, 1.6, 3.0);
        let k = (rt - rb) / h;
        let cone = build::cone(&base, rb, rt, h).unwrap();
        let rho = rb + k * 1.2;
        let cut = plane(&base, [0.0, 0.0, 1.2], [0.0, 0.0, 1.0]);
        expect_section(
            "frustum across",
            &section(&cone, &cut).unwrap(),
            1,
            0,
            PI * rho * rho,
            2.0 * PI * rho,
            Point2::new(0.0, 0.0),
        );
        let zc = 1.5;
        let (sn, cs) = sincos(25.0_f64.to_radians());
        let t = sn / cs;
        let reach = rb + k * zc;
        let (x1, x2) = (reach / (1.0 + k * t), -reach / (1.0 - k * t));
        let xc = 0.5 * (x1 + x2);
        let centre = base.point_at(xc, 0.0, zc - xc * t);
        let semi_tilt = 0.5 * (x1 - x2) / cs;
        let rho_c = rb + k * (zc - xc * t);
        let semi_cross = (rho_c * rho_c - xc * xc).sqrt();
        let cut = plane(&base, [0.0, 0.0, zc], [sn, 0.0, cs]);
        expect_section(
            "frustum tilted",
            &section(&cone, &cut).unwrap(),
            1,
            0,
            PI * semi_tilt * semi_cross,
            ellipse_perimeter(semi_tilt, semi_cross),
            chart(&cut, centre),
        );

        // Sphere at distance `d` from its centre.
        let r = 1.3;
        let ball = build::sphere(&base, r).unwrap();
        let d = 0.5;
        let n = [0.36, 0.48, 0.8];
        let cut = plane(&base, n.map(|c| c * d), n);
        let w = (r * r - d * d).sqrt();
        expect_section(
            "sphere",
            &section(&ball, &cut).unwrap(),
            1,
            0,
            PI * w * w,
            2.0 * PI * w,
            Point2::new(0.0, 0.0),
        );
    }
}

#[test]
fn tori_hollow_bodies_and_several_solids_give_holes_and_regions() {
    let base = frames()[1];
    let (major, minor) = (2.0, 0.6);
    let torus = build::torus(&base, major, minor).unwrap();
    // Across the axis at height `t`: one annulus.
    let t = 0.25;
    let w = (minor * minor - t * t).sqrt();
    let cut = plane(&base, [0.0, 0.0, t], [0.0, 0.0, 1.0]);
    expect_section(
        "torus across",
        &section(&torus, &cut).unwrap(),
        1,
        1,
        4.0 * PI * major * w,
        2.0 * PI * 2.0 * major,
        Point2::new(0.0, 0.0),
    );
    // Through the axis: two discs.
    let cut = plane(&base, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let found = section(&torus, &cut).unwrap();
    expect_section(
        "torus through its axis",
        &found,
        2,
        0,
        2.0 * PI * minor * minor,
        4.0 * PI * minor,
        Point2::new(0.0, 0.0),
    );
    for region in &found.regions {
        assert!((region.area - PI * minor * minor).abs() < 1e-12);
        assert!((region.centroid.norm() - major).abs() < 1e-12);
    }

    // A tube: an annulus profile extruded.
    let ring = |radius: f64| {
        vec![ProfileSegment::Circle {
            center: Point2::new(0.0, 0.0),
            radius,
        }]
    };
    let tube = build::extrude_profile(
        &base,
        &Profile {
            outer: ring(1.5),
            holes: vec![ring(0.7)],
        },
        3.0,
    )
    .unwrap();
    let cut = plane(&base, [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    expect_section(
        "tube",
        &section(&tube, &cut).unwrap(),
        1,
        1,
        PI * (1.5 * 1.5 - 0.7 * 0.7),
        2.0 * PI * (1.5 + 0.7),
        Point2::new(0.0, 0.0),
    );
    // A hollow ball through its centre.
    let hollow = boolean(
        &build::sphere(&base, 1.5).unwrap(),
        &build::sphere(&base, 0.8).unwrap(),
        BoolOp::Subtract,
    )
    .unwrap();
    let cut = plane(&base, [0.0; 3], [1.0, 2.0, 2.0]);
    expect_section(
        "hollow ball",
        &section(&hollow, &cut).unwrap(),
        1,
        1,
        PI * (1.5 * 1.5 - 0.8 * 0.8),
        2.0 * PI * (1.5 + 0.8),
        Point2::new(0.0, 0.0),
    );

    // Two disjoint blocks in one form: two rectangles.
    let mut pair = build::block(&base, [1.0, 2.0, 3.0]).unwrap();
    pair.append(
        &build::block(
            &base.with_origin(base.point_at(3.0, 0.0, 0.0)),
            [1.0, 1.0, 3.0],
        )
        .unwrap(),
    );
    let cut = plane(&base, [0.0, 0.0, 0.2], [0.0, 0.0, 1.0]);
    let found = section(&pair, &cut).unwrap();
    expect_section(
        "two blocks",
        &found,
        2,
        0,
        3.0,
        6.0 + 4.0,
        chart(&cut, base.point_at(1.0, 0.0, 0.2)),
    );
}

#[test]
fn misses_tangencies_and_coincidences_are_typed() {
    let base = frames()[1];
    let ball = build::sphere(&base, 1.0).unwrap();
    let away = plane(&base, [0.0, 0.0, 1.5], [0.0, 0.0, 1.0]);
    let empty = section(&ball, &away).unwrap();
    assert!(empty.is_empty() && empty.area == 0.0 && empty.centroid.is_none());
    let touching = plane(&base, [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    assert!(matches!(
        section(&ball, &touching),
        Err(QueryError::Tangent { .. })
    ));
    let block = build::block(&base, [2.0, 2.0, 2.0]).unwrap();
    let on_top = plane(&base, [0.3, 0.0, 1.0], [0.0, 0.0, -1.0]);
    assert!(matches!(
        section(&block, &on_top),
        Err(QueryError::Coincident { .. })
    ));
    // A cylinder touched along a ruling by a plane parallel to its axis.
    let cylinder = build::cylinder(&base, 1.0, 2.0).unwrap();
    let ruling = plane(&base, [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert!(matches!(
        section(&cylinder, &ruling),
        Err(QueryError::Tangent { .. })
    ));
    assert_eq!(section(&Brep::default(), &away), Err(QueryError::Empty));
    let nan = away.with_origin(Point3::new(0.0, f64::NAN, 0.0));
    assert_eq!(section(&ball, &nan), Err(QueryError::InvalidFrame));
}

/// An oblique cut of a torus is a quartic. At a tilt below the bitangent
/// one it is an annulus around the axis, whose area is that of the
/// projection onto the equator plane over the tilt's cosine.
#[test]
fn an_oblique_torus_section_matches_its_projection() {
    let (big, small) = (2.0, 0.5);
    for base in frames() {
        let torus = build::torus(&base, big, small).unwrap();
        let angle = 0.2;
        let (sn, cs) = sincos(angle);
        let cut = plane(&base, [0.0; 3], [0.0, sn, cs]);
        let found = section(&torus, &cut).unwrap();
        // On the plane `z = −y tan α`; at longitude `u` the meridian line
        // `z = −ρ k`, `k = sin u tan α`, meets the tube circle at
        // `ρ = (R ± √(r²(1 + k²) − R²k²)) / (1 + k²)`: the projected area is
        // the periodic integral of `(ρ₊² − ρ₋²)/2`.
        let n = 400;
        let projected: f64 = (0..n)
            .map(|i| {
                let (s, _) = sincos(2.0 * PI * f64::from(i) / f64::from(n));
                let k = s * sn / cs;
                let q = 1.0 + k * k;
                2.0 * big * (small * small * q - big * big * k * k).sqrt() / (q * q)
            })
            .sum::<f64>()
            * 2.0
            * PI
            / f64::from(n);
        assert_eq!((found.regions.len(), found.regions[0].holes.len()), (1, 1));
        let area = projected / cs;
        assert!((found.area - area).abs() < 1e-12 * area, "{}", found.area);
        assert!(found.centroid.unwrap().norm() < 1e-12);
        // Through the bitangent plane the two loops meet: refused.
        let steep = plane(
            &base,
            [0.0; 3],
            [0.0, small / big, (1.0 - small * small / (big * big)).sqrt()],
        );
        assert!(matches!(
            section(&torus, &steep),
            Err(QueryError::Tangent { .. })
        ));
    }
}

/// Area of the section as the general Boolean gives it: the solid less
/// everything above the plane, read off the faces left on the plane.
fn area_by_boolean(b: &Brep, cut: &Frame) -> Option<(f64, usize)> {
    let below = Frame::new(cut.point_at(0.0, 0.0, -20.0), cut.z(), cut.x()).unwrap();
    let tool = build::block(&below, [40.0, 40.0, 40.0]).unwrap();
    let kept = boolean(b, &tool, BoolOp::Intersect).ok()?;
    let read = Inquiry::new(&kept).ok()?;
    let (mut area, mut faces) = (0.0, 0);
    for f in 0..kept.faces.len() {
        let info = read.face_info(FaceIx(f)).ok()?;
        if let SurfaceKind::Plane { origin, normal } = info.surface
            && normal.dot(cut.z()) > 1.0 - 1e-12
            && (origin - cut.origin()).dot(cut.z()).abs() < 1e-7
        {
            area += info.area;
            faces += 1;
        }
    }
    Some((area, faces))
}

/// Planes in general position, through one vertex, along an edge, and
/// through three vertices, against the Boolean.
#[test]
fn sections_through_features_agree_with_the_boolean() {
    let base = frames()[1];
    let mut random = Random::new(77);
    let mut both = [0; 4];
    let mut worst = 0.0_f64;
    let mut only_boolean = Vec::new();
    for (name, b) in zoo(&base) {
        let solid = Inquiry::new(&b).unwrap();
        let bounds = solid.bounds_in(&Frame::world()).unwrap();
        for (kind, count) in both.iter_mut().enumerate() {
            for _ in 0..rounds() {
                let points: Vec<Vec3> = b.vertices.iter().map(|v| v.point).collect();
                let mut pick = || points[(random.unit() * points.len() as f64) as usize];
                let (o, n) = match kind {
                    1 | 3 if points.len() < 3 => continue,
                    2 if b.edges.is_empty() => continue,
                    0 => {
                        let o = random.point(bounds.center(), 0.3 * bounds.extents().norm());
                        (o, random.direction())
                    }
                    1 => (pick(), random.direction()),
                    3 => {
                        let (p, q, r) = (pick(), pick(), pick());
                        let Some(n) = (q - p).cross(r - p).normalized() else {
                            continue;
                        };
                        (p, n)
                    }
                    _ => {
                        let e = (random.unit() * b.edges.len() as f64) as usize;
                        let info = solid.edge_info(EdgeIx(e)).unwrap();
                        let at = solid.edge_at_fraction(EdgeIx(e), 0.4).unwrap();
                        let CurveKind::Line { direction, .. } = info.curve else {
                            continue;
                        };
                        let Some(n) = direction.cross(random.direction()).normalized() else {
                            continue;
                        };
                        (at.point, n)
                    }
                };
                let hint = if n.x.abs() < 0.6 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let cut = Frame::new(o, n, hint).unwrap();
                match (solid.section(&cut), area_by_boolean(&b, &cut)) {
                    (Ok(found), Some((area, faces))) => {
                        worst = worst.max((found.area - area).abs());
                        assert!(
                            (found.area - area).abs() < 1e-9 * (1.0 + area),
                            "{name} {kind}: {} {area} {cut:?}",
                            found.area
                        );
                        assert_eq!(found.regions.len(), faces, "{name} {kind} {cut:?}");
                        *count += 1;
                    }
                    (Err(why), Some(_)) => {
                        only_boolean.push(format!("{name} {kind}: {why:?} {o:?} {n:?}"));
                    }
                    _ => {}
                }
            }
        }
    }
    println!("{both:?} {worst:e} {only_boolean:#?}");
    assert!(both.iter().all(|n| *n >= rounds()), "{both:?}");
    // Refused: planes on a face, planes that leave no section face at a
    // touch (nothing to the Boolean), and planes tangent to an edge at the
    // vertex, or within a milliradian of it.
    let typed = ["Tangent", "Coincident", "edge near the section plane"];
    assert!(
        only_boolean
            .iter()
            .all(|w| typed.iter().any(|t| w.contains(t))),
        "{only_boolean:#?}"
    );
}

/// Across the mouth of a notch the two halves of the split edge line up: a
/// point between them lies on the extension of both, not on the boundary.
#[test]
fn a_plane_through_two_edges_in_line_skips_the_gap() {
    for base in frames() {
        let notch = build::block(
            &plane(&base, [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            [1.0, 0.6, 9.0],
        )
        .unwrap();
        let b = build::block(&base, [4.0, 4.0, 2.0]).unwrap();
        let b = boolean(&b, &notch, BoolOp::Subtract).unwrap();
        // The plane contains the split edge at x = 2, z = 1.
        let n = (base.z() * 2.0 - base.x()).normalized().unwrap();
        let cut = Frame::new(base.point_at(0.0, 0.0, 0.0), n, base.y()).unwrap();
        let found = section(&b, &cut).unwrap();
        // The plane has slope 1/2: lengths along x stretch by √5/2.
        let want = (4.0 * 4.0 - 0.5 * 0.6) * 5.0_f64.sqrt() / 2.0;
        assert!((found.area - want).abs() < 1e-12, "{} {want}", found.area);
        assert_eq!(found.regions.len(), 1);
        let q = Inquiry::new(&b).unwrap();
        let mouth = base.point_at(2.0, 0.1, 1.0);
        let near = q.signed_distance(mouth).unwrap().value();
        assert!((near - 0.2).abs() < 1e-14, "{near}");
    }
}

fn rounds() -> usize {
    std::env::var("GEOCORE_SECTION_ROUNDS").map_or(3, |n| n.parse().unwrap())
}
