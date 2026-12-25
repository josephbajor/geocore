//! Solids of the operation-chain campaign that OpenCascade reports as
//! crossing themselves and this check certifies, rebuilt from their recipes
//! and measured without the check: walls thinner than OpenCascade's working
//! tolerance, whose thickness follows from the construction, and a mirrored
//! solid in which no two faces are near each other.

use super::*;
use crate::build::{RevolveAxis, RevolveSweep, revolve_profile, sphere};
use crate::measure::volume;
use crate::tess::{TessOptions, tessellate};

/// Recipe s3018 (whose second step, two conical feet, is refused): a rounded
/// plate, a square hole through it and a round one that ends `2e-7` below
/// its top. Both planes are level, so their distance is the difference of
/// two heights.
#[test]
fn a_membrane_above_a_blind_hole_is_certified() {
    let line = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    let arc = |x: f64, y: f64, cx: f64, cy: f64| ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw: true,
    };
    let (w, r) = (35.75, 1.5);
    let section = vec![
        line(w - r, 0.0),
        arc(w, r, w - r, r),
        line(w, 7.5 - r),
        arc(w - r, 7.5, w - r, 7.5 - r),
        line(r - w, 7.5),
        arc(-w, 7.5 - r, r - w, 7.5 - r),
        line(-w, r),
        arc(r - w, 0.0, r - w, r),
    ];
    let side = Frame::new(v3(-19.875, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0));
    let form = extrude_profile(&side.unwrap(), &profile(section, vec![]), 39.75).unwrap();
    let pocket = Frame::world().with_origin(v3(-2.15, -2.7, 0.375));
    let form = subtract(&form, &block(&pocket, [4.0, 4.0, 14.25]).unwrap());
    let hole = rod(v3(2.85, -1.8, -6.75), v3(0.0, 0.0, 1.0), 1.3, 14.2499998);
    let form = subtract(&form, &hole);
    let mut levels: Vec<f64> = (form.faces.iter())
        .filter_map(|f| match &form.surfaces[f.surface.0] {
            BrepSurface::Plane(p) if p.frame().z().z.abs() == 1.0 => Some(p.frame().origin().z),
            _ => None,
        })
        .collect();
    levels.sort_by(f64::total_cmp);
    let [.., floor, top] = levels[..] else {
        panic!("{levels:?}")
    };
    assert!((top - floor - 2e-7).abs() < 1e-14, "{levels:?}");
    // As the kernel and OpenCascade both measured it.
    assert!((volume(&form).unwrap() - 21079.344007).abs() < 1e-5);
    for place in placements() {
        assert_eq!(check(&transform(&form, &place).unwrap()), Ok(()));
    }
}

/// Recipe s2850: a cup bored from both ends to a tube whose wall is `5e-6`
/// and `4.8e-6` thick, the difference of coaxial radii.
#[test]
fn a_tube_with_a_wall_of_five_microns_is_certified() {
    let line = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    let (r, low, round) = (0.0385, 0.0053, 0.0018);
    let half = profile(
        vec![
            line(r - round, low),
            ProfileSegment::Arc {
                to: Point2::new(r, low + round),
                center: Point2::new(r - round, low + round),
                ccw: true,
            },
            line(r, 0.0815),
            line(0.0, 0.0815),
            line(0.0, low),
        ],
        vec![],
    );
    // The profile's second axis is the axis of the cup.
    let frame = Frame::new(v3(0.0, 0.0, 0.0), v3(0.0, -1.0, 0.0), v3(1.0, 0.0, 0.0)).unwrap();
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    let cup = revolve_profile(&frame, &half, axis, RevolveSweep::Full).unwrap();
    let up = v3(0.0, 0.0, 1.0);
    let at = v3(0.0, 0.0, 0.0071);
    let bored = subtract(&cup, &rod(at, up, 0.038495, 0.019));
    let form = subtract(&bored, &rod(at, -up, 0.0384952, 0.03275));
    let mut radii: Vec<f64> = (form.surfaces.iter())
        .filter_map(|s| match s {
            BrepSurface::Cylinder(c) => {
                let f = c.frame();
                assert!(
                    f.z().cross(up).norm() == 0.0 && f.origin().x == 0.0 && f.origin().y == 0.0
                );
                Some(c.radius())
            }
            _ => None,
        })
        .collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup();
    assert_eq!(radii, [0.038495, 0.0384952, 0.0385]);
    assert_eq!(check(&form), Ok(()));
}

/// Recipes s2189, s3711, s3744 and s3954, which were undecided for their
/// edges: part of a ring with one end moved along its normal, so that the
/// end cuts the torus in no circle. The volumes are OpenCascade's.
#[test]
fn rings_with_an_end_moved_are_certified() {
    let third = 2.0 * core::f64::consts::PI / 3.0;
    for (name, big, small, angle, by, want) in [
        ("s2189", 45.75, 7.5, 1.5 * third, 5.2, 26319.757697090638),
        ("s3711", 0.0335, 0.0065, third, 0.0012, 9.472108043601648e-6),
        (
            "s3744",
            0.05375,
            0.009,
            third,
            0.0061,
            3.0202212440761858e-5,
        ),
        ("s3954", 53.5, 9.25, third, -3.1, 29285.594018319294),
    ] {
        let axis = RevolveAxis {
            origin: Point2::new(0.0, 0.0),
            direction: Vec2::new(0.0, 1.0),
        };
        let disc = profile(circle(big, 0.0, small), vec![]);
        for place in placements() {
            let ring = revolve_profile(&Frame::world(), &disc, axis, RevolveSweep::Angle(angle));
            let ring = transform(&ring.unwrap(), &place).unwrap();
            let is_flat = |f: &usize| {
                let s = &ring.surfaces[ring.faces[*f].surface.0];
                matches!(s, BrepSurface::Plane(_))
            };
            for end in (0..ring.faces.len()).filter(is_flat) {
                let form = crate::offset::offset_faces(&ring, &[(FaceIx(end), by)]);
                let form = form.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert_eq!(check(&form), Ok(()), "{name}");
                let off = volume(&form).unwrap() / want - 1.0;
                assert!(off.abs() < 1e-8, "{name}: {off:e}");
            }
        }
    }
}

/// Recipe s2457: a block with a round pocket across an edge and two hexagonal
/// bosses, united with its image in the plane of a flat of one boss.
#[test]
fn a_boss_united_with_its_image_along_a_flat_is_certified() {
    let block_z = v3(
        -0.4481427289175863,
        -0.8854667087718954,
        0.12295040534689625,
    );
    let block_x = v3(-0.89305107312918, 0.43722442002265893, -0.10627599596649022);
    let at = v3(8.854679757512326, -15.890567056140032, -17.16270875054121);
    let place = Frame::new(at, block_z, block_x).unwrap();
    let body = block(&place, [55.25, 30.0, 18.5]).unwrap();
    let ball = v3(2.4750744051084723, -12.567341280270675, -33.1558887342148);
    let body = subtract(&body, &sphere(&place.with_origin(ball), 4.8).unwrap());
    let foot = v3(-15.195444098233892, -1.886810354992119, -17.390668787217443);
    let across = v3(
        0.04034693670055578,
        -0.15742780628757072,
        -0.9867059392272677,
    );
    let w = 1.7320508075688772;
    let hexagon = [
        (2.0, 0.0),
        (1.0, w),
        (-1.0, w),
        (-2.0, 0.0),
        (-1.0, -w),
        (1.0, -w),
    ];
    let boss = |k: f64| {
        let o = foot + block_z * (7.7 * k);
        let f = Frame::new(o, block_x, across).unwrap();
        extrude_profile(&f, &profile(polygon(&hexagon), vec![]), 16.5).unwrap()
    };
    let body = unite(&unite(&body, &boss(0.0)), &boss(1.0));
    let flat = v3(
        -14.459585059406622,
        -0.19570922070083108,
        -16.616919196862188,
    );
    let mirror = Transform::reflection(flat, -block_z).unwrap();
    let form = unite(&body, &transform(&body, &mirror).unwrap());
    // As the kernel and OpenCascade both measured it.
    assert_eq!(form.faces.len(), 37);
    assert!((volume(&form).unwrap() - 42422.4264982).abs() < 1e-5);
    let (pair, gap) = nearest_strangers(&form);
    assert!(gap > 1.0, "{pair:?} {gap}");
    assert_eq!(check(&form), Ok(()));
}

/// The two faces without a common vertex or ring that come nearest to each
/// other, and a lower bound of their distance: that of their triangles less
/// the distance of either mesh from its surface.
fn nearest_strangers(brep: &Brep) -> ([usize; 2], f64) {
    const CHORD: f64 = 0.05;
    let mesh = tessellate(brep, &TessOptions::new(CHORD)).unwrap();
    let corners = |f: usize| -> Vec<[Vec3; 3]> {
        mesh.triangles[mesh.face_triangles[f].clone()]
            .iter()
            .map(|t| t.map(|i| mesh.positions[i as usize]))
            .collect()
    };
    let used = |f: usize| -> Vec<u32> {
        mesh.triangles[mesh.face_triangles[f].clone()]
            .iter()
            .flatten()
            .copied()
            .collect()
    };
    let mut least = ([0, 0], f64::INFINITY);
    for f in 0..brep.faces.len() {
        let (own, mine) = (corners(f), used(f));
        for g in f + 1..brep.faces.len() {
            if used(g).iter().any(|i| mine.contains(i)) {
                continue;
            }
            let theirs = corners(g);
            let middle = |t: &[Vec3; 3]| {
                let m = (t[0] + t[1] + t[2]) / 3.0;
                (m, t.map(|p| (p - m).norm()).into_iter().fold(0.0, f64::max))
            };
            for a in &own {
                let (m, r) = middle(a);
                for b in &theirs {
                    let (n, q) = middle(b);
                    if (m - n).norm() - r - q - 2.0 * CHORD > least.1 {
                        continue;
                    }
                    let d = triangles_apart(a, b) - 2.0 * CHORD;
                    if d < least.1 {
                        least = ([f, g], d);
                    }
                }
            }
        }
    }
    least
}

/// Distance of two triangles that do not cross.
fn triangles_apart(a: &[Vec3; 3], b: &[Vec3; 3]) -> f64 {
    let sides = |t: &[Vec3; 3]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
    let mut least = f64::INFINITY;
    for (t, u) in [(a, b), (b, a)] {
        let n = (t[1] - t[0]).cross(t[2] - t[0]);
        for &p in u {
            let over = sides(t)
                .iter()
                .all(|(x, y)| n.cross(*y - *x).dot(p - *x) >= 0.0);
            if over && n.norm() > 0.0 {
                least = least.min((p - t[0]).dot(n).abs() / n.norm());
            }
        }
        // A side of one through the inside of the other.
        for (p, q) in sides(u) {
            let (h, k) = ((p - t[0]).dot(n), (q - t[0]).dot(n));
            if h * k < 0.0 {
                let x = p + (q - p) * (h / (h - k));
                if sides(t)
                    .iter()
                    .all(|(r, s)| n.cross(*s - *r).dot(x - *r) >= 0.0)
                {
                    return 0.0;
                }
            }
        }
    }
    for (p, q) in sides(a) {
        for (r, s) in sides(b) {
            least = least.min(segments_apart((p, q), (r, s)));
        }
    }
    least
}

fn segments_apart((p, q): (Vec3, Vec3), (r, s): (Vec3, Vec3)) -> f64 {
    let (u, v, w) = (q - p, s - r, p - r);
    let (a, b, c, d, e) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
    let unit = |x: f64| x.clamp(0.0, 1.0);
    let at = |x: f64, y: f64| (w + u * x - v * y).norm();
    // The least of a convex function on the unit square: inside, or on one
    // of the four sides.
    let mut least = f64::INFINITY;
    let det = a * c - b * b;
    if det > 1e-12 * a * c {
        let (x, y) = ((b * e - c * d) / det, (a * e - b * d) / det);
        if unit(x) == x && unit(y) == y {
            least = at(x, y);
        }
    }
    for y in [0.0, 1.0] {
        least = least.min(at(unit((b * y - d) / a), y));
    }
    for x in [0.0, 1.0] {
        least = least.min(at(x, unit((b * x + e) / c)));
    }
    least
}
