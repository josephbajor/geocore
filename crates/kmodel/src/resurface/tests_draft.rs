//! Drafts against closed forms.
//!
//! Throughout, a drafted wall at height `z` stands `t(z) = (z − z₀) tan θ`
//! further in than before the draft (`z₀` the neutral height), along its own
//! outward normal. Sections are quadratic in `z`, so the prismatoid rule
//! `h/6 (A₀ + 4 A_m + A₁)` is exact, and a tilted strip of height `h` has
//! slant height `h / cos θ`.

use kcore::math::{cos, sincos};
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::{Point2, Vec3};

use super::tests::{
    PI, assert_result, close, cut, drilled_plate, faces_where, facing, facing_all, frames,
    plane_normal, polygon, tan,
};
use super::*;
use crate::boolean::{BoolOp, boolean};
use crate::build::{self, Profile, ProfileSegment};
use crate::measure;

/// The plane normal to `frame`'s z at height `z`.
fn level(frame: &Frame, z: f64) -> Plane {
    Plane::new(frame.with_origin(frame.point_at(0.0, 0.0, z)))
}

/// `h/6 (A₀ + 4 A_m + A₁)` of a section area over `[lo, hi]`.
fn prismatoid(area: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    (hi - lo) / 6.0 * (area(lo) + 4.0 * area(0.5 * (lo + hi)) + area(hi))
}

/// Every face parallel to `k`.
fn walls(brep: &Brep, k: Vec3) -> Vec<FaceIx> {
    (0..brep.faces.len())
        .map(FaceIx)
        .filter(|&f| plane_normal(brep, f).is_none_or(|n| n.dot(k).abs() < 0.5))
        .collect()
}

/// Draft twice: the results must be bit-identical.
fn draft(brep: &Brep, faces: &[FaceIx], frame: &Frame, z0: f64, angle: f64) -> Brep {
    let neutral = level(frame, z0);
    let out = draft_faces(brep, faces, frame.z(), &neutral, angle).unwrap();
    assert_eq!(
        out,
        draft_faces(brep, faces, frame.z(), &neutral, angle).unwrap()
    );
    out
}

fn volume_of(a: &Brep, b: &Brep, op: BoolOp) -> f64 {
    let out = boolean(a, b, op).unwrap();
    if out.solids.is_empty() {
        0.0
    } else {
        measure::volume(&out).unwrap()
    }
}

#[test]
fn drafted_block_is_a_rectangular_frustum() {
    let (w, d, h) = (4.0, 3.0, 2.0);
    for frame in frames() {
        let block = build::block(&frame, [w, d, h]).unwrap();
        let sides = walls(&block, frame.z());
        assert_eq!(sides.len(), 4);
        for z0 in [-1.0, 1.0, 0.0] {
            for angle in [0.15, -0.15] {
                let out = draft(&block, &sides, &frame, z0, angle);
                let t = |z: f64| (z - z0) * tan(angle);
                let section = |z: f64| (w - 2.0 * t(z)) * (d - 2.0 * t(z));
                let volume = prismatoid(section, -1.0, 1.0);
                // Opposite walls are equal trapezoids: twice the mean width.
                let mean = t(-1.0) + t(1.0);
                let lateral = 2.0 * ((w - mean) + (d - mean)) * h / cos(angle);
                let area = section(-1.0) + section(1.0) + lateral;
                assert_result(&block, &out, volume, area, "drafted block");
                // Neutral at the base with a positive angle only removes
                // material; neutral at the top only adds it.
                let (inner, outer) = match (z0 as i32, angle > 0.0) {
                    (-1, true) | (1, false) => (&out, &block),
                    (-1, false) | (1, true) => (&block, &out),
                    _ => continue,
                };
                let (vi, vo) = (
                    measure::volume(inner).unwrap(),
                    measure::volume(outer).unwrap(),
                );
                close(volume_of(inner, outer, BoolOp::Intersect), vi, "common");
                close(volume_of(outer, inner, BoolOp::Subtract), vo - vi, "excess");
                close(volume_of(inner, outer, BoolOp::Subtract), 0.0, "contained");
            }
        }
    }
}

#[test]
fn drafted_hole_is_conical_and_widens_along_the_pull() {
    let (w, d, h, r) = (4.0, 4.0, 1.5, 1.0);
    for frame in frames() {
        let plate = drilled_plate(&frame, (w, d, h), (2.0, 2.0, r));
        let hole = faces_where(&plate, |s| matches!(s, BrepSurface::Cylinder(_)));
        for z0 in [0.0, 0.5 * h, h] {
            for angle in [0.2, -0.2] {
                let out = draft(&plate, &hole, &frame, z0, angle);
                // The hole's outward normal points at its axis, so its
                // radius grows by t(z).
                let (r0, r1) = (r - z0 * tan(angle), r + (h - z0) * tan(angle));
                let removed = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
                let area = 2.0 * w * d - PI * (r0 * r0 + r1 * r1)
                    + 2.0 * (w + d) * h
                    + PI * (r0 + r1) * h / cos(angle);
                assert_result(&plate, &out, w * d * h - removed, area, "conical hole");
                let BrepSurface::Cone(cone) = out.surfaces[out.faces[hole[0].0].surface.0] else {
                    panic!("a cone");
                };
                let towards = if angle > 0.0 { frame.z() } else { -frame.z() };
                assert!((cone.frame().z() - towards).norm() < 1e-12);
                if z0 == 0.0 {
                    // Widened everywhere (θ > 0) or narrowed everywhere.
                    let (less, more) = if angle > 0.0 {
                        (&out, &plate)
                    } else {
                        (&plate, &out)
                    };
                    let (vl, vm) = (
                        measure::volume(less).unwrap(),
                        measure::volume(more).unwrap(),
                    );
                    close(volume_of(less, more, BoolOp::Intersect), vl, "hole common");
                    close(volume_of(more, less, BoolOp::Subtract), vm - vl, "hole rim");
                }
            }
        }
    }
}

#[test]
fn drafted_rounded_prism_keeps_its_tangent_corners() {
    // Half sizes a, b and corner radius r all shrink by t(z): the corner
    // axes stay, each corner is a quarter cone tangent to both walls.
    // Section 4ab − (4 − π) r², perimeter 4(a − r) + 4(b − r) + 2πr with
    // constant straight parts; the lateral area is the mean perimeter times
    // the slant height.
    let (a, b, r, h) = (3.0, 2.0, 0.5, 2.0);
    let arc = |x: f64, y: f64, cx: f64, cy: f64| ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw: true,
    };
    let line = |x, y| super::tests::line(x, y);
    let outer = vec![
        line(a - r, -b),
        arc(a, -b + r, a - r, -b + r),
        line(a, b - r),
        arc(a - r, b, a - r, b - r),
        line(-a + r, b),
        arc(-a, b - r, -a + r, b - r),
        line(-a, -b + r),
        arc(-a + r, -b, -a + r, -b + r),
    ];
    for frame in frames() {
        let profile = Profile {
            outer: outer.clone(),
            holes: Vec::new(),
        };
        let prism = build::extrude_profile(&frame, &profile, h).unwrap();
        let sides = walls(&prism, frame.z());
        assert_eq!(sides.len(), 8);
        for z0 in [0.0, 1.0, 2.0] {
            // Half a degree is a common mould draft.
            for angle in [0.15, -0.15, 0.5 * PI / 180.0] {
                let out = draft(&prism, &sides, &frame, z0, angle);
                let t = |z: f64| (z - z0) * tan(angle);
                let section = |z: f64| {
                    let t = t(z);
                    4.0 * (a - t) * (b - t) - (4.0 - PI) * (r - t) * (r - t)
                };
                let perimeter = |z: f64| 4.0 * (a - r) + 4.0 * (b - r) + 2.0 * PI * (r - t(z));
                let lateral = 0.5 * (perimeter(0.0) + perimeter(h)) * h / cos(angle);
                assert_result(
                    &prism,
                    &out,
                    prismatoid(section, 0.0, h),
                    section(0.0) + section(h) + lateral,
                    "drafted rounded prism",
                );
                let cones = faces_where(&out, |s| matches!(s, BrepSurface::Cone(_)));
                assert_eq!(cones.len(), 4);
            }
        }
        // The flat walls alone: each fillet keeps its radius and rolls along
        // the walls' new corner. Across that corner's direction (its cosine
        // with the pull is c / √(1 + s²)) the corner lies outside the fillet
        // by r² (tan ψ/2 − ψ/2), with cos ψ = s² between the walls' normals.
        let flat: Vec<FaceIx> = sides
            .iter()
            .copied()
            .filter(|&f| plane_normal(&prism, f).is_some())
            .collect();
        for angle in [0.1, -0.1] {
            let out = draft_faces(&prism, &flat, frame.z(), &level(&frame, 0.0), angle).unwrap();
            check_orientation(&out, Tolerances::default()).unwrap();
            let (s, c) = sincos(angle);
            let psi = kcore::math::atan2((1.0 - s.powi(4)).sqrt(), s * s);
            let lost = r * r * (tan(0.5 * psi) - 0.5 * psi) * (1.0 + s * s).sqrt() / c;
            let t = |z: f64| z * tan(angle);
            let section = |z: f64| 4.0 * (a - t(z)) * (b - t(z)) - 4.0 * lost;
            let volume = crate::measure::volume(&out).unwrap();
            close(
                volume,
                prismatoid(section, 0.0, h),
                "drafted between fillets",
            );
            let round = faces_where(&out, |s| matches!(s, BrepSurface::Cylinder(_)));
            assert_eq!((out.faces.len(), round.len()), (10, 4));
        }
        // At t = r the corner cones reach their apex on the top face.
        let steep = kcore::math::atan(r / h);
        for angle in [steep, steep + 0.1] {
            let got = draft_faces(&prism, &sides, frame.z(), &level(&frame, 0.0), angle);
            assert!(
                matches!(
                    got,
                    Err(ResurfaceError::EdgeCollapses { .. }
                        | ResurfaceError::EdgeReverses { .. }
                        | ResurfaceError::ApexInFace { .. })
                ),
                "{got:?}"
            );
        }
    }
}

#[test]
fn drafted_pocket_opens_along_the_pull() {
    let (w, d, h) = (6.0, 5.0, 2.0);
    let (pw, pd, floor) = (3.0, 2.0, 0.75);
    let depth = h - floor;
    for frame in frames() {
        let block = build::block(
            &frame.with_origin(frame.point_at(0.0, 0.0, 0.5 * h)),
            [w, d, h],
        )
        .unwrap();
        let tool = build::block(
            &frame.with_origin(frame.point_at(0.0, 0.0, floor + 1.0)),
            [pw, pd, 2.0],
        )
        .unwrap();
        let part = boolean(&block, &tool, BoolOp::Subtract).unwrap();
        // The pocket's walls are the lower of each pair of parallel faces.
        let pocket: Vec<FaceIx> = [frame.x(), -frame.x(), frame.y(), -frame.y()]
            .into_iter()
            .map(|n| facing_all(&part, n)[0])
            .collect();
        for z0 in [floor, h] {
            for angle in [0.1, -0.1] {
                let out = draft(&part, &pocket, &frame, z0, angle);
                let t = |z: f64| (z - z0) * tan(angle);
                let section = |z: f64| (pw + 2.0 * t(z)) * (pd + 2.0 * t(z));
                let mean = t(floor) + t(h);
                let lateral = 2.0 * (pw + pd + 2.0 * mean) * depth / cos(angle);
                assert_result(
                    &part,
                    &out,
                    w * d * h - prismatoid(section, floor, h),
                    2.0 * w * d + 2.0 * (w + d) * h - section(h) + section(floor) + lateral,
                    "drafted pocket",
                );
            }
        }
    }
}

#[test]
fn one_drafted_wall_of_an_l_prism_meets_undrafted_walls() {
    // The inner wall x = s, s ≤ y ≤ 3, tilted about its foot: the wedge of
    // section h² tan θ / 2 and length l = 3 − s goes; the top loses
    // l h tan θ, the wall grows to l h / cos θ, and the triangle gained by
    // the wall y = s is lost by the wall y = 3.
    let (s, h) = (1.5, 2.0);
    let l = 3.0 - s;
    let section = 4.0 * s + s * l;
    let sides = 2.0 * (4.0 + 3.0) * h;
    for frame in frames() {
        let profile = Profile {
            outer: polygon(&[
                (0.0, 0.0),
                (4.0, 0.0),
                (4.0, s),
                (s, s),
                (s, 3.0),
                (0.0, 3.0),
            ]),
            holes: Vec::new(),
        };
        let prism = build::extrude_profile(&frame, &profile, h).unwrap();
        let inner = facing_all(&prism, frame.x())[0];
        for angle in [0.2, -0.2] {
            let out = draft(&prism, &[inner], &frame, 0.0, angle);
            assert_result(
                &prism,
                &out,
                section * h - 0.5 * l * h * h * tan(angle),
                2.0 * section + sides + l * h * (1.0 / cos(angle) - 1.0 - tan(angle)),
                "one drafted wall",
            );
        }
    }
}

/// Volume and lateral area of the cone of half-angle `alpha` between its
/// apex and a plane at distance `d` whose normal makes the cosine `c` with
/// the axis, and the area of the elliptical section.
///
/// The section has semi-axes `a = d sin α cos α / A₂`, `b = d sin α / √A₂`,
/// `A₂ = c² − sin²α`; the volume is a third of base times height, and the
/// lateral surface projects along the axis onto the section's projection
/// (area `π a b c`) with factor `sin α`.
pub(super) fn cone_to_plane(alpha: f64, c: f64, d: f64) -> (f64, f64, f64) {
    let (sa, ca) = sincos(alpha);
    let a2 = c * c - sa * sa;
    let section = PI * (d * sa * ca / a2) * (d * sa / a2.sqrt());
    (section * d / 3.0, section * c / sa, section)
}

#[test]
fn a_drafted_rod_cut_obliquely_ends_in_an_ellipse_or_refuses() {
    let (sin_t, cos_t) = (0.6, 0.8);
    for frame in frames() {
        let rod = build::cylinder(&frame, 1.0, 4.0).unwrap();
        let rod = cut(
            &rod,
            &frame,
            Vec3::new(0.0, 0.0, 2.0),
            Vec3::new(sin_t, 0.0, cos_t),
        );
        let side = faces_where(&rod, |s| matches!(s, BrepSurface::Cylinder(_)));
        for angle in [0.2, -0.2] {
            let out = draft(&rod, &side, &frame, 0.0, angle);
            // Apex at height 1/tan θ on the axis (below the base for θ < 0).
            let apex = 1.0 / tan(angle);
            let alpha = angle.abs();
            let (vb, lb, sb) = cone_to_plane(alpha, 1.0, apex.abs());
            let (vt, lt, st) = cone_to_plane(alpha, cos_t, (2.0 - apex).abs() * cos_t);
            close(sb, PI, "base disc");
            assert_result(
                &rod,
                &out,
                (vb - vt).abs(),
                (lb - lt).abs() + sb + st,
                "drafted cut rod",
            );
        }
        // sin 1.0 > 0.8: the cut plane is shallower than the rulings, and no
        // closed edge runs along a hyperbola.
        assert!(matches!(
            draft_faces(&rod, &side, frame.z(), &level(&frame, 0.0), -1.0),
            Err(ResurfaceError::NonRepresentableMeeting {
                what: "a closed edge would lie on an open curve",
                ..
            })
        ));
    }
}

#[test]
fn undraftable_faces_and_invalid_requests_are_refused() {
    for frame in frames() {
        let k = frame.z();
        let base = level(&frame, -1.0);
        let block = build::block(&frame, [2.0, 3.0, 2.0]).unwrap();
        let sides = walls(&block, k);
        let top = facing(&block, k);
        assert_eq!(
            draft_faces(&block, &[top], k, &base, 0.1),
            Err(ResurfaceError::NotParallelToPull { face: top })
        );
        assert_eq!(
            draft_faces(&block, &sides, k + frame.x() * 0.1, &base, 0.1),
            Err(ResurfaceError::NeutralNotNormalToPull)
        );
        assert_eq!(
            draft_faces(&block, &sides, Vec3::new(0.0, 0.0, 0.0), &base, 0.1),
            Err(ResurfaceError::InvalidPull)
        );
        for angle in [0.5 * PI, -2.0, f64::INFINITY] {
            assert_eq!(
                draft_faces(&block, &sides, k, &base, angle),
                Err(ResurfaceError::InvalidAngle(angle))
            );
        }
        // At half the width over the height the top closes to a ridge, and
        // past it the walls meet below it: a hipped roof of slope 1/s over
        // the 2 by 3 base, `6 z − 5 s z² + 4 s² z³ / 3` high to z = 1/s.
        for s in [0.5, 0.6] {
            let roof = draft_faces(&block, &sides, k, &base, kcore::math::atan(s)).unwrap();
            let z = 1.0 / s;
            let volume = 6.0 * z - 5.0 * s * z * z + 4.0 * s * s * z * z * z / 3.0;
            close(measure::volume(&roof).unwrap(), volume, "hipped roof");
            assert_eq!((roof.faces.len(), roof.edges.len()), (5, 9));
        }
        // The pull's length and the neutral plane's side do not matter; a
        // zero angle is the identity.
        let flipped =
            Plane::new(Frame::new(frame.point_at(0.0, 0.0, -1.0), -k, frame.x()).unwrap());
        let one = draft_faces(&block, &sides, k * 3.0, &flipped, 0.1).unwrap();
        let two = draft_faces(&block, &sides, k, &base, 0.1).unwrap();
        close(
            measure::volume(&one).unwrap(),
            measure::volume(&two).unwrap(),
            "flipped neutral",
        );
        let same = draft_faces(&block, &sides, k, &base, 0.0).unwrap();
        assert_result(&block, &same, 12.0, 32.0, "zero draft");

        let rod = build::cylinder(&frame, 1.0, 2.0).unwrap();
        let side = faces_where(&rod, |s| matches!(s, BrepSurface::Cylinder(_)))[0];
        assert_eq!(
            draft_faces(
                &rod,
                &[side],
                frame.x(),
                &Plane::new(Frame::from_z(frame.origin(), frame.x()).unwrap()),
                0.1
            ),
            Err(ResurfaceError::NotParallelToPull { face: side })
        );
        // The rod's tip passes the apex.
        assert!(matches!(
            draft_faces(&rod, &[side], k, &level(&frame, 0.0), 0.6),
            Err(ResurfaceError::ApexInFace { .. })
        ));
        for solid in [
            build::sphere(&frame, 1.0).unwrap(),
            build::torus(&frame, 3.0, 1.0).unwrap(),
        ] {
            assert_eq!(
                draft_faces(&solid, &[FaceIx(0)], k, &base, 0.1),
                Err(ResurfaceError::NotDraftable { face: FaceIx(0) })
            );
        }
        let frustum = build::cone(&frame, 2.0, 1.0, 1.0).unwrap();
        let cone = faces_where(&frustum, |s| matches!(s, BrepSurface::Cone(_)))[0];
        assert_eq!(
            draft_faces(&frustum, &[cone], k, &base, 0.1),
            Err(ResurfaceError::NotDraftable { face: cone })
        );
    }
}
