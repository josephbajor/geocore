//! Face offsets against closed forms and independently generated solids.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec3};
use ktopo::entity::Sense;

use super::*;
use crate::brep::BrepSurface;
use crate::build::{self, Profile, ProfileSegment};
use crate::measure;

pub(super) const PI: f64 = core::f64::consts::PI;

/// The world frame and a tilted, shifted frame.
pub(super) fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Vec3::new(0.3, -0.2, 0.5),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, -1.0, 0.0),
        )
        .unwrap(),
    ]
}

pub(super) fn close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-10 * expected.abs().max(1.0),
        "{what}: {actual} vs {expected}"
    );
}

/// Volume and area of a valid form, compared with closed forms.
pub(super) fn assert_measures(brep: &Brep, volume: f64, area: f64, what: &str) {
    check_brep(brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    close(
        measure::volume(brep).unwrap(),
        volume,
        &format!("{what} volume"),
    );
    close(measure::area(brep).unwrap(), area, &format!("{what} area"));
}

pub(super) fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

pub(super) fn polygon(points: &[(f64, f64)]) -> Vec<ProfileSegment> {
    points.iter().map(|&(x, y)| line(x, y)).collect()
}

/// Rounded rectangle of half sizes `a`, `b` and corner radius `r`, centred.
pub(super) fn rounded(a: f64, b: f64, r: f64) -> Vec<ProfileSegment> {
    let arc = |x: f64, y: f64, cx: f64, cy: f64| ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw: true,
    };
    vec![
        line(a - r, -b),
        arc(a, -b + r, a - r, -b + r),
        line(a, b - r),
        arc(a - r, b, a - r, b - r),
        line(-a + r, b),
        arc(-a, b - r, -a + r, b - r),
        line(-a, -b + r),
        arc(-a + r, -b, -a + r, -b + r),
    ]
}

/// Area of a rounded rectangle.
pub(super) fn rounded_area(a: f64, b: f64, r: f64) -> f64 {
    4.0 * a * b - (4.0 - PI) * r * r
}

/// Perimeter of a rounded rectangle.
pub(super) fn rounded_perimeter(a: f64, b: f64, r: f64) -> f64 {
    4.0 * (a - r) + 4.0 * (b - r) + 2.0 * PI * r
}

/// Outward normal of a planar face, or `None`.
pub(super) fn plane_normal(brep: &Brep, face: FaceIx) -> Option<Vec3> {
    let f = &brep.faces[face.0];
    match brep.surfaces[f.surface.0] {
        BrepSurface::Plane(p) => Some(match f.sense {
            Sense::Forward => p.frame().z(),
            Sense::Reversed => -p.frame().z(),
        }),
        _ => None,
    }
}

/// The planar face whose outward normal is `n`.
pub(super) fn facing(brep: &Brep, n: Vec3) -> FaceIx {
    (0..brep.faces.len())
        .map(FaceIx)
        .find(|&f| plane_normal(brep, f).is_some_and(|m| (m - n).norm() < 1e-9))
        .expect("a face with that normal")
}

/// Every face on a carrier of the given class.
pub(super) fn faces_where(brep: &Brep, keep: impl Fn(&BrepSurface) -> bool) -> Vec<FaceIx> {
    (0..brep.faces.len())
        .map(FaceIx)
        .filter(|f| keep(&brep.surfaces[brep.faces[f.0].surface.0]))
        .collect()
}

pub(super) fn all_faces(brep: &Brep) -> Vec<FaceIx> {
    (0..brep.faces.len()).map(FaceIx).collect()
}

#[test]
fn press_pulled_block_faces_equal_the_resized_block() {
    for frame in frames() {
        let block = build::block(&frame, [2.0, 3.0, 4.0]).unwrap();
        let moved = offset_faces(
            &block,
            &[
                (facing(&block, frame.x()), 0.5),
                (facing(&block, -frame.y()), -0.5),
                (facing(&block, -frame.z()), 0.25),
            ],
        )
        .unwrap();
        // Independent construction: the block of the new extents about the
        // new center.
        let center = frame.point_at(0.25, 0.25, -0.125);
        let direct = build::block(&frame.with_origin(center), [2.5, 2.5, 4.25]).unwrap();
        let expected = measure::mass_properties(&direct).unwrap();
        assert_measures(&moved, expected.volume, expected.area, "pressed block");
        close(expected.volume, 2.5 * 2.5 * 4.25, "closed form");
        let got = measure::mass_properties(&moved).unwrap();
        assert!((got.centroid - expected.centroid).norm() < 1e-10);
        assert_eq!(moved.faces.len(), 6);
        assert_eq!(moved.edges.len(), 12);
        // Unlisted faces keep their carriers.
        let top = facing(&block, frame.z());
        assert_eq!(
            moved.surfaces[moved.faces[top.0].surface.0],
            block.surfaces[block.faces[top.0].surface.0]
        );
    }
}

#[test]
fn hole_is_resized_by_offsetting_its_cylinder() {
    let (w, d, h, r) = (6.0, 4.0, 1.5, 1.0);
    for frame in frames() {
        let plate = build::extrude_profile(
            &frame,
            &Profile {
                outer: polygon(&[(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)]),
                holes: vec![vec![ProfileSegment::Circle {
                    center: Point2::new(2.0, 2.0),
                    radius: r,
                }]],
            },
            h,
        )
        .unwrap();
        let [hole] = faces_where(&plate, |s| matches!(s, BrepSurface::Cylinder(_)))[..] else {
            panic!("one hole face");
        };
        // The hole's outward normal points at its axis: a positive offset
        // narrows it.
        for (offset, radius) in [(0.2, 0.8), (-0.3, 1.3)] {
            let moved = offset_faces(&plate, &[(hole, offset)]).unwrap();
            let section = w * d - PI * radius * radius;
            assert_measures(
                &moved,
                section * h,
                2.0 * section + 2.0 * (w + d) * h + 2.0 * PI * radius * h,
                "resized hole",
            );
            assert_eq!(moved.faces.len(), 7);
        }
        // Offsetting by the radius or more closes the hole.
        for offset in [r, r + 1e-6, 1.7 * r] {
            let closed = offset_faces(&plate, &[(hole, offset)]).unwrap();
            let area = 2.0 * w * d + 2.0 * (w + d) * h;
            assert_measures(&closed, w * d * h, area, "closed hole");
            assert_eq!((closed.faces.len(), closed.edges.len()), (6, 12));
        }
    }
}

#[test]
fn frustum_sphere_and_torus_offsets_match_closed_forms() {
    let (base, top, height): (f64, f64, f64) = (2.0, 1.0, 3.0);
    let slope = (base - top) / height;
    let secant = (1.0 + slope * slope).sqrt();
    for frame in frames() {
        // Frustum: the cone face out by 0.2, the top disc up by 0.5. Every
        // radius at fixed height grows by d / cos α.
        let frustum = build::cone(&frame, base, top, height).unwrap();
        let [cone] = faces_where(&frustum, |s| matches!(s, BrepSurface::Cone(_)))[..] else {
            panic!("one cone face");
        };
        let lid = facing(&frustum, frame.z());
        let moved = offset_faces(&frustum, &[(cone, 0.2), (lid, 0.5)]).unwrap();
        let rb = base + 0.2 * secant;
        let h2 = height + 0.5;
        let rt = rb - slope * h2;
        let slant = (h2 * h2 + (rb - rt) * (rb - rt)).sqrt();
        assert_measures(
            &moved,
            PI * h2 / 3.0 * (rb * rb + rb * rt + rt * rt),
            PI * (rb * rb + rt * rt) + PI * (rb + rt) * slant,
            "frustum",
        );

        for offset in [0.5, -0.75] {
            let ball = build::sphere(&frame, 2.0).unwrap();
            let moved = offset_faces(&ball, &[(FaceIx(0), offset)]).unwrap();
            let r: f64 = 2.0 + offset;
            assert_measures(
                &moved,
                4.0 / 3.0 * PI * r * r * r,
                4.0 * PI * r * r,
                "sphere",
            );
            let ring = build::torus(&frame, 3.0, 1.0).unwrap();
            let moved = offset_faces(&ring, &[(FaceIx(0), offset * 0.5)]).unwrap();
            let r = 1.0 + offset * 0.5;
            assert_measures(
                &moved,
                2.0 * PI * PI * 3.0 * r * r,
                4.0 * PI * PI * 3.0 * r,
                "torus",
            );
        }
    }
}

#[test]
fn rounded_and_reentrant_prisms_offset_like_resized_profiles() {
    let h = 2.0;
    for frame in frames() {
        // Tangent junctions: every side face of a rounded rectangle out by
        // the same distance grows the corner radius with it.
        let prism = build::extrude_profile(
            &frame,
            &Profile {
                outer: rounded(3.0, 2.0, 0.5),
                holes: Vec::new(),
            },
            h,
        )
        .unwrap();
        let sides: Vec<(FaceIx, f64)> = all_faces(&prism)
            .into_iter()
            .filter(|&f| plane_normal(&prism, f).is_none_or(|n| n.dot(frame.z()).abs() < 0.5))
            .map(|f| (f, 0.25))
            .collect();
        assert_eq!(sides.len(), 8);
        let grown = offset_faces(&prism, &sides).unwrap();
        let (a, b, r) = (3.25, 2.25, 0.75);
        assert_measures(
            &grown,
            rounded_area(a, b, r) * h,
            2.0 * rounded_area(a, b, r) + rounded_perimeter(a, b, r) * h,
            "rounded prism",
        );
        // Unequal offsets across a tangent junction are refused.
        let fillet = faces_where(&prism, |s| matches!(s, BrepSurface::Cylinder(_)))[0];
        assert!(matches!(
            offset_faces(&prism, &[(fillet, 0.25)]),
            Err(OffsetError::UnequalTangentOffsets { .. })
        ));
        // Shrinking by the corner radius or more leaves sharp corners.
        for t in [0.5, 0.7] {
            let shrink: Vec<(FaceIx, f64)> = sides.iter().map(|&(f, _)| (f, -t)).collect();
            let sharp = offset_faces(&prism, &shrink).unwrap();
            let (w, d) = (6.0 - 2.0 * t, 4.0 - 2.0 * t);
            let area = 2.0 * w * d + 2.0 * (w + d) * h;
            assert_measures(&sharp, w * d * h, area, "sharp prism");
            assert_eq!((sharp.faces.len(), sharp.edges.len()), (6, 12));
        }

        // A re-entrant corner: the L's two inner faces pushed into the
        // material equal the L built with thinner legs.
        let l = |t: f64| {
            build::extrude_profile(
                &frame,
                &Profile {
                    outer: polygon(&[
                        (0.0, 0.0),
                        (4.0, 0.0),
                        (4.0, t),
                        (t, t),
                        (t, 3.0),
                        (0.0, 3.0),
                    ]),
                    holes: Vec::new(),
                },
                h,
            )
            .unwrap()
        };
        let thick = l(1.5);
        // The x- and y-facing walls nearer the origin are the inner leg
        // walls at x = t and y = t, not the outer ends.
        let pick = |n: Vec3| {
            all_faces(&thick)
                .into_iter()
                .filter(|&f| plane_normal(&thick, f).is_some_and(|m| (m - n).norm() < 1e-9))
                .min_by(|&f, &g| {
                    let o = |f: FaceIx| match thick.surfaces[thick.faces[f.0].surface.0] {
                        BrepSurface::Plane(p) => (p.frame().origin() - frame.origin()).dot(n),
                        _ => f64::INFINITY,
                    };
                    o(f).total_cmp(&o(g))
                })
                .unwrap()
        };
        let walls = [pick(frame.y()), pick(frame.x())];
        let thin = offset_faces(&thick, &[(walls[0], -0.5), (walls[1], -0.5)]).unwrap();
        let direct = l(1.0);
        assert_measures(
            &thin,
            measure::volume(&direct).unwrap(),
            measure::area(&direct).unwrap(),
            "L prism",
        );
        close(
            measure::volume(&direct).unwrap(),
            (4.0 + 3.0 - 1.0) * h,
            "L area",
        );
    }
}

#[test]
fn collapsing_and_invalid_offsets_are_refused() {
    let frame = Frame::world();
    let rod = build::cylinder(&frame, 1.0, 2.0).unwrap();
    let side = faces_where(&rod, |s| matches!(s, BrepSurface::Cylinder(_)))[0];
    assert_eq!(
        offset_faces(&rod, &[(side, -1.0)]),
        Err(OffsetError::SurfaceCollapses { face: side })
    );
    assert_eq!(
        offset_faces(&rod, &[(side, -1.5)]),
        Err(OffsetError::SurfaceCollapses { face: side })
    );
    let ball = build::sphere(&frame, 1.0).unwrap();
    assert_eq!(
        offset_faces(&ball, &[(FaceIx(0), -1.0)]),
        Err(OffsetError::SurfaceCollapses { face: FaceIx(0) })
    );
    let ring = build::torus(&frame, 3.0, 1.0).unwrap();
    for offset in [-1.0, 2.0] {
        assert_eq!(
            offset_faces(&ring, &[(FaceIx(0), offset)]),
            Err(OffsetError::SurfaceCollapses { face: FaceIx(0) })
        );
    }
    // Two opposite block faces pushed through each other.
    let block = build::block(&frame, [2.0, 2.0, 2.0]).unwrap();
    let (top, bottom) = (facing(&block, frame.z()), facing(&block, -frame.z()));
    assert!(matches!(
        offset_faces(&block, &[(top, -1.0), (bottom, -1.0)]),
        Err(OffsetError::EdgeCollapses { .. })
    ));
    assert!(matches!(
        offset_faces(&block, &[(top, -1.25), (bottom, -1.0)]),
        Err(OffsetError::EdgeReverses { .. })
    ));
    // A square hole closing.
    let plate = build::extrude_profile(
        &frame,
        &Profile {
            outer: polygon(&[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]),
            holes: vec![polygon(&[(1.0, 1.0), (1.0, 3.0), (3.0, 3.0), (3.0, 1.0)])],
        },
        1.0,
    )
    .unwrap();
    let walls: Vec<FaceIx> = all_faces(&plate)
        .into_iter()
        .filter(|&f| {
            let BrepSurface::Plane(p) = plate.surfaces[plate.faces[f.0].surface.0] else {
                return false;
            };
            let o = p.frame().origin();
            p.frame().z().z.abs() < 0.5 && o.x > 0.5 && o.x < 3.5 && o.y > 0.5 && o.y < 3.5
        })
        .collect();
    assert_eq!(walls.len(), 4);
    for offset in [1.0, 1.25] {
        let closing: Vec<(FaceIx, f64)> = walls.iter().map(|&f| (f, offset)).collect();
        let closed = offset_faces(&plate, &closing).unwrap();
        assert_measures(&closed, 16.0, 48.0, "closed square hole");
        assert_eq!((closed.faces.len(), closed.edges.len()), (6, 12));
    }
    let narrowed: Vec<(FaceIx, f64)> = walls.iter().map(|&f| (f, 0.5)).collect();
    let narrowed = offset_faces(&plate, &narrowed).unwrap();
    assert_measures(
        &narrowed,
        16.0 - 1.0,
        2.0 * 15.0 + 16.0 + 4.0,
        "narrowed hole",
    );
    // Inputs.
    assert_eq!(
        offset_faces(&block, &[(FaceIx(6), 1.0)]),
        Err(OffsetError::UnknownFace(FaceIx(6)))
    );
    assert_eq!(
        offset_faces(&block, &[(top, 1.0), (top, 2.0)]),
        Err(OffsetError::DuplicateFace(top))
    );
    assert!(matches!(
        offset_faces(&block, &[(top, f64::NAN)]),
        Err(OffsetError::InvalidDistance(_))
    ));
    // The identity offset reproduces the measures.
    let same = offset_faces(&block, &[]).unwrap();
    assert_measures(&same, 8.0, 24.0, "identity");
}

/// `solid` with everything beyond the plane through `frame`'s `point`
/// with outward normal `normal` removed (both in `frame`'s coordinates).
fn cut(solid: &Brep, frame: &Frame, point: Vec3, normal: Vec3) -> Brep {
    let n = frame.point_at(normal.x, normal.y, normal.z) - frame.origin();
    let center = frame.point_at(point.x, point.y, point.z) + n * 10.0;
    let knife = build::block(&Frame::from_z(center, n).unwrap(), [40.0, 40.0, 20.0]).unwrap();
    crate::boolean::boolean(solid, &knife, crate::boolean::BoolOp::Subtract).unwrap()
}

/// `acos` through the deterministic `atan2`.
fn acos(x: f64) -> f64 {
    kcore::math::atan2((1.0 - x * x).max(0.0).sqrt(), x)
}

#[test]
fn cut_faces_and_their_conic_edges_follow_the_offset() {
    for frame in frames() {
        // A cylinder cut obliquely: the cut is an ellipse. Moving the cut
        // plane by d raises the axis height by d / cos θ.
        let (r, sin_t, cos_t) = (1.0, 0.6, 0.8);
        let rod = build::cylinder(&frame, r, 4.0).unwrap();
        let slanted = cut(
            &rod,
            &frame,
            Vec3::new(0.0, 0.0, 2.0),
            Vec3::new(sin_t, 0.0, cos_t),
        );
        let n = frame.point_at(sin_t, 0.0, cos_t) - frame.origin();
        let lid = facing(&slanted, n);
        let side = faces_where(&slanted, |s| matches!(s, BrepSurface::Cylinder(_)))[0];
        for (d, e) in [(0.3, 0.0), (-0.4, 0.2)] {
            let moved = offset_faces(&slanted, &[(lid, d), (side, e)]).unwrap();
            let (rr, hh) = (r + e, 2.0 + d / cos_t);
            assert_measures(
                &moved,
                PI * rr * rr * hh,
                PI * rr * rr * (1.0 + 1.0 / cos_t) + 2.0 * PI * rr * hh,
                "slanted rod",
            );
            assert!(
                moved
                    .curves
                    .iter()
                    .any(|c| matches!(c, crate::brep::BrepCurve::Ellipse(_)))
            );
        }

        // A ball cut below its equator: plane and sphere meet in a circle.
        let ball = build::sphere(&frame, 2.0).unwrap();
        let capped = cut(
            &ball,
            &frame,
            Vec3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let lid = facing(&capped, frame.z());
        let dome = faces_where(&capped, |s| matches!(s, BrepSurface::Sphere(_)))[0];
        for (d, e) in [(0.25, 0.0), (-0.5, 0.3)] {
            let moved = offset_faces(&capped, &[(lid, d), (dome, e)]).unwrap();
            let (rr, c) = (2.0 + e, 0.5 + d);
            let h = rr + c;
            assert_measures(
                &moved,
                PI * h * h * (3.0 * rr - h) / 3.0,
                2.0 * PI * rr * h + PI * (rr * rr - c * c),
                "capped ball",
            );
        }

        // A torus sliced through its tube: plane and torus meet in two
        // coaxial circles, each followed to its own new radius.
        let (major, minor) = (3.0, 1.0);
        let ring = build::torus(&frame, major, minor).unwrap();
        let sliced = cut(
            &ring,
            &frame,
            Vec3::new(0.0, 0.0, 0.25),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let lid = facing(&sliced, frame.z());
        let tube = faces_where(&sliced, |s| matches!(s, BrepSurface::Torus(_)))[0];
        for (d, e) in [(0.2, 0.0), (-0.5, 0.1)] {
            let moved = offset_faces(&sliced, &[(lid, d), (tube, e)]).unwrap();
            let (r, c) = (minor + e, 0.25 + d);
            let s = (r * r - c * c).sqrt();
            let theta = acos(c / r);
            assert_measures(
                &moved,
                2.0 * PI * major * (r * r * (PI - theta) + c * s),
                4.0 * PI * major * r * (PI - theta) + 4.0 * PI * major * s,
                "sliced torus",
            );
        }
        // Lifting the slice off the tube leaves the whole torus; sinking it
        // below the tube leaves nothing.
        let whole = offset_faces(&sliced, &[(lid, 0.8)]).unwrap();
        let (volume, area) = (2.0 * PI * PI * major, 4.0 * PI * PI * major);
        assert_measures(&whole, volume, area, "whole torus");
        assert!(matches!(
            offset_faces(&sliced, &[(lid, -1.4)]),
            Err(OffsetError::FacesNoLongerMeet { .. })
        ));
    }
}
