//! Shells against outer-minus-inner closed forms.

use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2};

use super::tests::{
    PI, all_faces, assert_measures, close, faces_where, facing, frames, polygon, rounded,
    rounded_area, rounded_perimeter,
};
use super::*;
use crate::brep::BrepSurface;
use crate::build::{self, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::measure;

/// Area and perimeter of a simple polygon.
fn polygon_measures(points: &[(f64, f64)]) -> (f64, f64) {
    let mut area = 0.0;
    let mut perimeter = 0.0;
    for (i, &(x0, y0)) in points.iter().enumerate() {
        let (x1, y1) = points[(i + 1) % points.len()];
        area += 0.5 * (x0 * y1 - x1 * y0);
        perimeter += ((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)).sqrt();
    }
    (area, perimeter)
}

/// Volume and area of a prism shelled with its top open, from the outer
/// and inner sections: walls `t` thick, inner floor at height `t`.
fn open_prism(outer: (f64, f64), inner: (f64, f64), h: f64, t: f64) -> (f64, f64) {
    let ((ao, po), (ai, pi)) = (outer, inner);
    let volume = ao * h - ai * (h - t);
    let area = ao + po * h + (ao - ai) + ai + pi * (h - t);
    (volume, area)
}

#[test]
fn open_box_cup_and_drilled_plate_match_outer_minus_inner() {
    let t = 0.25;
    for frame in frames() {
        // Open-top box.
        let (w, d, h) = (4.0, 3.0, 2.0);
        let block = build::block(&frame, [w, d, h]).unwrap();
        let top = facing(&block, frame.z());
        let tray = shell(&block, &[top], t).unwrap();
        let (wi, di) = (w - 2.0 * t, d - 2.0 * t);
        let (volume, area) = open_prism((w * d, 2.0 * (w + d)), (wi * di, 2.0 * (wi + di)), h, t);
        assert_measures(&tray, volume, area, "open box");
        assert_eq!(tray.faces.len(), 11);

        // Cup.
        let (r, h) = (2.0, 3.0);
        let rod = build::cylinder(&frame, r, h).unwrap();
        let cup = shell(&rod, &[facing(&rod, frame.z())], t).unwrap();
        let ri = r - t;
        let (volume, area) = open_prism(
            (PI * r * r, 2.0 * PI * r),
            (PI * ri * ri, 2.0 * PI * ri),
            h,
            t,
        );
        assert_measures(&cup, volume, area, "cup");

        // Drilled plate: the wall closes around the hole as a tube.
        let (w, d, h, r) = (6.0, 4.0, 1.5, 0.75);
        let plate = build::extrude_profile(
            &frame,
            &Profile {
                outer: polygon(&[(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)]),
                holes: vec![vec![ProfileSegment::Circle {
                    center: Point2::new(2.5, 2.0),
                    radius: r,
                }]],
            },
            h,
        )
        .unwrap();
        let tray = shell(&plate, &[facing(&plate, frame.z())], t).unwrap();
        let (wi, di, ro) = (w - 2.0 * t, d - 2.0 * t, r + t);
        let (volume, area) = open_prism(
            (w * d - PI * r * r, 2.0 * (w + d) + 2.0 * PI * r),
            (wi * di - PI * ro * ro, 2.0 * (wi + di) + 2.0 * PI * ro),
            h,
            t,
        );
        assert_measures(&tray, volume, area, "drilled plate");
    }
}

/// A stadium of half-length `l` and radius `r` about the origin.
fn stadium(l: f64, r: f64) -> Vec<ProfileSegment> {
    let arc = |x: f64, y: f64, cx: f64| ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, 0.0),
        ccw: true,
    };
    vec![
        ProfileSegment::Line {
            to: Point2::new(l, -r),
        },
        arc(l, r, l),
        ProfileSegment::Line {
            to: Point2::new(-l, r),
        },
        arc(-l, -r, -l),
    ]
}

fn stadium_measures(l: f64, r: f64) -> (f64, f64) {
    (4.0 * l * r + PI * r * r, 4.0 * l + 2.0 * PI * r)
}

#[test]
fn l_rounded_and_stadium_prisms_shell_with_tangent_junctions() {
    let (h, t) = (2.0, 0.2);
    for frame in frames() {
        let open_top = |brep: &Brep| facing(brep, frame.z());

        let outer = [
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 1.5),
            (1.5, 1.5),
            (1.5, 3.0),
            (0.0, 3.0),
        ];
        let l = build::extrude_profile(
            &frame,
            &Profile {
                outer: polygon(&outer),
                holes: Vec::new(),
            },
            h,
        )
        .unwrap();
        let tray = shell(&l, &[open_top(&l)], t).unwrap();
        let (a, b) = (1.5 - t, 3.0 - t);
        let inner = [(t, t), (4.0 - t, t), (4.0 - t, a), (a, a), (a, b), (t, b)];
        let (volume, area) = open_prism(polygon_measures(&outer), polygon_measures(&inner), h, t);
        assert_measures(&tray, volume, area, "L prism");

        let (a, b, r) = (3.0, 2.0, 0.5);
        let rounded_prism = build::extrude_profile(
            &frame,
            &Profile {
                outer: rounded(a, b, r),
                holes: Vec::new(),
            },
            h,
        )
        .unwrap();
        let tray = shell(&rounded_prism, &[open_top(&rounded_prism)], t).unwrap();
        let (volume, area) = open_prism(
            (rounded_area(a, b, r), rounded_perimeter(a, b, r)),
            (
                rounded_area(a - t, b - t, r - t),
                rounded_perimeter(a - t, b - t, r - t),
            ),
            h,
            t,
        );
        assert_measures(&tray, volume, area, "rounded prism");
        // A wall at least the corner radius leaves the cavity sharp.
        for t in [r, 1.5 * r] {
            let tray = shell(&rounded_prism, &[open_top(&rounded_prism)], t).unwrap();
            let (wi, di) = (2.0 * (a - t), 2.0 * (b - t));
            let outer = (rounded_area(a, b, r), rounded_perimeter(a, b, r));
            let (volume, area) = open_prism(outer, (wi * di, 2.0 * (wi + di)), h, t);
            assert_measures(&tray, volume, area, "sharp cavity");
        }

        // The hole's arcs are not internally tangent to the inner wall's
        // (1.5 - 0.8 differs from 1.0 - 0.5): the engine refuses that
        // accidental contact in tilted frames from overlapping boxes.
        let (l, lh, ro, ri) = (1.5, 0.8, 1.2, 0.5);
        let ring = build::extrude_profile(
            &frame,
            &Profile {
                outer: stadium(l, ro),
                holes: vec![stadium(lh, ri)],
            },
            h,
        )
        .unwrap();
        let tray = shell(&ring, &[open_top(&ring)], t).unwrap();
        let section = |outer: f64, hole: f64| {
            let (ao, po) = stadium_measures(l, outer);
            let (ah, ph) = stadium_measures(lh, hole);
            (ao - ah, po + ph)
        };
        let (volume, area) = open_prism(section(ro, ri), section(ro - t, ri + t), h, t);
        assert_measures(&tray, volume, area, "stadium ring");
    }
}

/// Volume and lateral area swept by a meridian polygon `(ρ, h)` turned
/// once about the axis (Pappus): `2π∬ρ dA` and `2π ∫ρ ds` per edge.
fn pappus(points: &[(f64, f64)]) -> (f64, Vec<f64>) {
    let mut moment = 0.0;
    let mut areas = Vec::new();
    for (i, &(r0, h0)) in points.iter().enumerate() {
        let (r1, h1) = points[(i + 1) % points.len()];
        moment += (r0 * h1 - r1 * h0) * (r0 + r1) / 6.0;
        let length = ((r1 - r0) * (r1 - r0) + (h1 - h0) * (h1 - h0)).sqrt();
        areas.push(PI * (r0 + r1) * length);
    }
    (2.0 * PI * moment, areas)
}

/// Intersection of the lines `p + s·u` and `q + s·v`.
fn meet(p: Vec2, u: Vec2, q: Vec2, v: Vec2) -> Vec2 {
    p + u * ((q - p).cross(v) / u.cross(v))
}

#[test]
fn revolved_bottle_shells_through_its_neck() {
    let t = 0.15;
    let (r, h1, n, h2, h3) = (2.0, 3.0, 0.6, 4.0, 5.0);
    let outer = [(0.0, 0.0), (r, 0.0), (r, h1), (n, h2), (n, h3), (0.0, h3)];
    // The inner meridian: every wall moved inward by t; the shoulder's
    // offset line crosses the moved body and neck lines. Clipped at the
    // outer top, where the cavity breaks through.
    let shoulder = Vec2::new(n - r, h2 - h1);
    let inward = Vec2::new(-shoulder.y, shoulder.x) / shoulder.norm();
    let base = Vec2::new(r, h1) + inward * t;
    let up = Vec2::new(0.0, 1.0);
    let a = meet(base, shoulder, Vec2::new(r - t, 0.0), up);
    let b = meet(base, shoulder, Vec2::new(n - t, 0.0), up);
    let inner = [
        (0.0, t),
        (r - t, t),
        (a.x, a.y),
        (b.x, b.y),
        (n - t, h3),
        (0.0, h3),
    ];
    let (vo, so) = pappus(&outer);
    let (vi, si) = pappus(&inner);
    let rim = PI * (n * n - (n - t) * (n - t));
    // Outer walls except the axis segment and the open top; inner walls
    // except the axis segment and the clipped top.
    let area = so[..4].iter().sum::<f64>() + rim + si[..4].iter().sum::<f64>();
    for frame in frames() {
        let profile = Profile {
            outer: polygon(&outer),
            holes: Vec::new(),
        };
        let axis = RevolveAxis {
            origin: Point2::new(0.0, 0.0),
            direction: Vec2::new(0.0, 1.0),
        };
        let bottle = build::revolve_profile(&frame, &profile, axis, RevolveSweep::Full).unwrap();
        close(measure::volume(&bottle).unwrap(), vo, "bottle volume");
        assert_eq!(bottle.faces.len(), 5);
        // The neck's top disc: the planar face farthest along the axis.
        let axis_dir = frame.y();
        let neck = faces_where(&bottle, |s| matches!(s, BrepSurface::Plane(_)))
            .into_iter()
            .max_by(|&f, &g| {
                let height = |f: FaceIx| match bottle.surfaces[bottle.faces[f.0].surface.0] {
                    BrepSurface::Plane(p) => (p.frame().origin() - frame.origin()).dot(axis_dir),
                    _ => f64::NEG_INFINITY,
                };
                height(f).total_cmp(&height(g))
            })
            .unwrap();
        let hollow = shell(&bottle, &[neck], t).unwrap();
        assert_measures(&hollow, vo - vi, area, "bottle");
        assert_eq!(hollow.faces.len(), 9);
    }
}

#[test]
fn hollow_ball_and_torus_have_closed_cavities() {
    let t = 0.3;
    for frame in frames() {
        let (r, ri) = (2.0, 2.0 - t);
        let ball = build::sphere(&frame, r).unwrap();
        let hollow = shell(&ball, &[], t).unwrap();
        assert_measures(
            &hollow,
            4.0 / 3.0 * PI * (r * r * r - ri * ri * ri),
            4.0 * PI * (r * r + ri * ri),
            "hollow ball",
        );
        assert_eq!(hollow.solids.len(), 1);
        assert_eq!(hollow.solids[0].cavities.len(), 1);

        let (major, minor, inner) = (3.0, 1.0, 1.0 - t);
        let ring = build::torus(&frame, major, minor).unwrap();
        let hollow = shell(&ring, &[], t).unwrap();
        assert_measures(
            &hollow,
            2.0 * PI * PI * major * (minor * minor - inner * inner),
            4.0 * PI * PI * major * (minor + inner),
            "hollow torus",
        );
        assert_eq!(hollow.solids[0].cavities.len(), 1);
    }
}

#[test]
fn outward_walls_enclose_the_solid() {
    let t = 0.25;
    for frame in frames() {
        let (w, d, h) = (4.0, 3.0, 2.0);
        let block = build::block(&frame, [w, d, h]).unwrap();
        let top = facing(&block, frame.z());
        let tray = shell_outward(&block, &[top], t).unwrap();
        let (wo, d_o) = (w + 2.0 * t, d + 2.0 * t);
        let volume = wo * d_o * (h + t) - w * d * h;
        let area =
            wo * d_o + 2.0 * (wo + d_o) * (h + t) + (wo * d_o - w * d) + w * d + 2.0 * (w + d) * h;
        assert_measures(&tray, volume, area, "outward box");
    }
}

#[test]
fn walls_thicker_than_half_the_part_and_invalid_shells_are_refused() {
    let frame = Frame::world();
    let block = build::block(&frame, [2.0, 2.0, 2.0]).unwrap();
    let top = facing(&block, frame.z());
    assert!(matches!(
        shell(&block, &[], 1.0),
        Err(OffsetError::EdgeCollapses { .. })
    ));
    assert!(matches!(
        shell(&block, &[], 1.25),
        Err(OffsetError::EdgeReverses { .. })
    ));
    // Open-top: the side walls meet first.
    assert!(matches!(
        shell(&block, &[top], 1.5),
        Err(OffsetError::EdgeReverses { .. })
    ));
    let ball = build::sphere(&frame, 1.0).unwrap();
    assert_eq!(
        shell(&ball, &[], 1.0),
        Err(OffsetError::SurfaceCollapses { face: FaceIx(0) })
    );
    for thickness in [0.0, -0.1, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            shell(&block, &[top], thickness),
            Err(OffsetError::InvalidDistance(_))
        ));
    }
    assert_eq!(
        shell(&block, &all_faces(&block), 0.1),
        Err(OffsetError::NothingLeft)
    );
    assert_eq!(
        shell(&block, &[top, top], 0.1),
        Err(OffsetError::DuplicateFace(top))
    );
    assert_eq!(
        shell(&block, &[FaceIx(9)], 0.1),
        Err(OffsetError::UnknownFace(FaceIx(9)))
    );
}
