//! Offsets and shells whose edges the carrier-pair solver newly reaches:
//! ellipses on cones and tube circles of tori.

use kcore::math::{atan, sin};
use kgeom::vec::{Point2, Vec3};

use super::tests::{PI, assert_result, close, cut, faces_where, facing, frames, plane_normal};
use super::tests_draft::cone_to_plane;
use super::*;
use crate::build::{self, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::measure;
use crate::offset::{offset_faces, shell};

#[test]
fn offset_and_shelled_frustum_with_an_oblique_top() {
    // Base radius 2 narrowing by 1/3: apex at height 6, sin α = 1/√10. The
    // cut passes through (0, 0, 1.5) with normal ∝ (0.3, 0, 1). Moving the
    // cone out by e lifts the apex by e / sin α; the base and the cut are
    // then at other distances from it.
    let alpha = atan(1.0 / 3.0);
    let c = 1.0 / (1.0_f64 + 0.09).sqrt();
    let measures = |e: f64, lid: f64, base: f64| {
        let apex = 6.0 + e / sin(alpha);
        let (vb, lb, sb) = cone_to_plane(alpha, 1.0, apex + base);
        let (vt, lt, st) = cone_to_plane(alpha, c, (apex - 1.5) * c - lid);
        (vb - vt, lb - lt + sb + st)
    };
    for frame in frames() {
        let frustum = build::cone(&frame, 2.0, 1.0, 3.0).unwrap();
        let solid = cut(
            &frustum,
            &frame,
            Vec3::new(0.0, 0.0, 1.5),
            Vec3::new(0.3 * c, 0.0, c),
        );
        let n = frame.point_at(0.3 * c, 0.0, c) - frame.origin();
        let lid = facing(&solid, n);
        let base = facing(&solid, -frame.z());
        let cone = faces_where(&solid, |s| matches!(s, BrepSurface::Cone(_)))[0];
        for (e, up, down) in [(0.0, 0.2, 0.0), (0.3, 0.0, 0.0), (-0.25, -0.3, 0.4)] {
            let moves = [(cone, e), (lid, up), (base, down)];
            let out = offset_faces(&solid, &moves).unwrap();
            let (volume, area) = measures(e, up, down);
            assert_result(&solid, &out, volume, area, "oblique frustum");
        }
        // A closed cavity one wall in from every face.
        let t = 0.2;
        let hollow = shell(&solid, &[], t).unwrap();
        let (vo, ao) = measures(0.0, 0.0, 0.0);
        let (vi, ai) = measures(-t, -t, -t);
        close(measure::volume(&hollow).unwrap(), vo - vi, "hollow volume");
        close(measure::area(&hollow).unwrap(), ao + ai, "hollow area");
        assert_eq!(hollow.solids[0].cavities.len(), 1);
    }
}

#[test]
fn offset_tube_of_a_partial_torus_keeps_its_end_circles() {
    // A disc of radius r at distance R swept through φ (Pappus): volume
    // φ R π r², tube area φ R 2π r, two end discs.
    let (major, minor) = (3.0, 1.0);
    for frame in frames() {
        for sweep in [PI, 1.0, 4.0] {
            let profile = Profile {
                outer: vec![ProfileSegment::Circle {
                    center: Point2::new(major, 0.0),
                    radius: minor,
                }],
                holes: Vec::new(),
            };
            let axis = RevolveAxis {
                origin: Point2::new(0.0, 0.0),
                direction: kgeom::vec::Vec2::new(0.0, 1.0),
            };
            let bend =
                build::revolve_profile(&frame, &profile, axis, RevolveSweep::Angle(sweep)).unwrap();
            let tube = faces_where(&bend, |s| matches!(s, BrepSurface::Torus(_)));
            assert_eq!(tube.len(), 1);
            for offset in [0.3, -0.4] {
                let out = offset_faces(&bend, &[(tube[0], offset)]).unwrap();
                let r = minor + offset;
                assert_result(
                    &bend,
                    &out,
                    sweep * major * PI * r * r,
                    sweep * major * 2.0 * PI * r + 2.0 * PI * r * r,
                    "thicker bend",
                );
            }
            // An end moved off the axis cuts the tube in a spiric curve.
            let end = (0..bend.faces.len())
                .map(FaceIx)
                .find(|&f| plane_normal(&bend, f).is_some())
                .unwrap();
            assert!(matches!(
                offset_faces(&bend, &[(end, 0.1)]),
                Err(ResurfaceError::NonRepresentableMeeting { .. })
            ));
        }
    }
}
