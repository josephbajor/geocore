//! Features smaller and larger than the change that reaches them, against
//! closed forms: nothing may be taken out that is still there.

use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::Point2;

use super::tests::{PI, close, faces_where, facing, frames, line, tan};
use super::*;
use crate::build::{self, Profile, ProfileSegment};
use crate::measure;
use crate::offset::offset_faces;

fn extruded(frame: &Frame, outer: Vec<ProfileSegment>, height: f64) -> Brep {
    let holes = Vec::new();
    build::extrude_profile(frame, &Profile { outer, holes }, height).unwrap()
}

fn arc(to: (f64, f64), center: (f64, f64)) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(to.0, to.1),
        center: Point2::new(center.0, center.1),
        ccw: true,
    }
}

fn volume(brep: &Brep) -> f64 {
    measure::volume(brep).unwrap()
}

/// A bar with one rounded long edge, its ends drafted about the bottom. At
/// height `y` an end stands `y tan θ` further in, so with the section's area
/// `A` and first moment `M` about the bottom, `V = L A − n tan θ M`. The
/// ends move at the fillet by less and by more than its radius.
#[test]
fn ends_drafted_past_a_fillet_keep_it() {
    let (w, h, length) = (3.0, 2.0, 6.0);
    for frame in frames() {
        for r in [0.05, 0.6] {
            let outer = vec![
                line(w, 0.0),
                line(w, h - r),
                arc((w - r, h), (w - r, h - r)),
                line(0.0, h),
                line(0.0, 0.0),
            ];
            let bar = extruded(&frame, outer, length);
            let quarter = 0.25 * PI * r * r;
            let area = w * h - r * r + quarter;
            let moment =
                0.5 * w * h * h - r * r * (h - 0.5 * r) + quarter * (h - r) + r * r * r / 3.0;
            let ends = [facing(&bar, frame.z()), facing(&bar, -frame.z())];
            let neutral = Plane::new(Frame::from_z(frame.origin(), frame.y()).unwrap());
            for angle in [0.02, 0.14, 0.5, -0.02, -0.14, -0.5] {
                for ends in [&ends[..1], &ends[..]] {
                    let what = format!("r {r}, angle {angle}, {} ends", ends.len());
                    let out = draft_faces(&bar, ends, frame.y(), &neutral, angle);
                    let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let removed = ends.len() as f64 * tan(angle) * moment;
                    close(volume(&out), length * area - removed, &what);
                    let round = faces_where(&out, |s| matches!(s, BrepSurface::Cylinder(_)));
                    assert_eq!((out.faces.len(), round.len()), (7, 1), "{what}");
                }
            }
        }
    }
}

/// A round bar with a flat a small step below its arc. Once the flat has
/// passed the steps, the caps have two sides left, a chord and an arc, and
/// are still there: `V = h (F(b) − F(a) − y (b − a))`, `F` the integral of
/// `√(r² − x²)`, over the part of the chord at height `y` inside the bar.
#[test]
fn a_flat_moved_past_its_steps_leaves_a_segment() {
    let (r, step, height) = (10.0, 0.5, 6.0);
    let half = |x: f64| {
        let top = (r * r - x * x).max(0.0).sqrt();
        0.5 * (x * top + r * r * atan2(x, top))
    };
    for frame in frames() {
        // Steps at both ends of the arc, then at the far end only.
        for end in [(-10.0, 0.0), (-6.0, 8.0)] {
            let outer = vec![
                line(r, 0.0),
                arc(end, (0.0, 0.0)),
                line(end.0, -step),
                line(r, -step),
            ];
            let bar = extruded(&frame, outer, height);
            let flat = facing(&bar, -frame.y());
            for (distance, faces) in [
                (0.3, 6),
                (-0.3, 6),
                (-0.8, 5),
                (-3.0, 5),
                (-7.5, 5),
                (-9.5, 4),
            ] {
                let what = format!("arc to {end:?}, flat by {distance}");
                let y = -step - distance;
                let reach = if y > 0.0 { (r * r - y * y).sqrt() } else { r };
                let from = end.0.max(-reach);
                let area = half(reach) - half(from) - y * (reach - from);
                let out = offset_faces(&bar, &[(flat, distance)]);
                let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                close(volume(&out), height * area, &what);
                let faces = if faces == 5 && end.0 == -r { 4 } else { faces };
                assert_eq!(out.faces.len(), faces, "{what}");
            }
            // A drafted flat passes the steps at one cap only: no solid but
            // the right one may come out, and today none does.
            let neutral = Plane::new(frame);
            for angle in [0.1, 0.3] {
                let out = draft_faces(&bar, &[flat], frame.z(), &neutral, angle);
                assert!(
                    matches!(out, Err(ResurfaceError::EdgeReverses { .. })),
                    "{angle}: {:?}",
                    out.map(|b| volume(&b))
                );
            }
        }
    }
}

/// A wall drafted flatter than the chamfer above it crosses the chamfer the
/// other way than before: refused, not built with the two exchanged.
#[test]
fn a_wall_leaning_past_its_chamfer_is_refused() {
    for frame in frames() {
        let outer = vec![
            line(4.0, 0.0),
            line(4.0, 1.5),
            line(3.5, 2.0),
            line(0.0, 2.0),
            line(0.0, 0.0),
        ];
        let bar = extruded(&frame, outer, 3.0);
        let wall = facing(&bar, frame.x());
        let neutral = Plane::new(Frame::from_z(frame.origin(), frame.y()).unwrap());
        let lean = |angle| draft_faces(&bar, &[wall], frame.y(), &neutral, angle);
        // Up to the chamfer the wall ends on it, at height y with
        // 4 − y tan θ = 5.5 − y.
        let t = tan(0.2);
        let y = 1.5 / (1.0 - t);
        let section = 0.5 * y * (8.0 - y * t) + 0.5 * (2.0 - y) * (9.0 - y);
        close(volume(&lean(0.2).unwrap()), 3.0 * section, "leaning wall");
        let past = lean(1.0);
        assert!(
            matches!(past, Err(ResurfaceError::TangencyGained { .. })),
            "{:?}",
            past.map(|b| volume(&b))
        );
    }
}
