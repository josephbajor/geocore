//! Shells and offsets whose blends, steps, holes and bosses vanish, against
//! closed forms, on either side of the vanishing and inside the guard band.

use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec3};

use super::tests::{
    PI, all_faces, close, faces_where, facing, frames, line, plane_normal, polygon, rounded,
    rounded_area, rounded_perimeter,
};
use super::*;
use crate::blend::{EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{BrepSurface, EdgeSpan};
use crate::build::{self, Profile, ProfileSegment};
use crate::check::check_orientation;
use crate::measure;
use crate::resurface::carrier::curve_eval;
use crate::tess::{TessOptions, tessellate};

/// `1/√2` legs: a chamfer of leg `d` keeps `d − SHRINK·t` of it when both
/// walls and the chamfer move in by `t`.
const SHRINK: f64 = 2.0 - core::f64::consts::SQRT_2;

/// A valid form of the given volume, and a mesh of it that agrees within
/// what its chords cut off.
pub(super) fn assert_solid(brep: &Brep, volume: f64, what: &str) {
    check_brep(brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_orientation(brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    close(measure::volume(brep).unwrap(), volume, what);
    let chord = 1e-3;
    let mesh = tessellate(brep, &TessOptions::new(chord)).unwrap_or_else(|e| panic!("{what}: {e}"));
    let slack = chord * measure::area(brep).unwrap();
    assert!(
        (mesh.volume() - volume).abs() <= slack,
        "{what}: mesh {}",
        mesh.volume()
    );
}

/// Edges with a point satisfying `keep`, in `frame`'s coordinates: the
/// middle of the edge and its unit tangent there.
pub(super) fn edges_where(
    brep: &Brep,
    frame: &Frame,
    keep: impl Fn(Vec3, Vec3) -> bool,
) -> Vec<EdgeIx> {
    let local = |v: Vec3| Vec3::new(v.dot(frame.x()), v.dot(frame.y()), v.dot(frame.z()));
    (0..brep.edges.len())
        .filter(|&e| {
            let edge = &brep.edges[e];
            let t = match edge.span {
                EdgeSpan::Bounded { range, .. } => 0.5 * (range.0 + range.1),
                EdgeSpan::Ring => 0.0,
            };
            let (p, d) = curve_eval(&brep.curves[edge.curve.0], t);
            keep(local(p - frame.origin()), local(d.normalized().unwrap()))
        })
        .map(EdgeIx)
        .collect()
}

/// The uprights of a block centred on `frame`, or those and the bottom
/// edges, or all.
pub(super) fn block_edges(brep: &Brep, frame: &Frame, which: &str) -> Vec<EdgeIx> {
    edges_where(brep, frame, |p, d| match which {
        "uprights" => d.z.abs() > 0.5,
        "all but top" => d.z.abs() > 0.5 || p.z < 0.0,
        _ => true,
    })
}

/// `∫` of the inset of a quarter-round of radius `r` over its height, and
/// of the inset squared.
fn round_moments(r: f64) -> (f64, f64) {
    (r * r * (1.0 - PI / 4.0), r * r * r * (5.0 / 3.0 - PI / 2.0))
}

/// A box with the given edges rounded by `r` (sphere corners where three
/// meet); sharp for `r <= 0`.
pub(super) fn rounded_box([l, w, h]: [f64; 3], which: &str, r: f64) -> f64 {
    let r = r.max(0.0);
    let (runs, corners) = match which {
        "uprights" => (4.0 * h, 0.0),
        "all but top" => (2.0 * (l + w - 4.0 * r) + 4.0 * (h - r), 4.0),
        _ => (4.0 * (l + w + h - 6.0 * r), 8.0),
    };
    l * w * h - (1.0 - PI / 4.0) * r * r * runs - corners * (1.0 - PI / 6.0) * r * r * r
}

/// The same box with chamfers of leg `d`, mitred where they meet: sections
/// inset by `i` over a chamfered base, `∫ (l−2i)(w−2i) − 2 (d−2i)₊² di`.
fn chamfered_box([l, w, h]: [f64; 3], which: &str, d: f64) -> f64 {
    let d = d.max(0.0);
    let section = l * w - 2.0 * d * d;
    let base = l * w * d - (l + w) * d * d + d * d * d;
    match which {
        "uprights" => section * h,
        "all but top" => section * (h - d) + base,
        _ => section * (h - 2.0 * d) + 2.0 * base,
    }
}

#[test]
fn shells_of_filleted_blocks_keep_shrink_or_drop_the_fillets() {
    blended_blocks(true);
}

#[test]
fn shells_of_chamfered_blocks_keep_shrink_or_drop_the_chamfers() {
    blended_blocks(false);
}

/// Shells of a block with some edges filleted (`round`) or chamfered.
fn blended_blocks(round: bool) {
    let size = [4.0, 3.0, 2.0];
    let b = 0.3;
    for frame in frames() {
        let block = build::block(&frame, size).unwrap();
        for which in ["uprights", "all but top", "all"] {
            let edges = block_edges(&block, &frame, which);
            let (blend, shrink) = if round {
                (EdgeBlend::Fillet { radius: b }, 1.0)
            } else {
                (EdgeBlend::Chamfer { distance: b }, SHRINK)
            };
            let form = if round { rounded_box } else { chamfered_box };
            let solid = blend_edges(&block, &edges, blend).unwrap();
            assert_solid(&solid, form(size, which, b), "blended block");
            let top = facing(&solid, frame.z());
            let open = if which == "all" { vec![] } else { vec![top] };
            let end = b / shrink;
            for t in [0.4 * end, 0.9 * end, end, 1.4 * end] {
                let what = format!("{which} round {round} t {t}");
                let hollow = shell(&solid, &open, t).unwrap_or_else(|e| panic!("{what}: {e}"));
                let [l, w, h] = size;
                let depth = if open.is_empty() { h - 2.0 * t } else { h - t };
                let inner = [l - 2.0 * t, w - 2.0 * t, depth];
                let left = if (t - end).abs() < 1e-12 {
                    0.0
                } else {
                    b - shrink * t
                };
                let cavity = form(inner, which, left);
                assert_solid(&hollow, form(size, which, b) - cavity, &what);
            }
            let shrunk = |t: f64| {
                let moves = all_faces(&solid).into_iter().map(|f| {
                    let kept = !open.contains(&f);
                    (f, if kept { -t } else { t })
                });
                offset_faces(&solid, &moves.collect::<Vec<_>>())
            };
            for off in [1e-6, -1e-4] {
                let t = end + off / shrink;
                let [l, w, h] = size;
                let depth = if open.is_empty() { h - 2.0 * t } else { h };
                let inner = [l - 2.0 * t, w - 2.0 * t, depth];
                let solid = shrunk(t).unwrap();
                // A ball at each of the four or eight corners.
                let balls = if round { edges.len() - 4 } else { 0 };
                let blends = edges.len() + balls;
                let faces = 6 + if off < 0.0 { blends } else { 0 };
                assert_eq!(solid.faces.len(), faces, "{which} round {round} {off}");
                assert_solid(&solid, form(inner, which, -off), "just past");
            }
            // Neither vanished nor not: within ten resolutions of it.
            for off in [3e-8, -3e-8] {
                let got = shrunk(end + off / shrink);
                assert!(
                    matches!(got, Err(OffsetError::AmbiguousGeometry { .. })),
                    "{which} round {round} {off}: {got:?}"
                );
            }
        }
    }
}

fn extruded(
    frame: &Frame,
    outer: Vec<ProfileSegment>,
    holes: Vec<Vec<ProfileSegment>>,
    h: f64,
) -> Brep {
    build::extrude_profile(frame, &Profile { outer, holes }, h).unwrap()
}

pub(super) fn block_at(frame: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let mid = [0, 1, 2].map(|i| 0.5 * (lo[i] + hi[i]));
    let center = frame.point_at(mid[0], mid[1], mid[2]);
    let size = [0, 1, 2].map(|i| hi[i] - lo[i]);
    build::block(&frame.with_origin(center), size).unwrap()
}

/// The planar face with outward normal `n` whose plane is `at` along it
/// from `frame`'s origin.
pub(super) fn wall(brep: &Brep, frame: &Frame, n: Vec3, at: f64) -> FaceIx {
    *faces_where(brep, |s| matches!(s, BrepSurface::Plane(_)))
        .iter()
        .find(|&&f| {
            let BrepSurface::Plane(p) = brep.surfaces[brep.faces[f.0].surface.0] else {
                return false;
            };
            plane_normal(brep, f).is_some_and(|m| (m - n).norm() < 1e-9)
                && ((p.frame().origin() - frame.origin()).dot(n) - at).abs() < 1e-9
        })
        .expect("such a face")
}

#[test]
fn shells_of_a_rounded_prism_lose_the_rim_fillet_before_the_corners() {
    // Corners of radius 0.6, the bottom rim filleted by 0.25: four pipes
    // and four torus patches. The section at inset i of a rounded rectangle
    // is A - P i + pi i^2.
    let (a, b, h, big, small) = (3.0, 2.0, 2.0, 0.6, 0.25);
    let form = |t: f64, h: f64| {
        let (a, b) = (a - t, b - t);
        let (big, small) = ((big - t).max(0.0), (small - t).max(0.0));
        let (inset, square) = round_moments(small);
        rounded_area(a, b, big) * h - rounded_perimeter(a, b, big) * inset + PI * square
    };
    for frame in frames() {
        let prism = extruded(&frame, rounded(a, b, big), Vec::new(), h);
        let rim = edges_where(&prism, &frame, |p, d| p.z.abs() < 1e-9 && d.z.abs() < 0.5);
        assert_eq!(rim.len(), 8);
        let solid = blend_edges(&prism, &rim, EdgeBlend::Fillet { radius: small }).unwrap();
        assert_solid(&solid, form(0.0, h), "rim fillet");
        let top = facing(&solid, frame.z());
        for t in [0.1, 0.25, 0.4, 0.6, 0.75] {
            let hollow = shell(&solid, &[top], t).unwrap_or_else(|e| panic!("{t}: {e}"));
            assert_solid(&hollow, form(0.0, h) - form(t, h - t), &format!("rim {t}"));
        }
    }
}

#[test]
fn shells_of_a_turned_rod_lose_its_rim_blend() {
    // Rod of radius 1.5: a rim fillet or chamfer of 0.3 takes
    // pi (2 R I1 - I2) with I1, I2 the moments of its inset.
    let (r, h, b) = (1.5, 2.0, 0.3);
    for frame in frames() {
        let rod = build::cylinder(&frame, r, h).unwrap();
        let rim = edges_where(&rod, &frame, |p, _| p.z.abs() < 1e-9);
        for round in [true, false] {
            let (blend, shrink) = if round {
                (EdgeBlend::Fillet { radius: b }, 1.0)
            } else {
                (EdgeBlend::Chamfer { distance: b }, SHRINK)
            };
            let form = |t: f64, h: f64| {
                let (r, b) = (r - t, (b - shrink * t).max(0.0));
                let (inset, square) = if round {
                    round_moments(b)
                } else {
                    (0.5 * b * b, b * b * b / 3.0)
                };
                PI * (r * r * h - 2.0 * r * inset + square)
            };
            let solid = blend_edges(&rod, &rim, blend).unwrap();
            assert_solid(&solid, form(0.0, h), "blended rod");
            let top = facing(&solid, frame.z());
            for t in [0.2, b / shrink, 0.7] {
                let cup = shell(&solid, &[top], t).unwrap_or_else(|e| panic!("{round} {t}: {e}"));
                assert_solid(&cup, form(0.0, h) - form(t, h - t), "cup");
                let faces = solid.faces.len() + if t < b / shrink - 1e-9 { 3 } else { 2 };
                assert_eq!(cup.faces.len(), faces);
            }
        }
    }
}

#[test]
fn outward_walls_fill_a_concave_fillet() {
    // An L prism whose inner corner is filleted with radius r: moved out by
    // t the fillet keeps r - t of it.
    let (h, r) = (1.0, 0.4);
    let arms = |t: f64, r: f64| {
        let r = r.max(0.0);
        let sharp = (4.0 + 2.0 * t) * (1.5 + 2.0 * t) + (1.5 + 2.0 * t) * 1.5;
        sharp + (1.0 - PI / 4.0) * r * r
    };
    for frame in frames() {
        let outline = vec![
            line(4.0, 0.0),
            line(4.0, 1.5),
            line(1.5 + r, 1.5),
            ProfileSegment::Arc {
                to: Point2::new(1.5, 1.5 + r),
                center: Point2::new(1.5 + r, 1.5 + r),
                ccw: false,
            },
            line(1.5, 3.0),
            line(0.0, 3.0),
            line(0.0, 0.0),
        ];
        let solid = extruded(&frame, outline, Vec::new(), h);
        assert_solid(&solid, arms(0.0, r) * h, "filleted L");
        let top = facing(&solid, frame.z());
        for t in [0.25, r, 0.6] {
            let tray = shell_outward(&solid, &[top], t).unwrap();
            let volume = arms(t, r - t) * (h + t) - arms(0.0, r) * h;
            assert_solid(&tray, volume, &format!("outward {t}"));
        }
    }
}

#[test]
fn a_face_moved_past_its_chamfer_or_cut_corner_swallows_it() {
    for frame in frames() {
        let (x, y, z) = (frame.x(), frame.y(), frame.z());
        // One chamfer of leg 0.5 between the +x and +y faces.
        let block = block_at(&frame, [0.0; 3], [3.0, 2.0, 1.0]);
        let edge = edges_where(&block, &frame, |p, d| {
            d.z.abs() > 0.5 && p.x > 2.0 && p.y > 1.0
        });
        let solid = blend_edges(&block, &edge, EdgeBlend::Chamfer { distance: 0.5 }).unwrap();
        for s in [0.2, 0.5, 0.8] {
            let left: f64 = (0.5_f64 - s).max(0.0);
            let out = offset_faces(&solid, &[(wall(&solid, &frame, x, 3.0), -s)]).unwrap();
            assert_solid(&out, (3.0 - s) * 2.0 - 0.5 * left * left, "chamfer");
            assert_eq!(out.faces.len(), if left > 0.0 { 7 } else { 6 });
        }
        // A corner cut off by a plane with legs 0.6: a triangle that
        // shrinks to the corner.
        let cut = |legs: [f64; 3]| {
            let n = Vec3::new(1.0 / legs[0], 1.0 / legs[1], 1.0 / legs[2]);
            let n = (x * n.x + y * n.y + z * n.z).normalized().unwrap();
            let on = frame.point_at(3.0 - legs[0], 2.0, 1.0);
            let far = build::block(&Frame::from_z(on + n * 5.0, n).unwrap(), [30.0, 30.0, 10.0]);
            boolean(&block, &far.unwrap(), BoolOp::Subtract).unwrap()
        };
        let solid = cut([0.6, 0.6, 0.6]);
        assert_solid(&solid, 6.0 - 0.036, "cut corner");
        for s in [0.2, 0.6, 0.9] {
            let left: f64 = (0.6_f64 - s).max(0.0);
            let out = offset_faces(&solid, &[(wall(&solid, &frame, x, 3.0), -s)]).unwrap();
            let volume = (3.0 - s) * 2.0 - left * left * left / 6.0;
            assert_solid(&out, volume, "corner");
            assert_eq!(out.faces.len(), if left > 0.0 { 7 } else { 6 });
        }
    }
}

#[test]
fn a_tapered_bevel_is_cut_short_through_a_four_face_vertex() {
    // The +x+y edge bevelled with legs from 0.8 at the bottom to 0.2 at the
    // top. Moved in by s, the +x face meets the +y face directly above the
    // height where the leg is s; at s = 0.2 four faces meet at the top.
    let (low, high) = (0.8, 0.2);
    for frame in frames() {
        let block = block_at(&frame, [0.0; 3], [3.0, 2.0, 1.0]);
        // x + y = 5 - leg(z) with leg(z) = 0.8 - 0.6 z.
        let n = frame.x() - frame.z() * 0.6 + frame.y();
        let n = n.normalized().unwrap();
        let on = frame.point_at(3.0 - low, 2.0, 0.0);
        let far = build::block(&Frame::from_z(on + n * 5.0, n).unwrap(), [30.0, 30.0, 10.0]);
        let solid = boolean(&block, &far.unwrap(), BoolOp::Subtract).unwrap();
        let legs = |s: f64| {
            let (a, b) = (low - s, (high - s).max(0.0));
            (a * a * a - b * b * b) / (6.0 * (low - high))
        };
        assert_solid(&solid, 6.0 - legs(0.0), "bevelled block");
        let side = wall(&solid, &frame, frame.x(), 3.0);
        for (s, faces, vertices) in [
            (0.1, 7, 10),
            (0.2, 7, 9),
            (0.5, 7, 10),
            (0.8, 6, 8),
            (1.1, 6, 8),
        ] {
            let out = offset_faces(&solid, &[(side, -s)]).unwrap_or_else(|e| panic!("{s}: {e}"));
            let left = if s < low { legs(s) } else { 0.0 };
            assert_solid(&out, (3.0 - s) * 2.0 - left, &format!("bevel {s}"));
            assert_eq!(
                (out.faces.len(), out.vertices.len()),
                (faces, vertices),
                "{s}"
            );
        }
    }
}

#[test]
fn holes_of_every_make_close() {
    let (w, d, h) = (6.0, 4.0, 2.0);
    for frame in frames() {
        let y = frame.y();
        let plate = block_at(&frame, [0.0; 3], [w, d, h]);
        let drill = |x: f64, y: f64, from: f64, r: f64| {
            let at = frame.with_origin(frame.point_at(x, y, from));
            build::cylinder(&at, r, 5.0).unwrap()
        };
        let cut = |a: &Brep, b: &Brep| boolean(a, b, BoolOp::Subtract).unwrap();
        let bores = |brep: &Brep, r: f64| {
            faces_where(
                brep,
                |s| matches!(s, BrepSurface::Cylinder(c) if (c.radius() - r).abs() < 1e-9),
            )
        };
        let close_by = |brep: &Brep, faces: &[FaceIx], t: f64| {
            offset_faces(brep, &faces.iter().map(|&f| (f, t)).collect::<Vec<_>>())
        };
        // Blind: the floor goes with the wall.
        let blind = cut(&plate, &drill(2.0, 2.0, 1.0, 0.5));
        for t in [0.5, 0.9] {
            let out = close_by(&blind, &bores(&blind, 0.5), t).unwrap();
            assert_solid(&out, w * d * h, "blind hole");
            assert_eq!(out.faces.len(), 6);
        }
        // Counterbored: closing the bore leaves the counterbore, closing
        // both leaves nothing.
        let stepped = cut(
            &cut(&plate, &drill(2.0, 2.0, -1.0, 0.5)),
            &drill(2.0, 2.0, 1.2, 0.9),
        );
        let out = close_by(&stepped, &bores(&stepped, 0.5), 0.5).unwrap();
        assert_solid(&out, w * d * h - PI * 0.81 * 0.8, "counterbore");
        let both = [
            (bores(&stepped, 0.5)[0], 1.0),
            (bores(&stepped, 0.9)[0], 1.0),
        ];
        assert_solid(
            &offset_faces(&stepped, &both).unwrap(),
            w * d * h,
            "both bores",
        );
        // A slot with round ends: the ends shrink to lines as the flanks
        // meet.
        let arc = |x: f64, y: f64, cx: f64| ProfileSegment::Arc {
            to: Point2::new(x, y),
            center: Point2::new(cx, 2.0),
            ccw: true,
        };
        let track = vec![
            line(3.0, 1.5),
            arc(3.0, 2.5, 3.0),
            line(2.0, 2.5),
            arc(2.0, 1.5, 2.0),
        ];
        let outline = polygon(&[(w, 0.0), (w, d), (0.0, d), (0.0, 0.0)]);
        let long = extruded(&frame, outline, vec![track], h);
        let mut round = bores(&long, 0.5);
        round.extend([wall(&long, &frame, y, 1.5), wall(&long, &frame, -y, -2.5)]);
        for t in [0.3, 0.5, 0.6] {
            let r: f64 = 0.5 - t;
            let r = r.max(0.0);
            let out = close_by(&long, &round, t).unwrap_or_else(|e| panic!("{t}: {e}"));
            assert_solid(&out, (w * d - 2.0 * r - PI * r * r) * h, "round slot");
        }
        // A vent into a cavity: closed, the cavity is one of its own.
        let hollow = shell(&plate, &[], 0.5).unwrap();
        let vented = cut(&hollow, &drill(2.0, 2.0, 1.0, 0.4));
        assert_eq!(vented.solids[0].cavities.len(), 0);
        let out = close_by(&vented, &bores(&vented, 0.4), 0.4).unwrap();
        assert_solid(&out, w * d * h - 5.0 * 3.0 * 1.0, "vent");
        assert_eq!((out.solids.len(), out.solids[0].cavities.len()), (1, 1));
        // A blunt cone tip cannot close: the apex is no face's.
        let sink = build::cone(
            &frame.with_origin(frame.point_at(2.0, 2.0, 1.0)),
            0.5,
            1.5,
            1.0,
        );
        let sunk = cut(&cut(&plate, &drill(2.0, 2.0, -1.0, 0.5)), &sink.unwrap());
        let bore = bores(&sunk, 0.5);
        assert_eq!(
            close_by(&sunk, &bore, 0.5),
            Err(OffsetError::SurfaceCollapses { face: bore[0] })
        );
    }
}

#[test]
fn slots_ribs_and_bosses_disappear() {
    let (w, d, h) = (6.0, 4.0, 2.0);
    for frame in frames() {
        let (x, y, z) = (frame.x(), frame.y(), frame.z());
        let plate = block_at(&frame, [0.0; 3], [w, d, h]);
        // A slot 1 wide and 1 deep across the plate, both walls moved in.
        let slot = block_at(&frame, [2.0, -1.0, 1.0], [3.0, 5.0, 3.0]);
        let slotted = boolean(&plate, &slot, BoolOp::Subtract).unwrap();
        let walls = [
            wall(&slotted, &frame, x, 2.0),
            wall(&slotted, &frame, -x, -3.0),
        ];
        for t in [0.2_f64, 0.5, 0.7] {
            let left: f64 = (1.0 - 2.0 * t).max(0.0);
            let out = offset_faces(&slotted, &walls.map(|f| (f, t))).unwrap();
            assert_solid(&out, w * d * h - left * d, &format!("slot {t}"));
            assert_eq!(out.faces.len(), if left > 0.0 { 10 } else { 6 });
        }
        // A pocket of the same width ending inside the plate.
        let pocket = block_at(&frame, [2.0, 1.0, 1.0], [3.0, 3.0, 3.0]);
        let pocketed = boolean(&plate, &pocket, BoolOp::Subtract).unwrap();
        let walls = [
            wall(&pocketed, &frame, x, 2.0),
            wall(&pocketed, &frame, -x, -3.0),
        ];
        for t in [0.5, 0.7] {
            let out = offset_faces(&pocketed, &walls.map(|f| (f, t))).unwrap();
            assert_solid(&out, w * d * h, "pocket");
            assert_eq!(out.faces.len(), 6);
        }
        // A rectangular boss 1 by 2 by 0.5: moved in on every side, pushed
        // flush, and a round one likewise.
        let pad = block_at(&frame, [2.0, 1.0, 1.5], [3.0, 3.0, 2.5]);
        let padded = boolean(&plate, &pad, BoolOp::Unite).unwrap();
        let sides = [
            wall(&padded, &frame, x, 3.0),
            wall(&padded, &frame, -x, -2.0),
            wall(&padded, &frame, y, 3.0),
            wall(&padded, &frame, -y, -1.0),
        ];
        for t in [0.2_f64, 0.5, 0.8] {
            let out = offset_faces(&padded, &sides.map(|f| (f, -t))).unwrap();
            let left: f64 = (1.0 - 2.0 * t).max(0.0);
            assert_solid(&out, w * d * h + left * (2.0 - 2.0 * t) * 0.5, "pad");
        }
        let lid = wall(&padded, &frame, z, 2.5);
        let flush = offset_faces(&padded, &[(lid, -0.5)]).unwrap();
        assert_solid(&flush, w * d * h, "flush pad");
        assert_eq!((flush.faces.len(), flush.edges.len()), (6, 12));
        // Pushed below the base it would have to become a pocket.
        assert!(offset_faces(&padded, &[(lid, -0.7)]).is_err());

        let post = build::cylinder(&frame.with_origin(frame.point_at(2.0, 2.0, 1.0)), 0.5, 2.0);
        let posted = boolean(&plate, &post.unwrap(), BoolOp::Unite).unwrap();
        let side = faces_where(&posted, |s| matches!(s, BrepSurface::Cylinder(_)))[0];
        let lid = wall(&posted, &frame, z, 3.0);
        for moves in [(side, -0.5), (side, -0.8), (lid, -1.0)] {
            let out = offset_faces(&posted, &[moves]).unwrap();
            assert_solid(&out, w * d * h, "round boss");
            assert_eq!(out.faces.len(), 6);
        }
        assert!(offset_faces(&posted, &[(lid, -1.3)]).is_err());
    }
}

#[test]
fn mitred_fillets_and_bent_rods_shell_along_their_pipes() {
    let [l, w, h] = [4.0, 3.0, 2.0];
    let r = 0.4;
    // Two bottom fillets that mitre: sections inset by i on two sides.
    let form = |t: f64, h: f64| {
        let (inset, square) = round_moments((r - t).max(0.0));
        let (l, w) = (l - 2.0 * t, w - 2.0 * t);
        l * w * h - (l + w) * inset + square
    };
    for frame in frames() {
        let block = build::block(&frame, [l, w, h]).unwrap();
        let edges = edges_where(&block, &frame, |p, d| {
            p.z < 0.0 && d.z.abs() < 0.5 && (p.x > 1.9 || p.y > 1.4)
        });
        assert_eq!(edges.len(), 2);
        let solid = blend_edges(&block, &edges, EdgeBlend::Fillet { radius: r }).unwrap();
        assert_solid(&solid, form(0.0, h), "mitred fillets");
        let top = facing(&solid, frame.z());
        for t in [0.1, 0.4, 0.5] {
            let tray = shell(&solid, &[top], t).unwrap_or_else(|e| panic!("{t}: {e}"));
            assert_solid(&tray, form(0.0, h) - form(t, h - t), &format!("mitre {t}"));
        }

        // A rod bent twice between straight legs, in an S: tori against
        // cylinders and against each other.
        let (rho, bend) = (0.5, 2.0);
        let circle = Profile {
            outer: vec![ProfileSegment::Circle {
                center: Point2::new(0.0, 0.0),
                radius: rho,
            }],
            holes: Vec::new(),
        };
        let quarter = |x: f64| build::PathPiece::Arc {
            radius: bend,
            angle: 0.5 * PI,
            toward: kgeom::vec::Vec2::new(x, 0.0),
        };
        let leg = |length: f64| build::PathPiece::Line { length };
        let path = [leg(1.0), quarter(1.0), quarter(-1.0), leg(1.5)];
        let rod = build::sweep_profile(&frame, &circle, &path).unwrap();
        let length = 2.5 + PI * bend;
        assert_solid(&rod, PI * rho * rho * length, "bent rod");
        for t in [0.1, 0.3] {
            let tube = shell(&rod, &[], t).unwrap_or_else(|e| panic!("{t}: {e}"));
            let bore = PI * (rho - t) * (rho - t) * (length - 2.0 * t);
            assert_solid(&tube, PI * rho * rho * length - bore, "bent tube");
            assert_eq!(tube.solids[0].cavities.len(), 1);
        }
        assert!(matches!(
            shell(&rod, &[], rho),
            Err(OffsetError::SurfaceCollapses { .. })
        ));
    }
}

/// Two bores 0.7 apart: from a thickness of 0.35 on, the walls around them
/// run into each other. Offset faces alone are refused then; the wall of a
/// shell is one body around both, compared with one cut from its parts. At
/// 0.7 the grown end of one bore touches the other bore as it was.
#[test]
fn walls_that_reach_each_other_join() {
    for frame in frames() {
        let bore = |o: [f64; 3], d: Vec3, r: f64| {
            let at = Frame::from_z(frame.point_at(o[0], o[1], o[2]), d).unwrap();
            build::cylinder(&at, r, 9.0).unwrap()
        };
        let cut = |a: &Brep, b: &Brep| boolean(a, b, BoolOp::Subtract).unwrap();
        // The bored block with all its faces a distance `t` further in.
        let within = |t: f64| {
            let block = block_at(&frame, [t; 3], [6.0 - t; 3]);
            let once = cut(&block, &bore([3.0, 2.0, -1.0], frame.z(), 0.3 + t));
            let second = bore([3.0, 3.0 - t, 3.5], frame.y(), 0.3 + t);
            cut(&once, &second)
        };
        let solid = within(0.0);
        let inner = |t: f64| {
            let moves: Vec<_> = all_faces(&solid).into_iter().map(|f| (f, -t)).collect();
            offset_faces(&solid, &moves)
        };
        let wall = |t: f64| measure::volume(&solid).unwrap() - measure::volume(&within(t)).unwrap();
        let thin = inner(0.2).unwrap();
        assert_solid(
            &sew::sew(&solid, &thin, &[]).unwrap(),
            wall(0.2),
            "thin wall",
        );
        for t in [0.4, 0.65, 0.7, 0.8] {
            let refused = inner(t);
            assert!(
                matches!(refused, Err(OffsetError::NotEmbedded { .. })),
                "{t}: {:?}",
                refused.map(|_| ())
            );
            let joined = shell(&solid, &[], t);
            let joined = joined.unwrap_or_else(|e| panic!("{t}: {e:?}"));
            assert_solid(&joined, wall(t), "joined walls");
        }
    }
}
