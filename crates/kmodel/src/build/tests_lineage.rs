//! Sources of generated faces and edges against the motion of the profile's
//! own features, computed here from the caller's input.

use core::f64::consts::PI;
use std::collections::BTreeMap;

use kcore::math::{atan2, sincos};
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::tests_profile::frames;
use super::{
    Draft, DraftPlane, EdgeSource, ExtrudeExtent, Extrusion, FaceSource, Generated, PathPiece,
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, extrude_traced, lowered_entities,
    revolve_traced, sweep_traced,
};
use crate::brep::{BrepSurface, EdgeSpan};
use crate::check::eval_curve;
use crate::materialize::tests::commit;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line { to: p(x, y) }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64, ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: p(x, y),
        center: p(cx, cy),
        ccw,
    }
}

fn circle(cx: f64, cy: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: p(cx, cy),
        radius,
    }]
}

fn loops(profile: &Profile) -> Vec<&Vec<ProfileSegment>> {
    core::iter::once(&profile.outer)
        .chain(&profile.holes)
        .collect()
}

fn end_of(segment: &ProfileSegment) -> Point2 {
    match *segment {
        ProfileSegment::Line { to } | ProfileSegment::Arc { to, .. } => to,
        ProfileSegment::Circle { center, .. } => center,
    }
}

/// Start of segment `index`: vertex `index` of the loop.
fn start_of(segments: &[ProfileSegment], index: usize) -> Point2 {
    end_of(&segments[(index + segments.len() - 1) % segments.len()])
}

fn middle_of(segments: &[ProfileSegment], index: usize) -> Point2 {
    let a = start_of(segments, index);
    match segments[index] {
        ProfileSegment::Line { to } => (a + to) * 0.5,
        ProfileSegment::Arc { to, center, ccw } => {
            let angle = |q: Point2| atan2(q.y - center.y, q.x - center.x);
            let turn = if ccw {
                angle(to) - angle(a)
            } else {
                angle(a) - angle(to)
            }
            .rem_euclid(2.0 * PI);
            let middle = angle(a) + if ccw { 0.5 * turn } else { -0.5 * turn };
            let (sin, cos) = sincos(middle);
            center + p(cos, sin) * (a - center).norm()
        }
        ProfileSegment::Circle { center, radius } => center + p(0.6, 0.8) * radius,
    }
}

fn residual(surface: &BrepSurface, q: Point3) -> f64 {
    let split = |frame: &Frame| {
        let d = q - frame.origin();
        let h = d.dot(frame.z());
        (h, (d - frame.z() * h).norm())
    };
    match surface {
        BrepSurface::Plane(plane) => split(plane.frame()).0.abs(),
        BrepSurface::Cylinder(c) => (split(c.frame()).1 - c.radius()).abs(),
        BrepSurface::Cone(c) => {
            let (h, rho) = split(c.frame());
            let (sin, cos) = sincos(c.half_angle());
            ((rho - c.radius()) * cos - h * sin).abs()
        }
        BrepSurface::Sphere(s) => ((q - s.frame().origin()).norm() - s.radius()).abs(),
        BrepSurface::Torus(t) => {
            let (h, rho) = split(t.frame());
            let r = rho - t.major_radius();
            ((r * r + h * h).sqrt() - t.minor_radius()).abs()
        }
        BrepSurface::Spline(_) => panic!("no such fixture"),
    }
}

/// Check `solid` against `place(q, piece)`, the model position of profile
/// point `q` halfway along a piece of the motion.
///
/// Every segment that sweeps a face, on every piece, must be the source of
/// exactly one face, whose surface holds the middle of the segment there
/// and whose boundary has the lateral edges of the segment's ends; every
/// lateral edge must pass through its vertex there.
fn verify(
    name: &str,
    solid: &Generated,
    profile: &Profile,
    pieces: usize,
    caps: usize,
    sweeps: impl Fn(Point2, Point2) -> bool,
    place: impl Fn(Point2, usize) -> Point3,
) {
    let (brep, lineage) = (&solid.brep, &solid.lineage);
    assert_eq!(lineage.faces.len(), brep.faces.len(), "{name}");
    assert_eq!(lineage.edges.len(), brep.edges.len(), "{name}");
    assert!(lineage.faces.iter().all(|sources| !sources.is_empty()));
    assert!(lineage.edges.iter().all(|sources| !sources.is_empty()));
    let mut face_of = BTreeMap::new();
    for (index, sources) in lineage.faces.iter().enumerate() {
        for source in sources {
            assert_eq!(face_of.insert(*source, index), None, "{name}: {source:?}");
        }
    }
    let mut edge_of = BTreeMap::new();
    for (index, sources) in lineage.edges.iter().enumerate() {
        for source in sources {
            assert_eq!(edge_of.insert(*source, index), None, "{name}: {source:?}");
        }
    }
    let mut expected = caps;
    for (loop_index, segments) in loops(profile).into_iter().enumerate() {
        let whole = matches!(segments[0], ProfileSegment::Circle { .. });
        for segment in 0..segments.len() {
            let ends = [start_of(segments, segment), start_of(segments, segment + 1)];
            for piece in 0..pieces {
                if !whole {
                    let lateral = EdgeSource::Lateral {
                        loop_index,
                        vertex: segment,
                        piece,
                    };
                    if let Some(&edge) = edge_of.get(&lateral) {
                        let record = &brep.edges[edge];
                        let curve = &brep.curves[record.curve.0];
                        let target = place(ends[0], piece);
                        let near = match record.span {
                            EdgeSpan::Bounded { range, .. } => (0..=64)
                                .map(|k| {
                                    let t = range.0 + (range.1 - range.0) * f64::from(k) / 64.0;
                                    (eval_curve(curve, t) - target).norm()
                                })
                                .fold(f64::INFINITY, f64::min),
                            EdgeSpan::Ring => 0.0,
                        };
                        let step = match record.span {
                            EdgeSpan::Bounded { range, .. } => {
                                (eval_curve(curve, range.1) - eval_curve(curve, range.0)).norm()
                            }
                            EdgeSpan::Ring => 0.0,
                        };
                        assert!(near <= step / 32.0 + 1e-9, "{name}: {lateral:?} {near}");
                    }
                }
                if !sweeps(ends[0], ends[1]) && !whole {
                    continue;
                }
                expected += 1;
                let source = FaceSource::Side {
                    loop_index,
                    segment,
                    piece,
                };
                let face = *face_of
                    .get(&source)
                    .unwrap_or_else(|| panic!("{name}: no face for {source:?}"));
                let surface = &brep.surfaces[brep.faces[face].surface.0];
                let off = residual(surface, place(middle_of(segments, segment), piece));
                assert!(off <= 1.0e-9, "{name}: {source:?} is {off} off its face");
                if whole {
                    continue;
                }
                let bounds: Vec<usize> = brep.faces[face]
                    .loops
                    .iter()
                    .flat_map(|boundary| boundary.uses.iter().map(|edge_use| edge_use.edge.0))
                    .collect();
                for vertex in [segment, (segment + 1) % segments.len()] {
                    let lateral = EdgeSource::Lateral {
                        loop_index,
                        vertex,
                        piece,
                    };
                    if let Some(edge) = edge_of.get(&lateral) {
                        assert!(bounds.contains(edge), "{name}: {lateral:?}");
                    }
                }
            }
        }
    }
    assert_eq!(face_of.len(), expected, "{name}");
    // The store entities found for the form are those carrying it.
    let mut store = Store::new();
    let (bodies, _) = commit(&mut store, brep, FullCommitRequirement::AllowIndeterminate);
    let lowered = lowered_entities(brep, &store, bodies[0])
        .unwrap_or_else(|| panic!("{name}: no correspondence with the store"));
    for (index, face) in lowered.faces.iter().enumerate() {
        use ktopo::geom::SurfaceGeom;
        let class = match store.get(store.get(*face).unwrap().surface()).unwrap() {
            SurfaceGeom::Plane(s) => BrepSurface::Plane(*s),
            SurfaceGeom::Cylinder(s) => BrepSurface::Cylinder(*s),
            SurfaceGeom::Cone(s) => BrepSurface::Cone(*s),
            SurfaceGeom::Sphere(s) => BrepSurface::Sphere(*s),
            SurfaceGeom::Torus(s) => BrepSurface::Torus(*s),
            other => panic!("{name}: {other:?}"),
        };
        for source in &lineage.faces[index] {
            if let FaceSource::Side {
                loop_index,
                segment,
                piece,
            } = *source
            {
                let middle = middle_of(loops(profile)[loop_index], segment);
                assert!(residual(&class, place(middle, piece)) <= 1.0e-9, "{name}");
            }
        }
    }
    let distinct: std::collections::HashSet<_> = lowered.edges.iter().collect();
    assert_eq!(distinct.len(), brep.edges.len(), "{name}");
}

/// A profile with lines, arcs, a round hole and a slot hole, its outer loop
/// clockwise and the slot counter-clockwise, all at `x > 0.5`.
fn mixed() -> Profile {
    Profile {
        outer: vec![
            line(1.0, 4.0),
            line(5.0, 4.0),
            arc(6.0, 3.0, 5.0, 3.0, false),
            line(6.0, 0.0),
            line(1.0, 0.0),
        ],
        holes: vec![
            circle(4.5, 2.0, 0.5),
            vec![
                line(3.0, 1.0),
                arc(3.0, 2.0, 3.0, 1.5, true),
                line(2.0, 2.0),
                arc(2.0, 1.0, 2.0, 1.5, true),
            ],
        ],
    }
}

#[test]
fn extrusions_and_drafts_map_every_segment() {
    let profile = mixed();
    for frame in frames() {
        for (backward, forward) in [(0.0, 2.0), (1.0, 1.0)] {
            for draft in [None, Some(DraftPlane::Through), Some(DraftPlane::Split)] {
                let slope = if draft.is_some() { 0.05 } else { 0.0 };
                let extrusion = Extrusion {
                    extent: ExtrudeExtent::TwoSided { forward, backward },
                    draft: draft.map(|plane| Draft {
                        angle: atan2(slope, 1.0),
                        plane,
                    }),
                };
                let solid = extrude_traced(&frame, &profile, &extrusion).unwrap();
                let bands: Vec<(f64, f64)> = if draft == Some(DraftPlane::Split) && backward > 0.0 {
                    vec![(-backward, 0.0), (0.0, forward)]
                } else {
                    vec![(-backward, forward)]
                };
                // Undrafted, or through the profile plane at height zero:
                // the profile itself is on every side. Split bands are
                // probed at the profile plane, their common edge.
                let place = |q: Point2, piece: usize| {
                    let height = match draft {
                        None => 0.5 * (bands[piece].0 + bands[piece].1),
                        Some(_) => 0.0,
                    };
                    frame.point_at(q.x, q.y, height)
                };
                verify(
                    "extrusion",
                    &solid,
                    &profile,
                    bands.len(),
                    2,
                    |_, _| true,
                    place,
                );
                assert_eq!(solid.lineage.faces[0], [FaceSource::StartCap]);
                assert_eq!(solid.lineage.faces[1], [FaceSource::EndCap]);
            }
        }
    }
}

#[test]
fn revolutions_map_every_segment_off_the_axis() {
    // Its left side on the axis x = 0.
    let on_axis = Profile {
        outer: vec![
            line(3.0, 0.0),
            line(2.0, 2.0),
            arc(0.0, 4.0, 0.0, 2.0, true),
            line(0.0, 0.0),
        ],
        holes: vec![circle(1.0, 1.0, 0.25)],
    };
    for frame in frames() {
        for profile in [&on_axis, &mixed()] {
            for direction in [1.0, -1.0] {
                for angle in [None, Some(2.0), Some(-1.25)] {
                    let axis = RevolveAxis {
                        origin: p(0.0, 1.0),
                        direction: Vec2::new(0.0, direction),
                    };
                    let sweep = angle.map_or(RevolveSweep::Full, RevolveSweep::Angle);
                    let solid = revolve_traced(&frame, profile, axis, sweep).unwrap();
                    let turn = 0.5 * angle.unwrap_or(1.0) * direction;
                    // About +y: x toward -z.
                    let (sin, cos) = sincos(turn);
                    let place = |q: Point2, _: usize| frame.point_at(q.x * cos, q.y, -q.x * sin);
                    verify(
                        "revolution",
                        &solid,
                        profile,
                        1,
                        if angle.is_some() { 2 } else { 0 },
                        |a, b| a.x > 0.0 || b.x > 0.0,
                        place,
                    );
                    // The start cap is in the profile's plane.
                    for (face, sources) in solid.brep.faces.iter().zip(&solid.lineage.faces) {
                        if sources[..] == [FaceSource::StartCap] {
                            let surface = &solid.brep.surfaces[face.surface.0];
                            assert!(residual(surface, frame.point_at(2.0, 1.0, 0.0)) <= 1e-12);
                            assert!(residual(surface, frame.point_at(5.0, -3.0, 0.0)) <= 1e-12);
                        }
                    }
                }
            }
        }
    }
}

/// Midpoints of the pieces of a path, as placements of the profile plane.
fn stations(frame: &Frame, path: &[PathPiece]) -> Vec<[Vec3; 4]> {
    let turn = |v: Vec3, axis: Vec3, angle: f64| {
        let (sin, cos) = sincos(angle);
        v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos))
    };
    let mut at = [frame.origin(), frame.x(), frame.y(), frame.z()];
    let mut out = Vec::new();
    for piece in path {
        let moved = |f: f64| match *piece {
            PathPiece::Line { length } => [at[0] + at[3] * (length * f), at[1], at[2], at[3]],
            PathPiece::Arc {
                radius,
                angle,
                toward,
            } => {
                let w = (at[1] * toward.x + at[2] * toward.y) / toward.norm();
                let axis = at[3].cross(w);
                let center = at[0] + w * radius;
                let r = |v| turn(v, axis, angle * f);
                [center + r(at[0] - center), r(at[1]), r(at[2]), r(at[3])]
            }
        };
        out.push(moved(0.5));
        at = moved(1.0);
    }
    out
}

fn bend(radius: f64, angle: f64, x: f64, y: f64) -> PathPiece {
    PathPiece::Arc {
        radius,
        angle,
        toward: Vec2::new(x, y),
    }
}

fn run(length: f64) -> PathPiece {
    PathPiece::Line { length }
}

#[test]
fn sweeps_map_every_segment_on_every_piece_of_the_path() {
    let half = 0.5 * PI;
    // Path, whether closed.
    let paths = [
        (vec![run(3.0)], false),
        (vec![run(3.0), bend(9.0, half, 1.0, 0.0), run(2.0)], false),
        // Bends in two planes, and pieces that continue one carrier.
        (
            vec![
                run(1.0),
                run(2.0),
                bend(9.0, 0.5, 1.0, 0.0),
                bend(9.0, 0.7, 1.0, 0.0),
                run(4.0),
                bend(8.0, 1.0, 0.0, 1.0),
            ],
            false,
        ),
        // A racetrack begun in the middle of a straight.
        (
            vec![
                run(3.0),
                bend(9.0, PI, 1.0, 0.0),
                run(7.0),
                bend(9.0, PI, 1.0, 0.0),
                run(4.0),
            ],
            true,
        ),
    ];
    for frame in frames() {
        for profile in [
            mixed(),
            Profile {
                outer: circle(0.0, 0.0, 1.0),
                holes: vec![circle(0.0, 0.0, 0.5)],
            },
        ] {
            for (path, closed) in &paths {
                let solid = sweep_traced(&frame, &profile, path).unwrap();
                let stations = stations(&frame, path);
                let place = |q: Point2, piece: usize| {
                    let [o, u, v, _] = stations[piece];
                    o + u * q.x + v * q.y
                };
                verify(
                    "sweep",
                    &solid,
                    &profile,
                    path.len(),
                    if *closed { 0 } else { 2 },
                    |_, _| true,
                    place,
                );
            }
        }
    }
}

/// The whole map of one elbow of a square bar, bent in the plane of two of
/// its sides: those two are single faces.
#[test]
fn an_elbow_joins_its_flat_sides_and_keeps_the_junctions() {
    let bar = Profile {
        outer: vec![
            line(1.0, -1.0),
            line(1.0, 1.0),
            line(-1.0, 1.0),
            line(-1.0, -1.0),
        ],
        holes: Vec::new(),
    };
    let path = [run(2.0), bend(3.0, 0.5 * PI, 1.0, 0.0), run(1.0)];
    for frame in frames() {
        let solid = sweep_traced(&frame, &bar, &path).unwrap();
        let side = |segment, piece| FaceSource::Side {
            loop_index: 0,
            segment,
            piece,
        };
        let mut faces = solid.lineage.faces.clone();
        faces.sort_unstable();
        let mut expected = vec![vec![FaceSource::StartCap], vec![FaceSource::EndCap]];
        // Segments 0 and 2 lie in planes of constant y.
        expected.push((0..3).map(|piece| side(0, piece)).collect());
        expected.push((0..3).map(|piece| side(2, piece)).collect());
        for segment in [1, 3] {
            expected.extend((0..3).map(|piece| vec![side(segment, piece)]));
        }
        expected.sort_unstable();
        assert_eq!(faces, expected);
        // Junction edges survive only beside the bent sides.
        let mut junctions: Vec<EdgeSource> = solid
            .lineage
            .edges
            .concat()
            .into_iter()
            .filter(|source| matches!(source, EdgeSource::Junction { .. }))
            .collect();
        junctions.sort_unstable();
        let junction = |segment, piece| EdgeSource::Junction {
            loop_index: 0,
            segment,
            piece,
        };
        assert_eq!(
            junctions,
            [
                junction(1, 1),
                junction(1, 2),
                junction(3, 1),
                junction(3, 2)
            ]
        );
        crate::check::check_brep(&solid.brep, Tolerances::default()).unwrap();
    }
}
