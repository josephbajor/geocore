//! Faces deleted from solids with a feature, against the solids built
//! without it.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2, Vec3};

use super::heal::delete_tracked;
use super::tests::{frames, line, polygon};
use super::*;
use crate::blend::{EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::build::{self, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::embed::check_embedding;
use crate::measure;
use crate::ssi::solids::{BORES, bored_shaft, placements};

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Unite).unwrap()
}

fn at(frame: &Frame, o: [f64; 3], z: [f64; 3]) -> Frame {
    let v = frame.x() * z[0] + frame.y() * z[1] + frame.z() * z[2];
    Frame::from_z(frame.point_at(o[0], o[1], o[2]), v).unwrap()
}

/// The box between two corners.
fn block(frame: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let mid = [0, 1, 2].map(|i| 0.5 * (lo[i] + hi[i]));
    let size = [0, 1, 2].map(|i| hi[i] - lo[i]);
    build::block(
        &frame.with_origin(frame.point_at(mid[0], mid[1], mid[2])),
        size,
    )
    .unwrap()
}

fn rod(frame: &Frame, o: [f64; 3], z: [f64; 3], r: f64, h: f64) -> Brep {
    build::cylinder(&at(frame, o, z), r, h).unwrap()
}

/// The faces of `solid` on no carrier of `plain`, whole faces or not.
fn extra(solid: &Brep, plain: &Brep) -> Vec<FaceIx> {
    let scale = 100.0;
    let known = |s: &BrepSurface| {
        plain.surfaces.iter().any(|t| {
            let same = vanish::layer(s, t, scale, Vec3::default());
            same.is_ok_and(|l| l.is_some_and(|l| l.distance.abs() < 1e-9))
        })
    };
    let faces = solid.faces.iter().enumerate();
    faces
        .filter(|(_, f)| !known(&solid.surfaces[f.surface.0]))
        .map(|(i, _)| FaceIx(i))
        .collect()
}

/// `healed` is `plain`: volume, area, faces, edges, vertices.
fn assert_same(healed: &Brep, plain: &Brep, what: &str) {
    let t = Tolerances::default();
    crate::check::check_brep(healed, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    crate::check::check_orientation(healed, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let general = |c: &BrepCurve| matches!(c, BrepCurve::Intersection(_));
    if !healed.curves.iter().any(general) {
        check_embedding(healed, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    }
    let close = |a: f64, b: f64, of: &str| {
        assert!((a - b).abs() <= 1e-10 * b.abs(), "{what} {of}: {a} vs {b}");
    };
    let volume = |b: &Brep| measure::volume(b).unwrap();
    close(volume(healed), volume(plain), "volume");
    let area = |b: &Brep| measure::area(b).unwrap();
    close(area(healed), area(plain), "area");
    let counts = |b: &Brep| {
        [
            b.faces.len(),
            b.edges.len(),
            b.vertices.len(),
            b.solids.len(),
        ]
    };
    assert_eq!(counts(healed), counts(plain), "{what}");
    for v in &healed.vertices {
        let near = plain.vertices.iter().map(|w| w.point.dist(v.point));
        assert!(near.fold(f64::INFINITY, f64::min) < 1e-9, "{what}: vertex");
    }
}

/// A solid with a feature, the solid without it, and the feature's faces:
/// those on carriers the plain solid does not have.
fn features(f: &Frame) -> Vec<(&'static str, Brep, Brep)> {
    let up = [0.0, 0.0, 1.0];
    let plate = block(f, [0.0; 3], [8.0, 6.0, 3.0]);
    let bore = |r: f64, z: f64, h: f64| rod(f, [3.0, 3.0, z], up, r, h);
    let mut out = vec![
        (
            "through hole",
            cut(&plate, &bore(1.0, -1.0, 5.0)),
            plate.clone(),
        ),
        (
            "blind hole",
            cut(&plate, &bore(1.0, 1.0, 5.0)),
            plate.clone(),
        ),
        (
            "pocket",
            cut(&plate, &block(f, [2.0, 2.0, 1.0], [5.0, 4.0, 4.0])),
            plate.clone(),
        ),
        (
            "round boss",
            unite(&plate, &bore(1.0, 2.0, 3.0)),
            plate.clone(),
        ),
        (
            "boss",
            unite(&plate, &block(f, [2.0, 2.0, 1.0], [5.0, 4.0, 4.0])),
            plate.clone(),
        ),
        // Openings in several faces.
        (
            "slot",
            cut(&plate, &block(f, [2.0, -1.0, 1.0], [5.0, 7.0, 4.0])),
            plate.clone(),
        ),
        (
            "notch in an edge",
            cut(&plate, &block(f, [2.0, -1.0, 1.0], [5.0, 2.0, 4.0])),
            plate.clone(),
        ),
        (
            "notch in a corner",
            cut(&plate, &block(f, [-1.0, -1.0, 1.0], [2.0, 2.0, 4.0])),
            plate.clone(),
        ),
        (
            "round notch",
            cut(&plate, &rod(f, [3.0, 0.0, 1.0], up, 1.0, 4.0)),
            plate.clone(),
        ),
    ];
    // Stepped holes: down to the bore, and down to the plate.
    let drilled = cut(&plate, &bore(0.5, -1.0, 5.0));
    let sink = build::cone(&at(f, [3.0, 3.0, 2.5], up), 0.5, 1.5, 1.0).unwrap();
    let sunk = cut(&drilled, &sink);
    out.push(("countersink", sunk.clone(), drilled.clone()));
    out.push(("countersunk hole", sunk, plate.clone()));
    out.push((
        "counterbore",
        cut(&drilled, &bore(1.0, 2.0, 3.0)),
        drilled.clone(),
    ));
    let twice = cut(&drilled, &rod(f, [5.5, 3.0, -1.0], up, 0.4, 5.0));
    let wide = block(f, [2.0, 2.0, 2.0], [6.5, 4.0, 4.0]);
    out.push(("a recess over two bores", cut(&twice, &wide), twice));
    // A boss in a pocket: the ring around it is filled.
    let moat = cut(&bore(2.0, 1.0, 3.0), &bore(1.0, 0.0, 5.0));
    out.push(("moat", cut(&plate, &moat), plate.clone()));
    let moat = cut(
        &block(f, [1.0, 1.0, 1.0], [7.0, 5.0, 4.0]),
        &block(f, [3.0, 2.0, 0.0], [5.0, 4.0, 5.0]),
    );
    out.push(("square moat", cut(&plate, &moat), plate.clone()));
    // Shafts.
    let shaft = rod(f, [0.0; 3], up, 2.0, 9.0);
    let ring = |z: f64| {
        cut(
            &rod(f, [0.0, 0.0, z], up, 3.0, 1.0),
            &rod(f, [0.0, 0.0, z - 1.0], up, 1.5, 3.0),
        )
    };
    out.push(("groove", cut(&shaft, &ring(4.0)), shaft.clone()));
    out.push((
        "collar",
        unite(&shaft, &rod(f, [0.0, 0.0, 4.0], up, 3.0, 1.0)),
        shaft.clone(),
    ));
    out.push((
        "keyway",
        cut(&shaft, &block(f, [1.0, -0.4, 5.0], [3.0, 0.4, 10.0])),
        shaft.clone(),
    ));
    // A bent wall between two flats, and an inner corner.
    let bent = vec![
        (0.0, 0.0),
        (9.0, 0.0),
        (9.0, 2.0),
        (4.0, 2.0),
        (3.0, 5.0),
        (0.0, 7.0),
    ];
    let bent = Profile {
        outer: polygon(&bent),
        holes: Vec::new(),
    };
    let bent = build::extrude_profile(f, &bent, 4.0).unwrap();
    let hole = rod(f, [2.0, 2.0, -1.0], up, 0.7, 6.0);
    out.push(("hole beside a corner", cut(&bent, &hole), bent));
    out
}

#[test]
fn a_deleted_feature_leaves_the_solid_without_it() {
    let mut wrong = Vec::new();
    for frame in frames() {
        for (name, solid, plain) in features(&frame) {
            let faces = extra(&solid, &plain);
            assert!(!faces.is_empty(), "{name}");
            match delete_faces(&solid, &faces) {
                Ok(healed) => assert_same(&healed, &plain, name),
                Err(e) => wrong.push(format!("{name}: {faces:?} {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

fn blends(f: &Frame, only: &str) -> Vec<(String, Brep, Brep)> {
    let plate = block(f, [0.0; 3], [8.0, 6.0, 3.0]);
    let up = [0.0, 0.0, 1.0];
    let shaft = rod(f, [0.0; 3], up, 2.0, 5.0);
    let step = unite(&shaft, &rod(f, [0.0; 3], up, 4.0, 2.0));
    let boss = unite(&plate, &rod(f, [3.0, 3.0, 2.0], up, 1.0, 3.0));
    let outer = vec![
        line(6.0, 0.0),
        ProfileSegment::Arc {
            to: Point2::new(8.0, 2.0),
            center: Point2::new(6.0, 2.0),
            ccw: true,
        },
        line(8.0, 6.0),
        line(0.0, 6.0),
        line(0.0, 0.0),
    ];
    let rounded = build::extrude_profile(
        f,
        &Profile {
            outer,
            holes: Vec::new(),
        },
        3.0,
    )
    .unwrap();
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    let outer = polygon(&[(6.0, 0.0), (6.0, 3.0), (3.0, 3.0), (3.0, 0.0)]);
    let arc = build::revolve_profile(
        f,
        &Profile {
            outer,
            holes: Vec::new(),
        },
        axis,
        RevolveSweep::Angle(1.3),
    )
    .unwrap();
    let wedge = polygon(&[(0.0, 0.0), (8.0, 0.0), (5.0, 5.0), (1.0, 4.0)]);
    let wedge = build::extrude_profile(
        f,
        &Profile {
            outer: wedge,
            holes: Vec::new(),
        },
        3.0,
    )
    .unwrap();
    let hex: Vec<(f64, f64)> = vec![
        (4.0, 0.0),
        (2.0, 3.5),
        (-2.0, 3.5),
        (-4.0, 0.0),
        (-2.0, -3.5),
        (2.0, -3.5),
    ];
    let hex = build::extrude_profile(
        f,
        &Profile {
            outer: polygon(&hex),
            holes: Vec::new(),
        },
        3.0,
    )
    .unwrap();
    let mut out = Vec::new();
    for (name, plain) in [
        ("plate", plate),
        ("shaft", shaft),
        ("step", step),
        ("boss", boss),
        ("rounded", rounded),
        ("arc", arc),
        ("wedge", wedge),
        ("hexagon", hex),
    ] {
        if name != only {
            continue;
        }
        let middle = |e: usize| {
            let samples = edge_samples(&plain, &plain.edges[e]);
            f.to_local(samples[1])
        };
        let n = plain.edges.len();
        let top = (0..n)
            .map(|e| middle(e).z)
            .fold(f64::NEG_INFINITY, f64::max);
        let choose = |keep: &dyn Fn(Vec3, usize) -> bool| -> Vec<EdgeIx> {
            (0..n).filter(|&e| keep(middle(e), e)).map(EdgeIx).collect()
        };
        for (which, edges) in [
            ("first", vec![EdgeIx(0)]),
            ("last", vec![EdgeIx(n - 1)]),
            ("top", choose(&|p, _| (p.z - top).abs() < 1e-9)),
            ("uprights", choose(&|p, _| p.z > 1e-9 && p.z < top - 1e-9)),
            ("every", choose(&|_, _| true)),
        ] {
            for (kind, blend) in [
                ("fillet", EdgeBlend::Fillet { radius: 0.3 }),
                ("chamfer", EdgeBlend::Chamfer { distance: 0.3 }),
            ] {
                if let Ok(solid) = blend_edges(&plain, &edges, blend) {
                    out.push((format!("{name} {which} {kind}"), solid, plain.clone()));
                }
            }
        }
    }
    out
}

/// Delete blends of the named solid, of single edges up to all.
fn restore(only: &str) {
    let mut wrong = Vec::new();
    let mut count = 0;
    for frame in frames() {
        for (name, solid, plain) in blends(&frame, only) {
            count += 1;
            let faces = extra(&solid, &plain);
            if faces.is_empty() {
                continue;
            }
            match delete_faces(&solid, &faces) {
                Ok(healed) => assert_same(&healed, &plain, &name),
                Err(e) => wrong.push(format!("{name}: {faces:?} {e:?}")),
            }
        }
    }
    assert!(count >= 10, "{only}: {count}");
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_plate() {
    restore("plate");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_shaft() {
    restore("shaft");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_stepped_shaft() {
    restore("step");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_plate_with_a_boss() {
    restore("boss");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_rounded_plate() {
    restore("rounded");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_ring_sector() {
    restore("arc");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_wedge() {
    restore("wedge");
}

#[test]
fn a_deleted_blend_restores_the_sharp_edge_of_a_hexagon() {
    restore("hexagon");
}

/// With next to no work allowed, a deletion is made rightly or stops at the
/// limit; it never says that there is no closing.
#[test]
fn a_deletion_stops_at_its_work_limit() {
    let mut stopped = 0;
    for (what, solid, plain) in features(&Frame::world()) {
        match delete_tracked(&solid, &extra(&solid, &plain), 1) {
            Ok((healed, _)) => assert_same(&healed, &plain, what),
            Err(ResurfaceError::SearchExhausted { .. }) => stopped += 1,
            Err(other) => panic!("{what}: {other:?}"),
        }
    }
    assert!(stopped > 0);
}

/// Slopes that meet in one point: the frustum becomes the pyramid.
#[test]
fn a_deleted_top_lets_four_slopes_meet() {
    for f in frames() {
        let base = block(&f, [-3.0, -2.0, 0.0], [3.0, 2.0, 1.5]);
        let sides = faces_beside(&base, f.z());
        // Slopes through one apex at height 4 and the base's edges.
        let neutral = kgeom::surface::Plane::new(f);
        let slope = |n: Vec3, half: f64| {
            let side: Vec<FaceIx> = sides
                .iter()
                .copied()
                .filter(|&s| super::tests::plane_normal(&base, s).unwrap().dot(n).abs() > 0.5)
                .collect();
            (side, kcore::math::atan2(half, 4.0))
        };
        let (x, a) = slope(f.x(), 3.0);
        let (y, b) = slope(f.y(), 2.0);
        let once = draft_faces(&base, &x, f.z(), &neutral, a).unwrap();
        let frustum = draft_faces(&once, &y, f.z(), &neutral, b).unwrap();
        let top = super::tests::facing(&frustum, f.z());
        let healed = delete_faces(&frustum, &[top]).unwrap();
        let volume = measure::volume(&healed).unwrap();
        assert!((volume - 32.0).abs() < 1e-11, "{volume}");
        let counts = [
            healed.faces.len(),
            healed.edges.len(),
            healed.vertices.len(),
        ];
        assert_eq!(counts, [5, 8, 5]);
        check_embedding(&healed, Tolerances::default()).unwrap();
    }
}

/// The faces parallel to `n`.
fn faces_beside(brep: &Brep, n: Vec3) -> Vec<FaceIx> {
    let normal = |f: &FaceIx| super::tests::plane_normal(brep, *f);
    let all = (0..brep.faces.len()).map(FaceIx);
    all.filter(|f| normal(f).is_some_and(|m| m.dot(n).abs() < 1e-9))
        .collect()
}

/// A bore whose rims are intersection curves is filled.
#[test]
fn a_bore_across_a_shaft_is_deleted() {
    for place in placements() {
        for (name, bore) in BORES {
            let solid = bored_shaft(name, &place, bore);
            let walls = super::tests::faces_where(
                &solid.brep,
                |s| matches!(s, BrepSurface::Cylinder(c) if c.radius() == bore.radius),
            );
            assert_eq!(walls.len(), 1, "{name}");
            let healed =
                delete_faces(&solid.brep, &walls).unwrap_or_else(|e| panic!("{name}: {e}"));
            let volume = core::f64::consts::PI * bore.shaft * bore.shaft * 2.0 * bore.half;
            let found = measure::volume(&healed).unwrap();
            assert!(
                (found - volume).abs() < 1e-10 * volume,
                "{name}: {found} {volume}"
            );
            assert_eq!(healed.faces.len(), 3, "{name}");
        }
    }
}

/// Features apart from each other are healed one after the other, and
/// faces that stay keep to themselves.
#[test]
fn several_features_are_deleted_together() {
    for f in frames() {
        let up = [0.0, 0.0, 1.0];
        let plate = block(&f, [0.0; 3], [12.0, 6.0, 3.0]);
        let holed = cut(&plate, &rod(&f, [9.0, 3.0, -1.0], up, 1.0, 5.0));
        let pocket = block(&f, [2.0, 2.0, 1.0], [5.0, 4.0, 4.0]);
        let both = cut(&holed, &pocket);
        let edges = edge_near(&both, f.point_at(0.0, 0.0, 1.5));
        let solid = blend_edges(&both, &edges, EdgeBlend::Fillet { radius: 0.5 }).unwrap();
        assert_same(
            &delete_faces(&solid, &extra(&solid, &plate)).unwrap(),
            &plate,
            "all",
        );
        assert_same(
            &delete_faces(&solid, &extra(&solid, &holed)).unwrap(),
            &holed,
            "all but the hole",
        );
        assert_same(&delete_faces(&solid, &[]).unwrap(), &solid, "nothing");
        // A cavity is filled.
        let hollow = crate::offset::shell(&plate, &[], 0.5).unwrap();
        let inner = extra(&hollow, &plate);
        assert_eq!(inner.len(), 6);
        assert_same(&delete_faces(&hollow, &inner).unwrap(), &plate, "cavity");
    }
}

fn edge_near(brep: &Brep, p: Vec3) -> Vec<EdgeIx> {
    let near = |e: &EdgeIx| edge_samples(brep, &brep.edges[e.0])[1].dist(p) < 1e-9;
    (0..brep.edges.len()).map(EdgeIx).filter(near).collect()
}

#[test]
fn gaps_the_neighbours_do_not_close_are_refused() {
    for f in frames() {
        let cube = block(&f, [0.0; 3], [2.0; 3]);
        let open = |b: &Brep, faces: &[FaceIx]| {
            let got = delete_faces(b, faces);
            let Err(ResurfaceError::GapNotClosed { face }) = got else {
                panic!("{faces:?}: {:?}", got.map(|b| measure::volume(&b)));
            };
            assert!(faces.contains(&face));
        };
        // One, two and three faces of a cube: the others are parallel.
        for face in 0..6 {
            open(&cube, &[FaceIx(face)]);
            for other in 0..face {
                open(&cube, &[FaceIx(face), FaceIx(other)]);
            }
        }
        // An end, and the side, of a rod.
        let up = [0.0, 0.0, 1.0];
        let shaft = rod(&f, [0.0; 3], up, 1.0, 3.0);
        for face in 0..3 {
            open(&shaft, &[FaceIx(face)]);
        }
        // The end of a cone leaves its apex, which no face holds.
        let cone = build::cone(&f, 2.0, 1.0, 1.0).unwrap();
        open(&cone, &[super::tests::facing(&cone, f.z())]);
        // The floor of a blind hole alone, and the end of a boss.
        let blind = cut(&cube, &rod(&f, [1.0, 1.0, 1.0], up, 0.5, 5.0));
        let floor = *super::tests::facing_all(&blind, f.z()).first().unwrap();
        open(&blind, &[floor]);
        // A fillet as round as the plate is thick: its neighbours are
        // parallel.
        let outer = vec![
            line(4.0, 0.0),
            ProfileSegment::Arc {
                to: Point2::new(4.0, 2.0),
                center: Point2::new(4.0, 1.0),
                ccw: true,
            },
            line(0.0, 2.0),
            line(0.0, 0.0),
        ];
        let round = Profile {
            outer,
            holes: Vec::new(),
        };
        let round = build::extrude_profile(&f, &round, 1.0).unwrap();
        let nose = super::tests::faces_where(&round, |s| matches!(s, BrepSurface::Cylinder(_)));
        open(&round, &nose);

        let all: Vec<FaceIx> = (0..6).map(FaceIx).collect();
        assert_eq!(delete_faces(&cube, &all), Err(ResurfaceError::NothingLeft));
        let twice = [FaceIx(1), FaceIx(1)];
        assert_eq!(
            delete_faces(&cube, &twice),
            Err(ResurfaceError::DuplicateFace(FaceIx(1)))
        );
        assert_eq!(
            delete_faces(&cube, &[FaceIx(6)]),
            Err(ResurfaceError::UnknownFace(FaceIx(6)))
        );
    }
}
