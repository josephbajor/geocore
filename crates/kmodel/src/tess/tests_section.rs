//! Meshes of solids with intersection-curve edges, against the quadrature
//! oracles of [`crate::ssi::solids`] and the closed forms of Viviani's
//! solid.

use core::f64::consts::PI;

use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Sphere};
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::tests::{assert_mesh, gradient};
use super::{Mesh, TessError, TessOptions, tessellate};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::build;
use crate::check::check_orientation;
use crate::ssi::metric::bend;
use crate::ssi::solids::{Bore, Solid, all, bored_shaft, drilled_ball, placements};
use crate::ssi::{Component, Domain, SsiCurve, components};

/// Euler characteristic of the boundary: a bore or a whole torus adds a
/// handle, everything else is a ball.
fn euler(name: &str) -> i64 {
    let handle = name.starts_with("cross hole") || name == "drilled ball" || name == "sliced torus";
    if handle { 0 } else { 2 }
}

/// Every promise at three tolerances, in one placement.
fn check_placement(place: &Frame) {
    for solid in all(place) {
        for chord in [0.1, 0.02, 0.003] {
            let options = TessOptions::new(chord);
            assert_mesh(solid.name, &solid.brep, &options, euler(solid.name));
        }
    }
}

#[test]
fn world_solids_get_closed_meshes_within_tolerance() {
    check_placement(&placements()[0]);
}

#[test]
fn tilted_solids_get_closed_meshes_within_tolerance() {
    check_placement(&placements()[1]);
}

#[test]
fn turned_solids_get_closed_meshes_within_tolerance() {
    check_placement(&placements()[2]);
}

/// Openings that nearly touch, or nearly break out of the side: the walls
/// between their edges are far narrower than the coarse segments, and two
/// faces want to join the same points across them.
#[test]
fn narrow_walls_and_grazing_openings_mesh() {
    let place = placements()[1];
    let bore = |radius: f64, offset: f64, tilt: f64| Bore {
        shaft: 1.0,
        half: 2.0,
        radius,
        offset,
        tilt,
    };
    let mut solids: Vec<Solid> = [
        bore(0.5, 0.49, 0.0),
        bore(0.5, 0.51, 0.0),
        bore(0.95, 0.01, 0.0),
        bore(0.01, 0.98, 0.4),
    ]
    .into_iter()
    .map(|b| bored_shaft("cross hole", &place, b))
    .collect();
    solids[1].name = "groove";
    solids.push(drilled_ball("drilled ball", &place, 1.5, 0.4, 1.09));
    for solid in &solids {
        for chord in [0.1, 0.01] {
            let options = TessOptions::new(chord);
            let mesh = assert_mesh(solid.name, &solid.brep, &options, euler(solid.name));
            let error = (mesh.volume() - solid.mass.volume).abs();
            assert!(error <= solid.mass.area * chord, "{}: {error}", solid.name);
        }
    }
}

/// Second order in the edge length is first order in the chord tolerance.
fn assert_convergence(name: &str, brep: &Brep, volume: f64, area: f64) {
    let error = |chord: f64| {
        let mesh = tessellate(brep, &TessOptions::new(chord)).unwrap();
        let dv = (mesh.volume() - volume).abs();
        assert!(dv <= area * chord, "{name} {chord}: {dv}");
        (dv, (mesh.area() - area).abs())
    };
    let (coarse, fine) = (error(0.016), error(0.001));
    let rates = (coarse.0 / fine.0, coarse.1 / fine.1);
    for rate in [rates.0, rates.1] {
        assert!((8.0..32.0).contains(&rate), "{name}: {rates:?}");
    }
}

#[test]
fn volume_and_area_converge_to_the_oracles_at_second_order() {
    for Solid { name, brep, mass } in all(&placements()[1]) {
        assert_convergence(name, &brep, mass.volume, mass.area);
    }
}

/// Cutting a solid open costs its new edges and little else.
#[test]
fn counts_stay_near_those_of_the_uncut_solids() {
    let f = Frame::world();
    let chord = 0.002;
    let count = |brep: &Brep| {
        let mesh = tessellate(brep, &TessOptions::new(chord)).unwrap();
        let along: usize = mesh.edge_polylines.iter().map(|l| l.len() - 1).sum();
        (mesh.triangles.len() as f64, along as f64)
    };
    let uncut = [
        ("c", build::cylinder(&f, 1.0, 4.0).unwrap()),
        ("side", build::cylinder(&f, 1.0, 4.0).unwrap()),
        ("cone", build::cone(&f, 2.0, 1.0, 2.0).unwrap()),
        ("drilled ball", build::sphere(&f, 1.5).unwrap()),
        ("notched ball", build::sphere(&f, 1.5).unwrap()),
        ("sliced torus", build::torus(&f, 2.0, 0.6).unwrap()),
        ("parted torus", build::torus(&f, 2.0, 0.6).unwrap()),
    ];
    for solid in all(&f) {
        let plain = uncut
            .iter()
            .rev()
            .find(|(prefix, _)| solid.name.starts_with(prefix))
            .map(|(_, brep)| count(brep).0)
            .unwrap();
        let (found, along) = count(&solid.brep);
        assert!(
            found <= plain + 2.5 * along,
            "{}: {found} {plain} {along}",
            solid.name
        );
    }
}

#[test]
fn angle_and_length_limits_hold() {
    let options = TessOptions {
        angle_tol: Some(0.4),
        max_edge_len: Some(0.5),
        ..TessOptions::new(0.05)
    };
    for solid in all(&placements()[2]) {
        let mesh = assert_mesh(solid.name, &solid.brep, &options, euler(solid.name));
        for (edge, line) in solid.brep.edges.iter().zip(&mesh.edge_polylines) {
            let BrepCurve::Intersection(curve) = &solid.brep.curves[edge.curve.0] else {
                continue;
            };
            // The tangent direction at a mesh point, from the two carriers.
            let (a, b) = curve.surfaces();
            let tangent = |v: u32| {
                let p = mesh.positions[v as usize];
                gradient(&a, p).cross(gradient(&b, p))
            };
            for pair in line.windows(2) {
                let (m, n) = (tangent(pair[0]), tangent(pair[1]));
                let angle = atan2(m.cross(n).norm(), m.dot(n));
                assert!(angle <= 0.4 + 1e-6, "{}: {angle}", solid.name);
            }
        }
    }
}

#[test]
fn meshes_are_reproducible_to_the_bit() {
    for solid in all(&placements()[1]) {
        let mesh = || tessellate(&solid.brep, &TessOptions::new(0.02)).unwrap();
        let (a, b) = (mesh(), mesh());
        let bits = |m: &Mesh| -> Vec<[u64; 3]> {
            let xyz = |p: &Vec3| p.to_array().map(f64::to_bits);
            m.positions.iter().map(xyz).collect()
        };
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(a, b);
    }
}

#[test]
fn limits_out_of_reach_are_refused_by_type() {
    for mut solid in all(&placements()[1]) {
        for tiny in [1e-14, 1e-200, f64::MIN_POSITIVE] {
            let options = TessOptions {
                max_triangles: 20_000,
                ..TessOptions::new(tiny)
            };
            let refusal = tessellate(&solid.brep, &options).unwrap_err();
            assert!(
                matches!(
                    refusal,
                    TessError::TriangleBudget { .. } | TessError::EdgeUnresolved { .. }
                ),
                "{}: {refusal}",
                solid.name
            );
        }
        // A vertex within the modelling tolerance of its curves, but not
        // within the chord tolerance.
        if let Some(vertex) = solid.brep.vertices.first_mut() {
            vertex.point += Vec3::new(3e-9, 3e-9, 3e-9);
            let refusal = tessellate(&solid.brep, &TessOptions::new(1e-9)).unwrap_err();
            assert!(
                matches!(refusal, TessError::EdgeUnresolved { .. }),
                "{}: {refusal}",
                solid.name
            );
        }
    }
}

/// [`bend`] against dense samples: never below them, and close to them on
/// short arcs.
#[test]
fn bend_bounds_the_sampled_arc() {
    for solid in all(&placements()[1]) {
        for edge in &solid.brep.edges {
            let BrepCurve::Intersection(curve) = &solid.brep.curves[edge.curve.0] else {
                continue;
            };
            let prep = curve.prepare();
            let (lo, hi) = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period().unwrap()),
            };
            for (pieces, k) in [(3_u32, 1_u32), (40, 7), (40, 22), (1000, 333)] {
                let step = (hi - lo) / f64::from(pieces);
                let (s, t) = (lo + step * f64::from(k), lo + step * f64::from(k + 1));
                let slack = (0.01 * step * step, 0.05 * step);
                let bound = bend(&prep, (s, t), slack).unwrap();
                let (p, q) = (prep.eval(s), prep.eval(t));
                let along = (q - p).normalized().unwrap();
                let (mut away, mut turn) = (0.0_f64, 0.0_f64);
                let mut last = prep.tangent(s);
                for i in 1..=200 {
                    let at = s + (t - s) * (f64::from(i) / 200.0);
                    away = away.max((prep.eval(at) - p).cross(along).norm());
                    let next = prep.tangent(at);
                    turn += atan2(last.cross(next).norm(), last.dot(next));
                    last = next;
                }
                let name = solid.name;
                assert!(away <= bound.deviation + 1e-15, "{name}: {away} {bound:?}");
                assert!(turn <= bound.turning + 1e-9, "{name}: {turn} {bound:?}");
                if pieces == 1000 {
                    assert!(
                        bound.deviation <= 1.3 * away + 1e-14,
                        "{name}: {away} {bound:?}"
                    );
                    assert!(
                        bound.turning <= 1.2 * turn + 1e-9,
                        "{name}: {turn} {bound:?}"
                    );
                }
            }
        }
    }
}

/// The part of the unit ball inside the cylinder of radius ½ that touches
/// it from within: its one intersection curve (Viviani's, of period `4π`)
/// passes the point of contact twice, so all four edges are arcs of it and
/// two pairs of them meet at one vertex.
fn viviani(place: &Frame) -> Brep {
    let ball = BrepSurface::Sphere(Sphere::new(*place, 1.0).unwrap());
    let axis = place.with_origin(place.point_at(0.5, 0.0, 0.0));
    let wall = BrepSurface::Cylinder(Cylinder::new(axis, 0.5).unwrap());
    let curve: SsiCurve = match components(&ball, &wall).unwrap().components[..] {
        [Component::Curve(curve)] => curve,
        ref other => panic!("{other:?}"),
    };
    let Domain::Periodic { period } = curve.domain() else {
        panic!("closed curve expected");
    };
    let mut brep = Brep {
        surfaces: vec![ball, wall],
        curves: vec![BrepCurve::Intersection(curve)],
        ..Brep::default()
    };
    // The contact, the north pole and the south pole.
    let spots = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
        .map(|p| place.point_at(p[0], p[1], p[2]));
    brep.vertices.extend(spots.map(|point| BrepVertex {
        point,
        source: None,
    }));
    // The curve passes one of them every quarter period.
    let quarter = 0.25 * period;
    let prep = curve.prepare();
    let near = |t: f64| {
        (0..3)
            .map(|k| ((prep.eval(t) - spots[k]).norm(), k))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap()
    };
    let start = (0..4096)
        .map(|k| quarter * f64::from(k) / 4096.0)
        .min_by(|a, b| near(*a).0.total_cmp(&near(*b).0))
        .unwrap();
    assert!(near(start).0 < 1e-9, "{:?}", near(start));
    let passes: Vec<f64> = (0..5).map(|k| start + quarter * f64::from(k)).collect();
    for pair in passes.windows(2) {
        brep.edges.push(BrepEdge {
            curve: CurveIx(0),
            span: EdgeSpan::Bounded {
                range: (pair[0], pair[1]),
                vertices: [near(pair[0]).1, near(pair[1]).1].map(VertexIx),
            },
            sources: Vec::new(),
        });
    }
    // Uses with the face on the left, by finite differences.
    let height = |p: Vec3| place.to_local(p).z;
    let middle = |e: usize| {
        let t = 0.5 * (passes[e] + passes[e + 1]);
        (prep.eval(t), prep.derivs(t, 1).d[1])
    };
    let oriented = |e: usize, outward: Vec3, into: Vec3| EdgeUse {
        edge: EdgeIx(e),
        sense: if outward.cross(middle(e).1).dot(into) > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        },
    };
    let loop_of = |side: f64, on_wall: bool, brep: &Brep| -> Vec<EdgeUse> {
        let mut uses: Vec<EdgeUse> = (0..4)
            .filter(|&e| height(middle(e).0) * side > 0.0)
            .map(|e| {
                let p = middle(e).0;
                let radial = p - axis.origin();
                let radial = radial - place.z() * radial.dot(place.z());
                if on_wall {
                    oriented(e, radial, place.z() * -side)
                } else {
                    oriented(e, p - place.origin(), -radial)
                }
            })
            .collect();
        // From the contact and back to it.
        uses.sort_by_key(|u| {
            crate::check::directed_ends(brep, u.edge, u.sense).unwrap()[0] != VertexIx(0)
        });
        uses
    };
    let mut around = loop_of(-1.0, true, &brep);
    around.extend(loop_of(1.0, true, &brep));
    let loops = [
        loop_of(1.0, false, &brep),
        loop_of(-1.0, false, &brep),
        around,
    ];
    for (surface, uses) in [0, 0, 1].into_iter().zip(loops) {
        brep.faces.push(BrepFace {
            surface: SurfaceIx(surface),
            sense: Sense::Forward,
            loops: vec![BrepLoop { uses }],
            sources: Vec::new(),
        });
    }
    brep.solids.push(BrepSolid {
        outer: BrepShell {
            faces: (0..3).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    });
    brep
}

#[test]
fn edges_through_a_tangency_mesh_to_vivianis_closed_forms() {
    for place in placements() {
        let brep = viviani(&place);
        check_orientation(&brep, kcore::tolerance::Tolerances::default()).unwrap();
        for chord in [0.1, 0.02, 0.003] {
            assert_mesh("viviani", &brep, &TessOptions::new(chord), 2);
        }
        assert_convergence("viviani", &brep, 2.0 * PI / 3.0 - 8.0 / 9.0, 2.0 * PI);
    }
}
