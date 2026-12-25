//! Solids on spline carriers through the store: lowered, checked, extracted
//! back and exchanged as X_T, against the oracles of
//! [`crate::build::curved_solids`].

use kcore::tolerance::Tolerances;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsSurface;
use kgeom::surface::{Dir, Surface};
use kgeom::vec::Point3;
use ktopo::check::{CheckLevel, CheckOutcome, check_body_report};
use ktopo::entity::BodyId;
use ktopo::geom::SurfaceGeom;
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::spline::ACCURACY;
use super::tests::{assert_fast_clean, commit, counts};
use super::{MaterializeError, materialize};
use crate::brep::{Brep, BrepCurve, EdgeSpan, EdgeUse, FaceIx};
use crate::build::curved_solids::{Mass, Solid, fixture, frames, p};
use crate::build::{CurveProfile, CurveSegment, RevolveAxis, RevolveSweep, revolve_curves};
use crate::check::{BrepCheckError, check_orientation};
use crate::extract::extract_solid;
use crate::measure::mass_properties;

const REQUIREMENT: FullCommitRequirement = FullCommitRequirement::AllowIndeterminate;

fn lower(brep: &Brep) -> (Store, BodyId) {
    let mut store = Store::new();
    let (bodies, _) = commit(&mut store, brep, REQUIREMENT);
    let [body] = bodies[..] else {
        panic!("one body expected")
    };
    (store, body)
}

fn through_xt(store: &Store, body: BodyId) -> (Store, BodyId) {
    let text = kxt::export_text(store, body).unwrap();
    let mut other = Store::new();
    let read = kxt::import(text.as_bytes(), &mut other).unwrap();
    let [body] = read.bodies[..] else {
        panic!("one body expected")
    };
    (other, body)
}

/// Every edge of a loop with its use, from the first edge in form order.
type Walk = Vec<(EdgeUse, EdgeSpan)>;

/// `back` is `brep` up to the numbering of its entities: the same shells of
/// faces on equal surfaces with equal loops on equal curves over equal
/// ranges. Poles and weights agree within `rounding`, points of edges within
/// `eps`.
fn assert_same(name: &str, brep: &Brep, back: &Brep, [rounding, eps]: [f64; 2]) {
    let shape = |b: &Brep| {
        let rings = b.edges.iter().filter(|e| e.span == EdgeSpan::Ring).count();
        (b.faces.len(), b.edges.len(), b.vertices.len(), rings)
    };
    assert_eq!(shape(brep), shape(back), "{name}");
    let faces = |b: &Brep| -> Vec<FaceIx> {
        let shells = |s: &crate::brep::BrepSolid| {
            core::iter::once(&s.outer)
                .chain(&s.cavities)
                .flat_map(|shell| shell.faces.clone())
                .collect::<Vec<_>>()
        };
        b.solids.iter().flat_map(shells).collect()
    };
    for (a, b) in faces(brep).into_iter().zip(faces(back)) {
        let (fa, fb) = (&brep.faces[a.0], &back.faces[b.0]);
        assert_eq!(fa.sense, fb.sense, "{name}");
        use crate::brep::BrepSurface as S;
        match (brep.surfaces[fa.surface.0], back.surfaces[fb.surface.0]) {
            (S::Spline(x), S::Spline(y)) => {
                let (x, y) = (
                    brep.splines.surface(x).unwrap().nurbs(),
                    back.splines.surface(y).unwrap().nurbs(),
                );
                let knots = |s: &NurbsSurface| [Dir::U, Dir::V].map(|d| s.knots(d).clone());
                assert_eq!(knots(x), knots(y), "{name}");
                let nets = (x.points(), y.points(), x.weights(), y.weights());
                assert!(same_net(nets, rounding), "{name}");
                assert!(rounding > 0.0 || x == y, "{name}");
            }
            (x, y) => assert_eq!(
                core::mem::discriminant(&x),
                core::mem::discriminant(&y),
                "{name}"
            ),
        }
        assert_eq!(fa.loops.len(), fb.loops.len(), "{name}");
        for (la, lb) in fa.loops.iter().zip(&fb.loops) {
            assert_eq!(la.uses.len(), lb.uses.len(), "{name}");
            let walk = |form: &Brep, uses: &[EdgeUse]| -> Walk {
                uses.iter()
                    .map(|u| (*u, form.edges[u.edge.0].span))
                    .collect()
            };
            let (wa, wb) = (walk(brep, &la.uses), walk(back, &lb.uses));
            let count = wa.len();
            let turned = (0..count).any(|shift| {
                (0..count).all(|i| {
                    let ((ua, sa), (ub, sb)) = (wa[i], wb[(i + shift) % count]);
                    ua.sense == ub.sense
                        && same_edge((brep, ua, sa), (back, ub, sb), [rounding, eps])
                })
            });
            assert!(turned, "{name}: loop of face {}", a.0);
        }
    }
}

type Net<'a> = (
    &'a [Point3],
    &'a [Point3],
    Option<&'a [f64]>,
    Option<&'a [f64]>,
);

fn same_net((p, q, v, w): Net<'_>, eps: f64) -> bool {
    let weights = match (v, w) {
        (Some(v), Some(w)) => v.iter().zip(w).all(|(v, w)| (v - w).abs() <= eps),
        (None, None) => true,
        _ => false,
    };
    weights && p.len() == q.len() && p.iter().zip(q).all(|(p, q)| (*p - *q).norm() <= eps)
}

fn same_edge(
    a: (&Brep, EdgeUse, EdgeSpan),
    b: (&Brep, EdgeUse, EdgeSpan),
    [rounding, eps]: [f64; 2],
) -> bool {
    let curve = |(form, use_, _): (&Brep, EdgeUse, EdgeSpan)| form.edges[use_.edge.0].curve;
    let (ca, cb) = (curve(a), curve(b));
    match (a.0.curves[ca.0], b.0.curves[cb.0]) {
        (BrepCurve::Spline(x), BrepCurve::Spline(y)) => {
            let nurbs = |form: &Brep, at| form.splines.curve(at).unwrap().nurbs().clone();
            let (x, y) = (nurbs(a.0, x), nurbs(b.0, y));
            let nets = (x.points(), y.points(), x.weights(), y.weights());
            if x.knots() != y.knots() || !same_net(nets, rounding) {
                return false;
            }
        }
        (x, y) => {
            if core::mem::discriminant(&x) != core::mem::discriminant(&y) {
                return false;
            }
        }
    }
    match (a.2, b.2) {
        (EdgeSpan::Ring, EdgeSpan::Ring) => true,
        (EdgeSpan::Bounded { range: r, .. }, EdgeSpan::Bounded { range: s, .. }) => {
            [0.0, 0.3, 1.0].into_iter().all(|x| {
                let at = |(lo, hi): (f64, f64)| lo + x * (hi - lo);
                (a.0.curve_point(ca, at(r)) - b.0.curve_point(cb, at(s))).norm() <= eps
            })
        }
        _ => false,
    }
}

/// Relative difference of volume, area and centroid from the neutral
/// measure and from the oracle.
fn errors(brep: &Brep, back: &Brep, mass: &Mass) -> [f64; 2] {
    let new = mass_properties(back).unwrap();
    let old = mass_properties(brep).unwrap();
    let far = |volume: f64, area: f64, centroid: Point3| {
        (new.volume / volume - 1.0)
            .abs()
            .max((new.area / area - 1.0).abs())
            .max((new.centroid - centroid).norm() / volume.cbrt())
    };
    [
        far(old.volume, old.area, old.centroid),
        far(mass.volume, mass.area, mass.centroid),
    ]
}

/// Lower, check and extract; through X_T and back.
fn round_trip(index: usize, place: usize) {
    let Solid { name, brep, mass } = fixture(index, &frames()[place]);
    let (store, body) = lower(&brep);
    assert_fast_clean(&store, body);
    let full = check_body_report(&store, body, CheckLevel::Full).unwrap();
    assert!(full.faults.is_empty(), "{name}: {:?}", full.faults);
    assert_eq!(full.outcome(), CheckOutcome::Indeterminate, "{name}");
    let back = extract_solid(&store, body).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_same(name, &brep, &back, [0.0, 1e-14]);
    check_orientation(&back, Tolerances::default()).unwrap();
    let [own, oracle] = errors(&brep, &back, &mass);
    assert!(own < 1e-12 && oracle < 1e-10, "{name}: {own:e} {oracle:e}");

    let (other, read) = through_xt(&store, body);
    assert_fast_clean(&other, read);
    let back = extract_solid(&other, read).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_same(name, &brep, &back, [1e-14, 1e-9]);
    let [own, _] = errors(&brep, &back, &mass);
    assert!(own < 1e-11, "{name} through X_T: {own:e}");
}

macro_rules! round_trips {
    ($($name:ident: $index:expr, $place:expr;)*) => {
        $(#[test]
        fn $name() {
            round_trip($index, $place);
        })*
    };
}

round_trips! {
    drilled_blob: 0, 0;
    drilled_blob_tilted: 0, 1;
    elliptic_cylinder: 1, 0;
    elliptic_cylinder_tilted: 1, 1;
    half_elliptic_cylinder: 2, 0;
    half_elliptic_cylinder_tilted: 2, 1;
    vase: 3, 0;
    vase_tilted: 3, 1;
    vase_slice: 4, 0;
    vase_slice_tilted: 4, 1;
    dome: 5, 0;
    dome_tilted: 5, 1;
    dome_slice: 6, 0;
    dome_slice_tilted: 6, 1;
    hollow_ring: 7, 0;
    hollow_ring_tilted: 7, 1;
}

/// The form read back lowers to the same counts and reads back the same.
#[test]
fn an_extracted_form_lowers_again() {
    for index in [2, 6] {
        let Solid { name, brep, .. } = fixture(index, &frames()[1]);
        let (store, body) = lower(&brep);
        let back = extract_solid(&store, body).unwrap();
        let (again, second) = lower(&back);
        assert_eq!(counts(&store, body), counts(&again, second), "{name}");
        let third = extract_solid(&again, second).unwrap();
        assert_same(name, &back, &third, [0.0, 1e-14]);
    }
}

/// Lowering is deterministic: equal exports, byte for byte.
#[test]
fn lowering_is_deterministic() {
    let brep = fixture(6, &frames()[1]).brep;
    let text = || {
        let (store, body) = lower(&brep);
        kxt::export_text(&store, body).unwrap()
    };
    assert_eq!(text(), text());
}

/// Between the samples of the Fast check too, every lifted pcurve on a
/// spline surface follows its edge within the stated accuracy, and the
/// stored surface is the form's own.
#[test]
fn stored_pcurves_keep_the_stated_accuracy() {
    const SAMPLES: usize = 1_000;
    let mut worst = 0.0_f64;
    for index in [0, 1, 4, 6] {
        let Solid { name, brep, .. } = fixture(index, &frames()[1]);
        let (store, body) = lower(&brep);
        let mut seen = 0;
        for handle in store.edges_of_body(body).unwrap() {
            let edge = store.get(handle).unwrap();
            assert_eq!(edge.tolerance(), None);
            let (Some((lo, hi)), curve) = (edge.bounds(), edge.curve().unwrap()) else {
                continue;
            };
            let curve = store.curve(curve).unwrap();
            for &fin in edge.fins() {
                let fin = store.get(fin).unwrap();
                let face = store.get(fin.parent()).unwrap().face();
                let surface = store.surface(store.get(face).unwrap().surface()).unwrap();
                let SurfaceGeom::Nurbs(surface) = surface else {
                    continue;
                };
                seen += 1;
                let use_ = fin.pcurve().unwrap();
                let image = store.pcurve(use_.curve()).unwrap().as_curve();
                for k in 0..=SAMPLES {
                    let t = (lo + (hi - lo) * (k as f64 / SAMPLES as f64)).min(hi);
                    let uv = image.eval(use_.edge_to_pcurve().map(t));
                    let lifted = surface.eval([uv.x, uv.y]);
                    worst = worst.max((lifted - curve.as_curve().eval(t)).norm());
                }
            }
        }
        assert!(seen > 0, "{name}");
    }
    println!("pcurve off edge {worst:.2e}");
    assert!(worst <= ACCURACY + 1e-14);
}

/// A closed spline surface without edges: cut open along its seams for the
/// store and whole again when read.
#[test]
fn whole_closed_surfaces_round_trip() {
    let frame = &frames()[1];
    let axis = RevolveAxis {
        origin: p(0.0, 0.0),
        direction: p(0.0, 1.0),
    };
    let (a, b, r) = (1.5, 0.8, 4.0);
    let half = vec![CurveSegment::Ellipse {
        center: p(r, 0.3),
        major: p(a, 0.0),
        ratio: b / a,
    }];
    let spheroid = vec![
        CurveSegment::Line { to: p(0.0, -a) },
        CurveSegment::EllipticArc {
            to: p(0.0, a),
            center: p(0.0, 0.0),
            major: p(0.0, a),
            ratio: b / a,
            ccw: true,
        },
    ];
    let pi = core::f64::consts::PI;
    let cases = [
        ("ring", half, 2.0 * pi * pi * r * a * b, (1, 2, 1)),
        ("spheroid", spheroid, 4.0 / 3.0 * pi * a * b * b, (1, 1, 2)),
    ];
    for (name, outer, volume, stored) in cases {
        let profile = CurveProfile {
            outer,
            holes: Vec::new(),
        };
        let brep = revolve_curves(frame, &profile, axis, RevolveSweep::Full)
            .unwrap()
            .brep;
        assert_eq!((brep.faces.len(), brep.edges.len()), (1, 0), "{name}");
        let (store, body) = lower(&brep);
        assert_fast_clean(&store, body);
        assert_eq!(counts(&store, body), stored, "{name}");
        let back = extract_solid(&store, body).unwrap();
        assert_same(name, &brep, &back, [0.0; 2]);
        let got = mass_properties(&back).unwrap().volume;
        assert!((got / volume - 1.0).abs() < 1e-11, "{name}: {got}");
        let (other, read) = through_xt(&store, body);
        assert_fast_clean(&other, read);
        assert_same(
            name,
            &brep,
            &extract_solid(&other, read).unwrap(),
            [1e-14, 0.0],
        );
    }
}

/// Edges that run across the seam of their closed surface away from any
/// vertex: circles whose parameter starts elsewhere are cut there, and are
/// rings again when read.
#[test]
fn edges_across_a_seam_are_cut_and_joined() {
    let Solid {
        name,
        mut brep,
        mass,
    } = fixture(3, &frames()[1]);
    let count = brep.edges.len();
    for curve in &mut brep.curves {
        if let BrepCurve::Circle(circle) = curve {
            let f = *circle.frame();
            let x = f.x() * 0.6 + f.y() * 0.8;
            let turned = Frame::new(f.origin(), f.z(), x).unwrap();
            *circle = Circle::new(turned, circle.radius()).unwrap();
        }
    }
    let (store, body) = lower(&brep);
    assert_fast_clean(&store, body);
    let back = extract_solid(&store, body).unwrap();
    assert_eq!(back.edges.len(), count, "{name}");
    assert_same(name, &brep, &back, [0.0, 1e-14]);
    let [own, _] = errors(&brep, &back, &mass);
    assert!(own < 1e-12, "{name}: {own:e}");
}

/// An edge that leaves its surface is refused before anything is stored.
#[test]
fn an_edge_off_its_spline_surface_is_refused() {
    let mut brep = fixture(3, &frames()[0]).brep;
    let circle = brep.curves.iter_mut().find_map(|curve| match curve {
        BrepCurve::Circle(circle) => Some(circle),
        _ => None,
    });
    let circle = circle.unwrap();
    *circle = Circle::new(*circle.frame(), circle.radius() + 1e-6).unwrap();
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let refused = materialize(&mut transaction, &brep, Tolerances::default());
    assert!(
        matches!(refused, Err(MaterializeError::Check(_))),
        "{refused:?}"
    );
}

/// The vase with every ring divided by two vertices, the first `ahead` of
/// the seam by that length.
fn vase_with_vertices_before_the_seam(ahead: f64) -> Brep {
    use crate::brep::{BrepEdge, BrepVertex, EdgeIx, VertexIx};
    let pi = core::f64::consts::PI;
    let mut brep = fixture(3, &frames()[0]).brep;
    for index in 0..brep.edges.len() {
        let BrepCurve::Circle(circle) = brep.curves[brep.edges[index].curve.0] else {
            continue;
        };
        assert_eq!(brep.edges[index].span, EdgeSpan::Ring);
        let start = 2.0 * pi - ahead / circle.radius();
        let ends = [start, start - pi].map(|t| {
            brep.vertices.push(BrepVertex {
                point: kgeom::curve::Curve::eval(&circle, t),
                source: None,
            });
            VertexIx(brep.vertices.len() - 1)
        });
        let curve = brep.edges[index].curve;
        let half = |range, vertices| BrepEdge {
            curve,
            span: EdgeSpan::Bounded { range, vertices },
            sources: Vec::new(),
        };
        brep.edges[index] = half((start, start + pi), ends);
        brep.edges
            .push(half((start - pi, start), [ends[1], ends[0]]));
        let other = EdgeIx(brep.edges.len() - 1);
        for loop_ in brep.faces.iter_mut().flat_map(|face| &mut face.loops) {
            if let [use_] = loop_.uses[..]
                && use_.edge == EdgeIx(index)
            {
                loop_.uses.push(EdgeUse {
                    edge: other,
                    ..use_
                });
            }
        }
    }
    brep
}

/// An edge that ends just beyond a seam is cut there and joined again. When
/// it ends within about `1e-7` m, the checks of the form refuse it already.
#[test]
fn an_edge_ending_next_to_a_seam_is_cut_or_refused_by_the_checks() {
    let brep = vase_with_vertices_before_the_seam(1e-6);
    let mut store = Store::new();
    let (bodies, _) = commit(&mut store, &brep, FullCommitRequirement::AllowIndeterminate);
    assert_eq!(counts(&store, bodies[0]), (3, 6, 6));
    let back = extract_solid(&store, bodies[0]).unwrap();
    assert_eq!((back.edges.len(), back.vertices.len()), (4, 4));
    let refusal = |ahead| {
        let brep = vase_with_vertices_before_the_seam(ahead);
        let mut store = Store::new();
        let mut transaction = store.transaction().unwrap();
        materialize(&mut transaction, &brep, Tolerances::default()).unwrap_err()
    };
    let near = refusal(5e-10);
    assert!(
        matches!(
            near,
            MaterializeError::Check(BrepCheckError::EdgeOffSurface { .. })
        ),
        "{near:?}"
    );
    let next = refusal(2e-8);
    assert!(
        matches!(
            next,
            MaterializeError::Check(BrepCheckError::FaceNotMeasurable(_))
        ),
        "{next:?}"
    );
}
