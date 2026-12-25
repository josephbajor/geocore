//! Solids with intersection-curve edges through the store: lowered, checked,
//! extracted back and exchanged as X_T, against the oracles of
//! [`crate::ssi::solids`].

use kcore::tolerance::{LINEAR_RESOLUTION, Tolerances};
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use ktopo::check::{CheckLevel, CheckOutcome, check_body_report};
use ktopo::entity::BodyId;
use ktopo::geom::{CurveGeom, SurfaceGeom};
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::curved::section::ACCURACY;
use super::tests::{assert_fast_clean, commit, counts, mesh_volume};
use super::{MaterializeError, materialize};
use crate::brep::{Brep, BrepCurve, EdgeSpan};
use crate::check::{check_brep, check_orientation};
use crate::extract::{ExtractError, extract_solid};
use crate::measure::mass_properties;
use crate::ssi::SsiCurve;
use crate::ssi::canon::{Relation, compare};
use crate::ssi::solids::{Mass, Solid, all, placements};

const REQUIREMENT: FullCommitRequirement = FullCommitRequirement::AllowIndeterminate;

/// The fixtures `range` of [`all`] in placement `place`.
fn fixtures(place: usize, range: core::ops::Range<usize>) -> Vec<Solid> {
    all(&placements()[place])
        .into_iter()
        .enumerate()
        .filter(|(index, _)| range.contains(index))
        .map(|(_, solid)| solid)
        .collect()
}

fn lower(brep: &Brep) -> (Store, BodyId) {
    let mut store = Store::new();
    let (bodies, _) = commit(&mut store, brep, REQUIREMENT);
    let [body] = bodies[..] else {
        panic!("one body expected")
    };
    (store, body)
}

fn sections(brep: &Brep) -> Vec<(SsiCurve, EdgeSpan)> {
    brep.edges
        .iter()
        .filter_map(|edge| match brep.curves[edge.curve.0] {
            BrepCurve::Intersection(curve) => Some((curve, edge.span)),
            _ => None,
        })
        .collect()
}

/// Largest relative error of volume, area and centroid.
fn mass_error(brep: &Brep, mass: &Mass) -> f64 {
    let got = mass_properties(brep).unwrap();
    (got.volume / mass.volume - 1.0)
        .abs()
        .max((got.area / mass.area - 1.0).abs())
        .max((got.centroid - mass.centroid).norm() / mass.volume.cbrt())
}

/// `back` is `original` again: same counts, the same exact curves edge by
/// edge, the same measures.
fn assert_same(name: &str, original: &Brep, back: &Brep, mass: &Mass) -> f64 {
    let shape = |b: &Brep| {
        let rings = b.edges.iter().filter(|e| e.span == EdgeSpan::Ring).count();
        (b.faces.len(), b.edges.len(), b.vertices.len(), rings)
    };
    assert_eq!(shape(original), shape(back), "{name}");
    let (old, new) = (sections(original), sections(back));
    assert_eq!(old.len(), new.len(), "{name}");
    let mut free: Vec<bool> = vec![true; new.len()];
    for (curve, span) in &old {
        let found = new.iter().enumerate().position(|(k, (other, range))| {
            free[k]
                && matches!(compare(curve, other), Relation::Same { .. })
                && same_arc(curve, *span, other, *range)
        });
        let k = found.unwrap_or_else(|| panic!("{name}: a section curve did not come back"));
        free[k] = false;
    }
    check_brep(back, Tolerances::default()).unwrap();
    check_orientation(back, Tolerances::default()).unwrap();
    let error = mass_error(back, mass);
    assert!(error < 1e-11, "{name}: {error:e}");
    error
}

/// Both spans are rings, or have the same ends and middle point set.
fn same_arc(a: &SsiCurve, span: EdgeSpan, b: &SsiCurve, other: EdgeSpan) -> bool {
    match (span, other) {
        (EdgeSpan::Ring, EdgeSpan::Ring) => true,
        (EdgeSpan::Bounded { range: r, .. }, EdgeSpan::Bounded { range: s, .. }) => {
            let near = |x: f64, y: f64| (a.eval(x) - b.eval(y)).norm() < 4.0 * LINEAR_RESOLUTION;
            (near(r.0, s.0) && near(r.1, s.1)) || (near(r.0, s.1) && near(r.1, s.0))
        }
        _ => false,
    }
}

/// Lower, check, extract, and lower again.
fn round_trips(place: usize, range: core::ops::Range<usize>) {
    for solid in fixtures(place, range) {
        let name = solid.name;
        let (store, body) = lower(&solid.brep);
        assert_fast_clean(&store, body);
        let full = check_body_report(&store, body, CheckLevel::Full).unwrap();
        assert_eq!(full.outcome(), CheckOutcome::Indeterminate, "{name}");
        assert!(full.faults.is_empty(), "{name}");
        for edge in store.edges_of_body(body).unwrap() {
            assert_eq!(store.get(edge).unwrap().tolerance(), None, "{name}");
        }

        let back = extract_solid(&store, body).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let error = assert_same(name, &solid.brep, &back, &solid.mass);
        println!("{name}, frame {place}: measures {error:.1e}");

        let (again, second) = lower(&back);
        assert_fast_clean(&again, second);
        assert_eq!(counts(&store, body), counts(&again, second), "{name}");
        let third = extract_solid(&again, second).unwrap();
        assert_same(name, &back, &third, &solid.mass);
    }
}

#[test]
fn crossed_cylinders_round_trip() {
    round_trips(0, 0..2);
}

#[test]
fn offset_crossed_cylinders_round_trip() {
    round_trips(0, 2..4);
}

#[test]
fn tilted_crossed_cylinders_round_trip() {
    round_trips(1, 0..2);
}

#[test]
fn tilted_offset_crossed_cylinders_round_trip() {
    round_trips(2, 2..4);
}

#[test]
fn cut_cones_round_trip() {
    round_trips(0, 4..9);
}

#[test]
fn tilted_cut_cones_round_trip() {
    round_trips(1, 4..9);
    round_trips(2, 4..9);
}

#[test]
fn cut_balls_round_trip() {
    round_trips(0, 9..11);
}

#[test]
fn tilted_cut_balls_round_trip() {
    round_trips(2, 9..11);
}

#[test]
fn sliced_tori_round_trip() {
    round_trips(0, 11..12);
    round_trips(1, 11..12);
}

#[test]
fn parted_tori_round_trip() {
    round_trips(0, 12..13);
    round_trips(1, 12..13);
}

/// Distance of a point from an analytic store surface, by its implicit form.
fn off(surface: &SurfaceGeom, p: kgeom::vec::Point3) -> f64 {
    let local = |f: &Frame| {
        let q = p - f.origin();
        let (x, y) = (q.dot(f.x()), q.dot(f.y()));
        ((x * x + y * y).sqrt(), q.dot(f.z()))
    };
    match surface {
        SurfaceGeom::Plane(s) => local(s.frame()).1.abs(),
        SurfaceGeom::Cylinder(s) => (local(s.frame()).0 - s.radius()).abs(),
        SurfaceGeom::Cone(s) => {
            let (rho, z) = local(s.frame());
            let (sin, cos) = kcore::math::sincos(s.half_angle());
            ((rho - s.radius()) * cos - z * sin).abs()
        }
        SurfaceGeom::Sphere(s) => {
            let (rho, z) = local(s.frame());
            ((rho * rho + z * z).sqrt() - s.radius()).abs()
        }
        SurfaceGeom::Torus(s) => {
            let (rho, z) = local(s.frame());
            let w = rho - s.major_radius();
            ((w * w + z * z).sqrt() - s.minor_radius()).abs()
        }
        _ => panic!("analytic surface expected"),
    }
}

/// Dense samples of every stored spline lie on both face surfaces, and every
/// lifted pcurve on the spline, within the stated accuracy.
#[test]
fn stored_splines_keep_the_stated_accuracy() {
    const SAMPLES: usize = 2_000;
    let mut worst = [0.0_f64; 2];
    for solid in [0, 2, 7, 9, 11].map(|k| all(&placements()[1]).swap_remove(k)) {
        let (store, body) = lower(&solid.brep);
        let mut seen = 0;
        for handle in store.edges_of_body(body).unwrap() {
            let edge = store.get(handle).unwrap();
            let CurveGeom::Nurbs(spline) = store.curve(edge.curve().unwrap()).unwrap() else {
                continue;
            };
            seen += 1;
            let (lo, hi) = edge.bounds().unwrap();
            for &fin in edge.fins() {
                let fin = store.get(fin).unwrap();
                let face = store.get(fin.parent()).unwrap().face();
                let surface = store.surface(store.get(face).unwrap().surface()).unwrap();
                let use_ = fin.pcurve().unwrap_or_else(|| {
                    panic!(
                        "{}: no pcurve on {surface:?}, loops {}",
                        solid.name,
                        store.get(face).unwrap().loops().len()
                    )
                });
                let image = store.pcurve(use_.curve()).unwrap().as_curve();
                for k in 0..=SAMPLES {
                    let t = lo + (hi - lo) * (k as f64 / SAMPLES as f64);
                    let p = spline.eval(t.min(hi));
                    let uv = image.eval(use_.edge_to_pcurve().map(t.min(hi)));
                    let lifted = surface.as_leaf_surface().unwrap().eval([uv.x, uv.y]);
                    worst[0] = worst[0].max(off(surface, p));
                    worst[1] = worst[1].max((lifted - p).norm());
                }
            }
        }
        assert_eq!(seen, sections(&solid.brep).len(), "{}", solid.name);
    }
    println!(
        "spline off surface {:.2e}, pcurve off spline {:.2e}",
        worst[0], worst[1]
    );
    // A pcurve and the spline are each within ACCURACY of the exact curve.
    assert!(worst[0] <= ACCURACY + 1e-14 && worst[1] <= 2.0 * ACCURACY + 1e-14);
}

/// The mesh of every fixture is watertight and converges on the oracle.
#[test]
fn lowered_fixtures_tessellate() {
    for solid in fixtures(0, 0..11) {
        // Reported defect of the trim triangulator, not of the lowering.
        if solid.name == "cone cut parallel to its axis below the top" {
            continue;
        }
        let (store, body) = lower(&solid.brep);
        let volume = mesh_volume(&store, body, 1e-2);
        let error = (volume / solid.mass.volume - 1.0).abs();
        assert!(error < 2e-2, "{}: {error:e}", solid.name);
    }
}

/// Lowering is deterministic: equal exports, byte for byte.
#[test]
fn lowering_is_deterministic() {
    let solid = &fixtures(1, 7..8)[0];
    let text = || {
        let (store, body) = lower(&solid.brep);
        kxt::export_text(&store, body).unwrap()
    };
    assert_eq!(text(), text());
}

/// X_T round trip where the format's reader accepts the edges: open arcs.
#[test]
fn open_arcs_round_trip_through_xt() {
    for solid in fixtures(1, 4..9) {
        let (store, body) = lower(&solid.brep);
        let text = kxt::export_text(&store, body).unwrap();
        let mut other = Store::new();
        let read = kxt::import(text.as_bytes(), &mut other).unwrap();
        let [body] = read.bodies[..] else {
            panic!("one body expected")
        };
        assert_fast_clean(&other, body);
        let back = extract_solid(&other, body).unwrap();
        let error = assert_same(solid.name, &solid.brep, &back, &solid.mass);
        println!("{} through X_T: {error:.1e}", solid.name);
    }
}

/// The X_T writer states a closed section edge as a B-curve through one
/// vertex; the reader does not find the bounds of such an edge yet and says
/// so by type. When it does, these fixtures belong in the test above.
#[test]
fn closed_section_edges_are_refused_by_the_xt_reader() {
    let solid = fixtures(0, 3..4).swap_remove(0);
    let (store, body) = lower(&solid.brep);
    let text = kxt::export_text(&store, body).unwrap();
    let read = kxt::import(text.as_bytes(), &mut Store::new());
    assert!(
        matches!(read, Err(kxt::XtError::BadField { .. })),
        "{read:?}"
    );
}

/// A vertex off its curve is refused by the gate before lowering.
#[test]
fn a_vertex_off_its_curve_is_refused() {
    let mut brep = fixtures(0, 6..7).swap_remove(0).brep;
    let EdgeSpan::Bounded { vertices, .. } = sections(&brep)[0].1 else {
        panic!("open arc expected")
    };
    brep.vertices[vertices[0].0].point.x += 1e-6;
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let refused = materialize(&mut transaction, &brep, Tolerances::default());
    assert!(
        matches!(refused, Err(MaterializeError::Check(_))),
        "{refused:?}"
    );
}

/// A stored curve that leaves the intersection by more than the resolution
/// is not taken for it, one within the resolution is.
#[test]
fn a_stored_curve_off_the_intersection_is_not_recovered() {
    let solid = fixtures(0, 6..7).swap_remove(0);
    for (shift, recovered) in [(2e-9, true), (1e-6, false)] {
        let (mut store, body) = lower(&solid.brep);
        let (handle, bent) = store
            .edges_of_body(body)
            .unwrap()
            .into_iter()
            .find_map(|edge| {
                let handle = store.get(edge).unwrap().curve()?;
                let CurveGeom::Nurbs(c) = store.curve(handle).unwrap() else {
                    return None;
                };
                let mut poles = c.points().to_vec();
                let middle = poles.len() / 2;
                poles[middle].z += shift;
                poles[middle].x += shift;
                let knots = c.knots().as_slice().to_vec();
                let bent = NurbsCurve::new(c.degree(), knots, poles, None).unwrap();
                Some((handle, bent))
            })
            .unwrap();
        let mut transaction = store.transaction().unwrap();
        transaction
            .assembly()
            .replace_curve(handle, CurveGeom::Nurbs(bent))
            .unwrap();
        let back = extract_solid(transaction.store(), body);
        if recovered {
            assert_same(solid.name, &solid.brep, &back.unwrap(), &solid.mass);
        } else {
            assert!(
                matches!(back, Err(ExtractError::CurveNotRecovered { .. })),
                "{back:?}"
            );
        }
    }
}
