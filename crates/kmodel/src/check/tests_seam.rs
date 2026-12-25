//! Edges that cross the seam of a spline surface close to their own end.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::curve::Curve;

use super::{check_brep, check_orientation};
use crate::brep::{Brep, BrepCurve, BrepEdge, BrepVertex, EdgeIx, EdgeSpan, EdgeUse, VertexIx};
use crate::build::curved_solids::{fixture, frames};
use crate::measure::mass_properties;

/// The vase with every ring divided by two vertices, the first `ahead` of
/// the seam by that length (behind it when negative).
fn vase_divided_at(ahead: f64) -> Brep {
    let mut brep = fixture(3, &frames()[0]).brep;
    for index in 0..brep.edges.len() {
        let curve = brep.edges[index].curve;
        let BrepCurve::Circle(circle) = brep.curves[curve.0] else {
            continue;
        };
        let start = 2.0 * PI - ahead / circle.radius();
        let ends = [start, start - PI].map(|t| {
            brep.vertices.push(BrepVertex {
                point: circle.eval(t),
                source: None,
            });
            VertexIx(brep.vertices.len() - 1)
        });
        let half = |range, vertices| BrepEdge {
            curve,
            span: EdgeSpan::Bounded { range, vertices },
            sources: Vec::new(),
        };
        brep.edges[index] = half((start, start + PI), ends);
        brep.edges
            .push(half((start - PI, start), [ends[1], ends[0]]));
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

/// Dividing a ring changes nothing about the solid: wherever the vertices
/// are, the form is valid and has the measures of the undivided one.
fn accepted(distances: &[f64]) {
    let tolerances = Tolerances::default();
    let whole = mass_properties(&fixture(3, &frames()[0]).brep).unwrap();
    for &distance in distances {
        for ahead in [distance, -distance] {
            let brep = vase_divided_at(ahead);
            assert_eq!(check_brep(&brep, tolerances), Ok(()), "{ahead:e}");
            assert_eq!(check_orientation(&brep, tolerances), Ok(()), "{ahead:e}");
            let m = mass_properties(&brep).unwrap();
            let off = [m.volume / whole.volume, m.area / whole.area];
            assert!(
                off.iter().all(|x| (x - 1.0).abs() < 1e-9),
                "{ahead:e}: {off:?}"
            );
        }
    }
}

/// One distance of each kind the trace once refused: below its shortest
/// step, below the tolerance of the form check, below that of the measures.
#[test]
#[ignore = "needs the fix of freeform::{invert, trace} reported with this test"]
fn edges_may_end_next_to_a_seam() {
    accepted(&[8e-12, 5e-10, 5e-8]);
}

/// `cargo test --release -p kmodel --lib check::tests_seam -- --ignored`
#[test]
#[ignore = "needs the same fix; a sweep over fifteen decades"]
fn edges_may_end_at_any_distance_from_a_seam() {
    let decades = (-16..=-2).map(|k| 10.0_f64.powi(k));
    let distances: Vec<f64> = decades
        .flat_map(|x| [1.0, 2.0, 3.0, 5.0, 8.0].map(|digit| digit * x))
        .collect();
    accepted(&distances);
}
