//! Mirrored solids against the same solids built directly from mirrored
//! inputs: exact measures, Boolean differences in both directions, and
//! certified point membership agree.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::tests::{
    Local, close, frames, props, reflect_point, reflect_vector, samples, shapes, v3,
};
use super::{Transform, transform};
use crate::boolean::{BoolOp, boolean, point_in_brep};
use crate::brep::{Brep, BrepCurve, EdgeSpan};
use crate::check::{check_brep, eval_curve};

/// A mirror plane in general position for each test frame.
fn plane() -> (Vec3, Vec3) {
    (v3(0.7, -1.1, 0.4), v3(0.48, 0.6, 0.64))
}

/// The right-handed image of a frame under the mirror, built from the
/// independently reflected origin and axes: `(H o, H x, −H y, H z)`.
fn mirrored_frame(frame: &Frame, q: Vec3, n: Vec3) -> Frame {
    Frame::new(
        reflect_point(frame.origin(), q, n),
        reflect_vector(frame.z(), n),
        reflect_vector(frame.x(), n),
    )
    .unwrap()
}

fn subtract_is_empty(a: &Brep, b: &Brep, what: &str) {
    let rest = boolean(a, b, BoolOp::Subtract).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let volume = if rest.solids.is_empty() {
        0.0
    } else {
        props(&rest).volume
    };
    assert!(
        volume.abs() <= 1e-9 * props(a).volume,
        "{what}: difference has volume {volume}"
    );
}

/// Vertex positions and edge midpoints of a form.
fn points(brep: &Brep) -> Vec<Vec3> {
    let mut points: Vec<Vec3> = brep.vertices.iter().map(|v| v.point).collect();
    for edge in &brep.edges {
        let curve = &brep.curves[edge.curve.0];
        match edge.span {
            EdgeSpan::Bounded { range, .. } => {
                points.push(eval_curve(curve, 0.5 * (range.0 + range.1)));
            }
            // A ring is pinned by its centre and a point at a quarter turn
            // is not frame-independent, so use the centre only.
            EdgeSpan::Ring => points.push(match curve {
                BrepCurve::Circle(c) => c.frame().origin(),
                BrepCurve::Ellipse(e) => e.frame().origin(),
                BrepCurve::Line(l) => l.origin(),
                BrepCurve::Intersection(c) => c.eval(0.0),
                BrepCurve::Spline(_) => panic!("no such fixture"),
            }),
        }
    }
    points
}

fn assert_same_points(a: &[Vec3], b: &[Vec3], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}");
    for (x, y) in [(a, b), (b, a)] {
        for p in x {
            assert!(
                y.iter().any(|q| (*p - *q).norm() <= 1e-9),
                "{what}: {p:?} has no counterpart"
            );
        }
    }
}

#[test]
fn mirrored_solids_equal_solids_built_from_mirrored_inputs() {
    let (q, n) = plane();
    let mirror = Transform::reflection(q, n).unwrap();
    for (frame_name, frame) in frames() {
        let image_frame = mirrored_frame(&frame, q, n);
        for shape in shapes() {
            let what = format!("{frame_name} {}", shape.name);
            let source = (shape.build)(&Local { frame, m: 1.0 });
            let mirrored = transform(&source, &mirror).unwrap();
            let direct = (shape.build)(&Local {
                frame: image_frame,
                m: -1.0,
            });
            check_brep(&mirrored, Tolerances::default())
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            check_brep(&direct, Tolerances::default()).unwrap();

            // Exact measures: equal, with the centroid at the mirror image.
            let (s, m, d) = (props(&source), props(&mirrored), props(&direct));
            assert!(close(m.volume, d.volume, 1e-11), "{what}: volume");
            assert!(close(m.volume, s.volume, 1e-11), "{what}: volume");
            assert!(close(m.area, d.area, 1e-11), "{what}: area");
            let image = reflect_point(s.centroid, q, n);
            assert!((m.centroid - image).norm() <= 1e-10, "{what}: centroid");
            assert!((d.centroid - image).norm() <= 1e-10, "{what}: centroid");
            assert_eq!(mirrored.faces.len(), direct.faces.len(), "{what}");
            // The same vertices and the same edge midpoints, as sets.
            assert_same_points(&points(&mirrored), &points(&direct), &what);

            // The two solids coincide: both differences are empty. Where
            // the engine cannot difference the untransformed solid with an
            // identical copy either, that limitation is asserted instead.
            if shape.engine_decides {
                subtract_is_empty(&mirrored, &direct, &what);
                subtract_is_empty(&direct, &mirrored, &what);
            } else {
                assert!(
                    boolean(&source, &source.clone(), BoolOp::Subtract).is_err(),
                    "{what}: the engine now differences identical copies; enable the check"
                );
            }

            // Certified membership of sample points and their images.
            let local = Local { frame, m: 1.0 };
            if !shape.engine_decides {
                let decided = samples(&shape, &local)
                    .into_iter()
                    .filter(|p| point_in_brep(&source, *p).is_ok())
                    .count();
                assert_eq!(decided, 0, "{what}: the engine now decides membership");
                continue;
            }
            let (mut inside, mut outside) = (0, 0);
            for p in samples(&shape, &local) {
                let Ok(verdict) = point_in_brep(&source, p) else {
                    continue;
                };
                let r = reflect_point(p, q, n);
                assert_eq!(point_in_brep(&mirrored, r), Ok(verdict), "{what}: {p:?}");
                assert_eq!(point_in_brep(&direct, r), Ok(verdict), "{what}: {p:?}");
                if verdict {
                    inside += 1;
                } else {
                    outside += 1;
                }
            }
            assert!(
                inside > 0 && outside > 0,
                "{what}: {inside} in, {outside} out"
            );
        }
    }
}

#[test]
fn mirroring_twice_restores_the_solid() {
    let (q, n) = plane();
    let mirror = Transform::reflection(q, n).unwrap();
    for (frame_name, frame) in frames() {
        for shape in shapes() {
            let what = format!("{frame_name} {}", shape.name);
            let source = (shape.build)(&Local { frame, m: 1.0 });
            let twice = transform(&transform(&source, &mirror).unwrap(), &mirror).unwrap();
            check_brep(&twice, Tolerances::default()).unwrap();
            let (a, b) = (props(&source), props(&twice));
            assert!(close(a.volume, b.volume, 1e-12), "{what}");
            assert!(close(a.area, b.area, 1e-12), "{what}");
            assert!((a.centroid - b.centroid).norm() <= 1e-12, "{what}");
            // Same tables: loops back in their original order, edges in
            // their original direction, vertices within rounding.
            assert_eq!(source.faces, twice.faces, "{what}");
            assert_eq!(source.solids, twice.solids, "{what}");
            for (x, y) in source.edges.iter().zip(&twice.edges) {
                assert_eq!(x.curve, y.curve);
                match (x.span, y.span) {
                    (
                        crate::brep::EdgeSpan::Bounded {
                            range: r,
                            vertices: v,
                        },
                        crate::brep::EdgeSpan::Bounded {
                            range: s,
                            vertices: w,
                        },
                    ) => {
                        assert_eq!(v, w, "{what}");
                        assert!((r.0 - s.0).abs() <= 1e-12 && (r.1 - s.1).abs() <= 1e-12);
                    }
                    (crate::brep::EdgeSpan::Ring, crate::brep::EdgeSpan::Ring) => {}
                    spans => panic!("{what}: {spans:?}"),
                }
            }
            for (x, y) in source.vertices.iter().zip(&twice.vertices) {
                assert!((x.point - y.point).norm() <= 1e-13, "{what}");
            }
        }
    }
}
