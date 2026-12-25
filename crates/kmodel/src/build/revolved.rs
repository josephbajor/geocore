//! Solids of revolution in the neutral form.

use kcore::math::atan;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Plane, Sphere, Torus};
use ktopo::entity::Sense;

use super::{BuildError, positive};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx,
};

fn finite_frame(frame: &Frame) -> Result<(), BuildError> {
    if crate::check::finite_point(frame.origin())
        && crate::check::finite_point(frame.x())
        && crate::check::finite_point(frame.z())
    {
        Ok(())
    } else {
        Err(BuildError::InvalidFrame)
    }
}

/// One solid whose boundary is a single face covering a closed surface.
fn closed_surface_solid(surface: BrepSurface) -> Brep {
    Brep {
        surfaces: vec![surface],
        faces: vec![BrepFace {
            surface: SurfaceIx(0),
            sense: Sense::Forward,
            loops: Vec::new(),
            sources: Vec::new(),
        }],
        solids: vec![BrepSolid {
            outer: BrepShell {
                faces: vec![FaceIx(0)],
            },
            cavities: Vec::new(),
        }],
        ..Brep::default()
    }
}

/// A solid sphere of `radius` about `frame`'s origin: one face, no edge.
pub fn sphere(frame: &Frame, radius: f64) -> Result<Brep, BuildError> {
    let radius = positive(radius, "sphere radius")?;
    finite_frame(frame)?;
    let sphere = Sphere::new(*frame, radius).map_err(|_| BuildError::Geometry("sphere"))?;
    Ok(closed_surface_solid(BrepSurface::Sphere(sphere)))
}

/// A solid ring torus about `frame.z` with its spine circle of
/// `major_radius` in the frame's xy plane and a tube of `minor_radius`,
/// `major_radius > minor_radius`: one face, no edge.
pub fn torus(frame: &Frame, major_radius: f64, minor_radius: f64) -> Result<Brep, BuildError> {
    let major = positive(major_radius, "torus major radius")?;
    let minor = positive(minor_radius, "torus minor radius")?;
    if major <= minor {
        return Err(BuildError::InvalidDimension(
            "torus major radius must exceed its minor radius",
        ));
    }
    finite_frame(frame)?;
    let torus = Torus::new(*frame, major, minor).map_err(|_| BuildError::Geometry("torus"))?;
    Ok(closed_surface_solid(BrepSurface::Torus(torus)))
}

/// A solid cone frustum: base disc of `base_radius` in `frame`'s xy plane
/// and top disc of `top_radius` at `height` along `frame.z`, matching
/// `ktopo::make::cone`. Both radii are positive and differ; a cone ending at
/// its apex is not representable (see the regular-face convention).
pub fn cone(
    frame: &Frame,
    base_radius: f64,
    top_radius: f64,
    height: f64,
) -> Result<Brep, BuildError> {
    let base = positive(base_radius, "cone base radius")?;
    let top = positive(top_radius, "cone top radius")?;
    let height = positive(height, "cone height")?;
    if base == top {
        return Err(BuildError::InvalidDimension(
            "cone radii must differ; equal radii make a cylinder",
        ));
    }
    finite_frame(frame)?;
    let geometry = |_| BuildError::Geometry("cone frustum");
    let top_frame =
        Frame::new(frame.point_at(0.0, 0.0, height), frame.z(), frame.x()).map_err(geometry)?;
    // The carrier widens along its own +z, so a narrowing frustum sits on a
    // carrier whose axis is reversed; the base circle is its `v = 0` circle
    // either way.
    let half_angle = atan((top - base).abs() / height);
    let carrier_frame = if top > base {
        *frame
    } else {
        Frame::new(frame.origin(), -frame.z(), frame.x()).map_err(geometry)?
    };
    let lateral = Cone::new(carrier_frame, base, half_angle).map_err(geometry)?;

    let ring = |curve: usize| BrepEdge {
        curve: CurveIx(curve),
        span: EdgeSpan::Ring,
        sources: Vec::new(),
    };
    let face = |surface: usize, sense: Sense, rings: &[(usize, Sense)]| BrepFace {
        surface: SurfaceIx(surface),
        sense,
        loops: rings
            .iter()
            .map(|&(edge, sense)| BrepLoop {
                uses: vec![EdgeUse {
                    edge: EdgeIx(edge),
                    sense,
                }],
            })
            .collect(),
        sources: Vec::new(),
    };
    Ok(Brep {
        surfaces: vec![
            BrepSurface::Plane(Plane::new(*frame)),
            BrepSurface::Plane(Plane::new(top_frame)),
            BrepSurface::Cone(lateral),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(*frame, base).map_err(geometry)?),
            BrepCurve::Circle(Circle::new(top_frame, top).map_err(geometry)?),
        ],
        vertices: Vec::new(),
        edges: vec![ring(0), ring(1)],
        faces: vec![
            // Seen from outside, each boundary runs with the face on its left.
            face(0, Sense::Reversed, &[(0, Sense::Reversed)]),
            face(1, Sense::Forward, &[(1, Sense::Forward)]),
            face(
                2,
                Sense::Forward,
                &[(0, Sense::Forward), (1, Sense::Reversed)],
            ),
        ],
        solids: vec![BrepSolid {
            outer: BrepShell {
                faces: vec![FaceIx(0), FaceIx(1), FaceIx(2)],
            },
            cavities: Vec::new(),
        }],
        ..Brep::default()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::check::{BrepCheckError, check_brep};
    use kcore::tolerance::Tolerances;
    use kgeom::curve::Ellipse;
    use kgeom::surface::{Cylinder, Surface};
    use kgeom::vec::{Point3, Vec3};

    fn tilted() -> Frame {
        Frame::new(
            Point3::new(0.3, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap()
    }

    #[test]
    fn revolved_primitives_satisfy_the_conventions_in_any_frame() {
        for frame in [Frame::world(), tilted()] {
            let ball = sphere(&frame, 1.5).unwrap();
            let ring = torus(&frame, 3.0, 0.75).unwrap();
            let narrowing = cone(&frame, 2.0, 0.5, 3.0).unwrap();
            let widening = cone(&frame, 0.5, 2.0, 3.0).unwrap();
            for brep in [&ball, &ring, &narrowing, &widening] {
                check_brep(brep, Tolerances::default()).unwrap();
                assert_eq!(brep.solids.len(), 1);
            }
            assert_eq!((ball.faces.len(), ball.edges.len()), (1, 0));
            assert_eq!((ring.faces.len(), ring.edges.len()), (1, 0));
            assert_eq!((narrowing.faces.len(), narrowing.edges.len()), (3, 2));

            // Both rims of a frustum lie on its carrier at the stated radii,
            // and the carrier's natural normal points away from the axis.
            for (brep, base, top) in [(&narrowing, 2.0, 0.5), (&widening, 0.5, 2.0)] {
                let BrepSurface::Cone(carrier) = brep.surfaces[2] else {
                    panic!("lateral carrier is a cone");
                };
                // The carrier's `v` is arc length along a ruling, measured
                // along its own axis, which is reversed when narrowing.
                let along = carrier.frame().z().dot(frame.z());
                let (_, cos) = kcore::math::sincos(carrier.half_angle());
                for (height, radius) in [(0.0, base), (3.0, top)] {
                    let rim = frame.point_at(radius, 0.0, height);
                    let uv = [0.0, along * height / cos];
                    assert!((carrier.eval(uv) - rim).norm() < 1e-12);
                    let outward = carrier.normal(uv).unwrap().dot(frame.x());
                    assert!(outward > 0.0, "normal points toward the axis");
                }
            }
        }
    }

    #[test]
    fn invalid_revolved_dimensions_are_refused() {
        let world = Frame::world();
        for refused in [
            sphere(&world, 0.0),
            sphere(&world, f64::NAN),
            torus(&world, 1.0, 1.0),
            torus(&world, 0.5, 1.0),
            cone(&world, 1.0, 1.0, 2.0),
            cone(&world, 1.0, 0.0, 2.0),
            cone(&world, 1.0, 2.0, -1.0),
        ] {
            assert!(matches!(refused, Err(BuildError::InvalidDimension(_))));
        }
    }

    /// A cylinder of radius `r` about the world z axis, cut at height `h`
    /// by a plane tilted by `angle` about y: the top rim is an ellipse.
    fn bevelled_cylinder(r: f64, h: f64, sin: f64, cos: f64, major: f64) -> Brep {
        let world = Frame::world();
        let top = Frame::new(
            Point3::new(0.0, 0.0, h),
            Vec3::new(-sin, 0.0, cos),
            Vec3::new(cos, 0.0, sin),
        )
        .unwrap();
        let ring = |curve: usize| BrepEdge {
            curve: CurveIx(curve),
            span: EdgeSpan::Ring,
            sources: Vec::new(),
        };
        let face = |surface: usize, sense: Sense, rings: &[(usize, Sense)]| BrepFace {
            surface: SurfaceIx(surface),
            sense,
            loops: rings
                .iter()
                .map(|&(edge, sense)| BrepLoop {
                    uses: vec![EdgeUse {
                        edge: EdgeIx(edge),
                        sense,
                    }],
                })
                .collect(),
            sources: Vec::new(),
        };
        Brep {
            surfaces: vec![
                BrepSurface::Plane(Plane::new(world)),
                BrepSurface::Plane(Plane::new(top)),
                BrepSurface::Cylinder(Cylinder::new(world, r).unwrap()),
            ],
            curves: vec![
                BrepCurve::Circle(Circle::new(world, r).unwrap()),
                BrepCurve::Ellipse(Ellipse::new(top, major, r).unwrap()),
            ],
            vertices: Vec::new(),
            edges: vec![ring(0), ring(1)],
            faces: vec![
                face(0, Sense::Reversed, &[(0, Sense::Reversed)]),
                face(1, Sense::Forward, &[(1, Sense::Forward)]),
                face(
                    2,
                    Sense::Forward,
                    &[(0, Sense::Forward), (1, Sense::Reversed)],
                ),
            ],
            solids: vec![BrepSolid {
                outer: BrepShell {
                    faces: vec![FaceIx(0), FaceIx(1), FaceIx(2)],
                },
                cavities: Vec::new(),
            }],
            ..Brep::default()
        }
    }

    #[test]
    fn ellipse_rings_are_checked_against_planes_and_cylinders() {
        // A 3-4-5 tilt: the section of a radius-2 cylinder has semi-axes
        // 2 / cos = 2.5 and 2.
        let (sin, cos) = (0.6, 0.8);
        let exact = bevelled_cylinder(2.0, 5.0, sin, cos, 2.5);
        check_brep(&exact, Tolerances::default()).unwrap();

        // A slightly longer major axis stays in the plane but leaves the
        // cylinder: only the lateral face reports it.
        let stretched = bevelled_cylinder(2.0, 5.0, sin, cos, 2.5 + 1e-6);
        assert_eq!(
            check_brep(&stretched, Tolerances::default()),
            Err(BrepCheckError::EdgeOffSurface {
                edge: EdgeIx(1),
                face: FaceIx(2),
            })
        );
    }

    #[test]
    fn a_face_without_loops_must_cover_a_closed_surface() {
        let mut ball = sphere(&Frame::world(), 1.0).unwrap();
        ball.surfaces[0] = BrepSurface::Plane(Plane::new(Frame::world()));
        assert_eq!(
            check_brep(&ball, Tolerances::default()),
            Err(BrepCheckError::FaceWithoutLoop(FaceIx(0)))
        );
    }
}
