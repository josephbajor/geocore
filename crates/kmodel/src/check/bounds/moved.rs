//! How far two placements of one surface lie apart.
//!
//! A face often names its carrier by another frame than the curve that was
//! cut from it: a cylinder's origin slid along its axis, a plane's within
//! itself. The two are one surface up to the rounding of the frames, which a
//! few comparisons bound for every point of a region at once.

use kgeom::vec::{Point3, Vec3};

use crate::ssi::fiber::Quad;

/// Largest distance from `to` of the points of `from` within `reach` of
/// `centre`; `None` for surfaces of different classes and for cones that
/// open to opposite sides.
///
/// With `tilt` the sine of the angle between the axes, a point of `from` at
/// the distance `s` from the point where the axes (or planes, or apices) are
/// compared is carried off by at most `tilt · s`; differences of positions
/// and sizes add to that.
pub(super) fn apart(from: &Quad, to: &Quad, centre: Point3, reach: f64) -> Option<f64> {
    let v = Vec3::from_array;
    let across = |x: Vec3, axis: Vec3| (x - axis * x.dot(axis)).norm();
    let bound = match (*from, *to) {
        (Quad::Plane { o, n }, Quad::Plane { o: p, n: m }) => {
            let (o, n, p, m) = (v(o), v(n), v(p), v(m));
            let gap = (centre - o).dot(n);
            let foot = centre - n * gap;
            (foot - p).dot(m).abs() + n.cross(m).norm() * (reach + gap.abs())
        }
        (Quad::Cyl { o, w, r }, Quad::Cyl { o: p, w: z, r: q }) => {
            let (o, w, p, z) = (v(o), v(w), v(p), v(z));
            let foot = o + w * (centre - o).dot(w);
            across(foot - p, z) + w.cross(z).norm() * (reach + r) + (r - q).abs()
        }
        (
            Quad::Cone { k, w, sb, cb },
            Quad::Cone {
                k: l,
                w: z,
                sb: sq,
                cb: cq,
            },
        ) if v(w).dot(v(z)) > 0.0 => {
            let (k, l) = (v(k), v(l));
            // The sine of the difference of the half angles.
            let opened = (sb * cq - cb * sq).abs();
            let far = (centre - k).norm() + reach;
            (k - l).norm() + (v(w).cross(v(z)).norm() + opened) * 1.6 * far
        }
        (Quad::Sphere { c, r }, Quad::Sphere { c: d, r: q }) => {
            (v(c) - v(d)).norm() + (r - q).abs()
        }
        (
            Quad::Torus { o, w, big, small },
            Quad::Torus {
                o: p,
                w: z,
                big: wide,
                small: thin,
            },
        ) => {
            let sizes = (big - wide).abs() + (small - thin).abs();
            (v(o) - v(p)).norm() + v(w).cross(v(z)).norm() * 1.6 * (big + small) + sizes
        }
        _ => return None,
    };
    let coordinates = centre.norm()
        + reach
        + [from, to]
            .iter()
            .map(|q| v(q.point()).norm() + q.size())
            .sum::<f64>();
    let bound = bound * (1.0 + 1e-12) + 64.0 * f64::EPSILON * coordinates;
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::BrepSurface;
    use kgeom::frame::Frame;
    use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

    /// Against the largest distance of a grid of points of one surface from
    /// the other's implicit form: never below it, and at rounding level for
    /// a frame slid along the surface's own symmetry.
    #[test]
    fn bounds_the_distance_of_every_point_in_reach() {
        let frame = |o: [f64; 3], z: [f64; 3]| {
            Frame::from_z(Vec3::from_array(o), Vec3::from_array(z)).unwrap()
        };
        let z = [0.36, 0.48, 0.8];
        let place = |t: f64| [1.0 + t * z[0], 2.0 + t * z[1], -1.0 + t * z[2]];
        let bent = [0.36 + 1e-6, 0.48, 0.8];
        type Make<'a> = &'a dyn Fn(&Frame, f64) -> BrepSurface;
        let made: [(Make<'_>, bool); 5] = [
            (&|f, _| BrepSurface::Plane(Plane::new(*f)), false),
            (
                &|f, d| BrepSurface::Cylinder(Cylinder::new(*f, 0.7 + d).unwrap()),
                true,
            ),
            (
                &|f, d| BrepSurface::Cone(Cone::new(*f, 0.7, 0.4 + d).unwrap()),
                false,
            ),
            (
                &|f, d| BrepSurface::Sphere(Sphere::new(*f, 0.7 + d).unwrap()),
                false,
            ),
            (
                &|f, d| BrepSurface::Torus(Torus::new(*f, 2.0, 0.5 + d).unwrap()),
                false,
            ),
        ];
        for (make, slides) in made {
            let base = make(&frame(place(0.0), z), 0.0);
            let shaped: Vec<(BrepSurface, bool)> = vec![
                (make(&frame(place(0.0), z), 0.0), true),
                (make(&frame(place(3.0), z), 0.0), slides),
                (make(&frame(place(1e-6), z), 0.0), false),
                (make(&frame(place(0.0), bent), 0.0), false),
                (make(&frame(place(0.0), z), 1e-6), false),
            ];
            for (other, same) in shaped {
                let (a, b) = (Quad::of(&base), Quad::of(&other));
                let mut points = Vec::new();
                for i in 0..24 {
                    for j in 0..24 {
                        let (s, t) = (f64::from(i) * 0.27, f64::from(j) * 0.13 - 1.0);
                        points.push(match &base {
                            BrepSurface::Plane(x) => x.eval([s, t]),
                            BrepSurface::Cylinder(x) => x.eval([s, t]),
                            BrepSurface::Cone(x) => x.eval([s, t]),
                            BrepSurface::Sphere(x) => x.eval([s, t]),
                            BrepSurface::Torus(x) => x.eval([s, t]),
                            BrepSurface::Spline(_) => unreachable!(),
                        });
                    }
                }
                let centre = points[300];
                let reach = points.iter().map(|p| p.dist(centre)).fold(0.0, f64::max);
                let seen = points
                    .iter()
                    .map(|p| b.dist_iv(p.to_array()).mig())
                    .fold(0.0, f64::max);
                let bound = apart(&a, &b, centre, reach).unwrap();
                assert!(bound >= seen, "{base:?} {other:?}: {bound:e} {seen:e}");
                assert!(!same || bound < 1e-12, "{base:?} {other:?}: {bound:e}");
                assert!(bound < 1e-4 || !slides && !same, "{bound:e}");
            }
        }
    }
}
