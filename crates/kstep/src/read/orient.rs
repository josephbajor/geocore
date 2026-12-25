//! Geometric orientation check of imported faces.
//!
//! Topological consistency (each edge used once in each direction) cannot
//! detect a solid whose orientation flags are consistently wrong. With the
//! loops oriented interior-left as seen from the outward side, every face has
//! positive area computed from its boundary by Green's theorem:
//!
//! * plane: `A = n · ½∮ p × dp`, `n` the outward normal;
//! * cylinder: `A = σ · (−∮ h r dθ)` in the cylinder's `(θ, h)` parameters
//!   (rulings contribute nothing), `σ = ±1` the face sense.
//!
//! A face with non-positive area is refused.

use kcore::math;
use kgeom::curve::Curve;
use kgeom::vec::Vec3;
use kmodel::brep::{Brep, BrepCurve, BrepFace, BrepSurface, EdgeSpan};
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;

fn window(span: EdgeSpan, sense: Sense) -> (f64, f64) {
    let (t0, t1) = match span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (0.0, TAU),
    };
    match sense {
        Sense::Forward => (t0, t1),
        Sense::Reversed => (t1, t0),
    }
}

/// Area of a face from its boundary; `None` for unsupported classes.
pub(crate) fn face_area(b: &Brep, f: &BrepFace) -> Option<f64> {
    let sigma = match f.sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    match b.surfaces.get(f.surface.0)? {
        BrepSurface::Plane(plane) => {
            let mut v = Vec3::new(0.0, 0.0, 0.0);
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                let e = b.edges.get(u.edge.0)?;
                let (ta, tb) = window(e.span, u.sense);
                v += match b.curves.get(e.curve.0)? {
                    BrepCurve::Line(l) => l.eval(ta).cross(l.eval(tb)) * 0.5,
                    BrepCurve::Circle(c) => {
                        let k = c.frame();
                        let r = c.radius();
                        let (sa, ca) = math::sincos(ta);
                        let (sb, cb) = math::sincos(tb);
                        let chord = k.x() * (cb - ca) + k.y() * (sb - sa);
                        (k.origin().cross(chord) * r + k.z() * (r * r * (tb - ta))) * 0.5
                    }
                    _ => return None,
                };
            }
            Some(v.dot(plane.frame().z()) * sigma)
        }
        BrepSurface::Cylinder(cyl) => {
            let fr = cyl.frame();
            let mut sum = 0.0;
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                let e = b.edges.get(u.edge.0)?;
                match b.curves.get(e.curve.0)? {
                    BrepCurve::Line(_) => {}
                    BrepCurve::Circle(c) => {
                        let (ta, tb) = window(e.span, u.sense);
                        let h = fr.to_local(c.eval(ta)).z;
                        let delta = (tb - ta) * c.frame().z().dot(fr.z()).signum();
                        sum -= h * cyl.radius() * delta;
                    }
                    _ => return None,
                }
            }
            Some(sum * sigma)
        }
        _ => None,
    }
}
