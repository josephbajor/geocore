//! Analytic surfaces as functions of position over any scalar ring.

use kgeom::frame::Frame;
use kgeom::vec::Point3;

use super::arc::{Arc, Span};
use super::ring::{Field, Ring};
use crate::brep::BrepSurface;
use crate::ssi::num::{Iv, Jet, Num};

/// An analytic surface in implicit form.
#[derive(Debug, Clone, Copy)]
pub struct Form {
    o: [Iv; 3],
    axes: [[Iv; 3]; 3],
    kind: Kind,
}

#[derive(Debug, Clone, Copy)]
enum Kind {
    Plane,
    Cylinder { r: Iv },
    Cone { r: Iv, sin: Iv, cos: Iv },
    Sphere { r: Iv },
    Torus { major: Iv, minor: Iv },
}

impl Form {
    /// The form of an analytic carrier; `None` for a spline.
    pub fn of(surface: &BrepSurface) -> Option<Form> {
        let (frame, kind): (&Frame, Kind) = match surface {
            BrepSurface::Plane(s) => (s.frame(), Kind::Plane),
            BrepSurface::Cylinder(s) => (
                s.frame(),
                Kind::Cylinder {
                    r: Iv::pt(s.radius()),
                },
            ),
            BrepSurface::Cone(s) => {
                let (sin, cos) = Num::sincos(Iv::pt(s.half_angle()));
                (
                    s.frame(),
                    Kind::Cone {
                        r: Iv::pt(s.radius()),
                        sin,
                        cos,
                    },
                )
            }
            BrepSurface::Sphere(s) => (
                s.frame(),
                Kind::Sphere {
                    r: Iv::pt(s.radius()),
                },
            ),
            BrepSurface::Torus(s) => (
                s.frame(),
                Kind::Torus {
                    major: Iv::pt(s.major_radius()),
                    minor: Iv::pt(s.minor_radius()),
                },
            ),
            BrepSurface::Spline(_) => return None,
        };
        let v = |p: Point3| p.to_array().map(Iv::pt);
        Some(Form {
            o: v(frame.origin()),
            axes: [v(frame.x()), v(frame.y()), v(frame.z())],
            kind,
        })
    }

    /// The form of an analytic surface in the kernel's internal class; for a
    /// cone the nappe on which the signed radius has the sign `nappe`.
    pub fn of_class(surface: &crate::geom::Surface, nappe: f64) -> Form {
        use crate::geom::Surface;
        let v = |p: Point3| p.to_array().map(Iv::pt);
        let frame = surface.frame();
        let mut axes = [v(frame.x), v(frame.y), v(frame.z)];
        let kind = match *surface {
            Surface::Plane(_) => Kind::Plane,
            Surface::Cyl(_, r) => Kind::Cylinder { r: Iv::pt(r) },
            Surface::Cone(k) => {
                // Seen from below the other nappe is the modelled one.
                axes[2] = v(frame.z * nappe);
                Kind::Cone {
                    r: Iv::pt(nappe * k.r),
                    sin: Iv::pt(k.sa),
                    cos: Iv::pt(k.ca),
                }
            }
            Surface::Sphere(_, r) => Kind::Sphere { r: Iv::pt(r) },
            Surface::Torus(_, major, minor) => Kind::Torus {
                major: Iv::pt(major),
                minor: Iv::pt(minor),
            },
        };
        Form {
            o: v(frame.o),
            axes,
            kind,
        }
    }

    fn local<T: Ring>(&self, p: [T; 3]) -> [T; 3] {
        let d: [T; 3] = core::array::from_fn(|k| p[k] - T::of(self.o[k]));
        self.axes
            .map(|a| d[0].times(a[0]) + d[1].times(a[1]) + d[2].times(a[2]))
    }

    /// A polynomial that vanishes exactly on the surface (a cone: on both
    /// of its nappes).
    pub fn value<T: Ring>(&self, p: [T; 3]) -> T {
        let [x, y, z] = self.local(p);
        match self.kind {
            Kind::Plane => z,
            Kind::Cylinder { r } => x * x + y * y - T::of(r.sqr()),
            Kind::Sphere { r } => x * x + y * y + z * z - T::of(r.sqr()),
            Kind::Cone { r, sin, cos } => {
                let h = T::of(r * cos) + z.times(sin);
                (x * x + y * y).times(cos.sqr()) - h * h
            }
            Kind::Torus { major, minor } => {
                let ring = x * x + y * y;
                let s = ring + z * z + T::of(major.sqr() - minor.sqr());
                s * s - ring.times(major.sqr().scale(4.0))
            }
        }
    }

    /// Positive on the modelled nappe of a cone; one elsewhere.
    pub fn nappe(&self, p: [Iv; 3]) -> Iv {
        match self.kind {
            Kind::Cone { r, sin, cos } => r * cos + self.local(p)[2] * sin,
            _ => Iv::pt(1.0),
        }
    }

    /// Signed distance, unbounded near the axis or the spine.
    pub fn distance<T: Field>(&self, p: [T; 3]) -> T {
        let [x, y, z] = self.local(p);
        let rho = |x: T, y: T| (x * x + y * y).root();
        match self.kind {
            Kind::Plane => z,
            Kind::Cylinder { r } => rho(x, y) - T::of(r),
            Kind::Sphere { r } => (x * x + y * y + z * z).root() - T::of(r),
            Kind::Cone { r, sin, cos } => (rho(x, y) - T::of(r)).times(cos) - z.times(sin),
            Kind::Torus { major, minor } => rho(rho(x, y) - T::of(major), z) - T::of(minor),
        }
    }

    /// Certified bound of the distance of every point of an edge range from
    /// the surface; `None` when it cannot be brought to `aim` or proved
    /// constant within the budget (the best bound is then not useful).
    pub fn deviation(&self, arc: &Arc, range: (f64, f64), aim: f64) -> Option<f64> {
        const TERMS: usize = 6;
        const CELLS: usize = 1 << 14;
        let mut stack: Vec<(Span, f64, f64)> = arc
            .spans(range)
            .into_iter()
            .map(|s| (s, s.lo, s.hi))
            .collect();
        let (mut worst, mut cells) = (0.0_f64, 0);
        while let Some((span, a, b)) = stack.pop() {
            cells += 1;
            let m = 0.5 * (a + b);
            if cells > CELLS || !(a < m && m < b) {
                return None;
            }
            let low = (Iv::pt(a) - Iv::pt(m)).div(Iv::pt(b) - Iv::pt(m)).lo();
            let along =
                |x: Iv| -> Jet<Iv, TERMS> { self.distance(arc.about(&span, m, b, Jet::var(x))) };
            let centre = along(Iv::pt(0.0));
            let whole = along(Iv::new(low.min(-1.0), 1.0));
            let mut sum = Iv::ZERO;
            let mut power = Iv::pt(1.0);
            for i in 0..TERMS {
                let c = if i + 1 == TERMS { &whole } else { &centre };
                sum = sum + Iv::pt(c.c[i].mag()) * power;
                power = power * Iv::pt(low.min(-1.0).abs());
            }
            let bound = sum.hi();
            // A distance at the middle above `aim` cannot be refined away.
            let here = centre.c[0].mag();
            if bound <= aim.max(1.1 * here) {
                worst = worst.max(bound);
            } else {
                stack.push((span, m, b));
                stack.push((span, a, m));
            }
        }
        Some(worst)
    }
}
