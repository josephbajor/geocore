//! Shared test helpers: seeded placements, surface constructors, and
//! implicit equations written independently of the module (from the
//! `kgeom` frame of each surface).

use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use crate::brep::BrepSurface;

/// Deterministic linear congruential generator for seeded sweeps.
pub struct Lcg(pub u64);

impl Lcg {
    /// Next value in `[0, 1)`.
    pub fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Next value in `[lo, hi)`.
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }

    /// A uniformly random rotation (rows of a matrix) and an offset.
    pub fn rigid(&mut self) -> Rigid {
        loop {
            let q = [
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
            ];
            let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
            if !(0.2..=1.0).contains(&n) {
                continue;
            }
            let [w, x, y, z] = q.map(|c| c / n);
            let m = [
                [
                    1.0 - 2.0 * (y * y + z * z),
                    2.0 * (x * y - w * z),
                    2.0 * (x * z + w * y),
                ],
                [
                    2.0 * (x * y + w * z),
                    1.0 - 2.0 * (x * x + z * z),
                    2.0 * (y * z - w * x),
                ],
                [
                    2.0 * (x * z - w * y),
                    2.0 * (y * z + w * x),
                    1.0 - 2.0 * (x * x + y * y),
                ],
            ];
            let t = Vec3::new(
                self.range(-3.0, 3.0),
                self.range(-3.0, 3.0),
                self.range(-3.0, 3.0),
            );
            return Rigid { m, t };
        }
    }
}

/// A rigid motion `x ↦ M x + t`.
#[derive(Debug, Clone, Copy)]
pub struct Rigid {
    /// Rotation matrix rows.
    pub m: [[f64; 3]; 3],
    /// Translation.
    pub t: Vec3,
}

impl Rigid {
    /// Identity.
    pub fn id() -> Rigid {
        Rigid {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            t: Vec3::default(),
        }
    }

    /// Rotate a direction.
    pub fn dir(&self, v: Vec3) -> Vec3 {
        let a = v.to_array();
        Vec3::new(
            self.m[0][0] * a[0] + self.m[0][1] * a[1] + self.m[0][2] * a[2],
            self.m[1][0] * a[0] + self.m[1][1] * a[1] + self.m[1][2] * a[2],
            self.m[2][0] * a[0] + self.m[2][1] * a[1] + self.m[2][2] * a[2],
        )
    }

    /// Move a point.
    pub fn pt(&self, p: Point3) -> Point3 {
        self.dir(p) + self.t
    }

    /// Frame with origin `o`, axis `z`, x hint `x`, moved.
    pub fn frame(&self, o: Point3, z: Vec3, x: Vec3) -> Frame {
        Frame::new(self.pt(o), self.dir(z), self.dir(x)).unwrap()
    }
}

/// A short constructor for a world frame.
pub fn fr(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> (Point3, Vec3, Vec3) {
    (
        Vec3::from_array(o),
        Vec3::from_array(z),
        Vec3::from_array(x),
    )
}

/// Surface constructors under a rigid motion.
pub fn plane(m: &Rigid, f: (Point3, Vec3, Vec3)) -> BrepSurface {
    BrepSurface::Plane(Plane::new(m.frame(f.0, f.1, f.2)))
}

/// Cylinder.
pub fn cyl(m: &Rigid, f: (Point3, Vec3, Vec3), r: f64) -> BrepSurface {
    BrepSurface::Cylinder(Cylinder::new(m.frame(f.0, f.1, f.2), r).unwrap())
}

/// Cone (radius `r` at the frame origin, half-angle `a`).
pub fn cone(m: &Rigid, f: (Point3, Vec3, Vec3), r: f64, a: f64) -> BrepSurface {
    BrepSurface::Cone(Cone::new(m.frame(f.0, f.1, f.2), r, a).unwrap())
}

/// Sphere.
pub fn sphere(m: &Rigid, c: [f64; 3], r: f64) -> BrepSurface {
    let f = fr(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    BrepSurface::Sphere(Sphere::new(m.frame(f.0, f.1, f.2), r).unwrap())
}

/// Torus.
pub fn torus(m: &Rigid, f: (Point3, Vec3, Vec3), big: f64, small: f64) -> BrepSurface {
    BrepSurface::Torus(Torus::new(m.frame(f.0, f.1, f.2), big, small).unwrap())
}

/// Signed distance-like residual of a point on a surface, from the
/// surface's own frame (independent of the module): exact Euclidean
/// distance for planes, cylinders, spheres and tori; for cones the
/// distance to the nearer generator.
pub fn residual(s: &BrepSurface, p: Point3) -> f64 {
    match s {
        BrepSurface::Plane(pl) => pl.frame().to_local(p).z,
        BrepSurface::Cylinder(c) => {
            let l = c.frame().to_local(p);
            (l.x * l.x + l.y * l.y).sqrt() - c.radius()
        }
        BrepSurface::Cone(c) => {
            // Local coordinates relative to the apex.
            let l = c.frame().to_local(p);
            let (sa, ca) = kcore::math::sincos(c.half_angle());
            let h = l.z - c.apex_v() * ca;
            let rho = (l.x * l.x + l.y * l.y).sqrt();
            rho * ca - h.abs() * sa
        }
        BrepSurface::Sphere(s) => (p - s.frame().origin()).norm() - s.radius(),
        BrepSurface::Torus(t) => {
            let l = t.frame().to_local(p);
            let rho = (l.x * l.x + l.y * l.y).sqrt();
            ((rho - t.major_radius()).powi(2) + l.z * l.z).sqrt() - t.minor_radius()
        }
        BrepSurface::Spline(_) => panic!("no such fixture"),
    }
}

/// Unit normal (away from axis/center/spine; plane frame z) from the
/// surface's own frame.
pub fn normal(s: &BrepSurface, p: Point3) -> Option<Vec3> {
    let h = 1e-6;
    let mut g = [0.0; 3];
    for (i, gi) in g.iter_mut().enumerate() {
        let mut e = [0.0; 3];
        e[i] = h;
        let e = Vec3::from_array(e);
        *gi = (residual(s, p + e) - residual(s, p - e)) / (2.0 * h);
    }
    let g = Vec3::from_array(g);
    // Undefined at a cone apex (the residual has a kink there).
    (g.norm() > 0.5).then(|| g.normalized()).flatten()
}

/// Ellipse perimeter `4a E(e)` with the complete elliptic integral of the
/// second kind from the arithmetic–geometric mean (Gauss–Legendre:
/// `E/K = 1 − Σ 2ⁿ⁻¹ cₙ²`, `K = π / (2 AGM(1, b/a))`).
pub fn agm_ellipse_perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (a, b);
    let mut sum = 0.5 * (a * a - b * b);
    let mut pow = 1.0;
    for _ in 0..40 {
        let c = 0.5 * (x - y);
        sum += pow * c * c;
        pow *= 2.0;
        let (nx, ny) = (0.5 * (x + y), (x * y).sqrt());
        x = nx;
        y = ny;
        if c.abs() <= 1e-17 * a {
            break;
        }
    }
    // Perimeter = 2π (a² − sum) / AGM(a, b).
    core::f64::consts::TAU * (a * a - sum) / x
}

/// Bisection for a sign change of `g` on `[a, b]` (`g(a)` and `g(b)` on
/// different sides of `≤ 0`), to rounding.
pub fn bisect(g: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let ia = g(a) <= 0.0;
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if m <= a.min(b) || m >= a.max(b) {
            break;
        }
        if (g(m) <= 0.0) == ia {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// Gauss–Legendre nodes and weights on `[−1, 1]` (Newton iteration on the
/// Legendre recurrence), independent of the module's quadrature.
pub fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = kcore::math::cos(core::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// `∫ₐᵇ f` by composite Gauss–Legendre (`cells` × 20 points).
pub fn integrate(f: &dyn Fn(f64) -> f64, a: f64, b: f64, cells: u32) -> f64 {
    let g = gauss_legendre(20);
    let h = (b - a) / f64::from(cells);
    let mut s = 0.0;
    for k in 0..cells {
        let m = a + h * (f64::from(k) + 0.5);
        s += g.iter().map(|&(x, w)| w * f(m + 0.5 * h * x)).sum::<f64>() * 0.5 * h;
    }
    s
}

/// Length of an arc of a module curve by the independent quadrature above.
pub fn length_of(c: &crate::ssi::SsiCurve, a: f64, b: f64) -> f64 {
    let p = c.prepare();
    integrate(&|t| p.derivs(t, 1).d[1].norm(), a, b, 64)
}
