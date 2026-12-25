//! Reduction of planar intersection components to the existing conic
//! classes.
//!
//! A closed component is returned as an [`Ellipse`] or [`Circle`] when it is
//! certified planar: plane sections of a cylinder or cone (planar by
//! construction), and winding components through tangency nodes (the
//! splitting of a quartic into two conics, e.g. equal cylinders with
//! intersecting axes, or a torus's Villarceau circles). Planarity is
//! certified by interval enclosures of the plane distance over the whole
//! period; a component that cannot be certified stays an [`SsiCurve`],
//! which is never wrong, only less reduced.

use kgeom::curve::{Circle, Ellipse};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::curve::{Branch, Domain, Known, Prepared, SsiCurve};
use super::fiber::Quad;
use super::num::{Iv, Jet};
use super::section::Setup;
use super::trig::Trig;
use super::{Component, SsiError};
use crate::numeric::EPS_ON;

/// Reduce a component to a conic class when certified, else keep it.
///
/// A candidate conic `K` comes from the component itself: the plane
/// through three of its points cuts a quadric host in a conic (closed
/// form), and a torus host's planar components are fitted by the circle
/// through three points. `K` is accepted when it is certified on both
/// surfaces (interval enclosures of both signed distances along `K`'s own
/// parametrization): then `K` is a closed component of the intersection
/// that shares points with this one, so they coincide.
pub(crate) fn reduce(c: SsiCurve, st: &Setup) -> Result<Component, SsiError> {
    let Domain::Periodic { period } = c.domain else {
        return Ok(Component::Curve(c));
    };
    let host = Quad::of(&c.host);
    // Two cones of one half-angle with parallel axes (a ≡ 0) also meet in a
    // plane section; like node curves, the plane is fitted and the
    // resulting conic certified on both surfaces.
    let graph = matches!(
        c.branch,
        Branch::Graph {
            known: Known::Infinity
        }
    );
    let planar_by_construction = graph && matches!(st.cut, Quad::Plane { .. });
    let has_nodes = matches!(c.branch, Branch::Root { nodes, .. } if nodes.n >= 2)
        || matches!(c.branch, Branch::Loop { nodes, .. } if nodes.n >= 1);
    if !graph && !has_nodes {
        return Ok(Component::Curve(c));
    }
    let prep = c.prepare();
    let plane = if let (true, Quad::Plane { o, n }) = (planar_by_construction, st.cut) {
        Some((v(o), v(n)))
    } else {
        fit_plane(&prep, period)
    };
    let Some((o, n)) = plane else {
        return Ok(Component::Curve(c));
    };
    let conic = match host {
        Quad::Cyl { .. } | Quad::Cone { .. } | Quad::Sphere { .. } => {
            plane_quadric_ellipse(&host, o, n).and_then(|e| oriented(&prep, e))
        }
        Quad::Torus { .. } => circle_fit(&prep, period).and_then(|e| oriented(&prep, e)),
        Quad::Plane { .. } => None,
    };
    let Some(conic) = conic else {
        return Ok(Component::Curve(c));
    };
    if certify_on(&conic, &host) != Some(true) || certify_on(&conic, &st.cut) != Some(true) {
        return Ok(Component::Curve(c));
    }
    // Defensive pointwise agreement (rounding-level for a correct conic).
    for k in 0..16 {
        let t = period * f64::from(k) / 16.0;
        let p = prep.eval(t);
        if conic.distance(p) > 1e-9 * (1.0 + conic.r1) {
            return Ok(Component::Curve(c));
        }
    }
    conic.component()
}

/// Whether the conic lies on the surface within `EPS_ON`.
///
/// The polynomial implicit function of the surface along the conic's
/// parametrization is a trigonometric polynomial of degree ≤ 4 in the
/// conic angle; its coefficients are enclosed exactly (interval sampling),
/// `Σ|coef|` bounds its maximum, and a lower bound of the factor between
/// the implicit value and the Euclidean distance converts it:
/// `|Q| / R` (cylinder), `|Q| / r` (sphere), `|Q| / (min(sin β, cos β) ·
/// dist(apex, plane))` (cone), `|Q| / (r (R² − r²))` (torus).
fn certify_on(k: &Conic, q: &Quad) -> Option<bool> {
    let y = k.n.cross(k.x);
    let (c0, x0, y0) = (k.center.to_array(), k.x.to_array(), y.to_array());
    let poly = Trig::<Iv>::from_samples(|c, s| {
        let mut pt = [Jet::<Iv, 1>::f(0.0); 3];
        for i in 0..3 {
            pt[i] = Jet::cst(Iv::pt(c0[i]) + c * Iv::pt(k.r1 * x0[i]) + s * Iv::pt(k.r2 * y0[i]));
        }
        q.poly(&pt).v()
    });
    let max: f64 = poly.c.iter().map(|x| x.mag()).sum();
    let g = match *q {
        Quad::Plane { .. } => 1.0,
        Quad::Cyl { r, .. } | Quad::Sphere { r, .. } => r,
        Quad::Cone {
            k: apex, sb, cb, ..
        } => sb.min(cb) * (k.n.dot(v(apex) - k.center)).abs(),
        Quad::Torus { big, small, .. } => small * (big * big - small * small),
    };
    let g = g * (1.0 - 1e-12);
    if g > 0.0 && max <= EPS_ON * g {
        Some(true)
    } else {
        None
    }
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// Plane through three well-spread points of a closed component.
fn fit_plane(prep: &Prepared, period: f64) -> Option<(Vec3, Vec3)> {
    let p0 = prep.eval(0.0);
    let p1 = prep.eval(period / 3.0);
    let p2 = prep.eval(2.0 * period / 3.0);
    let n = (p1 - p0).cross(p2 - p0).normalized()?;
    Some((p0, n))
}

/// A planar ellipse (or circle) in an explicit frame.
#[derive(Debug, Clone, Copy)]
struct Conic {
    center: Vec3,
    /// Unit major axis.
    x: Vec3,
    /// Unit plane normal (orientation set later).
    n: Vec3,
    r1: f64,
    r2: f64,
}

impl Conic {
    /// Approximate distance (sanity check only): out-of-plane offset
    /// plus the in-plane implicit residual scaled to a length.
    fn distance(&self, p: Vec3) -> f64 {
        let y = self.n.cross(self.x);
        let d = p - self.center;
        let (lx, ly, lz) = (d.dot(self.x), d.dot(y), d.dot(self.n));
        let e = (lx / self.r1).powi(2) + (ly / self.r2).powi(2) - 1.0;
        lz.abs() + 0.5 * e.abs() * self.r2
    }

    fn component(&self) -> Result<Component, SsiError> {
        let frame = Frame::new(self.center, self.n, self.x)
            .map_err(|_| SsiError::InvalidInput("conic frame"))?;
        if (self.r1 - self.r2).abs() <= EPS_ON {
            Ok(Component::Circle(
                Circle::new(frame, self.r1).map_err(|_| SsiError::InvalidInput("circle"))?,
            ))
        } else {
            Ok(Component::Ellipse(
                Ellipse::new(frame, self.r1, self.r2)
                    .map_err(|_| SsiError::InvalidInput("ellipse"))?,
            ))
        }
    }
}

/// Orient the conic's normal so that its parametrization runs with the
/// component.
fn oriented(prep: &Prepared, mut e: Conic) -> Option<Conic> {
    let d = prep.derivs(0.0, 1);
    let s = e.n.cross(d.d[0] - e.center).dot(d.d[1]);
    if s < 0.0 {
        e.n = -e.n;
    }
    Some(e)
}

/// `(M, ref, μ)` with `Q(x) = (x − ref)ᵀ M (x − ref) + μ`.
fn quad_matrix(q: &Quad) -> Option<([[f64; 3]; 3], Vec3, f64)> {
    let outer = |w: [f64; 3], k: f64, diag: f64| {
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = if i == j { diag } else { 0.0 } - k * w[i] * w[j];
            }
        }
        m
    };
    match *q {
        Quad::Cyl { o, w, r } => Some((outer(w, 1.0, 1.0), v(o), -r * r)),
        Quad::Cone { k, w, cb, .. } => Some((outer(w, 1.0, cb * cb), v(k), 0.0)),
        Quad::Sphere { c, r } => Some((outer([0.0; 3], 0.0, 1.0), v(c), -r * r)),
        _ => None,
    }
}

fn mv(m: &[[f64; 3]; 3], x: Vec3) -> Vec3 {
    let a = x.to_array();
    Vec3::new(
        m[0][0] * a[0] + m[0][1] * a[1] + m[0][2] * a[2],
        m[1][0] * a[0] + m[1][1] * a[1] + m[1][2] * a[2],
        m[2][0] * a[0] + m[2][1] * a[1] + m[2][2] * a[2],
    )
}

/// The plane section of a quadric when it is an ellipse.
fn plane_quadric_ellipse(q: &Quad, p0: Vec3, n: Vec3) -> Option<Conic> {
    let (m, rf, mu) = quad_matrix(q)?;
    let op = rf - n * (rf - p0).dot(n);
    let fr = Frame::from_z(op, n).ok()?;
    let (e1, e2) = (fr.x(), fr.y());
    let g = op - rf;
    let (me1, me2, mg) = (mv(&m, e1), mv(&m, e2), mv(&m, g));
    let (a, b, cc) = (e1.dot(me1), e1.dot(me2), e2.dot(me2));
    let (m1, m2) = (e1.dot(mg), e2.dot(mg));
    let mu2 = g.dot(mg) + mu;
    let det = a * cc - b * b;
    if det.abs() <= 1e-300 {
        return None;
    }
    // Center: [a b; b c] x = −m.
    let cx = (-m1 * cc + m2 * b) / det;
    let cy = (-m2 * a + m1 * b) / det;
    let muc = mu2 + m1 * cx + m2 * cy;
    let half = 0.5 * (a - cc);
    let rad = (half * half + b * b).sqrt();
    let lp = 0.5 * (a + cc) + rad;
    let lm = 0.5 * (a + cc) - rad;
    let (rp, rm) = (-muc / lp, -muc / lm);
    if !(rp > 0.0 && rm > 0.0) {
        return None;
    }
    let phi = 0.5 * kcore::math::atan2(2.0 * b, a - cc);
    let (s, c) = kcore::math::sincos(phi);
    // Eigenvector of the larger eigenvalue (shorter axis) at φ; the major
    // axis is perpendicular.
    let minor_dir = e1 * c + e2 * s;
    let major_dir = n.cross(minor_dir);
    let center = op + e1 * cx + e2 * cy;
    Some(Conic {
        center,
        x: major_dir,
        n,
        r1: rm.sqrt(),
        r2: rp.sqrt(),
    })
}

/// Circle through three well-spread points of a planar closed component.
fn circle_fit(prep: &Prepared, period: f64) -> Option<Conic> {
    let a = prep.eval(0.0);
    let b = prep.eval(period / 3.0);
    let c = prep.eval(2.0 * period / 3.0);
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    let nn = n.norm_sq();
    if nn <= 1e-300 {
        return None;
    }
    let center = a + (n.cross(ab) * ac.norm_sq() + ac.cross(n) * ab.norm_sq()) / (2.0 * nn);
    let r = (a - center).norm();
    let x = (a - center).normalized()?;
    Some(Conic {
        center,
        x,
        n: n.normalized()?,
        r1: r,
        r2: r,
    })
}
