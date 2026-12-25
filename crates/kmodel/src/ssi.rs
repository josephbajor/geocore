//! Surface/surface intersection: the complete, certified meeting of two
//! analytic surfaces, and one general edge-curve class for components that
//! are not lines, circles or ellipses.
//!
//! [`components`] returns every connected component of `a ∩ b` for every
//! pair of planes, cylinders, cones and spheres, and for a torus against a
//! plane or a sphere (other torus pairs: [`SsiError::NotSupported`] unless
//! coaxial). Components that are lines, circles or ellipses come back as
//! those classes; the rest are [`SsiCurve`] values with an explicit smooth
//! parametrization, a periodic (closed) or open (runs to infinity) domain,
//! and certified queries. Topology — how many components, which are closed,
//! where the surfaces touch — is decided by certified root isolation with
//! the guard band of [`crate::numeric`]: configurations inside the band are
//! refused with [`SsiError::Ambiguous`], tangencies certified within
//! [`crate::numeric::EPS_ON`] are reported as [`Singular`] points.
//!
//! Mechanisms (one per mathematical structure):
//! * coaxial surfaces of revolution meet in circles ([`revol`]);
//! * a fibered host (rulings of a cylinder or cone, minor circles of a torus)
//!   against a cutter whose equation is quadratic along each fiber gives a
//!   curve on the fiber torus ([`fiber`], [`section`]);
//! * planar components reduce to conics ([`conic`]).

pub mod approx;
pub(crate) mod ball;
pub mod canon;
mod conic;
pub mod curve;
pub mod fiber;
mod image;
pub mod metric;
pub(crate) mod model;
pub mod num;
pub mod query;
pub mod reach;
pub mod recover;
mod revol;
pub(crate) mod section;
pub mod trig;
mod window;

#[cfg(test)]
mod edge_tests;
#[cfg(test)]
pub(crate) mod solids;
#[cfg(test)]
mod tests;

pub use curve::{Branch, Domain, Known, Nodes, Prepared, SsiCurve};
pub use fiber::SurfaceClass;
pub(crate) use image::Similarity;

use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use crate::brep::BrepSurface;
use fiber::Quad;

/// One connected component of an intersection.
// Plain `Copy` values by design (like `BrepCurve`); boxing the general
// curve would buy nothing for a value returned once per component.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Component {
    /// A straight line (oriented along `n_a × n_b`).
    Line(Line),
    /// A circle (parametrized along `n_a × n_b`).
    Circle(Circle),
    /// An ellipse (parametrized along `n_a × n_b`).
    Ellipse(Ellipse),
    /// Any other component.
    Curve(SsiCurve),
}

/// A point or component where the two surfaces are tangent.
#[derive(Debug, Clone, PartialEq)]
pub enum Singular {
    /// The surfaces are tangent at `point` and the intersection crosses
    /// itself there; `tangents` are the unit directions of the branches
    /// through it (each listed component passing through it contributes).
    Node {
        /// The tangency point.
        point: Point3,
        /// Branch directions.
        tangents: Vec<Vec3>,
    },
    /// The surfaces touch at an isolated point of the intersection (also
    /// used for the cone apex when it is an isolated meeting point).
    Isolated {
        /// The point.
        point: Point3,
    },
    /// The surfaces are tangent along the whole component with this index.
    Touch {
        /// Index into [`Section::components`].
        component: usize,
    },
}

/// The complete intersection of two surfaces.
#[derive(Debug, Clone, PartialEq)]
pub struct Section {
    /// Connected components (an empty list: the surfaces do not meet, or
    /// meet only in isolated points).
    pub components: Vec<Component>,
    /// Tangency structure; empty for a transversal intersection.
    pub singular: Vec<Singular>,
}

impl Section {
    /// Whether the intersection is transversal everywhere.
    pub fn is_transversal(&self) -> bool {
        self.singular.is_empty()
    }
}

/// Typed refusal.
#[derive(Debug, Clone, PartialEq)]
pub enum SsiError {
    /// The pair (in canonical class order) is not supported in this
    /// position.
    NotSupported {
        /// The two surface classes.
        pair: (SurfaceClass, SurfaceClass),
        /// What is missing.
        reason: &'static str,
    },
    /// The surfaces coincide (same point set within tolerance).
    Coincident,
    /// A topological decision fell inside the guard band.
    Ambiguous {
        /// The undecided predicate.
        what: &'static str,
        /// A point near the undecided configuration, when known.
        near: Option<Point3>,
    },
    /// Invalid or non-finite input.
    InvalidInput(&'static str),
    /// A certified search exceeded its budget.
    Limit(&'static str),
    /// A parameter or point outside the curve's domain.
    OutOfDomain,
}

impl core::fmt::Display for SsiError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{self:?}")
    }
}

/// Which surface hosts the parametrization of the new curves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HostChoice {
    /// The canonical choice (independent of operand order).
    Auto,
    /// The first operand (must be a cylinder, cone or torus).
    First,
    /// The second operand.
    Second,
}

fn finite_surface(s: &BrepSurface) -> bool {
    let q = Quad::of(s);
    let ok = |a: [f64; 3]| a.iter().all(|x| x.is_finite());
    let p = ok(q.point());
    let ax = q.axis().is_none_or(ok);
    p && ax && q.size().is_finite()
}

/// Length scale of a pair: sizes plus the distance of their reference
/// points (at least a millimetre).
fn extent(a: &Quad, b: &Quad) -> f64 {
    let (p, q) = (a.point(), b.point());
    let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
    (a.size() + b.size() + d).max(1e-3)
}

/// The complete intersection of two surfaces (canonical host choice).
pub fn components(a: &BrepSurface, b: &BrepSurface) -> Result<Section, SsiError> {
    components_with(a, b, HostChoice::Auto)
}

/// The complete intersection of two surfaces, with an explicit host for
/// the parametrization of the new curves. Every component is oriented along
/// `n_a × n_b` (natural normals).
pub fn components_with(
    a: &BrepSurface,
    b: &BrepSurface,
    host: HostChoice,
) -> Result<Section, SsiError> {
    if !finite_surface(a) || !finite_surface(b) {
        return Err(SsiError::InvalidInput("non-finite surface data"));
    }
    let (qa, qb) = (Quad::of(a), Quad::of(b));
    let ell = extent(&qa, &qb);
    if let (Quad::Plane { .. }, Quad::Plane { .. }) = (qa, qb) {
        return revol::plane_plane(&qa, &qb, ell);
    }
    if let Some((o, w)) = revol::common_axis(&qa, &qb, ell)? {
        let mut s = revol::coaxial(&qa, &qb, o, w, ell)?;
        for c in &mut s.components {
            *c = orient_conic(*c, &qa, &qb);
        }
        return Ok(s);
    }
    let pick_first = match host {
        HostChoice::First => true,
        HostChoice::Second => false,
        HostChoice::Auto => auto_host(&qa, &qb)?,
    };
    let (hq, cq) = if pick_first { (qa, qb) } else { (qb, qa) };
    let valid = match hq {
        Quad::Cyl { .. } | Quad::Cone { .. } => !matches!(cq, Quad::Torus { .. }),
        Quad::Torus { .. } => matches!(cq, Quad::Plane { .. } | Quad::Sphere { .. }),
        _ => false,
    };
    if !valid {
        let (x, y) = (qa.class().min(qb.class()), qa.class().max(qb.class()));
        return Err(SsiError::NotSupported {
            pair: (x, y),
            reason: if matches!(hq, Quad::Torus { .. }) || matches!(cq, Quad::Torus { .. }) {
                "torus against a cylinder, cone or torus in general position"
            } else {
                "the chosen host has no fibration"
            },
        });
    }
    let fibers = section::host_fibers(&hq, &cq, ell)?;
    let st = section::Setup {
        host_s: if pick_first { *a } else { *b },
        cut_s: if pick_first { *b } else { *a },
        cut: cq,
        fibers,
        ell,
        host_first: pick_first,
    };
    section::section(&st)
}

/// Canonical host: a torus (against a plane or sphere), else a cylinder
/// before a cone (smaller radius, then smaller half-angle, then the
/// lexicographically smaller reference point). Returns whether `a` hosts.
pub(crate) fn auto_host(a: &Quad, b: &Quad) -> Result<bool, SsiError> {
    let rank = |q: &Quad| match q {
        Quad::Torus { .. } => 0,
        Quad::Cyl { .. } => 1,
        Quad::Cone { .. } => 2,
        _ => 3,
    };
    let (ra, rb) = (rank(a), rank(b));
    if ra == 0 && rb == 0 {
        return Err(SsiError::NotSupported {
            pair: (SurfaceClass::Torus, SurfaceClass::Torus),
            reason: "two tori in general position",
        });
    }
    if ra == 0 || rb == 0 {
        let other = if ra == 0 { b } else { a };
        if !matches!(other, Quad::Plane { .. } | Quad::Sphere { .. }) {
            return Err(SsiError::NotSupported {
                pair: (
                    other.class().min(SurfaceClass::Torus),
                    other.class().max(SurfaceClass::Torus),
                ),
                reason: "torus against a cylinder or cone in general position",
            });
        }
        return Ok(ra == 0);
    }
    if ra != rb {
        return Ok(ra < rb);
    }
    let key = |q: &Quad| match *q {
        Quad::Cyl { r, .. } => r,
        Quad::Cone { sb, .. } => sb,
        _ => 0.0,
    };
    let (ka, kb) = (key(a), key(b));
    if ka != kb {
        return Ok(ka < kb);
    }
    let (pa, pb) = (a.point(), b.point());
    Ok(pa
        .iter()
        .zip(pb)
        .map(|(x, y)| x.total_cmp(&y))
        .find(|o| o.is_ne())
        != Some(core::cmp::Ordering::Greater))
}

/// Orient a line, circle or ellipse along `n_first × n_second`.
pub(crate) fn orient_conic(c: Component, first: &Quad, second: &Quad) -> Component {
    let along = |p: Point3| -> Option<Vec3> {
        let (x, y) = (first.normal(p.to_array())?, second.normal(p.to_array())?);
        let t = x.cross(y);
        (t.norm() > 1e-9).then_some(t)
    };
    match c {
        Component::Line(l) => match along(l.origin()) {
            Some(t) if t.dot(l.dir()) < 0.0 => Line::new(l.origin(), -l.dir())
                .map(Component::Line)
                .unwrap_or(c),
            _ => c,
        },
        Component::Circle(k) => {
            let f = k.frame();
            let p = f.origin() + f.x() * k.radius();
            match along(p) {
                Some(t) if t.dot(f.y()) < 0.0 => Frame::new(f.origin(), -f.z(), f.x())
                    .ok()
                    .and_then(|fr| Circle::new(fr, k.radius()).ok())
                    .map(Component::Circle)
                    .unwrap_or(c),
                _ => c,
            }
        }
        Component::Ellipse(e) => {
            let f = e.frame();
            let p = f.origin() + f.x() * e.major_radius();
            match along(p) {
                Some(t) if t.dot(f.y()) < 0.0 => Frame::new(f.origin(), -f.z(), f.x())
                    .ok()
                    .and_then(|fr| Ellipse::new(fr, e.major_radius(), e.minor_radius()).ok())
                    .map(Component::Ellipse)
                    .unwrap_or(c),
                _ => c,
            }
        }
        Component::Curve(_) => c,
    }
}
