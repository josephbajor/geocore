//! Catalogue of configurations with hand-derived intersections (the
//! derivation of each expected count and type is in the comment beside
//! it), checked in the world frame, under seeded rigid placements, and
//! with operands swapped. Every curve component is also checked against
//! the implicit equations written from the surfaces' own frames
//! (`support::residual`), its tangent against independent normals, and its
//! derivatives against high-order finite differences.

use kgeom::vec::Vec3;

use super::support::*;
use crate::brep::BrepSurface;
use crate::ssi::canon::{Relation, canonical, compare};
use crate::ssi::query::param_of;
use crate::ssi::{
    Component, Domain, HostChoice, Section, Singular, SsiCurve, components, components_with,
};

/// Expected component kind.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum K {
    /// A line.
    L,
    /// A circle of this radius.
    C(f64),
    /// An ellipse with these semi-axes.
    E(f64, f64),
    /// A closed general curve.
    Closed,
    /// An open general curve.
    Open,
}

/// Expected singular structure: (nodes, isolated points, touching components).
pub type Sing = (usize, usize, usize);

/// One catalogue entry, built in a frame `m`.
pub struct Entry {
    /// Name.
    pub name: &'static str,
    /// Builder of the two surfaces under a rigid motion.
    pub make: fn(&Rigid) -> (BrepSurface, BrepSurface),
    /// Expected components (any order).
    pub kinds: Vec<K>,
    /// Expected singular structure.
    pub sing: Sing,
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];
/// Cone half-angle used throughout (tan α = 1/2).
fn alpha() -> f64 {
    kcore::math::atan(0.5)
}
/// Cone with apex at the origin, axis z, half-angle α (radius `tan α` at z = 1).
fn apex_cone(m: &Rigid) -> BrepSurface {
    cone(m, fr([0.0, 0.0, 1.0], Z, X), 0.5, alpha())
}

macro_rules! entry {
    ($name:expr, |$m:ident| ($a:expr, $b:expr), $kinds:expr, $sing:expr) => {
        Entry {
            name: $name,
            make: |$m: &Rigid| ($a, $b),
            kinds: $kinds.to_vec(),
            sing: $sing,
        }
    };
}

/// The catalogue.
pub fn catalogue() -> Vec<Entry> {
    use K::*;
    vec![
        // Hole r = 1/2 (axis z) through shaft R = 1 (axis y), axes meeting:
        // the hole cylinder pierces the shaft wall twice (z > 0 and z < 0
        // sides), each a closed loop winding once around the hole.
        entry!(
            "cylcyl cross hole",
            |m| (cyl(m, fr(O, Z, X), 0.5), cyl(m, fr(O, Y, X), 1.0)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Axes 0.3 apart: d + r = 0.8 < R, still two loops.
        entry!(
            "cylcyl offset two loops",
            |m| (
                cyl(m, fr([0.3, 0.0, 0.0], Z, X), 0.5),
                cyl(m, fr(O, Y, X), 1.0)
            ),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // d = 0.8: d − r < R < d + r, the hole only bites the side: one
        // loop that does not wind around either cylinder.
        entry!(
            "cylcyl one loop",
            |m| (
                cyl(m, fr([0.8, 0.0, 0.0], Z, X), 0.5),
                cyl(m, fr(O, Y, X), 1.0)
            ),
            &[Closed],
            (0, 0, 0)
        ),
        // d = 0.5: d + r = R, the hole is internally tangent to the shaft
        // at (1, 0, 0): the two loops merge into one curve crossing itself
        // there (a node with two branch directions).
        entry!(
            "cylcyl transitional",
            |m| (
                cyl(m, fr([0.5, 0.0, 0.0], Z, X), 0.5),
                cyl(m, fr(O, Y, X), 1.0)
            ),
            &[Closed],
            (1, 0, 0)
        ),
        // d = 1.5: d − r = R, external tangency at the single point
        // (1, 0, 0): isolated point, no component.
        entry!(
            "cylcyl external touch",
            |m| (
                cyl(m, fr([1.5, 0.0, 0.0], Z, X), 0.5),
                cyl(m, fr(O, Y, X), 1.0)
            ),
            &[],
            (0, 1, 0)
        ),
        // d = 2: d − r > R, disjoint.
        entry!(
            "cylcyl none",
            |m| (
                cyl(m, fr([2.0, 0.0, 0.0], Z, X), 0.5),
                cyl(m, fr(O, Y, X), 1.0)
            ),
            &[],
            (0, 0, 0)
        ),
        // Steinmetz r = R = 1: x² + y² = 1 and x² + z² = 1 give y = ±z, two
        // ellipses in those planes with semi-axes √2 (along (0,1,±1)
        // scaled) and 1 (along x), crossing at the nodes (±1, 0, 0).
        entry!(
            "steinmetz",
            |m| (cyl(m, fr(O, Z, X), 1.0), cyl(m, fr(O, Y, X), 1.0)),
            &[
                E(core::f64::consts::SQRT_2, 1.0),
                E(core::f64::consts::SQRT_2, 1.0)
            ],
            (2, 0, 0)
        ),
        // Equal radii, axes meeting at 60°: common inscribed sphere, so the
        // intersection splits into two ellipses in the planes bisecting
        // the axes: semi-axes r / sin 30° = 2 and r / cos 30° = 2/√3, with
        // the other semi-axis r = 1 along the common perpendicular.
        entry!(
            "equal cylinders at 60 deg",
            |m| (
                cyl(m, fr(O, Z, X), 1.0),
                cyl(m, fr(O, [0.0, 0.75f64.sqrt(), 0.5], X), 1.0)
            ),
            &[E(2.0, 1.0), E(2.0 / 3.0f64.sqrt(), 1.0)],
            (2, 0, 0)
        ),
        // Parallel cylinders at distance 1.5 < 2r: two common rulings.
        entry!(
            "parallel cylinders",
            |m| (
                cyl(m, fr(O, Z, X), 1.0),
                cyl(m, fr([1.5, 0.0, 0.0], Z, X), 1.0)
            ),
            &[L, L],
            (0, 0, 0)
        ),
        // Parallel at distance 2r: tangent along one ruling.
        entry!(
            "parallel cylinders tangent",
            |m| (
                cyl(m, fr(O, Z, X), 1.0),
                cyl(m, fr([2.0, 0.0, 0.0], Z, X), 1.0)
            ),
            &[L],
            (0, 0, 1)
        ),
        // Coaxial cylinders of different radii: disjoint.
        entry!(
            "coaxial cylinders",
            |m| (
                cyl(m, fr(O, Z, X), 1.0),
                cyl(m, fr([0.0, 0.0, 3.0], Z, X), 2.0)
            ),
            &[],
            (0, 0, 0)
        ),
        // Plane z = 1 tilted: normal (0.3, 0.2, 1) against x² + y² = 1:
        // ellipse, minor 1, major 1/cos θ = |n| / n_z = √1.13.
        entry!(
            "plane cylinder ellipse",
            |m| (
                plane(m, fr([0.0, 0.0, 1.0], [0.3, 0.2, 1.0], X)),
                cyl(m, fr(O, Z, X), 1.0)
            ),
            &[E(1.13f64.sqrt(), 1.0)],
            (0, 0, 0)
        ),
        // Plane x = 1/2 parallel to the axis: two rulings y = ±√3/2.
        entry!(
            "plane cylinder two lines",
            |m| (
                plane(m, fr([0.5, 0.0, 0.0], X, Y)),
                cyl(m, fr(O, Z, X), 1.0)
            ),
            &[L, L],
            (0, 0, 0)
        ),
        // Plane x = 1: tangent along the ruling (1, 0, z).
        entry!(
            "plane cylinder tangent",
            |m| (
                plane(m, fr([1.0, 0.0, 0.0], X, Y)),
                cyl(m, fr(O, Z, X), 1.0)
            ),
            &[L],
            (0, 0, 1)
        ),
        // Plane perpendicular to the axis: circle of radius 1.
        entry!(
            "plane cylinder circle",
            |m| (
                plane(m, fr([0.0, 0.0, 2.0], Z, X)),
                cyl(m, fr(O, Z, X), 1.0)
            ),
            &[C(1.0)],
            (0, 0, 0)
        ),
        // Cone ρ = |z|/2 (apex at origin). Plane z = 2: circle radius 1.
        entry!(
            "plane cone circle",
            |m| (plane(m, fr([0.0, 0.0, 2.0], Z, X)), apex_cone(m)),
            &[C(1.0)],
            (0, 0, 0)
        ),
        // Plane x = 1 (parallel to the axis): y² = z²/4 − 1, a hyperbola
        // with one branch on each nappe (z ≥ 2 and z ≤ −2).
        entry!(
            "plane cone hyperbola",
            |m| (plane(m, fr([1.0, 0.0, 0.0], X, Y)), apex_cone(m)),
            &[Open, Open],
            (0, 0, 0)
        ),
        // Plane parallel to the generator direction (sin α, 0, cos α):
        // normal (cos α, 0, −sin α) through (1, 0, 0) meets one nappe only,
        // in a parabola.
        entry!(
            "plane cone parabola",
            |m| (
                plane(m, fr([1.0, 0.0, 0.0], [2.0, 0.0, -1.0], Y)),
                apex_cone(m)
            ),
            &[Open],
            (0, 0, 0)
        ),
        // Plane z − x/4 = 2 cuts every generator of the upper nappe once
        // (slope 1/4 < cot α = 2): an ellipse. In y = 0 the generators
        // x = ±z/2 meet the plane at (8/7, 0, 16/7) and (−8/9, 0, 16/9):
        // semi-major 16√17/63; centre (8/63, 0, 128/63), where
        // y² = z²/4 − x² = 4032/63², semi-minor √4032/63.
        entry!(
            "plane cone ellipse",
            |m| (
                plane(m, fr([0.0, 0.0, 2.0], [-0.25, 0.0, 1.0], X)),
                apex_cone(m)
            ),
            &[E(16.0 * 17.0f64.sqrt() / 63.0, 4032.0f64.sqrt() / 63.0)],
            (0, 0, 0)
        ),
        // Plane x = 0 through the apex contains the axis: the generators
        // y = ±z/2, crossing at the apex.
        entry!(
            "plane cone through axis",
            |m| (plane(m, fr(O, X, Y)), apex_cone(m)),
            &[L, L],
            (1, 0, 0)
        ),
        // Plane z = 0 through the apex, transverse to every generator: the
        // apex alone.
        entry!(
            "plane cone apex only",
            |m| (plane(m, fr(O, Z, X)), apex_cone(m)),
            &[],
            (0, 1, 0)
        ),
        // Plane 2x − z = 0 through the apex containing the generator
        // (1, 0, 2)/√5: tangent along it.
        entry!(
            "plane cone tangent generator",
            |m| (plane(m, fr(O, [2.0, 0.0, -1.0], Y)), apex_cone(m)),
            &[L],
            (0, 0, 1)
        ),
        // Plane z = 0.6 tilted against the unit sphere: circle radius
        // √(1 − d²) with d = 0.6 / |n| (n = (0, 0.3, 1)).
        entry!(
            "plane sphere circle",
            |m| (
                plane(m, fr([0.0, 0.0, 0.6], [0.0, 0.3, 1.0], X)),
                sphere(m, O, 1.0)
            ),
            &[C((1.0 - 0.36 / 1.09f64).sqrt())],
            (0, 0, 0)
        ),
        // Plane z = 1: tangent at the pole.
        entry!(
            "plane sphere touch",
            |m| (plane(m, fr([0.0, 0.0, 1.0], Z, X)), sphere(m, O, 1.0)),
            &[],
            (0, 1, 0)
        ),
        // Spheres radius 1 at distance 1: circle at x = 1/2, radius √3/2.
        entry!(
            "sphere sphere circle",
            |m| (sphere(m, O, 1.0), sphere(m, [1.0, 0.0, 0.0], 1.0)),
            &[C(0.75f64.sqrt())],
            (0, 0, 0)
        ),
        // Coaxial cylinder r = 1 and sphere R = 2: circles at z = ±√3.
        entry!(
            "coaxial cylinder sphere",
            |m| (cyl(m, fr(O, Z, X), 1.0), sphere(m, [0.0, 0.0, 0.5], 2.0)),
            &[C(1.0), C(1.0)],
            (0, 0, 0)
        ),
        // Coaxial cone ρ = |z|/2 and cylinder r = 1: circles at z = ±2.
        entry!(
            "coaxial cone cylinder",
            |m| (apex_cone(m), cyl(m, fr(O, Z, X), 1.0)),
            &[C(1.0), C(1.0)],
            (0, 0, 0)
        ),
        // Coaxial cone (apex at origin) and sphere R = 1 at the origin:
        // each nappe meets the sphere in a circle of radius sin α at
        // z = ±cos α; sin α = 1/√5.
        entry!(
            "coaxial cone sphere",
            |m| (apex_cone(m), sphere(m, O, 1.0)),
            &[C(0.2f64.sqrt()), C(0.2f64.sqrt())],
            (0, 0, 0)
        ),
        // Cylinder (x − 0.3)² + y² = 1/4 inside the sphere of radius 2: the
        // two caps z > 0 and z < 0 give two closed curves.
        entry!(
            "cylinder sphere two loops",
            |m| (cyl(m, fr([0.3, 0.0, 0.0], Z, X), 0.5), sphere(m, O, 2.0)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Cylinder centred at x = 1.5, r = 1, sphere R = 2: the cylinder
        // straddles the sphere: one loop.
        entry!(
            "cylinder sphere one loop",
            |m| (cyl(m, fr([1.5, 0.0, 0.0], Z, X), 1.0), sphere(m, O, 2.0)),
            &[Closed],
            (0, 0, 0)
        ),
        // Viviani: cylinder through the centre, internally tangent to the
        // sphere of radius 2 at (2, 0, 0): one figure-eight with a node.
        entry!(
            "viviani",
            |m| (cyl(m, fr([1.0, 0.0, 0.0], Z, X), 1.0), sphere(m, O, 2.0)),
            &[Closed],
            (1, 0, 0)
        ),
        // Cylinder externally tangent to the sphere: isolated point.
        entry!(
            "cylinder sphere touch",
            |m| (cyl(m, fr([3.0, 0.0, 0.0], Z, X), 1.0), sphere(m, O, 2.0)),
            &[],
            (0, 1, 0)
        ),
        // Cylinder r = 0.3 along x at height z = 1.5: its half-width 0.3 is
        // below the cone's radius (≥ 0.6) throughout 1.2 ≤ z ≤ 1.8, so it
        // pierces the upper nappe at x > 0 and at x < 0: two loops.
        entry!(
            "cylinder cone two loops",
            |m| (apex_cone(m), cyl(m, fr([0.0, 0.0, 1.5], X, Y), 0.3)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Cylinder parallel to the cone axis, off-axis, not containing the
        // apex: it crosses both nappes, one winding loop on each.
        entry!(
            "cylinder parallel to cone axis",
            |m| (apex_cone(m), cyl(m, fr([0.5, 0.0, 0.0], Z, X), 0.3)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // The apex is strictly inside the sphere (|c| = √0.5 < 1.5), so
        // every ruling line leaves the sphere once in each direction: one
        // winding loop on each nappe.
        entry!(
            "cone sphere apex inside",
            |m| (apex_cone(m), sphere(m, [0.5, 0.0, 0.5], 1.5)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Apex on the sphere |x − c|² = |c|², c = (1/2, 0, 1/2): along the
        // ruling s D(u) (|D| = 1), s² = 2 s D·c, so s = 0 (the apex) or
        // s = 2 D·c = (cos u + 2)/√5 > 0: one closed curve on the upper
        // nappe that never reaches the apex, and the apex as an isolated
        // meeting point.
        entry!(
            "cone sphere apex on sphere",
            |m| (apex_cone(m), sphere(m, [0.5, 0.0, 0.5], 0.5f64.sqrt())),
            &[Closed],
            (0, 1, 0)
        ),
        // Viviani-type: c = (1/2, 0, 0), so s = 2 D·c = sin α cos u changes
        // sign: one closed curve through the apex twice (u = ±π/2) with
        // the distinct directions D(π/2), D(−π/2): a node at the apex.
        entry!(
            "cone sphere through apex",
            |m| (apex_cone(m), sphere(m, [0.5, 0.0, 0.0], 0.5)),
            &[Closed],
            (1, 0, 0)
        ),
        // Two cones with perpendicular axes through each other's region:
        // the second (axis x, apex (0, 0, 1)) meets the upper nappe of the
        // first in two loops (one per nappe of the second).
        entry!(
            "cone cone",
            |m| (apex_cone(m), cone(m, fr([0.0, 0.0, 3.0], X, Y), 0.5, 0.4)),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Torus R = 2, r = 1/2 (axis z). Plane z = 0.2: two circles of radii
        // R ± √(r² − z²).
        entry!(
            "plane torus perpendicular",
            |m| (
                plane(m, fr([0.0, 0.0, 0.2], Z, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[C(2.0 - 0.21f64.sqrt()), C(2.0 + 0.21f64.sqrt())],
            (0, 0, 0)
        ),
        // Plane z = r: tangent along the circle of radius R.
        entry!(
            "plane torus top",
            |m| (
                plane(m, fr([0.0, 0.0, 0.5], Z, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[C(2.0)],
            (0, 0, 1)
        ),
        // Plane x = 0 contains the axis: two meridian circles radius r.
        entry!(
            "plane torus meridian",
            |m| (plane(m, fr(O, X, Y)), torus(m, fr(O, Z, X), 2.0, 0.5)),
            &[C(0.5), C(0.5)],
            (0, 0, 0)
        ),
        // Villarceau: plane through the centre tangent to the tube at two
        // points, normal at angle asin(r/R) to the axis: two circles of
        // radius R crossing at the two tangency points.
        entry!(
            "plane torus villarceau",
            |m| (
                plane(m, fr(O, [-0.25, 0.0, (1.0 - 0.0625f64).sqrt()], Y)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[C(2.0), C(2.0)],
            (2, 0, 0)
        ),
        // Plane y = 1 parallel to the axis, |y| < R − r: the two spiric
        // loops (around x > 0 and x < 0 parts of the tube).
        entry!(
            "plane torus spiric two loops",
            |m| (
                plane(m, fr([0.0, 1.0, 0.0], Y, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // y = R − r: the loops touch at (0, 1.5, 0) on the inner equator: one
        // curve with a node.
        entry!(
            "plane torus spiric node",
            |m| (
                plane(m, fr([0.0, 1.5, 0.0], Y, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[Closed],
            (1, 0, 0)
        ),
        // R − r < y < R + r: one oval.
        entry!(
            "plane torus spiric one loop",
            |m| (
                plane(m, fr([0.0, 1.8, 0.0], Y, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[Closed],
            (0, 0, 0)
        ),
        // y = R + r: touches the outer equator at one point.
        entry!(
            "plane torus outer touch",
            |m| (
                plane(m, fr([0.0, 2.5, 0.0], Y, X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[],
            (0, 1, 0)
        ),
        // Tilted plane through z = 0.1 with small slope: cuts the tube all
        // the way round twice (inside and outside): two winding loops.
        entry!(
            "plane torus oblique",
            |m| (
                plane(m, fr([0.0, 0.0, 0.1], [0.1, 0.0, 1.0], X)),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Sphere radius 0.8 > r centred on the spine: cuts the tube in two
        // loops on either side of its centre.
        entry!(
            "sphere torus spine",
            |m| (
                sphere(m, [2.0, 0.0, 0.0], 0.8),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[Closed, Closed],
            (0, 0, 0)
        ),
        // Sphere of radius 2 centred on the torus centre: in the meridian
        // half-plane x² + z² = 4 meets (x − 2)² + z² = 1/4 at x = 31/16,
        // z = ±√(4 − x²): two circles of radius 31/16.
        entry!(
            "sphere torus coaxial",
            |m| (sphere(m, O, 2.0), torus(m, fr(O, Z, X), 2.0, 0.5)),
            &[C(31.0 / 16.0), C(31.0 / 16.0)],
            (0, 0, 0)
        ),
        // Cylinder and cone around the unit sphere at the origin: cylinder
        // x² + y² = 1, cone y² + z² = (x + √5)²/4 (sin β = 1/√5, apex at
        // distance √5). Subtracting: z² = (√5 x + 1)²/4, two planes
        // z = ±(√5 x + 1)/2: ellipses with semi-axes √(1 + 5/4) = 3/2 and 1,
        // crossing where z = 0, x = −1/√5, y = ±2/√5.
        entry!(
            "cylinder cone inscribed sphere",
            |m| (
                cyl(m, fr(O, Z, X), 1.0),
                cone(m, fr(O, X, Y), 1.25f64.sqrt(), alpha())
            ),
            &[E(1.5, 1.0), E(1.5, 1.0)],
            (2, 0, 0)
        ),
        // Cones with one apex: x² + y² = z²/4 and y² + z² = 9 x². At z = 1:
        // x² = y² = 1/8, four common rulings crossing at the apex.
        entry!(
            "cones common apex",
            |m| (
                apex_cone(m),
                cone(m, fr(X, X, Y), 3.0, kcore::math::atan(3.0))
            ),
            &[L, L, L, L],
            (1, 0, 0)
        ),
        // The same with y² + z² = x²: at z = 1, x² = 1 + y² > 1/4: only the
        // apex.
        entry!(
            "cones common apex only",
            |m| (
                apex_cone(m),
                cone(m, fr(X, X, Y), 1.0, kcore::math::atan(1.0))
            ),
            &[],
            (0, 1, 0)
        ),
        // Parallel cones of one half-angle, apexes (0,0,0) and (1/5, 0, 1):
        // the difference of the equations is the plane x = 1.25 z − 0.525,
        // steeper than the generators: an ellipse, from (0.35, 0, 0.7) to
        // (−0.15, 0, 0.3), semi-major √0.41/2; at the centre (0.1, 0, 0.5),
        // y² = z²/4 − x² = 0.0525.
        entry!(
            "parallel equal cones ellipse",
            |m| (
                apex_cone(m),
                cone(m, fr([0.2, 0.0, 2.0], Z, X), 0.5, alpha())
            ),
            &[E(0.41f64.sqrt() / 2.0, 0.0525f64.sqrt())],
            (0, 0, 0)
        ),
        // Apexes (0,0,0) and (1, 0, 1): plane x = z/4 + 3/8, flatter than
        // the generators against the axis: it meets both nappes, a
        // hyperbola.
        entry!(
            "parallel equal cones hyperbola",
            |m| (
                apex_cone(m),
                cone(m, fr([1.0, 0.0, 2.0], Z, X), 0.5, alpha())
            ),
            &[Open, Open],
            (0, 0, 0)
        ),
        // Unit spheres at distance 2 (external touch) and 3 (disjoint).
        entry!(
            "sphere sphere touch",
            |m| (sphere(m, O, 1.0), sphere(m, [0.0, 2.0, 0.0], 1.0)),
            &[],
            (0, 1, 0)
        ),
        entry!(
            "sphere sphere none",
            |m| (sphere(m, O, 1.0), sphere(m, [0.0, 3.0, 0.0], 1.0)),
            &[],
            (0, 0, 0)
        ),
        // Coaxial torus pairs, from the meridian profile (tube circle about
        // (2, 0), radius 1/2). Cylinder ρ = 2: (2, ±1/2).
        entry!(
            "coaxial cylinder torus",
            |m| (cyl(m, fr(O, Z, X), 2.0), torus(m, fr(O, Z, X), 2.0, 0.5)),
            &[C(2.0), C(2.0)],
            (0, 0, 0)
        ),
        // Cone with apex (0, −4): its line ρ = (z + 4)/2 passes the tube
        // centre, direction (1, 2)/√5: ρ = 2 ± 1/(2√5).
        entry!(
            "coaxial cone torus",
            |m| (
                cone(m, fr([0.0, 0.0, -2.0], Z, X), 1.0, alpha()),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[C(2.0 - 0.05f64.sqrt()), C(2.0 + 0.05f64.sqrt())],
            (0, 0, 0)
        ),
        // The same torus raised by 0.6: tube circles meet at z = 0.3,
        // ρ = 2 ± 0.4.
        entry!(
            "coaxial tori",
            |m| (
                torus(m, fr(O, Z, X), 2.0, 0.5),
                torus(m, fr([0.0, 0.0, 0.6], Z, X), 2.0, 0.5)
            ),
            &[C(1.6), C(2.4)],
            (0, 0, 0)
        ),
        // Sphere of the tube's radius centred on the spine: tangent along
        // the minor circle through its centre.
        entry!(
            "sphere torus tube touch",
            |m| (
                sphere(m, [2.0, 0.0, 0.0], 0.5),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[C(0.5)],
            (0, 0, 1)
        ),
        // Sphere of radius 1/2 at (3, 0, 0) touches the outer equator from
        // outside at (2.5, 0, 0).
        entry!(
            "sphere torus outer touch",
            |m| (
                sphere(m, [3.0, 0.0, 0.0], 0.5),
                torus(m, fr(O, Z, X), 2.0, 0.5)
            ),
            &[],
            (0, 1, 0)
        ),
    ]
}

/// Characteristic length for tolerances.
fn scale(m: &Rigid) -> f64 {
    4.0 + m.t.norm()
}

fn kind_of(c: &Component) -> K {
    match c {
        Component::Line(_) => K::L,
        Component::Circle(k) => K::C(k.radius()),
        Component::Ellipse(e) => K::E(e.major_radius(), e.minor_radius()),
        Component::Curve(c) => {
            if c.is_closed() {
                K::Closed
            } else {
                K::Open
            }
        }
    }
}

fn kind_matches(a: K, b: K) -> bool {
    match (a, b) {
        (K::C(x), K::C(y)) => (x - y).abs() < 1e-12,
        (K::E(x1, y1), K::E(x2, y2)) => (x1 - x2).abs() < 1e-12 && (y1 - y2).abs() < 1e-12,
        _ => a == b,
    }
}

/// Multiset match of component kinds.
pub fn check_kinds(name: &str, sec: &Section, kinds: &[K]) {
    let got: Vec<K> = sec.components.iter().map(kind_of).collect();
    let mut used = vec![false; got.len()];
    assert_eq!(got.len(), kinds.len(), "{name}: {got:?} vs {kinds:?}");
    for k in kinds {
        let i = (0..got.len()).find(|&i| !used[i] && kind_matches(got[i], *k));
        let Some(i) = i else {
            panic!("{name}: {got:?} vs {kinds:?}");
        };
        used[i] = true;
    }
}

/// Count singular structure.
pub fn sing_of(sec: &Section) -> Sing {
    let mut s = (0, 0, 0);
    for x in &sec.singular {
        match x {
            Singular::Node { .. } => s.0 += 1,
            Singular::Isolated { .. } => s.1 += 1,
            Singular::Touch { .. } => s.2 += 1,
        }
    }
    s
}

/// Sample parameters of a curve: the whole period, or the middle of an
/// open domain.
pub fn samples(c: &SsiCurve, n: usize) -> Vec<f64> {
    match c.domain() {
        Domain::Periodic { period } => (0..n).map(|k| period * k as f64 / n as f64).collect(),
        Domain::Open { lo, hi } => (0..n)
            .map(|k| lo + (hi - lo) * (0.05 + 0.9 * k as f64 / (n - 1) as f64))
            .collect(),
    }
}

/// Dense residual, tangent, derivative and inversion checks of one curve.
pub fn check_curve(name: &str, c: &SsiCurve, a: &BrepSurface, b: &BrepSurface, ell: f64) {
    let prep = c.prepare();
    let mut worst_res: f64 = 0.0;
    for (i, t) in samples(c, 160).into_iter().enumerate() {
        let d = prep.derivs(t, 3);
        let p = d.d[0];
        let (ra, rb) = (residual(a, p), residual(b, p));
        worst_res = worst_res.max(ra.abs()).max(rb.abs());
        // Tangent: unit, orthogonal to both independent normals, along d1.
        let tg = prep.tangent(t);
        assert!((tg.norm() - 1.0).abs() < 1e-14, "{name}: |T| at {t}");
        for n in [normal(a, p), normal(b, p)].into_iter().flatten() {
            assert!(tg.dot(n).abs() < 1e-7, "{name}: T not tangent at {t}");
        }
        let sp = d.d[1].norm();
        assert!(
            sp > 0.0 && tg.dot(d.d[1]) > 0.99 * sp,
            "{name}: T against P' at {t}"
        );
        if i % 4 != 0 {
            continue;
        }
        // Derivatives against 4th-order central differences.
        // Open curves have poles just outside the sampled range.
        let hh = if c.is_closed() { 1e-3 } else { 3e-4 };
        let fd = |k: usize| -> Vec3 {
            let e = |s: f64| prep.derivs(t + s * hh, 3).d[k];
            (e(-2.0) - e(-1.0) * 8.0 + e(1.0) * 8.0 - e(2.0)) / (12.0 * hh)
        };
        for k in 0..3 {
            let (exact, approx) = (d.d[k + 1], fd(k));
            let tol = 1e-7 * (1.0 + exact.norm() + d.d[k.min(1)].norm());
            assert!(
                (exact - approx).norm() < tol,
                "{name}: d{} at {t}: {exact:?} vs {approx:?}",
                k + 1
            );
        }
        // Inversion.
        let back = param_of(c, p).unwrap_or_else(|e| panic!("{name}: param_of at {t}: {e}"));
        let q = prep.eval(back);
        assert!(
            (q - p).norm() < 1e-9 * ell,
            "{name}: param_of({t}) = {back}"
        );
    }
    assert!(
        worst_res <= 1e-13 * ell,
        "{name}: residual {worst_res:e} > 1e-13 × {ell}"
    );
}

/// Check the singular points: on both surfaces, normals parallel.
fn check_singular(name: &str, sec: &Section, a: &BrepSurface, b: &BrepSurface, ell: f64) {
    for s in &sec.singular {
        let p = match s {
            Singular::Node { point, tangents } => {
                for t in tangents {
                    assert!((t.norm() - 1.0).abs() < 1e-12, "{name}");
                }
                *point
            }
            Singular::Isolated { point } => *point,
            Singular::Touch { component } => {
                assert!(*component < sec.components.len(), "{name}");
                continue;
            }
        };
        assert!(
            residual(a, p).abs() < 1e-9 * ell && residual(b, p).abs() < 1e-9 * ell,
            "{name}: singular point off"
        );
    }
}

fn run_entry(e: &Entry, m: &Rigid) {
    let (a, b) = (e.make)(m);
    let ell = scale(m);
    let sec = components(&a, &b).unwrap_or_else(|x| panic!("{}: {x}", e.name));
    check_kinds(e.name, &sec, &e.kinds);
    assert_eq!(
        sing_of(&sec),
        e.sing,
        "{}: singular {:?}",
        e.name,
        sec.singular
    );
    check_singular(e.name, &sec, &a, &b, ell);
    for c in &sec.components {
        if let Component::Curve(c) = c {
            check_curve(e.name, c, &a, &b, ell);
        }
    }
    // Swapped operands: the same set of canonical components.
    let swapped = components(&b, &a).unwrap();
    check_kinds(e.name, &swapped, &e.kinds);
    assert_eq!(sing_of(&swapped), e.sing, "{}: swapped singular", e.name);
    for (x, y) in sec.components.iter().zip(swapped.components.iter()) {
        if let (Component::Curve(x), Component::Curve(_)) = (x, y) {
            let cx = canonical(x).unwrap();
            let found = swapped.components.iter().any(|y| match y {
                Component::Curve(y) => canonical(y).unwrap() == cx,
                _ => false,
            });
            assert!(
                found,
                "{}: no swapped component with the same canonical form",
                e.name
            );
        }
    }
}

#[test]
fn catalogue_world_frame() {
    for e in catalogue() {
        run_entry(&e, &Rigid::id());
    }
}

#[test]
fn catalogue_rigid_placements() {
    let mut g = Lcg(0x5eed_0007);
    for e in catalogue() {
        for _ in 0..2 {
            run_entry(&e, &g.rigid());
        }
    }
}

#[test]
fn canonical_form_is_independent_of_construction() {
    let mut g = Lcg(0x5eed_0011);
    for e in catalogue() {
        let m = g.rigid();
        let (a, b) = (e.make)(&m);
        let Ok(sec) = components(&a, &b) else {
            continue;
        };
        for c in sec.components.iter().filter_map(|c| match c {
            Component::Curve(c) => Some(*c),
            _ => None,
        }) {
            let base = canonical(&c).unwrap();
            let variants = [c.reversed(), c.shifted(0.37), c.reversed().shifted(-1.1)];
            for v in variants {
                assert_eq!(canonical(&v).unwrap(), base, "{}", e.name);
                let rel = compare(&c, &v);
                assert!(matches!(rel, Relation::Same { .. }), "{}: {rel:?}", e.name);
            }
            assert_eq!(
                compare(&c, &c.reversed()),
                Relation::Same { reversed: true },
                "{}",
                e.name
            );
            // Other host where both choices are supported.
            for h in [HostChoice::First, HostChoice::Second] {
                if let Ok(s) = components_with(&a, &b, h) {
                    let hit = s.components.iter().any(|y| match y {
                        Component::Curve(y) => canonical(y).unwrap() == base,
                        y => base == *y,
                    });
                    assert!(hit, "{}: host {h:?} gives no canonical match", e.name);
                }
            }
        }
        // Distinct components of one section compare Different.
        let cs: Vec<SsiCurve> = sec
            .components
            .iter()
            .filter_map(|c| match c {
                Component::Curve(c) => Some(*c),
                _ => None,
            })
            .collect();
        if cs.len() == 2 && e.sing == (0, 0, 0) {
            assert_eq!(compare(&cs[0], &cs[1]), Relation::Different, "{}", e.name);
        }
    }
}
