//! Structural validation of the neutral [`Brep`] form.
//!
//! [`check_brep`] verifies every convention stated in [`crate::brep`] that can
//! be decided from the plain-value tables: index ranges, bounded-edge ranges
//! and endpoint incidence, loop closure, manifold edge use, shell partition
//! and connectivity, and edge-on-surface incidence for the admitted carrier
//! classes. It never panics, whatever the input.
//!
//! Metric decisions compare a residual bound against the linear tolerance
//! after adding a scale-aware floating-point guard, so rounding in the bound
//! itself cannot admit an incidence that exact arithmetic would refuse by
//! more than the guard. Line/Circle × Plane/Cylinder use closed-form bounds.
//! Every other admitted pair samples the edge span: a line or conic that
//! meets an algebraic surface of degree `d` in more than `2d` points lies on
//! it, so nine samples decide incidence on quadrics and on the torus.

use core::fmt;

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Curve, Line};
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use crate::brep::{
    Brep, BrepCurve, BrepShell, BrepSurface, CurveIx, EdgeIx, EdgeSpan, FaceIx, SurfaceIx, VertexIx,
};

#[cfg(test)]
pub(crate) mod tests;

/// One full turn of a circle parameter.
pub(crate) const FULL_TURN: f64 = core::f64::consts::TAU;

/// A specific violated [`crate::brep`] convention.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BrepCheckError {
    /// A face references a surface index outside [`Brep::surfaces`].
    SurfaceIndex {
        /// Offending face.
        face: FaceIx,
        /// Missing surface index.
        surface: SurfaceIx,
    },
    /// An edge references a curve index outside [`Brep::curves`].
    CurveIndex {
        /// Offending edge.
        edge: EdgeIx,
        /// Missing curve index.
        curve: CurveIx,
    },
    /// A bounded edge references a vertex index outside [`Brep::vertices`].
    VertexIndex {
        /// Offending edge.
        edge: EdgeIx,
        /// Missing vertex index.
        vertex: VertexIx,
    },
    /// A loop use references an edge index outside [`Brep::edges`].
    EdgeIndex {
        /// Face owning the loop.
        face: FaceIx,
        /// Face-local loop index.
        loop_index: usize,
        /// Missing edge index.
        edge: EdgeIx,
    },
    /// A shell references a face index outside [`Brep::faces`].
    FaceIndex {
        /// Solid owning the shell.
        solid: usize,
        /// Missing face index.
        face: FaceIx,
    },
    /// A surface has non-finite placement or a non-positive radius.
    InvalidSurface(SurfaceIx),
    /// A curve has non-finite placement or a non-positive radius.
    InvalidCurve(CurveIx),
    /// A vertex position is not finite.
    InvalidVertex(VertexIx),
    /// A bounded edge range is not finite and strictly increasing.
    EdgeRange(EdgeIx),
    /// A bounded edge starts and ends at the same vertex.
    EdgeVerticesNotDistinct(EdgeIx),
    /// A circular arc range is not strictly shorter than a full turn.
    ArcRangeNotBelowFullTurn(EdgeIx),
    /// A ring edge has a carrier that is not a circle or an ellipse.
    RingRequiresClosedCarrier(EdgeIx),
    /// A bounded edge vertex is not on the carrier at its range end.
    VertexOffCarrier {
        /// Offending edge.
        edge: EdgeIx,
        /// `0` for the start vertex, `1` for the end vertex.
        end: usize,
    },
    /// A face without a boundary loop is not a whole sphere or torus.
    FaceWithoutLoop(FaceIx),
    /// A loop has no edge use.
    EmptyLoop {
        /// Face owning the loop.
        face: FaceIx,
        /// Face-local loop index.
        loop_index: usize,
    },
    /// A ring edge is used in a loop together with other uses.
    RingNotAlone {
        /// Face owning the loop.
        face: FaceIx,
        /// Face-local loop index.
        loop_index: usize,
    },
    /// The end vertex of one use is not the start vertex of the next.
    LoopNotClosed {
        /// Face owning the loop.
        face: FaceIx,
        /// Face-local loop index.
        loop_index: usize,
        /// Use whose end misses its successor's start.
        use_index: usize,
    },
    /// An edge is not used exactly twice.
    EdgeUseCount {
        /// Offending edge.
        edge: EdgeIx,
        /// Observed number of uses.
        uses: usize,
    },
    /// The two uses of an edge traverse it in the same direction.
    EdgeUsesNotOpposed(EdgeIx),
    /// Both uses of an edge belong to the same face (a seam).
    EdgeUsedTwiceByFace {
        /// Offending edge.
        edge: EdgeIx,
        /// Face using it twice.
        face: FaceIx,
    },
    /// The two uses of an edge belong to faces of different shells.
    EdgeAcrossShells(EdgeIx),
    /// An edge carrier could not be confirmed to lie on a using face's surface.
    EdgeOffSurface {
        /// Offending edge.
        edge: EdgeIx,
        /// Face whose carrier surface does not contain the edge.
        face: FaceIx,
    },
    /// A face belongs to no shell or to more than one shell.
    FaceShellMembership {
        /// Offending face.
        face: FaceIx,
        /// Number of shells listing it.
        shells: usize,
    },
    /// A shell has no face.
    EmptyShell {
        /// Solid owning the shell.
        solid: usize,
        /// `0` for the outer shell, `1 + k` for cavity `k`.
        shell: usize,
    },
    /// The faces of one shell are not connected through shared edges.
    ShellDisconnected {
        /// Solid owning the shell.
        solid: usize,
        /// `0` for the outer shell, `1 + k` for cavity `k`.
        shell: usize,
    },
    /// The form contains no solid.
    NoSolid,
}

impl fmt::Display for BrepCheckError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "neutral B-rep convention violated: {self:?}")
    }
}

impl std::error::Error for BrepCheckError {}

/// Verify every documented [`crate::brep`] convention on `brep`.
///
/// Metric incidences use `tolerances.linear()`. The first violation found is
/// returned; the order is indices, geometry, loops, shells, incidence.
pub fn check_brep(brep: &Brep, tolerances: Tolerances) -> Result<(), BrepCheckError> {
    let tolerance = tolerances.linear();
    check_indices(brep)?;
    check_geometry(brep)?;
    check_edges(brep, tolerance)?;
    check_loops(brep)?;
    let shell_of_face = check_shells(brep)?;
    check_uses(brep, &shell_of_face)?;
    check_connectivity(brep)?;
    check_incidence(brep, tolerance)
}

fn check_indices(brep: &Brep) -> Result<(), BrepCheckError> {
    for (index, face) in brep.faces.iter().enumerate() {
        let face_ix = FaceIx(index);
        if face.surface.0 >= brep.surfaces.len() {
            return Err(BrepCheckError::SurfaceIndex {
                face: face_ix,
                surface: face.surface,
            });
        }
        for (loop_index, loop_) in face.loops.iter().enumerate() {
            if let Some(use_) = loop_.uses.iter().find(|u| u.edge.0 >= brep.edges.len()) {
                return Err(BrepCheckError::EdgeIndex {
                    face: face_ix,
                    loop_index,
                    edge: use_.edge,
                });
            }
        }
    }
    for (index, edge) in brep.edges.iter().enumerate() {
        let edge_ix = EdgeIx(index);
        if edge.curve.0 >= brep.curves.len() {
            return Err(BrepCheckError::CurveIndex {
                edge: edge_ix,
                curve: edge.curve,
            });
        }
        if let EdgeSpan::Bounded { vertices, .. } = edge.span
            && let Some(vertex) = vertices.iter().find(|v| v.0 >= brep.vertices.len())
        {
            return Err(BrepCheckError::VertexIndex {
                edge: edge_ix,
                vertex: *vertex,
            });
        }
    }
    for (solid_index, solid) in brep.solids.iter().enumerate() {
        for shell in core::iter::once(&solid.outer).chain(&solid.cavities) {
            if let Some(face) = shell.faces.iter().find(|f| f.0 >= brep.faces.len()) {
                return Err(BrepCheckError::FaceIndex {
                    solid: solid_index,
                    face: *face,
                });
            }
        }
    }
    Ok(())
}

pub(crate) fn finite_point(point: Point3) -> bool {
    point.x.is_finite() && point.y.is_finite() && point.z.is_finite()
}

fn finite_frame(frame: &kgeom::frame::Frame) -> bool {
    finite_point(frame.origin())
        && finite_point(frame.x())
        && finite_point(frame.y())
        && finite_point(frame.z())
}

fn positive_radius(radius: f64) -> bool {
    radius.is_finite() && radius > 0.0
}

fn check_geometry(brep: &Brep) -> Result<(), BrepCheckError> {
    for (index, surface) in brep.surfaces.iter().enumerate() {
        let valid = match surface {
            BrepSurface::Plane(plane) => finite_frame(plane.frame()),
            BrepSurface::Cylinder(cylinder) => {
                finite_frame(cylinder.frame()) && positive_radius(cylinder.radius())
            }
            BrepSurface::Cone(cone) => {
                let half_angle = cone.half_angle();
                finite_frame(cone.frame())
                    && positive_radius(cone.radius())
                    && half_angle > 0.0
                    && half_angle < core::f64::consts::FRAC_PI_2
            }
            BrepSurface::Sphere(sphere) => {
                finite_frame(sphere.frame()) && positive_radius(sphere.radius())
            }
            BrepSurface::Torus(torus) => {
                finite_frame(torus.frame())
                    && positive_radius(torus.minor_radius())
                    && torus.major_radius().is_finite()
                    && torus.major_radius() > torus.minor_radius()
            }
        };
        if !valid {
            return Err(BrepCheckError::InvalidSurface(SurfaceIx(index)));
        }
    }
    for (index, curve) in brep.curves.iter().enumerate() {
        let valid = match curve {
            BrepCurve::Line(line) => finite_point(line.origin()) && finite_point(line.dir()),
            BrepCurve::Circle(circle) => {
                finite_frame(circle.frame()) && positive_radius(circle.radius())
            }
            BrepCurve::Ellipse(ellipse) => {
                finite_frame(ellipse.frame())
                    && positive_radius(ellipse.minor_radius())
                    && ellipse.major_radius().is_finite()
                    && ellipse.major_radius() >= ellipse.minor_radius()
            }
        };
        if !valid {
            return Err(BrepCheckError::InvalidCurve(CurveIx(index)));
        }
    }
    if let Some(index) = brep.vertices.iter().position(|v| !finite_point(v.point)) {
        return Err(BrepCheckError::InvalidVertex(VertexIx(index)));
    }
    Ok(())
}

/// Evaluate a carrier curve at one parameter.
pub(crate) fn eval_curve(curve: &BrepCurve, parameter: f64) -> Point3 {
    match curve {
        BrepCurve::Line(line) => line.eval(parameter),
        BrepCurve::Circle(circle) => circle.eval(parameter),
        BrepCurve::Ellipse(ellipse) => ellipse.eval(parameter),
    }
}

/// Whether a carrier closes on itself after one full turn of its parameter.
pub(crate) fn is_closed_carrier(curve: &BrepCurve) -> bool {
    matches!(curve, BrepCurve::Circle(_) | BrepCurve::Ellipse(_))
}

/// Largest absolute coordinate among points, used to scale rounding guards.
fn magnitude(points: &[Point3]) -> f64 {
    points
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(1.0, f64::max)
}

/// Whether a residual bound is within tolerance after a rounding guard.
fn within(residual: f64, scale: f64, tolerance: f64) -> bool {
    let guard = 64.0 * f64::EPSILON * scale;
    residual.is_finite() && residual + guard <= tolerance
}

fn check_edges(brep: &Brep, tolerance: f64) -> Result<(), BrepCheckError> {
    for (index, edge) in brep.edges.iter().enumerate() {
        let edge_ix = EdgeIx(index);
        let curve = &brep.curves[edge.curve.0];
        match edge.span {
            EdgeSpan::Ring => {
                if !is_closed_carrier(curve) {
                    return Err(BrepCheckError::RingRequiresClosedCarrier(edge_ix));
                }
            }
            EdgeSpan::Bounded { range, vertices } => {
                let (lo, hi) = range;
                if !lo.is_finite() || !hi.is_finite() || lo >= hi || !(hi - lo).is_finite() {
                    return Err(BrepCheckError::EdgeRange(edge_ix));
                }
                if vertices[0] == vertices[1] {
                    return Err(BrepCheckError::EdgeVerticesNotDistinct(edge_ix));
                }
                if is_closed_carrier(curve) && hi - lo >= FULL_TURN {
                    return Err(BrepCheckError::ArcRangeNotBelowFullTurn(edge_ix));
                }
                for (end, parameter) in [lo, hi].into_iter().enumerate() {
                    let on_carrier = eval_curve(curve, parameter);
                    let vertex = brep.vertices[vertices[end].0].point;
                    let distance = (on_carrier - vertex).norm();
                    if !within(distance, magnitude(&[on_carrier, vertex]), tolerance) {
                        return Err(BrepCheckError::VertexOffCarrier { edge: edge_ix, end });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Directed start and end vertex of one use; `None` for a ring edge.
pub(crate) fn directed_ends(brep: &Brep, edge: EdgeIx, sense: Sense) -> Option<[VertexIx; 2]> {
    match brep.edges.get(edge.0)?.span {
        EdgeSpan::Bounded { vertices, .. } => Some(match sense {
            Sense::Forward => vertices,
            Sense::Reversed => [vertices[1], vertices[0]],
        }),
        EdgeSpan::Ring => None,
    }
}

fn check_loops(brep: &Brep) -> Result<(), BrepCheckError> {
    for (index, face) in brep.faces.iter().enumerate() {
        let face_ix = FaceIx(index);
        let closed_surface = matches!(
            brep.surfaces.get(face.surface.0),
            Some(BrepSurface::Sphere(_) | BrepSurface::Torus(_))
        );
        if face.loops.is_empty() && !closed_surface {
            return Err(BrepCheckError::FaceWithoutLoop(face_ix));
        }
        for (loop_index, loop_) in face.loops.iter().enumerate() {
            if loop_.uses.is_empty() {
                return Err(BrepCheckError::EmptyLoop {
                    face: face_ix,
                    loop_index,
                });
            }
            let ends: Vec<Option<[VertexIx; 2]>> = loop_
                .uses
                .iter()
                .map(|use_| directed_ends(brep, use_.edge, use_.sense))
                .collect();
            if ends.iter().any(Option::is_none) {
                if ends.len() != 1 {
                    return Err(BrepCheckError::RingNotAlone {
                        face: face_ix,
                        loop_index,
                    });
                }
                continue;
            }
            for use_index in 0..ends.len() {
                let next = (use_index + 1) % ends.len();
                let (Some(current), Some(successor)) = (ends[use_index], ends[next]) else {
                    continue;
                };
                if current[1] != successor[0] {
                    return Err(BrepCheckError::LoopNotClosed {
                        face: face_ix,
                        loop_index,
                        use_index,
                    });
                }
            }
        }
    }
    Ok(())
}

/// All shells of the form in solid order, each with its solid and local index.
pub(crate) fn shells(brep: &Brep) -> impl Iterator<Item = (usize, usize, &BrepShell)> {
    brep.solids.iter().enumerate().flat_map(|(solid, s)| {
        core::iter::once(&s.outer)
            .chain(&s.cavities)
            .enumerate()
            .map(move |(local, shell)| (solid, local, shell))
    })
}

/// Map every face to its global shell ordinal, verifying the partition.
fn check_shells(brep: &Brep) -> Result<Vec<usize>, BrepCheckError> {
    if brep.solids.is_empty() {
        return Err(BrepCheckError::NoSolid);
    }
    let mut membership = vec![(0_usize, usize::MAX); brep.faces.len()];
    for (ordinal, (solid, local, shell)) in shells(brep).enumerate() {
        if shell.faces.is_empty() {
            return Err(BrepCheckError::EmptyShell {
                solid,
                shell: local,
            });
        }
        for face in &shell.faces {
            let slot = &mut membership[face.0];
            slot.0 += 1;
            slot.1 = ordinal;
        }
    }
    membership
        .iter()
        .enumerate()
        .map(|(face, &(count, ordinal))| {
            if count == 1 {
                Ok(ordinal)
            } else {
                Err(BrepCheckError::FaceShellMembership {
                    face: FaceIx(face),
                    shells: count,
                })
            }
        })
        .collect()
}

/// Every use of each edge as `(face, sense)`, in face/loop/use order.
pub(crate) fn edge_uses(brep: &Brep) -> Vec<Vec<(FaceIx, Sense)>> {
    let mut uses = vec![Vec::new(); brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        for use_ in face.loops.iter().flat_map(|l| &l.uses) {
            if let Some(slot) = uses.get_mut(use_.edge.0) {
                slot.push((FaceIx(index), use_.sense));
            }
        }
    }
    uses
}

fn check_uses(brep: &Brep, shell_of_face: &[usize]) -> Result<(), BrepCheckError> {
    for (index, uses) in edge_uses(brep).iter().enumerate() {
        let edge = EdgeIx(index);
        let [(first_face, first_sense), (second_face, second_sense)] = uses[..] else {
            return Err(BrepCheckError::EdgeUseCount {
                edge,
                uses: uses.len(),
            });
        };
        if first_face == second_face {
            return Err(BrepCheckError::EdgeUsedTwiceByFace {
                edge,
                face: first_face,
            });
        }
        if first_sense == second_sense {
            return Err(BrepCheckError::EdgeUsesNotOpposed(edge));
        }
        if shell_of_face[first_face.0] != shell_of_face[second_face.0] {
            return Err(BrepCheckError::EdgeAcrossShells(edge));
        }
    }
    Ok(())
}

fn find_root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

fn check_connectivity(brep: &Brep) -> Result<(), BrepCheckError> {
    let mut parent: Vec<usize> = (0..brep.faces.len()).collect();
    for uses in edge_uses(brep) {
        if let [(a, _), (b, _)] = uses[..] {
            let (ra, rb) = (find_root(&mut parent, a.0), find_root(&mut parent, b.0));
            parent[ra.max(rb)] = ra.min(rb);
        }
    }
    for (solid, local, shell) in shells(brep) {
        let Some(first) = shell.faces.first() else {
            continue;
        };
        let root = find_root(&mut parent, first.0);
        if shell
            .faces
            .iter()
            .any(|face| find_root(&mut parent, face.0) != root)
        {
            return Err(BrepCheckError::ShellDisconnected {
                solid,
                shell: local,
            });
        }
    }
    Ok(())
}

fn check_incidence(brep: &Brep, tolerance: f64) -> Result<(), BrepCheckError> {
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = &brep.surfaces[face.surface.0];
        for use_ in face.loops.iter().flat_map(|l| &l.uses) {
            let edge = &brep.edges[use_.edge.0];
            let curve = &brep.curves[edge.curve.0];
            let range = match edge.span {
                EdgeSpan::Bounded { range, .. } => Some(range),
                EdgeSpan::Ring => None,
            };
            if !edge_on_surface(curve, range, surface, tolerance) {
                return Err(BrepCheckError::EdgeOffSurface {
                    edge: use_.edge,
                    face: FaceIx(index),
                });
            }
        }
    }
    Ok(())
}

/// Whether the carrier span (or whole circle for `None`) lies on `surface`.
pub(crate) fn edge_on_surface(
    curve: &BrepCurve,
    range: Option<(f64, f64)>,
    surface: &BrepSurface,
    tolerance: f64,
) -> bool {
    match (curve, surface, range) {
        (BrepCurve::Line(line), BrepSurface::Plane(plane), Some(range)) => {
            line_on_plane(line, range, plane, tolerance)
        }
        (BrepCurve::Line(line), BrepSurface::Cylinder(cylinder), Some(range)) => {
            line_on_cylinder(line, range, cylinder, tolerance)
        }
        (BrepCurve::Circle(circle), BrepSurface::Plane(plane), _) => {
            circle_on_plane(circle, plane, tolerance)
        }
        (BrepCurve::Circle(circle), BrepSurface::Cylinder(cylinder), _) => {
            circle_on_cylinder(circle, cylinder, tolerance)
        }
        (BrepCurve::Line(_), _, None) => false,
        // No straight line lies on a sphere or a ring torus.
        (BrepCurve::Line(_), BrepSurface::Sphere(_) | BrepSurface::Torus(_), _) => false,
        _ => sampled_on_surface(curve, range, surface, tolerance),
    }
}

/// Samples deciding incidence of a line or conic on a surface of degree at
/// most four (more than twice the degree).
const INCIDENCE_SAMPLES: usize = 9;

/// Whether evenly spaced points of the span (or of one full turn for `None`)
/// all lie on `surface` within tolerance.
fn sampled_on_surface(
    curve: &BrepCurve,
    range: Option<(f64, f64)>,
    surface: &BrepSurface,
    tolerance: f64,
) -> bool {
    let (lo, hi, steps) = match range {
        Some((lo, hi)) => (lo, hi, INCIDENCE_SAMPLES - 1),
        // The last sample of a full turn would repeat the first.
        None => (0.0, FULL_TURN, INCIDENCE_SAMPLES),
    };
    (0..INCIDENCE_SAMPLES).all(|sample| {
        let point = eval_curve(curve, lo + (hi - lo) * sample as f64 / steps as f64);
        let (distance, scale) = distance_to_surface(surface, point);
        within(distance, scale, tolerance)
    })
}

/// Distance from `point` to `surface` and the coordinate scale of the
/// computation. For a cone the value is exact away from the apex, where
/// regular faces lie.
fn distance_to_surface(surface: &BrepSurface, point: Point3) -> (f64, f64) {
    let axial = |frame: &kgeom::frame::Frame| {
        let offset = point - frame.origin();
        let height = offset.dot(frame.z());
        (radial(offset, frame.z()).norm(), height)
    };
    match surface {
        BrepSurface::Plane(plane) => {
            let frame = plane.frame();
            let distance = (point - frame.origin()).dot(frame.z()).abs();
            (distance, magnitude(&[point, frame.origin()]))
        }
        BrepSurface::Cylinder(cylinder) => {
            let (rho, _) = axial(cylinder.frame());
            let scale = magnitude(&[point, cylinder.frame().origin()]).max(cylinder.radius());
            ((rho - cylinder.radius()).abs(), scale)
        }
        BrepSurface::Cone(cone) => {
            let (rho, height) = axial(cone.frame());
            let (sin, cos) = sincos(cone.half_angle());
            // In the meridian half-plane the cone is `rho = |r + h tan a|`.
            let radius = (cone.radius() + height * sin / cos).abs();
            let scale = magnitude(&[point, cone.frame().origin()]).max(radius);
            ((rho - radius).abs() * cos, scale)
        }
        BrepSurface::Sphere(sphere) => {
            let center = sphere.frame().origin();
            let scale = magnitude(&[point, center]).max(sphere.radius());
            (((point - center).norm() - sphere.radius()).abs(), scale)
        }
        BrepSurface::Torus(torus) => {
            let (rho, height) = axial(torus.frame());
            let tube = Vec3::new(rho - torus.major_radius(), height, 0.0).norm();
            let scale = magnitude(&[point, torus.frame().origin()]).max(torus.major_radius());
            ((tube - torus.minor_radius()).abs(), scale)
        }
    }
}

/// A segment lies on a plane iff both ends do: distance is affine along it.
fn line_on_plane(line: &Line, range: (f64, f64), plane: &Plane, tolerance: f64) -> bool {
    let frame = plane.frame();
    [range.0, range.1].into_iter().all(|t| {
        let point = line.eval(t);
        let distance = (point - frame.origin()).dot(frame.z()).abs();
        within(distance, magnitude(&[point, frame.origin()]), tolerance)
    })
}

/// Component of `vector` orthogonal to the unit `axis`.
fn radial(vector: Vec3, axis: Vec3) -> Vec3 {
    vector - axis * vector.dot(axis)
}

/// A segment lies on a cylinder iff it is a ruling: both radial projections
/// are on the circle and agree, so every interior projection is their common
/// point up to the bound used.
fn line_on_cylinder(line: &Line, range: (f64, f64), cylinder: &Cylinder, tolerance: f64) -> bool {
    let frame = cylinder.frame();
    let ends = [line.eval(range.0), line.eval(range.1)];
    let projections = ends.map(|point| radial(point - frame.origin(), frame.z()));
    let scale = magnitude(&[ends[0], ends[1], frame.origin()]).max(cylinder.radius());
    let spread = (projections[0] - projections[1]).norm();
    projections.iter().all(|projection| {
        let off_circle = (projection.norm() - cylinder.radius()).abs();
        within(off_circle + spread, scale, tolerance)
    })
}

/// Bound `|n·(c-o)| + r |n × z_c|` of the circle's distance to the plane.
fn circle_on_plane(circle: &Circle, plane: &Plane, tolerance: f64) -> bool {
    let frame = plane.frame();
    let center = circle.frame().origin();
    let offset = (center - frame.origin()).dot(frame.z()).abs();
    let tilt = frame.z().cross(circle.frame().z()).norm();
    let scale = magnitude(&[center, frame.origin()]).max(circle.radius());
    within(offset + circle.radius() * tilt, scale, tolerance)
}

/// Bound `|r_c - r| + d + r_c |z_c × z|` of the circle's distance to the
/// cylinder, with `d` the center's distance from the axis.
fn circle_on_cylinder(circle: &Circle, cylinder: &Cylinder, tolerance: f64) -> bool {
    let frame = cylinder.frame();
    let center = circle.frame().origin();
    let axis_offset = radial(center - frame.origin(), frame.z()).norm();
    let tilt = frame.z().cross(circle.frame().z()).norm();
    let radius_mismatch = (circle.radius() - cylinder.radius()).abs();
    let scale = magnitude(&[center, frame.origin()]).max(circle.radius());
    within(
        radius_mismatch + axis_offset + circle.radius() * tilt,
        scale,
        tolerance,
    )
}
