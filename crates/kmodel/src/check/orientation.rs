//! Face-sense and shell-orientation consistency of a neutral form.
//!
//! [`check_orientation`] decides, from the exact boundary integrals of
//! [`crate::measure`], whether every face sense agrees with its loops and
//! every shell with its role. It assumes the form already passed
//! [`super::check_brep`]. Five rules, each necessary for a valid form:
//!
//! 1. **Face area.** With the face on the left of its loops seen against
//!    the outward normal, Green's theorem in the face chart gives the
//!    face's area. On an open carrier (plane, cylinder, cone) flipping the
//!    sense while keeping the loops negates that integral, so a face whose
//!    area is not certifiably positive is refused
//!    ([`BrepCheckError::FaceAreaNotPositive`]).
//! 2. **Folds.** Two faces sharing an edge on the same carrier surface lie
//!    on opposite sides of it exactly when their senses agree; with
//!    opposite senses they overlap on one side
//!    ([`BrepCheckError::FoldedFaces`]).
//! 3. **Closed-carrier coverage.** On a sphere or torus a flipped sense
//!    with unchanged loops reads the complementary region with the opposite
//!    normal, whose area is also positive. The faces of one solid on one
//!    closed carrier are disjoint pieces of it (as are those of one sense,
//!    across solids), so their areas sum to at most the carrier's area
//!    ([`BrepCheckError::CarrierOvercovered`]). A complement read this way
//!    contains every other face of its solid on the carrier, so it is caught
//!    whenever those have more area than the face itself (a sphere made of
//!    octant faces with one flipped).
//! 4. **Shell volume.** The divergence integral over an exterior shell is
//!    the enclosed volume, positive; over a cavity shell it is negative
//!    ([`BrepCheckError::ShellVolumeSign`]). Reading one closed-carrier face
//!    as its complement changes the shell's integral by minus the volume the
//!    carrier encloses, which this rule catches whenever that exceeds the
//!    solid's volume (a flipped sphere octant, a flipped half torus).
//! 5. **Loop roles.** A face is one connected region, so on a plane,
//!    cylinder, cone or torus the turns of its loops around the carrier
//!    cancel, and of the loops that bound a disc of the carrier at most one
//!    runs around the region (none beside loops that wind; exactly one when
//!    no loop winds on an open carrier) while the others are holes
//!    ([`BrepCheckError::LoopOrientation`]). This catches a hole boundary
//!    reversed in both of its faces, whose total areas can stay positive.
//!    On a sphere every loop bounds a disc on both sides; there each loop
//!    must have all the others on its left.
//!
//! Decisions compare against a rounding floor; a value inside it is
//! refused, never guessed. A boundary known to `ε L` (`L` the largest
//! coordinate magnitude involved) encloses an area known to `ε L` times its
//! length, and a volume to `ε L` times its area, so the floors are
//! `1e-13 · L · length · (1 + n)` and `1e-13 · L · area · (1 + n)` with `n`
//! the number of terms summed. They follow a solid's scale and grow with
//! its distance from the origin no faster than its coordinates' rounding;
//! the integrals are taken about a point near the solid to match.
//!
//! The measures themselves refuse a non-positive area on cones and
//! oblique cylinder faces; such a face that does measure once its sense is
//! flipped is reported under rule 1, any other face the measures cannot
//! integrate is refused ([`BrepCheckError::FaceNotMeasurable`]).
//!
//! Not detected: a closed-carrier face read as its complement when the
//! result still passes rules 3 and 4 — either because it is itself a valid
//! solid (the sphere bump of `block ∪ ball` flipped reads `block − ball`
//! exactly), or because the solid's volume outside the carrier exceeds the
//! carrier's volume outside the solid. Those shells are not embedded but
//! need a global self-intersection test; the Full checker reports them as
//! gaps, never as valid.

use kcore::tolerance::Tolerances;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::BrepCheckError;
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::measure::{
    FaceTerms, LoopShape, face_terms_about, loop_shapes, misplaced_spherical_loop, reference,
};

/// Relative rounding floor of the boundary integrals.
const FLOOR: f64 = 1.0e-13;

/// Relative slack on a closed carrier's area when summing its faces.
const COVER_SLACK: f64 = 1.0e-9;

/// Verify that every face sense agrees with its loops and every shell
/// encloses volume of the sign its role requires (see the module docs).
pub fn check_orientation(brep: &Brep, _tolerances: Tolerances) -> Result<(), BrepCheckError> {
    let about = reference(brep);
    let mut terms: Vec<FaceTerms> = Vec::with_capacity(brep.faces.len());
    let mut coordinates: Vec<f64> = Vec::with_capacity(brep.faces.len());
    let mut undecided = None;
    for index in 0..brep.faces.len() {
        let face = FaceIx(index);
        let extent = FaceExtent::of(brep, face);
        let measured = match face_terms_about(brep, index, about) {
            Ok(measured) => measured,
            Err(_) => {
                let refused = unmeasured(brep, face, about);
                // Loops that bound no region explain a face that does not
                // measure either way.
                if refused == BrepCheckError::FaceNotMeasurable(face) {
                    check_loop_roles(brep, face, &extent)?;
                }
                return Err(refused);
            }
        };
        let floor = extent.loops.iter().map(|&length| extent.floor(length));
        if !(measured.area.is_finite() && measured.area > floor.sum()) {
            return Err(BrepCheckError::FaceAreaNotPositive(face));
        }
        match check_loop_roles(brep, face, &extent) {
            // Another face may tell what is wrong here.
            Err(BrepCheckError::FaceNotMeasurable(_)) => undecided = undecided.or(Some(face)),
            other => other?,
        }
        terms.push(measured);
        coordinates.push(extent.coordinate);
    }
    if let Some(face) = undecided {
        return Err(BrepCheckError::FaceNotMeasurable(face));
    }
    check_folds(brep)?;
    check_coverage(brep, &terms)?;
    for (solid, record) in brep.solids.iter().enumerate() {
        let shells = core::iter::once(&record.outer).chain(&record.cavities);
        for (shell, faces) in shells.enumerate() {
            let sum = |value: fn(&FaceTerms) -> f64| -> f64 {
                let members = faces.faces.iter().filter_map(|face| terms.get(face.0));
                members.map(value).sum()
            };
            let (volume, area) = (sum(|t| t.volume), sum(|t| t.area));
            let coordinate = faces
                .faces
                .iter()
                .filter_map(|face| coordinates.get(face.0))
                .fold(0.0_f64, |acc, s| acc.max(*s));
            let floor = FLOOR * coordinate * area * (1.0 + faces.faces.len() as f64);
            let signed = if shell == 0 { volume } else { -volume };
            if !(signed.is_finite() && signed > floor) {
                return Err(BrepCheckError::ShellVolumeSign { solid, shell });
            }
        }
    }
    Ok(())
}

/// Rule 5: the loops of a face bound one connected region on their left.
/// (A single loop is settled by the face's area.)
fn check_loop_roles(brep: &Brep, face: FaceIx, extent: &FaceExtent) -> Result<(), BrepCheckError> {
    let Some(record) = brep.faces.get(face.0) else {
        return Ok(());
    };
    let surface = brep.surfaces.get(record.surface.0);
    if record.loops.len() < 2 {
        return Ok(());
    }
    let refused = |loop_index| BrepCheckError::LoopOrientation { face, loop_index };
    let undecided = BrepCheckError::FaceNotMeasurable(face);
    if matches!(surface, Some(BrepSurface::Sphere(_))) {
        return match misplaced_spherical_loop(brep, face.0).ok_or(undecided)? {
            Some(loop_index) => Err(refused(loop_index)),
            None => Ok(()),
        };
    }
    let shapes = loop_shapes(brep, face.0).ok_or(undecided)?;
    if let Some(BrepSurface::Spline(_)) = surface {
        let floor =
            |index: usize| extent.floor(extent.loops.get(index).copied().unwrap_or(f64::INFINITY));
        return super::freeform::wrong_loop(brep, face, &shapes, floor)
            .map_or(Ok(()), |index| Err(refused(index)));
    }
    let (mut turns, mut winding, mut outer) = ((0_i64, 0_i64), None, None);
    for (index, shape) in shapes.iter().enumerate() {
        let floor = extent.floor(extent.loops.get(index).copied().unwrap_or(f64::INFINITY));
        match *shape {
            LoopShape::Winding { axis, tube } => {
                turns = (turns.0 + axis, turns.1 + tube);
                winding = Some(index);
            }
            LoopShape::Closed { area } if area < -floor => {}
            LoopShape::Closed { area } if area > floor && outer.is_none() => outer = Some(index),
            LoopShape::Closed { .. } => return Err(refused(index)),
        }
    }
    let closed = surface.is_some_and(|surface| closed_area(brep, surface).is_some());
    match (winding, outer) {
        (Some(last), _) if turns != (0, 0) => Err(refused(last)),
        (Some(_), Some(outer)) => Err(refused(outer)),
        (None, None) if !closed => Err(refused(0)),
        _ => Ok(()),
    }
}

/// Why a face could not be measured: the measures refuse a non-positive
/// area on an open carrier of revolution, so a face that measures once its
/// sense is flipped has its sense contradicting its loops.
fn unmeasured(brep: &Brep, face: FaceIx, about: Vec3) -> BrepCheckError {
    let mut flipped = brep.clone();
    if let Some(record) = flipped.faces.get_mut(face.0) {
        record.sense = match record.sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
    }
    let closed = brep
        .faces
        .get(face.0)
        .and_then(|record| brep.surfaces.get(record.surface.0))
        .is_some_and(|surface| closed_area(brep, surface).is_some());
    match face_terms_about(&flipped, face.0, about) {
        Ok(terms) if !closed && terms.area > 0.0 => BrepCheckError::FaceAreaNotPositive(face),
        _ => BrepCheckError::FaceNotMeasurable(face),
    }
}

/// Parameter intervals of a curved edge's length estimate.
const LENGTH_STEPS: u32 = 8;

/// What the rounding of a face's boundary integrals is measured by.
struct FaceExtent {
    /// Largest world coordinate magnitude its points are computed from.
    coordinate: f64,
    /// Estimated length of each loop.
    loops: Vec<f64>,
    /// Number of edge uses.
    uses: usize,
}

impl FaceExtent {
    /// Rounding floor of the area inside a loop of the given length.
    fn floor(&self, length: f64) -> f64 {
        FLOOR * self.coordinate * length * (1.0 + self.uses as f64)
    }

    fn of(brep: &Brep, face: FaceIx) -> Self {
        let mut out = FaceExtent {
            coordinate: f64::MIN_POSITIVE,
            loops: Vec::new(),
            uses: 0,
        };
        let Some(record) = brep.faces.get(face.0) else {
            return out;
        };
        let mut coordinate = match brep.surfaces.get(record.surface.0) {
            Some(BrepSurface::Plane(s)) => s.frame().origin().norm(),
            Some(BrepSurface::Cylinder(s)) => s.frame().origin().norm() + s.radius(),
            Some(BrepSurface::Cone(s)) => s.frame().origin().norm() + s.radius(),
            Some(BrepSurface::Sphere(s)) => s.frame().origin().norm() + s.radius(),
            Some(BrepSurface::Torus(s)) => {
                s.frame().origin().norm() + s.major_radius() + s.minor_radius()
            }
            Some(BrepSurface::Spline(handle)) => brep
                .splines
                .surface(*handle)
                .map_or(f64::INFINITY, |s| 2.0 * s.reach()),
            None => f64::INFINITY,
        };
        for lp in &record.loops {
            let mut length = 0.0;
            for use_ in &lp.uses {
                out.uses += 1;
                let Some(edge) = brep.edges.get(use_.edge.0) else {
                    continue;
                };
                let Some(curve) = brep.curves.get(edge.curve.0) else {
                    continue;
                };
                let (range, steps) = match (edge.span, curve) {
                    (EdgeSpan::Bounded { range, .. }, BrepCurve::Line(_)) => (range, 1),
                    (EdgeSpan::Bounded { range, .. }, _) => (range, LENGTH_STEPS),
                    (EdgeSpan::Ring, _) => ((0.0, curve.period().unwrap_or(0.0)), LENGTH_STEPS),
                };
                coordinate = coordinate.max(match curve {
                    BrepCurve::Line(_) | BrepCurve::Intersection(_) => 0.0,
                    BrepCurve::Circle(c) => c.frame().origin().norm() + c.radius(),
                    BrepCurve::Ellipse(e) => e.frame().origin().norm() + e.major_radius(),
                    BrepCurve::Spline(handle) => brep
                        .splines
                        .curve(*handle)
                        .map_or(f64::INFINITY, |c| 2.0 * c.reach()),
                });
                let mut previous: Option<Point3> = None;
                for step in 0..=steps {
                    let part = f64::from(step) / f64::from(steps);
                    let point = brep.curve_point(edge.curve, range.0 + (range.1 - range.0) * part);
                    coordinate = coordinate.max(point.norm());
                    length += previous.map_or(0.0, |p| (point - p).norm());
                    previous = Some(point);
                }
            }
            out.loops.push(length);
        }
        out.coordinate = coordinate.max(f64::MIN_POSITIVE);
        out
    }
}

/// Whether two faces lie on the same carrier surface.
fn same_carrier(brep: &Brep, a: FaceIx, b: FaceIx) -> bool {
    let (Some(fa), Some(fb)) = (brep.faces.get(a.0), brep.faces.get(b.0)) else {
        return false;
    };
    fa.surface == fb.surface
        || brep
            .surfaces
            .get(fa.surface.0)
            .zip(brep.surfaces.get(fb.surface.0))
            .is_some_and(|(x, y)| x == y)
}

/// Rule 2: faces sharing an edge on one carrier must agree in sense.
fn check_folds(brep: &Brep) -> Result<(), BrepCheckError> {
    let mut users: Vec<Vec<FaceIx>> = vec![Vec::new(); brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        for use_ in face.loops.iter().flat_map(|l| &l.uses) {
            if let Some(slot) = users.get_mut(use_.edge.0) {
                slot.push(FaceIx(index));
            }
        }
    }
    for (edge, faces) in users.iter().enumerate() {
        let [a, b] = faces[..] else { continue };
        if !same_carrier(brep, a, b) {
            continue;
        }
        let sense = |face: FaceIx| brep.faces.get(face.0).map(|f| f.sense);
        if sense(a) != sense(b) {
            return Err(BrepCheckError::FoldedFaces(EdgeIx(edge)));
        }
    }
    Ok(())
}

/// Area of a closed carrier, `None` for an open one.
fn closed_area(brep: &Brep, surface: &BrepSurface) -> Option<f64> {
    use core::f64::consts::PI;
    match surface {
        BrepSurface::Sphere(s) => Some(4.0 * PI * s.radius() * s.radius()),
        BrepSurface::Spline(handle) => {
            crate::measure::freeform::whole_area(brep.splines.surface(*handle)?)
        }
        BrepSurface::Torus(s) => Some(4.0 * PI * PI * s.major_radius() * s.minor_radius()),
        _ => None,
    }
}

/// Rule 3: faces on one closed carrier that belong to one solid, or that
/// have one sense, are disjoint pieces of it and cover at most its area.
/// (Faces of different solids and opposite senses may coincide: two solids
/// touching along a sphere.)
fn check_coverage(brep: &Brep, terms: &[FaceTerms]) -> Result<(), BrepCheckError> {
    let mut solid_of = vec![usize::MAX; brep.faces.len()];
    for (solid, record) in brep.solids.iter().enumerate() {
        for face in core::iter::once(&record.outer)
            .chain(&record.cavities)
            .flat_map(|shell| &shell.faces)
        {
            if let Some(slot) = solid_of.get_mut(face.0) {
                *slot = solid;
            }
        }
    }
    // Group key: the carrier and either a solid or a sense; then the
    // carrier area, the covered area, and the last face added.
    type Group = ((BrepSurface, Result<usize, Sense>), f64, f64, FaceIx);
    let mut groups: Vec<Group> = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        let Some(surface) = brep.surfaces.get(face.surface.0) else {
            continue;
        };
        let Some(total) = closed_area(brep, surface) else {
            continue;
        };
        let area = terms.get(index).map_or(0.0, |t| t.area);
        for side in [Ok(solid_of[index]), Err(face.sense)] {
            let key = (*surface, side);
            match groups.iter_mut().find(|(known, ..)| *known == key) {
                Some(group) => {
                    group.2 += area;
                    group.3 = FaceIx(index);
                }
                None => groups.push((key, total, area, FaceIx(index))),
            }
        }
    }
    for (_, total, covered, last) in groups {
        // NaN compares false: an unmeasured sum is refused too.
        let within = covered <= total * (1.0 + COVER_SLACK);
        if !within {
            return Err(BrepCheckError::CarrierOvercovered(last));
        }
    }
    Ok(())
}
