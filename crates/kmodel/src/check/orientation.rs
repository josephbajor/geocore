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
//!    On a sphere every loop bounds a disc on both sides and the rule says
//!    nothing.
//!
//! Decisions compare against a rounding floor `1e-13 · L^k · (1 + n)`
//! (`L` the largest coordinate magnitude involved, `k` the dimension, `n`
//! the number of terms summed); a value inside the floor is refused, never
//! guessed. The measures themselves refuse a non-positive area on cones and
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
use kgeom::vec::Point3;
use ktopo::entity::Sense;

use super::{BrepCheckError, eval_curve};
use crate::brep::{Brep, BrepCurve, BrepShell, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::measure::{FaceTerms, LoopShape, face_terms, loop_shapes};

/// Relative rounding floor of the boundary integrals.
const FLOOR: f64 = 1.0e-13;

/// Relative slack on a closed carrier's area when summing its faces.
const COVER_SLACK: f64 = 1.0e-9;

/// Verify that every face sense agrees with its loops and every shell
/// encloses volume of the sign its role requires (see the module docs).
pub fn check_orientation(brep: &Brep, _tolerances: Tolerances) -> Result<(), BrepCheckError> {
    let mut terms: Vec<FaceTerms> = Vec::with_capacity(brep.faces.len());
    let mut scales: Vec<f64> = Vec::with_capacity(brep.faces.len());
    for index in 0..brep.faces.len() {
        let face = FaceIx(index);
        let measured = face_terms(brep, index).map_err(|_| unmeasured(brep, face))?;
        let (scale, uses) = face_scale(brep, face);
        let floor = FLOOR * scale * scale * (1.0 + uses as f64);
        if !(measured.area.is_finite() && measured.area > floor) {
            return Err(BrepCheckError::FaceAreaNotPositive(face));
        }
        check_loop_roles(brep, face, floor)?;
        terms.push(measured);
        scales.push(scale);
    }
    check_folds(brep)?;
    check_coverage(brep, &terms)?;
    for (solid, record) in brep.solids.iter().enumerate() {
        let shells = core::iter::once(&record.outer).chain(&record.cavities);
        for (shell, faces) in shells.enumerate() {
            let volume = shell_sum(faces, &terms);
            let scale = faces
                .faces
                .iter()
                .filter_map(|face| scales.get(face.0))
                .fold(0.0_f64, |acc, s| acc.max(*s));
            let floor = FLOOR * scale * scale * scale * (1.0 + faces.faces.len() as f64);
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
fn check_loop_roles(brep: &Brep, face: FaceIx, floor: f64) -> Result<(), BrepCheckError> {
    let Some(record) = brep.faces.get(face.0) else {
        return Ok(());
    };
    let surface = brep.surfaces.get(record.surface.0);
    if record.loops.len() < 2 || matches!(surface, Some(BrepSurface::Sphere(_))) {
        return Ok(());
    }
    let shapes = loop_shapes(brep, face.0).ok_or(BrepCheckError::FaceNotMeasurable(face))?;
    let refused = |loop_index| BrepCheckError::LoopOrientation { face, loop_index };
    let (mut turns, mut winding, mut outer) = ((0_i64, 0_i64), None, None);
    for (index, shape) in shapes.iter().enumerate() {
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
    let closed = surface.is_some_and(|surface| closed_area(surface).is_some());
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
fn unmeasured(brep: &Brep, face: FaceIx) -> BrepCheckError {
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
        .is_some_and(|surface| closed_area(surface).is_some());
    match face_terms(&flipped, face.0) {
        Ok(terms) if !closed && terms.area > 0.0 => BrepCheckError::FaceAreaNotPositive(face),
        _ => BrepCheckError::FaceNotMeasurable(face),
    }
}

fn shell_sum(shell: &BrepShell, terms: &[FaceTerms]) -> f64 {
    shell
        .faces
        .iter()
        .filter_map(|face| terms.get(face.0))
        .map(|t| t.volume)
        .sum()
}

/// Largest world coordinate magnitude of a face's carrier and boundary, and
/// its number of edge uses.
fn face_scale(brep: &Brep, face: FaceIx) -> (f64, usize) {
    let Some(record) = brep.faces.get(face.0) else {
        return (1.0, 0);
    };
    let norm = |p: Point3| p.norm();
    let mut scale = match brep.surfaces.get(record.surface.0) {
        Some(BrepSurface::Plane(s)) => norm(s.frame().origin()),
        Some(BrepSurface::Cylinder(s)) => norm(s.frame().origin()) + s.radius(),
        Some(BrepSurface::Cone(s)) => norm(s.frame().origin()) + s.radius(),
        Some(BrepSurface::Sphere(s)) => norm(s.frame().origin()) + s.radius(),
        Some(BrepSurface::Torus(s)) => {
            norm(s.frame().origin()) + s.major_radius() + s.minor_radius()
        }
        None => 1.0,
    };
    let mut uses = 0;
    for use_ in record.loops.iter().flat_map(|l| &l.uses) {
        uses += 1;
        let Some(edge) = brep.edges.get(use_.edge.0) else {
            continue;
        };
        let Some(curve) = brep.curves.get(edge.curve.0) else {
            continue;
        };
        let reach = match (curve, edge.span) {
            (BrepCurve::Line(_), EdgeSpan::Bounded { range, .. }) => {
                norm(eval_curve(curve, range.0)).max(norm(eval_curve(curve, range.1)))
            }
            (BrepCurve::Line(line), EdgeSpan::Ring) => norm(line.origin()),
            (BrepCurve::Circle(c), _) => norm(c.frame().origin()) + c.radius(),
            (BrepCurve::Ellipse(e), _) => norm(e.frame().origin()) + e.major_radius(),
            (BrepCurve::Intersection(c), span) => {
                let range = match (span, c.period()) {
                    (EdgeSpan::Bounded { range, .. }, _) => range,
                    (EdgeSpan::Ring, period) => (0.0, period.unwrap_or(0.0)),
                };
                crate::ssi::metric::extent(&c.prepare(), range).unwrap_or(f64::INFINITY)
            }
        };
        scale = scale.max(reach);
    }
    (
        if scale.is_finite() {
            scale.max(f64::MIN_POSITIVE)
        } else {
            f64::INFINITY
        },
        uses,
    )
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
fn closed_area(surface: &BrepSurface) -> Option<f64> {
    use core::f64::consts::PI;
    match surface {
        BrepSurface::Sphere(s) => Some(4.0 * PI * s.radius() * s.radius()),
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
        let Some(total) = closed_area(surface) else {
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
