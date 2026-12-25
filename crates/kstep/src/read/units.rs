//! Representation-context units: the length unit (SI metre with prefix, or a
//! `CONVERSION_BASED_UNIT` such as inch, chained through
//! `*_MEASURE_WITH_UNIT`) and the length uncertainty, both in metres, and the
//! plane-angle unit (SI radian with prefix, or a conversion-based unit such as
//! the degree) in radians.
//!
//! The only angle-valued parameter of the supported subset is the
//! `semi_angle` of `CONICAL_SURFACE` (trim parameters of `TRIMMED_CURVE` are
//! not used; edge extents come from vertices). A context that assigns no
//! plane-angle unit is read in radians.

use super::model::{Model, Rec, number};
use crate::error::{At, StepReadError};
use crate::part21::Body;

/// Bound on `CONVERSION_BASED_UNIT` chains.
const MAX_CONVERSIONS: usize = 8;

/// Length scale and uncertainty of a representation context.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Units {
    /// Metres per file length unit.
    pub length: f64,
    /// Stated length uncertainty in metres.
    pub uncertainty: Option<f64>,
    /// Radians per file plane-angle unit; `None` when the context's
    /// plane-angle unit cannot be interpreted (refused only where an angle is
    /// read).
    pub angle: Option<f64>,
}

impl Units {
    pub const METRE: Units = Units {
        length: 1.0,
        uncertainty: None,
        angle: Some(1.0),
    };
}

fn units_error(at: At, reason: &'static str) -> StepReadError {
    StepReadError::Units { at, reason }
}

fn si_prefix(prefix: Option<&str>) -> Option<f64> {
    Some(match prefix? {
        "EXA" => 1e18,
        "PETA" => 1e15,
        "TERA" => 1e12,
        "GIGA" => 1e9,
        "MEGA" => 1e6,
        "KILO" => 1e3,
        "HECTO" => 1e2,
        "DECA" => 1e1,
        "DECI" => 1e-1,
        "CENTI" => 1e-2,
        "MILLI" => 1e-3,
        "MICRO" => 1e-6,
        "NANO" => 1e-9,
        "PICO" => 1e-12,
        "FEMTO" => 1e-15,
        "ATTO" => 1e-18,
        _ => return None,
    })
}

/// Units of the context instance `ctx`.
pub(crate) fn context_units(m: &Model<'_>, ctx: u64, from: At) -> Result<Units, StepReadError> {
    let inst = m.inst(ctx, from)?;
    let at = m.at(ctx);
    let assigned = inst
        .part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        .ok_or(units_error(at, "context assigns no units"))?;
    let assigned = Rec { at, rec: assigned };
    assigned.arity(1)?;
    let mut length = None;
    let mut angle = None;
    for u in assigned.refs(0)? {
        if let Some(scale) = length_scale(m, u, at, 0)? {
            if length.is_some_and(|l| l != scale) {
                return Err(units_error(at, "context assigns several length units"));
            }
            length = Some(scale);
        } else {
            match angle_scale(m, u, at, 0) {
                Ok(None) => {}
                Ok(Some(scale)) => {
                    angle = Some(match angle {
                        Some(Some(a)) if a != scale => None,
                        Some(None) => None,
                        _ => Some(scale),
                    });
                }
                Err(_) => angle = Some(None),
            }
        }
    }
    let length = length.ok_or(units_error(at, "context has no length unit"))?;
    let mut uncertainty: Option<f64> = None;
    if let Some(part) = inst.part("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
        let part = Rec { at, rec: part };
        part.arity(1)?;
        for u in part.refs(0)? {
            let rec = m.simple(u, at)?;
            if rec.name() != "UNCERTAINTY_MEASURE_WITH_UNIT" {
                continue;
            }
            rec.arity(4)?;
            let value = rec.real(0)?;
            let Some(scale) = length_scale(m, rec.reference(1)?, rec.at, 0)? else {
                continue;
            };
            let v = value * scale;
            if !(v.is_finite() && v > 0.0) {
                return Err(units_error(rec.at, "uncertainty is not positive"));
            }
            uncertainty = Some(uncertainty.map_or(v, |u| u.min(v)));
        }
    }
    Ok(Units {
        length,
        uncertainty,
        angle: angle.unwrap_or(Some(1.0)),
    })
}

/// Radians per unit for a plane-angle unit instance; `None` for other units.
fn angle_scale(
    m: &Model<'_>,
    id: u64,
    from: At,
    depth: usize,
) -> Result<Option<f64>, StepReadError> {
    let at = m.at(id);
    if depth > MAX_CONVERSIONS {
        return Err(StepReadError::CyclicReference { at });
    }
    let inst = m.inst(id, from)?;
    if inst.part("PLANE_ANGLE_UNIT").is_none() {
        return Ok(None);
    }
    if let Some(si) = inst.part("SI_UNIT") {
        let si = Rec { at, rec: si };
        si.arity(2)?;
        if si.enumeration(1)? != Some("RADIAN") {
            return Err(units_error(at, "SI plane-angle unit is not the radian"));
        }
        return match si.enumeration(0)? {
            None => Ok(Some(1.0)),
            p => si_prefix(p)
                .map(Some)
                .ok_or(units_error(at, "unknown SI prefix")),
        };
    }
    if let Some(cb) = inst.part("CONVERSION_BASED_UNIT") {
        let cb = Rec { at, rec: cb };
        cb.arity(2)?;
        let (value, unit) = measure_with_unit(m, cb.reference(1)?, at)?;
        let inner = angle_scale(m, unit, at, depth + 1)?
            .ok_or(units_error(at, "conversion factor is not a plane angle"))?;
        let scale = value * inner;
        if !(scale.is_finite() && scale > 0.0) {
            return Err(units_error(at, "conversion factor is not positive"));
        }
        return Ok(Some(scale));
    }
    Err(StepReadError::Unsupported {
        at,
        entity: inst.type_name(),
    })
}

/// Metres per unit for a length unit instance; `None` for other units.
fn length_scale(
    m: &Model<'_>,
    id: u64,
    from: At,
    depth: usize,
) -> Result<Option<f64>, StepReadError> {
    let at = m.at(id);
    if depth > MAX_CONVERSIONS {
        return Err(StepReadError::CyclicReference { at });
    }
    let inst = m.inst(id, from)?;
    if inst.part("LENGTH_UNIT").is_none() {
        return Ok(None);
    }
    if let Some(si) = inst.part("SI_UNIT") {
        let si = Rec { at, rec: si };
        si.arity(2)?;
        if si.enumeration(1)? != Some("METRE") {
            return Err(units_error(at, "SI length unit is not the metre"));
        }
        let prefix = si.enumeration(0)?;
        return match prefix {
            None => Ok(Some(1.0)),
            p => si_prefix(p)
                .map(Some)
                .ok_or(units_error(at, "unknown SI prefix")),
        };
    }
    if let Some(cb) = inst.part("CONVERSION_BASED_UNIT") {
        let cb = Rec { at, rec: cb };
        cb.arity(2)?;
        let (value, unit) = measure_with_unit(m, cb.reference(1)?, at)?;
        let inner = length_scale(m, unit, at, depth + 1)?
            .ok_or(units_error(at, "conversion factor is not a length"))?;
        let scale = value * inner;
        if !(scale.is_finite() && scale > 0.0) {
            return Err(units_error(at, "conversion factor is not positive"));
        }
        return Ok(Some(scale));
    }
    Err(StepReadError::Unsupported {
        at,
        entity: inst.type_name(),
    })
}

/// `(value, unit)` of a `MEASURE_WITH_UNIT` (simple subtype or complex).
fn measure_with_unit(m: &Model<'_>, id: u64, from: At) -> Result<(f64, u64), StepReadError> {
    let inst = m.inst(id, from)?;
    let at = m.at(id);
    let rec = inst
        .records()
        .iter()
        .find(|r| {
            (r.name == "MEASURE_WITH_UNIT" || r.name.ends_with("_MEASURE_WITH_UNIT"))
                && r.params.len() == 2
        })
        .ok_or(units_error(
            at,
            "conversion factor is not a measure with unit",
        ))?;
    let rec = Rec { at, rec };
    let value = rec
        .get(0)
        .ok()
        .and_then(number)
        .ok_or(units_error(at, "measure value is not a number"))?;
    Ok((value, rec.reference(1)?))
}

/// Units shared by every context in the file, if there is any context.
pub(crate) fn file_units(m: &Model<'_>) -> Result<Option<Units>, StepReadError> {
    let mut found: Option<Units> = None;
    for (&id, inst) in &m.ex.data {
        let Body::Complex(_) = inst.body else {
            continue;
        };
        if inst.part("GLOBAL_UNIT_ASSIGNED_CONTEXT").is_none() {
            continue;
        }
        let u = context_units(m, id, m.at(id))?;
        if found.is_some_and(|f| f != u) {
            return Err(units_error(
                m.at(id),
                "solid outside any representation and contexts disagree",
            ));
        }
        found = Some(u);
    }
    Ok(found)
}
