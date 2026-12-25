//! Profiles carried along a helix: springs and threads.
//!
//! The profile lies in a half-plane through the axis and stays in one while
//! it turns and rises, so the solid meets every half-plane through the axis
//! in translates of the profile by whole turns. That decides everything: it
//! is embedded exactly when those translates are disjoint, which is a
//! certified distance between plane curves. The motion is a spline with a
//! certified deviation; both ends are the profile itself.

use core::f64::consts::TAU;

use kgeom::frame::Frame;
use kgeom::vec::Vec2;

use super::carry::placement;
use super::curved::{CurveProfile, loops, shifted_apart};
use super::path::{Stretch, Swept, extent, number, skin};
use super::skin::support;
use super::{BuildError, SkinError};
use crate::freeform::sweep_motion::Screw;
use crate::numeric::EPS_OFF;

/// Polynomial pieces of one face along the helix.
const PIECES: usize = 256;

/// Most turns.
const TURNS: f64 = 1000.0;

/// A helix about the `z` axis of a frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Helix {
    /// Rise per turn along the axis; it may be negative or zero.
    pub pitch: f64,
    /// Number of turns, positive, whole or not, at most 1000.
    pub turns: f64,
    /// Change of the distance from the axis per turn: zero for a
    /// cylindrical helix, another value for a conical one.
    pub growth: f64,
    /// Turn clockwise as seen from the tip of the axis.
    pub left: bool,
}

/// Sweep a profile along a helix about the `z` axis of `frame`.
///
/// The profile's `x` is the distance from the axis, along `frame.x()` at
/// the start, and must stay positive; its `y` is the height. The ends are
/// flat faces with the shape of the profile, in planes through the axis.
/// `tolerance` is the deviation aimed at, between `1e-12` and `1e-8`:
/// [`Swept::deviation`] is what was certified.
///
/// Refused: a profile that reaches the axis anywhere on the way
/// ([`BuildError::CrossesAxis`]) and turns that come closer to each other
/// than the guard band ([`SkinError::TurnsOverlap`]).
pub fn sweep_helix(
    frame: &Frame,
    profile: &CurveProfile,
    helix: Helix,
    tolerance: f64,
) -> Result<Swept, SkinError> {
    let refused = |reason| SkinError::Profile { section: 0, reason };
    let Helix {
        pitch,
        turns,
        growth,
        left,
    } = helix;
    if !(1e-12..=1e-8).contains(&tolerance) {
        return Err(SkinError::InvalidDimension("tolerance of a helix"));
    }
    if !(turns > 1e-6 && turns <= TURNS) {
        return Err(SkinError::InvalidDimension("turns of a helix"));
    }
    if !(pitch.is_finite() && growth.is_finite()) {
        return Err(SkinError::InvalidDimension("pitch of a helix"));
    }
    placement(frame).map_err(refused)?;
    // A right-handed turn leaves the half-plane `(x, z)` against `x × z`.
    let loops = loops(profile, !left).map_err(refused)?;
    let outer = &loops[0].parts;
    let nearest = -support(outer.iter(), Vec2::new(-1.0, 0.0)).hi();
    let clear = nearest.min(nearest + growth * turns) > EPS_OFF;
    if !clear {
        return Err(refused(BuildError::CrossesAxis));
    }
    // Whole turns apart, translates of the profile must not touch. Beyond
    // its own size a translate is clear.
    let extent = extent(&loops);
    let step = Vec2::new(growth, pitch);
    let mut count = 1;
    while f64::from(count) <= turns + 1e-9 {
        let shift = step * f64::from(count);
        if shift.x.abs() > 2.01 * extent[0] || shift.y.abs() > 2.01 * extent[1] {
            break;
        }
        if !shifted_apart(outer, shift) {
            return Err(SkinError::TurnsOverlap {
                turns: count as usize,
            });
        }
        count += 1;
    }
    let screw = Screw {
        origin: frame.origin(),
        axis: frame.z(),
        toward: frame.x(),
        angle: turns * TAU,
        rise: pitch / TAU,
        growth: growth / TAU,
        left,
    };
    let failed = |reason| SkinError::PathCurve { piece: 0, reason };
    let motions = screw.fit(extent, tolerance, PIECES).map_err(failed)?;
    let mut stretches: Vec<Stretch> = (motions.into_iter())
        .map(|motion| Stretch {
            motion,
            exact: None,
            piece: 0,
            part: None,
        })
        .collect();
    number(&mut stretches);
    let deviation = (stretches.iter())
        .map(|s| s.motion.deviation(extent))
        .fold(0.0, f64::max);
    // The gap between turns is several times what both sides may be off.
    let close = deviation < 0.25 * EPS_OFF;
    if !close {
        return Err(SkinError::Geometry("a helix fitted too coarsely"));
    }
    let solid = skin(&loops, &stretches, false, left, true)?;
    Ok(Swept { solid, deviation })
}
