//! Evidence for sewing. Solids whose measures are proven elsewhere (against
//! OpenCascade or closed forms) are taken apart into faces that share
//! nothing, damaged within the tolerance, and must come back with the same
//! measures ([`corpora`]); what cannot close is refused by name and place
//! ([`refusals`]).

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::*;
use crate::brep::{Brep, SplineTable};
use crate::check::check_brep;
use crate::measure::mass_properties;
use crate::transform::{Transform, transform};

mod corpora;
mod mangle;
mod refusals;
mod speed;
mod splines;

use mangle::{Damage, Rng, mangle};

const TOL: f64 = 1e-8;

/// [`super::sew`] for faces without splines.
fn sew(faces: &[SewFace], tolerance: f64) -> Result<Sewn, SewError> {
    super::sew(faces, &SplineTable::default(), tolerance)
}

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The world placement and a tilted one.
fn placements() -> [Transform; 2] {
    let tilted = Frame::new(v3(3.0, -1.2, 2.5), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0)).unwrap();
    [Frame::world(), tilted].map(|f| Transform::placement(&f).unwrap())
}

/// `sewn` is the solid `original`: equal volume, area, centroid and number
/// of faces, solids and cavities.
fn same_solid(original: &Brep, sewn: &Brep) -> Result<(), String> {
    check_brep(sewn, Tolerances::default()).map_err(|e| e.to_string())?;
    let (a, b) = (
        mass_properties(original).map_err(|e| format!("{e:?}"))?,
        mass_properties(sewn).map_err(|e| format!("{e:?}"))?,
    );
    let size = original
        .vertices
        .iter()
        .map(|v| v.point.norm())
        .fold(1.0, f64::max);
    let off = [
        (a.volume - b.volume).abs() / a.volume,
        (a.area - b.area).abs() / a.area,
        a.centroid.dist(b.centroid) / size,
    ];
    if off.iter().any(|x| x.is_nan() || *x > 1e-10) {
        return Err(format!("measures off by {off:?}"));
    }
    let shape = |b: &Brep| {
        let mut cavities: Vec<usize> = b.solids.iter().map(|s| s.cavities.len()).collect();
        cavities.sort_unstable();
        (b.faces.len(), cavities)
    };
    if shape(original) != shape(sewn) {
        return Err(format!("{:?} became {:?}", shape(original), shape(sewn)));
    }
    Ok(())
}

/// Take apart, damage, sew and compare.
fn round_trip(original: &Brep, seed: u64) -> Result<Sewn, String> {
    let mut rng = Rng::new(seed);
    let damaged = mangle(original, &mut rng, &Damage::within(TOL));
    let sewn = super::sew(&damaged.faces, &damaged.splines, TOL).map_err(|e| e.to_string())?;
    same_solid(original, &sewn.brep)?;
    if sewn.flipped != damaged.flipped {
        return Err(format!(
            "turned {:?}, not {:?}",
            sewn.flipped, damaged.flipped
        ));
    }
    for (i, f) in sewn.faces.iter().enumerate() {
        let own = &sewn.brep.surfaces[sewn.brep.faces[f.0].surface.0];
        if core::mem::discriminant(own) != core::mem::discriminant(&damaged.faces[i].surface) {
            return Err(format!("face {i} mapped to another surface"));
        }
    }
    Ok(sewn)
}
