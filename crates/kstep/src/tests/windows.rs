//! Corpus shapes whose periodic faces have windows no straight seam avoids:
//! staggered slots around a tube, pockets across the outer equator of a
//! torus, of an elbow, and around the whole ring.

use core::f64::consts::PI;

use kgeom::frame::Frame;
use kmodel::boolean::BoolOp;
use kmodel::brep::Brep;
use kmodel::build::{RevolveSweep, revolve_profile, torus};

use super::corpus::{Built, op, polygon, revolve, solid, y_axis};

/// The sector `ρ ∈ r, h ∈ h` about frame `y`, from angle `from` through
/// `turn`.
fn sector(f: &Frame, s: f64, r: [f64; 2], h: [f64; 2], from: f64, turn: f64) -> Built {
    let (sin, cos) = kcore::math::sincos(from);
    // Right-handed about y: x turns toward −z.
    let x = f.x() * cos - f.z() * sin;
    let turned = Frame::new(f.origin(), x.cross(f.y()), x).map_err(|e| format!("frame: {e:?}"))?;
    let p = polygon(&[(r[0], h[0]), (r[1], h[0]), (r[1], h[1]), (r[0], h[1])], s);
    revolve_profile(&turned, &solid(p), y_axis(), RevolveSweep::Angle(turn))
        .map_err(|e| format!("sector: {e:?}"))
}

fn cut(b: &Brep, tool: Built) -> Built {
    op(b, &tool?, BoolOp::Subtract)
}

/// A torus about frame `y`: major radius 1.5, minor 0.4.
fn ring(f: &Frame, s: f64) -> Built {
    let about = Frame::new(f.origin(), f.y(), f.x()).map_err(|e| format!("frame: {e:?}"))?;
    torus(&about, 1.5 * s, 0.4 * s).map_err(|e| format!("torus: {e:?}"))
}

/// A tube with three slots through its wall, each a little more than a
/// third of a turn, at three heights: every ruling meets one.
pub fn staggered_slots(f: &Frame, s: f64) -> Built {
    let p = polygon(&[(0.7, 0.0), (1.0, 0.0), (1.0, 2.0), (0.7, 2.0)], s);
    let mut b = revolve(f, &solid(p), RevolveSweep::Full)?;
    for k in 0..3 {
        let k = f64::from(k);
        let h = [0.3 + 0.5 * k, 0.6 + 0.5 * k];
        b = cut(&b, sector(f, s, [0.4, 1.4], h, 0.3 + 2.0 * k, 2.4))?;
    }
    Ok(b)
}

/// One pocket across the outer equator of a torus.
pub fn torus_pocket(f: &Frame, s: f64) -> Built {
    cut(
        &ring(f, s)?,
        sector(f, s, [1.6, 2.4], [-0.15, 0.2], 0.4, 1.1),
    )
}

/// Three pockets across the outer equator and two long ones above and
/// below it: every meridian meets one.
pub fn torus_pockets(f: &Frame, s: f64) -> Built {
    let mut b = ring(f, s)?;
    for k in 0..3 {
        let from = 0.2 + 2.0 * f64::from(k);
        b = cut(&b, sector(f, s, [1.7, 2.4], [-0.1, 0.1], from, 0.9))?;
    }
    b = cut(&b, sector(f, s, [1.3, 1.6], [0.25, 0.9], 0.1, 3.3))?;
    cut(&b, sector(f, s, [1.3, 1.6], [-0.9, -0.25], 3.2, 3.3))
}

/// A round bar bent through `1.2 π` with two pockets across the outside of
/// the bend.
pub fn bend_pockets(f: &Frame, s: f64) -> Built {
    let p = super::corpus::circle((1.5 * s, 0.0), 0.4 * s);
    let bend = revolve(f, &solid(p), RevolveSweep::Angle(1.2 * PI))?;
    let b = cut(&bend, sector(f, s, [1.6, 2.4], [-0.15, 0.2], 0.4, 0.8))?;
    cut(&b, sector(f, s, [1.7, 2.4], [-0.1, 0.05], 1.9, 1.0))
}

/// A pocket with one side along the outer equator of a torus.
pub fn torus_pocket_on_equator(f: &Frame, s: f64) -> Built {
    cut(&ring(f, s)?, sector(f, s, [1.6, 2.4], [0.0, 0.2], 0.4, 1.1))
}

/// The same on a bent bar.
pub fn bend_pocket_on_equator(f: &Frame, s: f64) -> Built {
    let p = super::corpus::circle((1.5 * s, 0.0), 0.4 * s);
    let bend = revolve(f, &solid(p), RevolveSweep::Angle(1.2 * PI))?;
    cut(&bend, sector(f, s, [1.6, 2.4], [0.0, 0.2], 0.4, 0.8))
}
