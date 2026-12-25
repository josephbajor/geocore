//! Blends next to the largest size that fits.
//!
//! Every limit is tried at 1e-6 below it, at it, and 1e-6 and more beyond
//! it: a blend that is built must have the volume and area of the closed
//! form and an embedded boundary, and from the limit on, where a contact
//! line has reached the end of its face, it must be refused.

use core::f64::consts::PI;

use kgeom::frame::Frame;

use super::tests::{TOLERANCE, blends, frames, near, pick};
use super::{BlendError, EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx};
use crate::build::{block, cylinder};
use crate::embed::check_embedding;
use crate::measure::{area, volume};

/// Area of the spandrel between two perpendicular lines and a quarter circle
/// of radius one, and its centroid's distance from each line.
const SPANDREL: f64 = 1.0 - 0.25 * PI;
const SPANDREL_MID: f64 = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);

/// Section of a blend of size `s` in a right angle: its area, the distance
/// of its centroid from either face, the length of the blend curve and the
/// distance of that curve's centroid.
fn right_angle(blend: EdgeBlend) -> [f64; 4] {
    match blend {
        EdgeBlend::Chamfer { distance: s } => [0.5 * s * s, s / 3.0, s * 2.0_f64.sqrt(), 0.5 * s],
        EdgeBlend::Fillet { radius: s } => [
            SPANDREL * s * s,
            SPANDREL_MID * s,
            0.5 * PI * s,
            s * (1.0 - 2.0 / PI),
        ],
        other => panic!("no closed form for {other:?}"),
    }
}

/// Distance from the axis at which a ball's centre is put on it, a tenth of
/// the engine's resolution; the boundary moves by no more.
const SNAP: f64 = 1.0e-9;

/// A solid, the edges to blend, the size at which a contact line reaches the
/// end of its face, and the volume and area for a blend.
struct Limit {
    name: &'static str,
    solid: Brep,
    edges: Vec<EdgeIx>,
    at: f64,
    /// Whether the fillet of exactly the limit is proper: it closes over the
    /// axis in a sphere.
    closes: bool,
    right: Box<dyn Fn(EdgeBlend) -> [f64; 2]>,
}

fn limits(f: &Frame) -> Vec<Limit> {
    let up = |x: f64, y: f64, z: f64| f.with_origin(f.point_at(x, y, z));
    let circle = |solid: &Brep, z: f64, r: f64| {
        pick(solid, f, |p, curve| {
            near(p[2], z) && matches!(curve, BrepCurve::Circle(c) if near(c.radius(), r))
        })
    };
    let bar = block(f, [4.0, 1.0, 3.0]).unwrap();
    let top = pick(&bar, f, |p, _| near(p[2], 1.5) && near(p[0], 0.0));
    let straight = |edges: f64| {
        move |blend| {
            let [section, _, curve, _] = right_angle(blend);
            let s = match blend {
                EdgeBlend::Chamfer { distance: s } | EdgeBlend::Fillet { radius: s } => s,
                _ => unreachable!(),
            };
            [
                12.0 - edges * 4.0 * section,
                38.0 - edges * (4.0 * (2.0 * s - curve) + 2.0 * section),
            ]
        }
    };
    let rod = cylinder(f, 1.0, 3.0).unwrap();
    let foot = boolean(
        &cylinder(f, 2.5, 1.0).unwrap(),
        &cylinder(f, 1.0, 4.0).unwrap(),
        BoolOp::Unite,
    )
    .unwrap();
    let low = boolean(
        &cylinder(f, 4.0, 1.0).unwrap(),
        &cylinder(f, 1.0, 2.5).unwrap(),
        BoolOp::Unite,
    )
    .unwrap();
    let ring = boolean(
        &cylinder(f, 2.0, 3.0).unwrap(),
        &cylinder(&up(0.0, 0.0, -1.0), 1.0, 5.0).unwrap(),
        BoolOp::Subtract,
    )
    .unwrap();
    // A blend about the axis at radius `r`, on the side `way` of it.
    let round = |volume: f64, area: f64, r: f64, way: f64, adds: f64| {
        move |blend| {
            let [section, middle, curve, mid] = right_angle(blend);
            let s = match blend {
                EdgeBlend::Chamfer { distance: s } | EdgeBlend::Fillet { radius: s } => s,
                _ => unreachable!(),
            };
            let turn = |x: f64, at: f64| 2.0 * PI * x * at;
            [
                volume + adds * turn(section, r + way * middle),
                area - turn(s, r) - turn(s, r + 0.5 * way * s) + turn(curve, r + way * mid),
            ]
        }
    };
    let disc = |r: f64| PI * r * r;
    vec![
        Limit {
            name: "one edge of a bar",
            edges: top[..1].to_vec(),
            solid: bar.clone(),
            at: 1.0,
            closes: false,
            right: Box::new(straight(1.0)),
        },
        Limit {
            name: "both edges of a bar",
            edges: top,
            solid: bar,
            at: 0.5,
            closes: false,
            right: Box::new(straight(2.0)),
        },
        Limit {
            name: "end of a rod",
            edges: circle(&rod, 3.0, 1.0),
            solid: rod,
            at: 1.0,
            closes: true,
            right: Box::new(round(3.0 * PI, 8.0 * PI, 1.0, -1.0, -1.0)),
        },
        Limit {
            name: "shoulder",
            edges: circle(&foot, 1.0, 1.0),
            solid: foot,
            at: 1.5,
            closes: false,
            right: Box::new(round(
                disc(2.5) + 3.0 * PI,
                2.0 * disc(2.5) + 5.0 * PI + 6.0 * PI,
                1.0,
                1.0,
                1.0,
            )),
        },
        Limit {
            name: "neck",
            edges: circle(&low, 1.0, 1.0),
            solid: low,
            at: 1.5,
            closes: false,
            right: Box::new(round(
                disc(4.0) + 1.5 * PI,
                2.0 * disc(4.0) + 8.0 * PI + 3.0 * PI,
                1.0,
                1.0,
                1.0,
            )),
        },
        Limit {
            name: "mouth of a tube",
            edges: circle(&ring, 3.0, 1.0),
            solid: ring,
            at: 1.0,
            closes: false,
            right: Box::new(round(9.0 * PI, 6.0 * PI + 18.0 * PI, 1.0, 1.0, -1.0)),
        },
    ]
}

/// Try `blend` and compare it with `right`; whether it was built.
fn attempt(limit: &Limit, blend: EdgeBlend) -> bool {
    let name = limit.name;
    let made = match blend_edges(&limit.solid, &limit.edges, blend) {
        Ok(made) => made,
        // The blend does not fit, or the engine cannot tell.
        Err(
            BlendError::Interference { .. }
            | BlendError::Tool { .. }
            | BlendError::Boolean {
                error:
                    BooleanError::AmbiguousGeometry { .. }
                    | BooleanError::DegenerateSliver { .. }
                    | BooleanError::NonManifoldResult { .. },
                ..
            },
        ) => return false,
        Err(other) => panic!("{name} {blend:?}: {other:?}"),
    };
    check_embedding(&made, Default::default())
        .unwrap_or_else(|e| panic!("{name} {blend:?}: {e:?}"));
    let [v, a] = (limit.right)(blend);
    let (w, b) = (volume(&made).unwrap(), area(&made).unwrap());
    assert!(
        (w - v).abs() <= TOLERANCE * v + SNAP * a && (b - a).abs() <= TOLERANCE * a + SNAP * a,
        "{name} {blend:?}: volume {w} vs {v}, area {b} vs {a}"
    );
    true
}

#[test]
fn blends_next_to_the_largest_that_fits() {
    for frame in frames() {
        for limit in limits(&frame) {
            for below in [1.0e-2, 1.0e-4, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9] {
                let [chamfer, fillet] = blends(limit.at - below);
                let built = [attempt(&limit, chamfer), attempt(&limit, fillet)];
                // A chamfer is built down to the engine's resolution. A
                // fillet meets its faces at a vanishing angle, and one about
                // to close over the axis is a spindle torus.
                assert!(built[0] || below < 1.0e-6, "{} {chamfer:?}", limit.name);
                assert!(
                    built[1] || limit.closes || below < 1.0e-2,
                    "{} {fillet:?}",
                    limit.name
                );
            }
            for beyond in [0.0, 1.0e-10, 1.0e-8, 1.0e-7, 1.0e-6, 1.0e-4, 0.3] {
                let [chamfer, fillet] = blends(limit.at + beyond);
                // Within the resolution the size is the limit itself.
                let same = limit.closes && beyond < SNAP;
                assert!(!attempt(&limit, chamfer), "{} {chamfer:?}", limit.name);
                assert_eq!(attempt(&limit, fillet), same, "{} {fillet:?}", limit.name);
            }
        }
    }
}

/// A block rounded on every edge up to half its smallest side: the inner
/// block grown by a ball.
#[test]
fn a_block_rounded_up_to_half_its_width() {
    let frame = frames()[1];
    let solid = block(&frame, [3.0, 1.0, 2.0]).unwrap();
    let grown = |blend| {
        let EdgeBlend::Fillet { radius: r } = blend else {
            unreachable!()
        };
        let [a, b, c] = [3.0, 1.0, 2.0].map(|side| side - 2.0 * r);
        let (faces, edges) = (a * b + b * c + c * a, a + b + c);
        [
            a * b * c + 2.0 * r * faces + PI * r * r * edges + 4.0 / 3.0 * PI * r * r * r,
            2.0 * faces + 2.0 * PI * r * edges + 4.0 * PI * r * r,
        ]
    };
    let limit = Limit {
        name: "rounded block",
        edges: (0..12).map(EdgeIx).collect(),
        solid,
        at: 0.5,
        closes: false,
        right: Box::new(grown),
    };
    let fillet = |radius| attempt(&limit, EdgeBlend::Fillet { radius });
    assert!(fillet(0.49));
    for beyond in [0.0, 1.0e-6, 1.0e-2] {
        assert!(!fillet(0.5 + beyond), "{beyond}");
    }
}
