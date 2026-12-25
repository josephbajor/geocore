//! Blend oracles: closed forms from the blend's cross-section.
//!
//! In the plane across an edge the blend removes (or adds) the region
//! between the corner `E` and the blend curve. Its area and centroid are
//! written here by hand: a triangle for a chamfer; for a fillet the kite
//! `E, T₁, C, T₂` less the circular sector about the centre `C`. Swept
//! along a straight edge the region moves its area times the edge length;
//! swept about an axis it moves `θ · area · ρ̄` (Pappus). The same goes for
//! the surface: the two strips `E T₁`, `E T₂` are replaced by the blend
//! curve.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

use super::{BlendDomain, BlendError, EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx, EdgeSpan};
use crate::build::{Profile, ProfileSegment, block, cone, cylinder, extrude_profile, sphere};
use crate::check::check_brep;
use crate::measure::{area, volume};

const TOLERANCE: f64 = 1.0e-10;

fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(0.3, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap(),
    ]
}

/// The blend's cross-section in coordinates where the corner is `corner`
/// and the faces leave along the unit directions `leave`.
struct Section {
    area: f64,
    /// Centroid of the region.
    centroid: [f64; 2],
    /// Length of each strip `E Tᵢ` and of the blend curve.
    strip: f64,
    curve: f64,
    /// Mid points of the two strips and centroid of the blend curve.
    strip_mid: [[f64; 2]; 2],
    curve_mid: [f64; 2],
}

fn section(corner: [f64; 2], leave: [[f64; 2]; 2], blend: EdgeBlend) -> Section {
    let unit = |v: [f64; 2]| {
        let n = (v[0] * v[0] + v[1] * v[1]).sqrt();
        [v[0] / n, v[1] / n]
    };
    let leave = [unit(leave[0]), unit(leave[1])];
    let cos = leave[0][0] * leave[1][0] + leave[0][1] * leave[1][1];
    let sin = (leave[0][0] * leave[1][1] - leave[0][1] * leave[1][0]).abs();
    let along = |v: [f64; 2], t: f64| [corner[0] + v[0] * t, corner[1] + v[1] * t];
    let mid = |a: [f64; 2], b: [f64; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
    match blend {
        EdgeBlend::Chamfer { distance } => {
            let (t1, t2) = (along(leave[0], distance), along(leave[1], distance));
            Section {
                area: 0.5 * distance * distance * sin,
                centroid: [
                    (corner[0] + t1[0] + t2[0]) / 3.0,
                    (corner[1] + t1[1] + t2[1]) / 3.0,
                ],
                strip: distance,
                curve: ((t1[0] - t2[0]).powi(2) + (t1[1] - t2[1]).powi(2)).sqrt(),
                strip_mid: [mid(corner, t1), mid(corner, t2)],
                curve_mid: mid(t1, t2),
            }
        }
        EdgeBlend::Fillet { radius } => {
            // Half the angle between the faces, from its cosine.
            let tan_half = ((1.0 - cos) / (1.0 + cos)).sqrt();
            let reach = radius / tan_half;
            let (t1, t2) = (along(leave[0], reach), along(leave[1], reach));
            // The centre is on the bisector, `r / sin(θ/2)` from the corner.
            let bisector = unit([leave[0][0] + leave[1][0], leave[0][1] + leave[1][1]]);
            let sin_half = (0.5 * (1.0 - cos)).sqrt();
            let center = along(bisector, radius / sin_half);
            // Sector of half-angle `φ = (π − θ)/2` about the centre, opening
            // toward the corner; `sin φ = cos(θ/2)`.
            let cos_half = (0.5 * (1.0 + cos)).sqrt();
            let phi = 0.5 * PI - kcore::math::atan2(sin_half, cos_half);
            let toward = |distance: f64| {
                [
                    center[0] - bisector[0] * distance,
                    center[1] - bisector[1] * distance,
                ]
            };
            let kite_area = reach * radius;
            let kite = [
                (2.0 * corner[0] + 2.0 * center[0] + t1[0] + t2[0]) / 6.0,
                (2.0 * corner[1] + 2.0 * center[1] + t1[1] + t2[1]) / 6.0,
            ];
            let sector_area = radius * radius * phi;
            let sector = toward(2.0 * radius * cos_half / (3.0 * phi));
            let area = kite_area - sector_area;
            Section {
                area,
                centroid: [
                    (kite_area * kite[0] - sector_area * sector[0]) / area,
                    (kite_area * kite[1] - sector_area * sector[1]) / area,
                ],
                strip: reach,
                curve: 2.0 * radius * phi,
                strip_mid: [mid(corner, t1), mid(corner, t2)],
                curve_mid: toward(radius * cos_half / phi),
            }
        }
    }
}

/// Edges whose representative point (mid point of a bounded edge, centre of
/// a ring) in `frame` coordinates satisfies `wanted`.
fn pick(brep: &Brep, frame: &Frame, wanted: impl Fn([f64; 3], &BrepCurve) -> bool) -> Vec<EdgeIx> {
    let mut found = Vec::new();
    for (index, edge) in brep.edges.iter().enumerate() {
        let curve = &brep.curves[edge.curve.0];
        let point = match (curve, edge.span) {
            (BrepCurve::Circle(circle), EdgeSpan::Ring) => circle.frame().origin(),
            (BrepCurve::Ellipse(ellipse), EdgeSpan::Ring) => ellipse.frame().origin(),
            (BrepCurve::Line(line), EdgeSpan::Bounded { range, .. }) => {
                line.eval(0.5 * (range.0 + range.1))
            }
            (BrepCurve::Circle(circle), EdgeSpan::Bounded { range, .. }) => {
                circle.eval(0.5 * (range.0 + range.1))
            }
            (BrepCurve::Ellipse(ellipse), EdgeSpan::Bounded { range, .. }) => {
                ellipse.eval(0.5 * (range.0 + range.1))
            }
            (BrepCurve::Line(_), EdgeSpan::Ring) => continue,
        };
        let local = frame.to_local(point);
        if wanted([local.x, local.y, local.z], curve) {
            found.push(EdgeIx(index));
        }
    }
    found
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1.0e-9
}

fn blends(size: f64) -> [EdgeBlend; 2] {
    [
        EdgeBlend::Chamfer { distance: size },
        EdgeBlend::Fillet { radius: size },
    ]
}

/// Assert a valid solid with the expected volume, area and face count.
fn expect(name: &str, result: &Brep, volume_: f64, area_: f64, faces: usize) {
    check_brep(result, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_eq!(result.solids.len(), 1, "{name}");
    assert_eq!(result.faces.len(), faces, "{name}: faces");
    let (v, a) = (volume(result).unwrap(), area(result).unwrap());
    assert!(
        (v - volume_).abs() <= TOLERANCE * volume_,
        "{name}: volume {v} vs {volume_}"
    );
    assert!(
        (a - area_).abs() <= TOLERANCE * area_,
        "{name}: area {a} vs {area_}"
    );
}

#[test]
fn one_edge_of_a_block() {
    let (dx, dy, dz) = (4.0, 3.0, 2.0);
    for frame in frames() {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        // The upright edge at +x +y, and the long edge at +y +z.
        let upright = pick(&solid, &frame, |p, _| near(p[0], 2.0) && near(p[1], 1.5));
        let long = pick(&solid, &frame, |p, _| near(p[1], 1.5) && near(p[2], 1.0));
        for (edges, length) in [(&upright, dz), (&long, dx)] {
            assert_eq!(edges.len(), 1);
            for size in [0.25, 0.9] {
                for blend in blends(size) {
                    let s = section([0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]], blend);
                    let result = blend_edges(&solid, edges, blend).unwrap();
                    expect(
                        &format!("{blend:?} over {length}"),
                        &result,
                        dx * dy * dz - s.area * length,
                        2.0 * (dx * dy + dy * dz + dz * dx) - 2.0 * s.strip * length
                            + s.curve * length
                            - 2.0 * s.area,
                        7,
                    );
                }
            }
        }
    }
}

#[test]
fn the_four_upright_edges_round_a_block() {
    let (dx, dy, dz, r) = (4.0, 3.0, 2.0, 0.6);
    for frame in frames() {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        let upright = pick(&solid, &frame, |p, _| {
            near(p[0].abs(), 2.0) && near(p[1].abs(), 1.5)
        });
        assert_eq!(upright.len(), 4);
        let result = blend_edges(&solid, &upright, EdgeBlend::Fillet { radius: r }).unwrap();
        let cap = dx * dy - (4.0 - PI) * r * r;
        let around = 2.0 * (dx + dy) - 8.0 * r + 2.0 * PI * r;
        expect("rounded", &result, cap * dz, 2.0 * cap + around * dz, 10);
    }
}

/// Chamfers of edges that meet at a corner mitre: the three chamfer planes
/// meet in a point.
#[test]
fn every_edge_of_a_cube_chamfered() {
    let (s, d) = (2.0, 0.3);
    for frame in frames() {
        let solid = block(&frame, [s, s, s]).unwrap();
        let all: Vec<EdgeIx> = (0..solid.edges.len()).map(EdgeIx).collect();
        assert_eq!(all.len(), 12);
        let result = blend_edges(&solid, &all, EdgeBlend::Chamfer { distance: d }).unwrap();
        // Twelve prisms less what they share at the eight corners.
        expect(
            "chamfered cube",
            &result,
            s * s * s - 6.0 * s * d * d + 6.0 * d * d * d,
            6.0 * (s - 2.0 * d).powi(2) + 12.0 * 2.0_f64.sqrt() * d * (s - 1.5 * d),
            18,
        );
    }
}

/// Faces of revolution about the edge's axis: rims of a cylinder, of a
/// frustum, of a hole, and the foot of a boss.
#[test]
fn rims_are_blended_by_revolved_tools() {
    let (radius, height, size) = (1.5, 2.0, 0.4);
    for frame in frames() {
        // Meridian coordinates are (distance from the axis, height).
        let shaft = cylinder(&frame, radius, height).unwrap();
        let shaft_volume = PI * radius * radius * height;
        let shaft_area = 2.0 * PI * radius * (radius + height);
        let frustum = cone(&frame, 2.0, 1.0, 2.0).unwrap();
        let slant = 5.0_f64.sqrt();
        let frustum_volume = PI * 2.0 / 3.0 * (4.0 + 2.0 + 1.0);
        let frustum_area = PI * (4.0 + 1.0) + PI * 3.0 * slant;
        // A plate with a hole through it, and a plate with a boss on it.
        let plate = block(&frame, [6.0, 5.0, 1.0]).unwrap();
        let drill = cylinder(
            &frame.with_origin(frame.point_at(0.0, 0.0, -2.0)),
            radius,
            4.0,
        )
        .unwrap();
        let holed = boolean(&plate, &drill, BoolOp::Subtract).unwrap();
        let holed_volume = 30.0 - PI * radius * radius;
        let holed_area = 2.0 * (30.0 - PI * radius * radius) + 22.0 + 2.0 * PI * radius;
        let boss = cylinder(&frame.with_origin(frame.point_at(0.0, 0.0, 0.5)), 1.0, 1.5).unwrap();
        let bossed = boolean(&plate, &boss, BoolOp::Unite).unwrap();
        let bossed_volume = 30.0 + PI * 1.5;
        let bossed_area = 2.0 * 30.0 + 22.0 + 2.0 * PI * 1.5;

        type Case<'a> = (
            &'a str,
            &'a Brep,
            f64,
            f64,
            // Height of the ring, corner, leave directions, sign of the
            // volume change.
            f64,
            [f64; 2],
            [[f64; 2]; 2],
            f64,
        );
        let cases: [Case; 5] = [
            (
                "shaft top rim",
                &shaft,
                shaft_volume,
                shaft_area,
                height,
                [radius, height],
                [[-1.0, 0.0], [0.0, -1.0]],
                -1.0,
            ),
            (
                "frustum top rim",
                &frustum,
                frustum_volume,
                frustum_area,
                2.0,
                [1.0, 2.0],
                [[-1.0, 0.0], [1.0, -2.0]],
                -1.0,
            ),
            (
                "frustum base rim",
                &frustum,
                frustum_volume,
                frustum_area,
                0.0,
                [2.0, 0.0],
                [[-1.0, 0.0], [-1.0, 2.0]],
                -1.0,
            ),
            (
                "hole rim",
                &holed,
                holed_volume,
                holed_area,
                0.5,
                [radius, 0.5],
                [[1.0, 0.0], [0.0, -1.0]],
                -1.0,
            ),
            (
                "boss foot",
                &bossed,
                bossed_volume,
                bossed_area,
                0.5,
                [1.0, 0.5],
                [[1.0, 0.0], [0.0, 1.0]],
                1.0,
            ),
        ];
        for (name, solid, volume_, area_, at, corner, leave, sign) in cases {
            let rim = pick(solid, &frame, |p, curve| {
                matches!(curve, BrepCurve::Circle(c) if near(c.radius(), corner[0]))
                    && near(p[0], 0.0)
                    && near(p[1], 0.0)
                    && near(p[2], at)
            });
            assert_eq!(rim.len(), 1, "{name}");
            for blend in blends(size) {
                let s = section(corner, leave, blend);
                let result = blend_edges(solid, &rim, blend)
                    .unwrap_or_else(|e| panic!("{name} {blend:?}: {e:?}"));
                expect(
                    &format!("{name} {blend:?}"),
                    &result,
                    volume_ + sign * 2.0 * PI * s.area * s.centroid[0],
                    area_
                        + 2.0
                            * PI
                            * (s.curve * s.curve_mid[0]
                                - s.strip * (s.strip_mid[0][0] + s.strip_mid[1][0])),
                    solid.faces.len() + 1,
                );
            }
        }
    }
}

fn polygon(points: &[[f64; 2]]) -> Profile {
    let mut outer: Vec<ProfileSegment> = points[1..]
        .iter()
        .map(|p| ProfileSegment::Line {
            to: Point2::new(p[0], p[1]),
        })
        .collect();
    outer.push(ProfileSegment::Line {
        to: Point2::new(points[0][0], points[0][1]),
    });
    Profile {
        outer,
        holes: Vec::new(),
    }
}

/// The inner corner of an L-shaped prism: the blend adds material.
#[test]
fn a_concave_edge_is_filled() {
    let (height, size) = (1.5, 0.5);
    let outline = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    let (cap, around) = (4.0 + 2.0, 14.0);
    for frame in frames() {
        let solid = extrude_profile(&frame, &polygon(&outline), height).unwrap();
        let inner = pick(&solid, &frame, |p, _| near(p[0], 1.0) && near(p[1], 1.0));
        assert_eq!(inner.len(), 1);
        for blend in blends(size) {
            let s = section([1.0, 1.0], [[1.0, 0.0], [0.0, 1.0]], blend);
            let result = blend_edges(&solid, &inner, blend).unwrap();
            expect(
                &format!("inner {blend:?}"),
                &result,
                (cap + s.area) * height,
                2.0 * (cap + s.area) + (around - 2.0 * s.strip + s.curve) * height,
                9,
            );
        }
    }
}

/// An edge whose end faces are oblique to it: the long edge over the
/// hypotenuse of a right triangular prism. The tool stops on the planes of
/// the two upright faces, so the region moved is the section swept along
/// the edge with oblique ends: its area times the edge length at its
/// centroid.
#[test]
fn oblique_end_faces_trim_the_tool() {
    let (height, size) = (2.0, 0.4);
    // Legs 4 and 3: hypotenuse 5 at altitude 2.4 from the right angle. A
    // line parallel to it, `t` inside the triangle, has length 5(1 − t/2.4).
    let outline = [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0]];
    let length = |inside: f64| 5.0 * (1.0 - inside / 2.4);
    for frame in frames() {
        let solid = extrude_profile(&frame, &polygon(&outline), height).unwrap();
        let top = pick(&solid, &frame, |p, _| {
            near(p[0], 2.0) && near(p[1], 1.5) && near(p[2], height)
        });
        assert_eq!(top.len(), 1);
        for blend in blends(size) {
            // First coordinate: into the top face; second: down the wall.
            let s = section([0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]], blend);
            let result = blend_edges(&solid, &top, blend)
                .unwrap_or_else(|e| panic!("oblique {blend:?}: {e:?}"));
            check_brep(&result, Tolerances::default()).unwrap();
            assert_eq!(result.faces.len(), 6, "{blend:?}");
            let expected = 6.0 * height - s.area * length(s.centroid[0]);
            let measured = volume(&result).unwrap();
            assert!(
                (measured - expected).abs() <= TOLERANCE * expected,
                "{blend:?}: {measured} vs {expected}"
            );
        }
    }
}

/// A half cylinder: the arc over its round face ends on the flat face,
/// which holds the axis.
#[test]
fn an_arc_edge_is_blended_through_its_angle() {
    let (radius, height, size) = (1.5, 2.0, 0.3);
    let half_disc = Profile {
        outer: vec![
            ProfileSegment::Arc {
                to: Point2::new(-radius, 0.0),
                center: Point2::new(0.0, 0.0),
                ccw: true,
            },
            ProfileSegment::Line {
                to: Point2::new(radius, 0.0),
            },
        ],
        holes: Vec::new(),
    };
    for frame in frames() {
        let solid = extrude_profile(&frame, &half_disc, height).unwrap();
        let arc = pick(&solid, &frame, |p, curve| {
            matches!(curve, BrepCurve::Circle(_)) && near(p[2], height)
        });
        assert_eq!(arc.len(), 1);
        for blend in blends(size) {
            let s = section([radius, height], [[-1.0, 0.0], [0.0, -1.0]], blend);
            let result = blend_edges(&solid, &arc, blend);
            if matches!(blend, EdgeBlend::Fillet { .. }) {
                // Known refusal: the upright edge where the round face meets
                // the flat one touches the tool's torus at the point where
                // the torus runs smoothly into the tool's cylinder band.
                // Flip to the closed form below when the engine decides
                // tangency at a smooth junction.
                assert!(
                    matches!(
                        result,
                        Err(BlendError::Boolean {
                            error: BooleanError::AmbiguousGeometry { .. },
                            ..
                        })
                    ),
                    "{result:?}"
                );
                continue;
            }
            let result = result.unwrap_or_else(|e| panic!("arc {blend:?}: {e:?}"));
            expect(
                &format!("arc {blend:?}"),
                &result,
                0.5 * PI * radius * radius * height - PI * s.area * s.centroid[0],
                PI * radius * radius
                    + PI * radius * height
                    + 2.0 * radius * height
                    + PI * (s.curve * s.curve_mid[0]
                        - s.strip * (s.strip_mid[0][0] + s.strip_mid[1][0]))
                    - 2.0 * s.area,
                5,
            );
        }
    }
}

#[test]
fn blends_outside_the_domain_are_refused() {
    let frame = Frame::world();
    let solid = block(&frame, [4.0, 3.0, 2.0]).unwrap();
    let edge = pick(&solid, &frame, |p, _| near(p[0], 2.0) && near(p[1], 1.5));
    let chamfer = |distance: f64| EdgeBlend::Chamfer { distance };

    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            blend_edges(&solid, &edge, chamfer(size)),
            Err(BlendError::InvalidSize)
        );
    }
    assert_eq!(
        blend_edges(&solid, &[EdgeIx(99)], chamfer(0.2)),
        Err(BlendError::InvalidIndex)
    );
    assert_eq!(
        blend_edges(&solid, &[edge[0], edge[0]], chamfer(0.2)),
        Err(BlendError::DuplicateEdge { edge: edge[0] })
    );
    // Nothing to do is not an error.
    assert_eq!(blend_edges(&solid, &[], chamfer(0.2)), Ok(solid.clone()));
    // Wider than the 3-wide face beside the edge.
    assert_eq!(
        blend_edges(&solid, &edge, chamfer(3.5)),
        Err(BlendError::Interference { edge: edge[0] })
    );
    assert!(matches!(
        blend_edges(&solid, &edge, EdgeBlend::Fillet { radius: 3.5 }),
        Err(BlendError::Interference { .. })
    ));

    // A hole beside the edge: the blend would run into it.
    let drill = cylinder(&frame.with_origin(Point3::new(1.5, 1.0, -3.0)), 0.3, 6.0).unwrap();
    let holed = boolean(&solid, &drill, BoolOp::Subtract).unwrap();
    let beside = pick(&holed, &frame, |p, _| near(p[0], 2.0) && near(p[1], 1.5));
    assert!(matches!(
        blend_edges(&holed, &beside, chamfer(0.8)),
        Err(BlendError::Interference { .. })
    ));
    // Clear of the hole it goes through.
    assert!(blend_edges(&holed, &beside, chamfer(0.1)).is_ok());

    // The rim of a ball's flat: one neighbour is a sphere.
    let ball = sphere(&frame, 1.5).unwrap();
    let slab = block(
        &frame.with_origin(Point3::new(0.0, 0.0, -2.0)),
        [4.0, 4.0, 4.0],
    )
    .unwrap();
    let dome = boolean(&ball, &slab, BoolOp::Subtract).unwrap();
    let rim = pick(&dome, &frame, |_, curve| {
        matches!(curve, BrepCurve::Circle(_))
    });
    assert_eq!(rim.len(), 1);
    assert_eq!(
        blend_edges(&dome, &rim, chamfer(0.1)),
        Err(BlendError::OutsideDomain {
            edge: rim[0],
            reason: BlendDomain::Faces
        })
    );

    // A rim blend that would reach the axis.
    let shaft = cylinder(&frame, 0.5, 2.0).unwrap();
    let top = pick(&shaft, &frame, |p, _| near(p[2], 2.0));
    assert!(matches!(
        blend_edges(&shaft, &top, chamfer(0.5)),
        Err(BlendError::Tool { .. })
    ));
}

#[test]
fn blending_is_deterministic() {
    let frame = frames()[1];
    let solid = block(&frame, [2.0, 2.0, 2.0]).unwrap();
    let all: Vec<EdgeIx> = (0..solid.edges.len()).map(EdgeIx).collect();
    let blend = EdgeBlend::Chamfer { distance: 0.25 };
    let first = blend_edges(&solid, &all, blend).unwrap();
    assert_eq!(blend_edges(&solid, &all, blend).unwrap(), first);
}

/// Several edges at once: tools that share a corner overlap there, tools
/// on the new edges of an earlier blend meet its face at 135 degrees.
#[test]
fn several_edges_are_blended_together() {
    for frame in frames() {
        // The four top edges of a block: each pair of prisms shares
        // `d³/3` at its corner.
        let (dx, dy, dz, d) = (4.0, 3.0, 2.0, 0.4);
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        let top = pick(&solid, &frame, |p, _| near(p[2], 1.0));
        assert_eq!(top.len(), 4);
        let result = blend_edges(&solid, &top, EdgeBlend::Chamfer { distance: d }).unwrap();
        check_brep(&result, Tolerances::default()).unwrap();
        assert_eq!(result.faces.len(), 10);
        let expected = dx * dy * dz - 0.5 * d * d * 2.0 * (dx + dy) + 4.0 * d * d * d / 3.0;
        let measured = volume(&result).unwrap();
        assert!(
            (measured - expected).abs() <= TOLERANCE * expected,
            "top loop: {measured} vs {expected}"
        );

        // One upright edge chamfered, then the two edges of the chamfer.
        let one = pick(&solid, &frame, |p, _| near(p[0], 2.0) && near(p[1], 1.5));
        let first = blend_edges(&solid, &one, EdgeBlend::Chamfer { distance: 0.5 }).unwrap();
        let flanks = pick(&first, &frame, |p, _| {
            (near(p[0], 1.5) && near(p[1], 1.5)) || (near(p[0], 2.0) && near(p[1], 1.0))
        });
        assert_eq!(flanks.len(), 2);
        for blend in blends(0.1) {
            let s = section([1.5, 1.5], [[-1.0, 0.0], [1.0, -1.0]], blend);
            let result = blend_edges(&first, &flanks, blend).unwrap();
            let chamfer_width = 0.5 * 2.0_f64.sqrt();
            expect(
                &format!("flanks {blend:?}"),
                &result,
                dx * dy * dz - (0.125 + 2.0 * s.area) * dz,
                2.0 * (dx * dy + dy * dz + dz * dx) - 2.0 * 0.125
                    + (chamfer_width - 1.0) * dz
                    + 2.0 * (s.curve - 2.0 * s.strip) * dz
                    - 4.0 * s.area,
                9,
            );
        }

        // Both rims of a cylinder.
        let (radius, height, size) = (1.5, 2.0, 0.3);
        let shaft = cylinder(&frame, radius, height).unwrap();
        let rims = pick(&shaft, &frame, |_, curve| {
            matches!(curve, BrepCurve::Circle(_))
        });
        assert_eq!(rims.len(), 2);
        for blend in blends(size) {
            let s = section([radius, height], [[-1.0, 0.0], [0.0, -1.0]], blend);
            let result = blend_edges(&shaft, &rims, blend).unwrap();
            expect(
                &format!("both rims {blend:?}"),
                &result,
                PI * radius * radius * height - 4.0 * PI * s.area * s.centroid[0],
                2.0 * PI * radius * (radius + height)
                    + 4.0
                        * PI
                        * (s.curve * s.curve_mid[0]
                            - s.strip * (s.strip_mid[0][0] + s.strip_mid[1][0])),
                5,
            );
        }
    }
}

/// Known refusals, each a typed engine reason. Flip to closed forms when
/// the engine covers them.
#[test]
fn fillets_that_meet_are_refused_by_the_engine() {
    let frame = Frame::world();
    let solid = block(&frame, [4.0, 3.0, 2.0]).unwrap();
    let refused = |result: Result<Brep, BlendError>| {
        assert!(
            matches!(
                result,
                Err(BlendError::Boolean {
                    error: BooleanError::NonRepresentableIntersection { .. },
                    ..
                })
            ),
            "{result:?}"
        );
    };
    // Two fillets at a corner: their cylinders cross. A rolling-ball corner
    // needs a spherical patch.
    let corner = pick(&solid, &frame, |p, _| {
        near(p[2], 1.0) && (near(p[0], 2.0) || near(p[1], 1.5))
    });
    assert_eq!(corner.len(), 2);
    refused(blend_edges(
        &solid,
        &corner,
        EdgeBlend::Fillet { radius: 0.4 },
    ));
    // A chain of edges that run smoothly into each other: the tool of one
    // edge touches the faces of the next at a single point, where their
    // carriers meet in a curve the engine does not represent.
    let upright = pick(&solid, &frame, |p, _| {
        near(p[0].abs(), 2.0) && near(p[1].abs(), 1.5)
    });
    let rounded = blend_edges(&solid, &upright, EdgeBlend::Fillet { radius: 0.6 }).unwrap();
    let chain = pick(&rounded, &frame, |p, _| near(p[2], 1.0));
    assert_eq!(chain.len(), 8);
    for blend in blends(0.2) {
        refused(blend_edges(&rounded, &chain, blend));
    }
}
