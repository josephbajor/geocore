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
            (BrepCurve::Line(_), EdgeSpan::Ring) | (BrepCurve::Intersection(_), _) => continue,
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
            let result =
                blend_edges(&solid, &arc, blend).unwrap_or_else(|e| panic!("arc {blend:?}: {e:?}"));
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

/// Two fillets that meet at a corner mitre along a quarter ellipse; a chain
/// of smoothly joined edges is blended by one tool per edge.
#[test]
fn fillets_that_meet_and_chains_of_smooth_edges() {
    let (dx, dy, dz, round) = (4.0, 3.0, 2.0, 0.6);
    // Two fillets of radius `r` on the top edges along x and y that meet at
    // a corner: each removes a spandrel prism `(1 − π/4)r²` along its whole
    // edge; the prisms overlap in the mitre `∫₀ʳ (r − √(r² − w²))² dw =
    // (5/3 − π/2)r³`, where the two cylinders meet along a quarter ellipse.
    // The top face loses two strips sharing an `r × r` square, each side
    // face one strip, each far end face a spandrel; the cylinders keep
    // `(π/2)r(ℓ − r) + r²` each.
    let r = 0.4;
    for frame in frames() {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        let corner = pick(&solid, &frame, |p, _| {
            near(p[2], 1.0) && (near(p[0], 2.0) || near(p[1], 1.5))
        });
        assert_eq!(corner.len(), 2);
        let result = blend_edges(&solid, &corner, EdgeBlend::Fillet { radius: r })
            .unwrap_or_else(|e| panic!("two fillets at a corner: {e:?}"));
        expect(
            "two fillets at a corner",
            &result,
            dx * dy * dz - (dx + dy) * (1.0 - 0.25 * PI) * r * r
                + (5.0 / 3.0 - 0.5 * PI) * r.powi(3),
            2.0 * (dx * dy + dy * dz + dz * dx) - (2.0 - 0.5 * PI) * r * (dx + dy)
                + (1.0 - 0.5 * PI) * r * r,
            8,
        );
    }
    // A chain of edges that run smoothly into each other (the top loop of
    // a rounded prism): the tool of one edge touches the faces of the next
    // at single points. The section runs along the straight edges and once
    // around through the four corner arcs. In the small set the corner
    // tori's whole boxes and tangent circles reach each other although the
    // corner faces do not.
    let sets = [
        ([dx, dy, dz], round, 0.2),
        ([0.08, 0.03, 0.012], 0.010, 0.004),
    ];
    for (frame, ([dx, dy, dz], round, size)) in frames()
        .into_iter()
        .flat_map(|frame| sets.map(|set| (frame, set)))
    {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        let upright = pick(&solid, &frame, |p, _| {
            near(p[0].abs(), 0.5 * dx) && near(p[1].abs(), 0.5 * dy)
        });
        let rounded = blend_edges(&solid, &upright, EdgeBlend::Fillet { radius: round }).unwrap();
        let chain = pick(&rounded, &frame, |p, _| near(p[2], 0.5 * dz));
        assert_eq!(chain.len(), 8);
        let straight = 2.0 * (dx - 2.0 * round) + 2.0 * (dy - 2.0 * round);
        let base = dx * dy - (4.0 - PI) * round * round;
        // The small set repeats only the fillet, whose tools are tori.
        let which = blends(size).into_iter().skip(usize::from(dx < 1.0));
        for blend in which {
            let s = section([round, dz], [[-1.0, 0.0], [0.0, -1.0]], blend);
            let result = blend_edges(&rounded, &chain, blend)
                .unwrap_or_else(|e| panic!("chain {blend:?}: {e:?}"));
            expect(
                &format!("chain {blend:?}"),
                &result,
                base * dz - s.area * straight - 2.0 * PI * s.area * s.centroid[0],
                2.0 * base
                    + (straight + 2.0 * PI * round) * dz
                    + straight * (s.curve - 2.0 * s.strip)
                    + 2.0
                        * PI
                        * (s.curve * s.curve_mid[0]
                            - s.strip * (s.strip_mid[0][0] + s.strip_mid[1][0])),
                18,
            );
        }
    }
}

/// The corner cell less the ball, alone: a valid solid whose measures are
/// the cell's (three pyramids from the centre, one on each face) less the
/// ball's sector over the spherical triangle of the three feet.
#[test]
fn the_corner_patch_is_a_closed_solid_with_closed_form_measures() {
    let unit = |v: Vec3| v.normalized().unwrap();
    let radius = 0.4;
    // Edge directions leaving the vertex: a box corner and a skew one.
    let corners = [
        [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        [
            Vec3::new(1.0, 0.0, 0.0),
            unit(Vec3::new(0.3, 1.0, 0.0)),
            unit(Vec3::new(0.2, 0.3, 1.0)),
        ],
    ];
    let vertex = Point3::new(0.5, -0.25, 2.0);
    for leave in corners {
        for convex in [true, false] {
            // The face opposite edge `k` holds the other two; its outward
            // normal points away from edge `k` when material fills the
            // corner and toward it in a pocket.
            let mut normals = [Vec3::new(0.0, 0.0, 0.0); 3];
            for k in 0..3 {
                let across = unit(leave[(k + 1) % 3].cross(leave[(k + 2) % 3]));
                let inward = if across.dot(leave[k]) > 0.0 {
                    across
                } else {
                    -across
                };
                normals[k] = if convex { -inward } else { inward };
            }
            let made = super::corner::corner(vertex, leave, normals, radius, convex).unwrap();
            check_brep(&made.tool, Tolerances::default())
                .unwrap_or_else(|e| panic!("{leave:?} {convex}: {e:?}"));
            assert_eq!(made.tool.faces.len(), 7);

            // Independently: the centre is `radius` from each face on the
            // side the edges are on.
            let det = normals[0].dot(normals[1].cross(normals[2]));
            let h = if convex { -radius } else { radius };
            let offset = (normals[1].cross(normals[2])
                + normals[2].cross(normals[0])
                + normals[0].cross(normals[1]))
                * (h / det);
            let mut cell = 0.0;
            let mut flats = 0.0;
            let mut sections = 0.0;
            for k in 0..3 {
                // Feet of the centre on the two edges of face `k` and on it.
                let foot = offset - normals[k] * h;
                let mut kite = 0.0;
                for j in [(k + 1) % 3, (k + 2) % 3] {
                    let along = offset.dot(leave[j]);
                    assert!((made.setback[j] - along).abs() <= 1e-12);
                    kite += 0.5 * along * (foot - leave[j] * along).norm();
                }
                cell += kite * radius / 3.0;
                flats += kite;
                // Cross-section of edge `k`: a kite with two right angles
                // at the feet on its faces, less the ball's sector.
                let on_edge = leave[k] * offset.dot(leave[k]);
                let (a, b) = (
                    offset - normals[(k + 1) % 3] * h - on_edge,
                    offset - normals[(k + 2) % 3] * h - on_edge,
                );
                let to_centre = offset - on_edge;
                let angle = kcore::math::atan2(
                    (a - to_centre).cross(b - to_centre).norm(),
                    (a - to_centre).dot(b - to_centre),
                );
                sections += 0.5 * radius * (a.norm() + b.norm()) - 0.5 * radius * radius * angle;
            }
            // Solid angle of the triangle of unit normals (Van Oosterom
            // and Strackee).
            let solid_angle = 2.0
                * kcore::math::atan2(
                    det.abs(),
                    1.0 + normals[0].dot(normals[1])
                        + normals[1].dot(normals[2])
                        + normals[2].dot(normals[0]),
                );
            let expected_volume = cell - radius.powi(3) * solid_angle / 3.0;
            let expected_area = flats + sections + radius * radius * solid_angle;
            let (v, a) = (volume(&made.tool).unwrap(), area(&made.tool).unwrap());
            assert!(
                (v - expected_volume).abs() <= 1e-12,
                "{leave:?} {convex}: volume {v} vs {expected_volume}"
            );
            assert!(
                (a - expected_area).abs() <= 1e-12,
                "{leave:?} {convex}: area {a} vs {expected_area}"
            );
        }
    }
    // The box corner in numbers: r³(1 − π/6) and r²(6 − π/4).
    let made =
        super::corner::corner(vertex, corners[0], corners[0].map(|d| -d), radius, true).unwrap();
    let v = volume(&made.tool).unwrap();
    assert!((v - radius.powi(3) * (1.0 - PI / 6.0)).abs() <= 1e-13);
    let a = area(&made.tool).unwrap();
    assert!((a - radius * radius * (6.0 - 0.25 * PI)).abs() <= 1e-13);
}

/// Three fillets at a corner: the edge tools start at the ball's
/// cross-sections and the corner patch joins them. The patch's sphere
/// touches each face of the block at one point, a vertex of the patch.
#[test]
fn three_fillets_meet_in_a_spherical_corner() {
    let (dx, dy, dz, r) = (4.0, 3.0, 2.0, 0.4);
    let spandrel = (1.0 - 0.25 * PI) * r * r;
    for frame in frames() {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        // One corner: the block less the patch `r³(1 − π/6)` and three
        // spandrel prisms long `dx − r`, `dy − r`, `dz − r`. Each fillet
        // trades two strips `r` wide for a quarter cylinder and takes a
        // spandrel from the face at its far end; the patch trades three
        // `r × r` squares for an octant of the sphere. 6 + 3 + 1 faces.
        let three = pick(&solid, &frame, |p, _| {
            (near(p[0], 2.0) && near(p[1], 1.5))
                || (near(p[0], 2.0) && near(p[2], 1.0))
                || (near(p[1], 1.5) && near(p[2], 1.0))
        });
        assert_eq!(three.len(), 3);
        let run = (dx - r) + (dy - r) + (dz - r);
        let result = blend_edges(&solid, &three, EdgeBlend::Fillet { radius: r })
            .unwrap_or_else(|e| panic!("one corner: {e:?}"));
        expect(
            "one corner",
            &result,
            dx * dy * dz - r.powi(3) * (1.0 - PI / 6.0) - spandrel * run,
            2.0 * (dx * dy + dy * dz + dz * dx)
                - (2.0 - 0.5 * PI) * r * run
                - 3.0 * spandrel
                - 3.0 * r * r
                + 0.5 * PI * r * r,
            10,
        );
        // Every edge: the box `A × B × C` with `A = dx − 2r`, ... grown by
        // a ball; 6 + 12 + 8 faces.
        let (a, b, c) = (dx - 2.0 * r, dy - 2.0 * r, dz - 2.0 * r);
        let all: Vec<EdgeIx> = (0..solid.edges.len()).map(EdgeIx).collect();
        let result = blend_edges(&solid, &all, EdgeBlend::Fillet { radius: r })
            .unwrap_or_else(|e| panic!("every edge: {e:?}"));
        expect(
            "every edge",
            &result,
            a * b * c
                + 2.0 * r * (a * b + b * c + c * a)
                + PI * r * r * (a + b + c)
                + 4.0 * PI * r.powi(3) / 3.0,
            2.0 * (a * b + b * c + c * a) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r,
            26,
        );
    }
    let frame = Frame::world();

    // Three fillets at a vertex with edges of both kinds: the top of the
    // inner corner of an L prism joins one concave and two convex edges,
    // where no single ball fits.
    let outline = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    let bracket = extrude_profile(&frame, &polygon(&outline), 1.5).unwrap();
    let mixed = pick(&bracket, &frame, |p, _| {
        (near(p[0], 1.0) && near(p[1], 1.0))
            || (near(p[2], 1.5) && near(p[1], 1.0) && near(p[0], 2.5))
            || (near(p[2], 1.5) && near(p[0], 1.0) && near(p[1], 2.0))
    });
    assert_eq!(mixed.len(), 3);
    assert_eq!(
        blend_edges(&bracket, &mixed, EdgeBlend::Fillet { radius: 0.2 }),
        Err(BlendError::OutsideDomain {
            edge: mixed[0],
            reason: BlendDomain::Corner
        })
    );
    // Chamfers are made independently; at this vertex the piece added in
    // the inner corner and the two pieces cut beside it would meet along a
    // line, which is not a solid.
    let result = blend_edges(&bracket, &mixed, EdgeBlend::Chamfer { distance: 0.2 });
    assert!(
        matches!(
            result,
            Err(BlendError::Boolean {
                error: BooleanError::NonManifoldResult { .. },
                ..
            })
        ),
        "{result:?}"
    );
}

/// Both rims of a hole chamfered so far that the two cones share their
/// apex at mid height: one double cone carries both chamfers, one on each
/// nappe.
#[test]
fn rim_chamfers_on_the_two_nappes_of_one_cone() {
    use crate::brep::BrepSurface;
    use crate::check::check_orientation;
    let (l, w, t, round, bore, d) = (8.0, 5.0, 1.0, 1.0, 0.3, 0.2);
    assert!(near(0.5 * t, bore + d));
    for frame in frames() {
        let solid = block(&frame, [l, w, t]).unwrap();
        let upright = pick(&solid, &frame, |p, _| {
            near(p[0].abs(), 0.5 * l) && near(p[1].abs(), 0.5 * w)
        });
        let rounded = blend_edges(&solid, &upright, EdgeBlend::Fillet { radius: round }).unwrap();
        let below = Frame::new(frame.point_at(0.0, 0.0, -t), frame.z(), frame.x()).unwrap();
        let drill = cylinder(&below, bore, 2.0 * t).unwrap();
        let drilled = boolean(&rounded, &drill, BoolOp::Subtract).unwrap();
        let rims = pick(&drilled, &frame, |p, curve| {
            matches!(curve, BrepCurve::Circle(c) if near(c.radius(), bore))
                && near(p[0], 0.0)
                && near(p[1], 0.0)
        });
        assert_eq!(rims.len(), 2);
        let result = blend_edges(&drilled, &rims, EdgeBlend::Chamfer { distance: d }).unwrap();
        check_orientation(&result, Tolerances::default()).unwrap();
        let cones: Vec<_> = result
            .faces
            .iter()
            .filter(|face| matches!(result.surfaces[face.surface.0], BrepSurface::Cone(_)))
            .map(|face| face.surface)
            .collect();
        assert_eq!(cones.len(), 2);
        assert_eq!(cones[0], cones[1], "one carrier for both nappes");
        let base = l * w - (4.0 - PI) * round * round;
        let ring = PI * ((bore + d).powi(2) - bore * bore);
        expect(
            "double cone",
            &result,
            (base - PI * bore * bore) * t - 2.0 * PI * (bore + d / 3.0) * d * d,
            2.0 * (base - PI * bore * bore - ring)
                + (2.0 * (l - 2.0 * round) + 2.0 * (w - 2.0 * round) + 2.0 * PI * round) * t
                + 2.0 * PI * bore * (t - 2.0 * d)
                + 2.0 * PI * (2.0 * bore + d) * d * 2.0_f64.sqrt(),
            13,
        );
    }
}
