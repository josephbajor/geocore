//! Lineage and the wider generators through the facade: every face has the
//! area its sources sweep, computed here from the caller's outline.

use core::f64::consts::PI;
use std::collections::BTreeMap;

use kcore::math::sincos;

use super::*;
use crate::{
    DraftPlane, Kernel, MeasureBodyRequest, PartId, Point3, Session, SweepPathSegment,
    SweepRegionRequest, Vec3,
};

fn point(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(x: f64, y: f64) -> RegionSegment {
    RegionSegment::Line { to: point(x, y) }
}

fn frames() -> [Frame; 2] {
    let tilted = Frame::new(
        Point3::new(3.0, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    );
    [Frame::world(), tilted.unwrap()]
}

/// A plate with one rounded corner and a round hole, and for each segment
/// its length and the `x` of its centroid. The outer loop is clockwise when
/// `reversed`; its segments are then listed in the other order.
fn plate(reversed: bool) -> (PlanarRegion, Vec<Vec<[f64; 2]>>, f64) {
    let arc = |to, ccw| RegionSegment::Arc {
        to,
        center: point(4.0, 3.0),
        ccw,
    };
    let rounded = [PI, 4.0 + 4.0 / PI];
    let (outer, sizes) = if reversed {
        (
            vec![
                line(0.0, 5.0),
                line(4.0, 5.0),
                arc(point(6.0, 3.0), false),
                line(6.0, 0.0),
                line(0.0, 0.0),
            ],
            vec![[5.0, 0.0], [4.0, 2.0], rounded, [3.0, 6.0], [6.0, 3.0]],
        )
    } else {
        (
            vec![
                line(6.0, 0.0),
                line(6.0, 3.0),
                arc(point(4.0, 5.0), true),
                line(0.0, 5.0),
                line(0.0, 0.0),
            ],
            vec![[6.0, 3.0], [3.0, 6.0], rounded, [4.0, 2.0], [5.0, 0.0]],
        )
    };
    let hole = RegionSegment::Circle {
        center: point(2.0, 2.0),
        radius: 0.4,
    };
    let area = 30.0 - 4.0 + PI - 0.16 * PI;
    (
        PlanarRegion::new(outer).with_hole(vec![hole]),
        vec![sizes, vec![[0.8 * PI, 2.0]]],
        area,
    )
}

/// Every source with the area it sweeps.
fn expected(
    lengths: &[Vec<[f64; 2]>],
    cap: f64,
    pieces: &[&dyn Fn([f64; 2]) -> f64],
) -> BTreeMap<FaceSource, f64> {
    let mut areas = BTreeMap::from([(FaceSource::StartCap, cap), (FaceSource::EndCap, cap)]);
    for (loop_index, segments) in lengths.iter().enumerate() {
        for (segment, &size) in segments.iter().enumerate() {
            for (piece, swept) in pieces.iter().enumerate() {
                let side = FaceSource::Side {
                    loop_index,
                    segment,
                    piece,
                };
                areas.insert(side, swept(size));
            }
        }
    }
    areas
}

/// Each source on exactly one face, and each face as large as its sources.
fn assert_map(
    what: &str,
    session: &Session,
    part: &PartId,
    created: &BodyCreated,
    mut areas: BTreeMap<FaceSource, f64>,
) {
    let view = session.part(part.clone()).unwrap();
    let measured = view
        .measure_body(MeasureBodyRequest::new(created.body()))
        .unwrap()
        .into_result()
        .unwrap();
    let measure = measured.measure().unwrap();
    let lineage = created.lineage().unwrap();
    let body = view.body(created.body()).unwrap();
    assert_eq!(lineage.faces().len(), body.faces().unwrap().count());
    assert_eq!(lineage.edges().len(), body.edges().unwrap().count());
    for (face, sources) in lineage.faces() {
        assert_eq!(lineage.sources_of_face(face), &sources[..]);
        let mut sum = 0.0;
        for source in sources {
            assert_eq!(lineage.face(*source).as_ref(), Some(face), "{what}");
            sum += areas
                .remove(source)
                .unwrap_or_else(|| panic!("{what}: {source:?} twice or unknown"));
        }
        let area = measure.face_area(face).unwrap();
        assert!(
            (area - sum).abs() < 1.0e-12 * sum,
            "{what}: {sources:?} {area} {sum}"
        );
    }
    assert!(areas.is_empty(), "{what}: without a face {areas:?}");
    for (edge, sources) in lineage.edges() {
        assert!(!sources.is_empty(), "{what}");
        assert_eq!(lineage.sources_of_edge(edge), &sources[..]);
        for source in sources {
            assert_eq!(lineage.edge(*source).as_ref(), Some(edge), "{what}");
        }
    }
}

#[test]
fn region_operations_return_the_source_of_every_face_and_edge() {
    for (index, frame) in frames().into_iter().enumerate() {
        for reversed in [false, true] {
            let what = format!("frame {index}, reversed {reversed}");
            let (region, sizes, cap) = plate(reversed);
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let mut edit = session.edit_part(part.clone()).unwrap();
            let extruded = edit
                .extrude_region(ExtrudeRegionRequest::new(frame, region.clone(), 2.0))
                .unwrap()
                .into_result()
                .unwrap()
                .into_created()
                .unwrap();
            let revolved = edit
                .revolve_region(RevolveRegionRequest::new(
                    frame,
                    region.clone(),
                    [point(-1.0, 0.0), point(-1.0, 1.0)],
                    RevolveExtent::Angle(1.25),
                ))
                .unwrap()
                .into_result()
                .unwrap()
                .into_created()
                .unwrap();
            let path = vec![
                SweepPathSegment::Line { length: 2.0 },
                SweepPathSegment::Arc {
                    radius: 10.0,
                    angle: 0.5,
                    toward: Vec2::new(1.0, 0.0),
                },
                SweepPathSegment::Line { length: 3.0 },
            ];
            let swept = edit
                .sweep_region(SweepRegionRequest::new(frame, region, path))
                .unwrap()
                .into_result()
                .unwrap()
                .into_created()
                .unwrap();
            let along = |length: f64| move |[size, _]: [f64; 2]| size * length;
            let around = |[size, x]: [f64; 2]| 1.25 * size * (x + 1.0);
            let bend = |[size, x]: [f64; 2]| 0.5 * size * (10.0 - x);
            let areas = expected(&sizes, cap, &[&along(2.0)]);
            assert_map(&what, &session, &part, &extruded, areas);
            let areas = expected(&sizes, cap, &[&around]);
            assert_map(&what, &session, &part, &revolved, areas);
            let areas = expected(&sizes, cap, &[&along(2.0), &bend, &along(3.0)]);
            assert_map(&what, &session, &part, &swept, areas);

            // Vertex `i` starts segment `i`: its lateral edge stands there.
            let view = session.part(part.clone()).unwrap();
            let lineage = extruded.lineage().unwrap();
            let starts = if reversed {
                [[0.0, 0.0], [0.0, 5.0], [4.0, 5.0], [6.0, 3.0], [6.0, 0.0]]
            } else {
                [[0.0, 0.0], [6.0, 0.0], [6.0, 3.0], [4.0, 5.0], [0.0, 5.0]]
            };
            for (vertex, [x, y]) in starts.into_iter().enumerate() {
                let edge = lineage
                    .edge(EdgeSource::Lateral {
                        loop_index: 0,
                        vertex,
                        piece: 0,
                    })
                    .unwrap();
                let mut heights: Vec<f64> = view
                    .edge(edge)
                    .unwrap()
                    .vertices()
                    .into_iter()
                    .map(|end| {
                        let at = view.vertex(end.unwrap()).unwrap().position().unwrap();
                        let local = frame.to_local(at);
                        assert!((local.x - x).abs() + (local.y - y).abs() < 1.0e-12);
                        local.z
                    })
                    .collect();
                heights.sort_by(f64::total_cmp);
                assert!(heights[0].abs() < 1.0e-12 && (heights[1] - 2.0).abs() < 1.0e-12);
            }
        }
    }
}

fn square(side: f64) -> PlanarRegion {
    PlanarRegion::polygon(&[
        point(0.0, 0.0),
        point(side, 0.0),
        point(side, side),
        point(0.0, side),
    ])
}

/// Commit the request and return volume and height of the centroid above
/// the region's plane.
fn built(request: ExtrudeRegionRequest) -> core::result::Result<[f64; 2], SolidRefusal> {
    let frame = request.frame();
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let outcome = session
        .edit_part(part.clone())
        .unwrap()
        .extrude_region(request)
        .unwrap()
        .into_result()
        .unwrap();
    if let Some(refusal) = outcome.refusal() {
        return Err(refusal.clone());
    }
    let created = outcome.into_created().unwrap();
    assert!(created.lineage().is_some());
    let measured = session
        .part(part)
        .unwrap()
        .measure_body(MeasureBodyRequest::new(created.body()))
        .unwrap()
        .into_result()
        .unwrap();
    let measure = measured.measure().unwrap();
    let height = frame.to_local(measure.centroid().unwrap()).z;
    Ok([measure.volume(), height])
}

#[test]
fn extents_drafts_and_walls_have_closed_form_volume() {
    let (sin, cos) = sincos(0.1);
    let slope = sin / cos;
    // A frustum of a square pyramid between half-sides `a` and `b`.
    let frustum = |a: f64, b: f64, h: f64| 4.0 * h / 3.0 * (a * a + a * b + b * b);
    let draft = |plane| Draft { angle: 0.1, plane };
    let circle = PlanarRegion::new(vec![RegionSegment::Circle {
        center: point(1.0, 1.0),
        radius: 2.0,
    }]);
    for frame in frames() {
        let request = |region: &PlanarRegion| ExtrudeRegionRequest::new(frame, region.clone(), 3.0);
        let square = square(4.0);
        let two_sided = ExtrudeExtent::TwoSided {
            forward: 2.0,
            backward: 1.0,
        };
        let cases = [
            (request(&square), 48.0, Some(1.5)),
            (
                request(&square).with_extent(ExtrudeExtent::Symmetric(3.0)),
                48.0,
                Some(0.0),
            ),
            (request(&square).with_extent(two_sided), 48.0, Some(0.5)),
            (
                request(&square)
                    .with_extent(ExtrudeExtent::Symmetric(2.0))
                    .with_draft(draft(DraftPlane::Split)),
                2.0 * frustum(2.0, 2.0 - slope, 1.0),
                Some(0.0),
            ),
            // Rounded outside, sharp inside.
            (
                request(&square).with_wall(0.5, 0.25),
                3.0 * (16.0 + 8.0 + 0.25 * PI - 12.25),
                Some(1.5),
            ),
            (
                request(&circle).with_wall(0.0, 0.5),
                3.0 * PI * (4.0 - 2.25),
                Some(1.5),
            ),
        ];
        for (index, (request, volume, height)) in cases.into_iter().enumerate() {
            let [found, centroid] = built(request).unwrap();
            assert!((found - volume).abs() < 1.0e-12 * volume, "case {index}");
            if let Some(height) = height {
                assert!((centroid - height).abs() < 1.0e-12, "case {index}");
            }
        }
    }
}

#[test]
fn outlines_offset_and_stroke_or_are_refused_with_the_rule() {
    let volume = |region: PlanarRegion| {
        built(ExtrudeRegionRequest::new(Frame::world(), region, 1.0)).unwrap()[0]
    };
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1.0e-12 * b, "{a} {b}");
    let square = square(4.0);
    let one = |regions: Vec<PlanarRegion>| {
        let [region] = <[_; 1]>::try_from(regions).unwrap();
        region
    };
    near(volume(one(square.offset(1.0).unwrap())), 16.0 + 16.0 + PI);
    near(volume(one(square.offset(-1.0).unwrap())), 4.0);
    near(volume(square.offset_mitred(1.0).unwrap()), 36.0);
    let slot = PlanarRegion::stroke(point(0.0, 0.0), &[line(5.0, 0.0)], 0.5).unwrap();
    near(volume(one(slot)), 5.0 + 0.25 * PI);
    let kind = |fault: RegionFault| fault.kind();
    assert_eq!(
        square.offset(-3.0).map_err(kind),
        Err(RegionFaultKind::OffsetVanishes)
    );
    assert_eq!(
        square.offset_mitred(-3.0).map_err(kind),
        Err(RegionFaultKind::SectionCollapses)
    );

    // One wall around the outside and one around the hole.
    let holed = square.with_hole(vec![RegionSegment::Circle {
        center: point(2.0, 2.0),
        radius: 1.0,
    }]);
    let request = ExtrudeRegionRequest::new(Frame::world(), holed.clone(), 1.0);
    assert_eq!(
        built(request.with_wall(0.0, 0.25)),
        Err(SolidRefusal::SeveralSolids { count: 2 })
    );
    let mut walls: Vec<f64> = holed
        .walls(0.0, 0.25)
        .unwrap()
        .into_iter()
        .map(volume)
        .collect();
    walls.sort_by(f64::total_cmp);
    near(walls[0], PI * (1.5625 - 1.0));
    near(walls[1], 16.0 - 12.25);

    // A line meets an arc at an angle: the drafted edge is a parabola.
    let bow = PlanarRegion::new(vec![
        line(2.0, 0.0),
        RegionSegment::Arc {
            to: point(-2.0, 0.0),
            center: point(0.0, 0.0),
            ccw: true,
        },
    ]);
    let drafted = ExtrudeRegionRequest::new(Frame::world(), bow, 1.0).with_draft(Draft {
        angle: 0.1,
        plane: DraftPlane::Through,
    });
    match built(drafted) {
        Err(SolidRefusal::InvalidRegion(fault)) => {
            assert_eq!(fault.kind(), RegionFaultKind::CornerNotMitred);
        }
        other => panic!("{other:?}"),
    }
}
