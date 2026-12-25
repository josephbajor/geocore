//! Regions with ellipses and splines through the facade.

use core::f64::consts::PI;

use kgeom::frame::Frame;

use super::*;
use crate::{
    BlendEdgesRequest, BlockRequest, BodyBoundsRequest, BodyEmbeddingRequest, BodyInquiryRequest,
    BooleanBodiesRequest, BooleanOperation, BooleanStrategy, BooleanToolsRequest, CheckBodyRequest,
    CheckLevel, CheckOutcome, DraftFacesRequest, EdgeBlendShape, ExportStepRequest,
    ExportXtRequest, ImportXtRequest, Kernel, MeasureBodyRequest, MeshBodyRequest, MeshOptions,
    MirrorBodyRequest, MoveFacesRequest, OffsetFacesRequest, PartId, PlaneSectionRequest, Point3,
    Session, ShellBodyRequest, SweepPathSegment, SweepRegionRequest, Transform,
    TransformBodyRequest, Vec3,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(x: f64, y: f64) -> RegionSegment {
    RegionSegment::Line { to: p(x, y) }
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(3.0, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap()
}

fn part() -> (Session, PartId) {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    (session, part)
}

fn ellipse(a: f64, b: f64) -> RegionSegment {
    RegionSegment::Ellipse {
        center: p(1.0, 0.5),
        axis: Vec2::new(0.6 * a, 0.8 * a),
        other: b,
    }
}

fn extrude(edit: &mut PartEdit<'_>, region: PlanarRegion, extent: ExtrudeExtent) -> SolidOutcome {
    edit.extrude_region(ExtrudeRegionRequest::new(tilted(), region, 0.0).with_extent(extent))
        .unwrap()
        .into_result()
        .unwrap()
}

fn volume(session: &Session, part: &PartId, body: &BodyId) -> f64 {
    let view = session.part(part.clone()).unwrap();
    let outcome = view
        .measure_body(MeasureBodyRequest::new(body.clone()))
        .unwrap()
        .into_result()
        .unwrap();
    outcome.measure().unwrap().volume()
}

fn near(found: f64, expected: f64) {
    assert!(
        (found - expected).abs() < 1e-11 * expected.abs(),
        "{found} is not {expected}"
    );
}

/// Bézier curve in control-point form after its first point.
fn bezier(points: &[(f64, f64)]) -> RegionSegment {
    let degree = points.len();
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    RegionSegment::Spline {
        degree,
        knots,
        points: points.iter().map(|&(x, y)| p(x, y)).collect(),
        weights: None,
    }
}

/// `∫ x dy` minus `∫ y dx`, halved, over a cubic Bézier curve.
fn under(b: [(f64, f64); 4]) -> f64 {
    let cross = |i: usize, j: usize| b[i].0 * b[j].1 - b[j].0 * b[i].1;
    (6.0 * cross(0, 1)
        + 3.0 * cross(0, 2)
        + cross(0, 3)
        + 3.0 * cross(1, 2)
        + 3.0 * cross(1, 3)
        + 6.0 * cross(2, 3))
        / 20.0
}

fn face_count(session: &Session, part: &PartId, body: &BodyId) -> usize {
    let view = session.part(part.clone()).unwrap();
    view.body(body.clone()).unwrap().faces().unwrap().count()
}

/// Every source on one face; the body Fast-clean; through X_T with the same
/// volume and as many faces.
fn assert_usable(session: &mut Session, part: &PartId, created: &BodyCreated, expected: f64) {
    let body = created.body();
    near(volume(session, part, &body), expected);
    let view = session.part(part.clone()).unwrap();
    let checked = view
        .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
        .unwrap()
        .into_result()
        .unwrap();
    assert_eq!(checked.outcome(), CheckOutcome::Valid);
    let faces = face_count(session, part, &body);
    let lineage = created.lineage().unwrap();
    assert_eq!(lineage.faces().len(), faces);
    for (face, sources) in lineage.faces() {
        assert!(!sources.is_empty());
        for source in sources {
            assert_eq!(lineage.face(*source).as_ref(), Some(face));
        }
    }
    let view = session.part(part.clone()).unwrap();
    let text = view
        .export_xt(ExportXtRequest::new(body))
        .unwrap()
        .into_result()
        .unwrap()
        .into_text();
    let (mut other, id) = self::part();
    let read = other
        .edit_part(id.clone())
        .unwrap()
        .import_xt(ImportXtRequest::new(text.as_bytes()))
        .unwrap()
        .into_result()
        .unwrap();
    let [body] = read.bodies() else {
        panic!("one body expected")
    };
    near(volume(&other, &id, body), expected);
    assert_eq!(face_count(&other, &id, body), faces);
}

fn side(loop_index: usize, segment: usize) -> FaceSource {
    FaceSource::Side {
        loop_index,
        segment,
        piece: 0,
    }
}

#[test]
fn an_ellipse_extrudes_to_both_sides() {
    // The given semi-axis is the shorter one of the hole.
    let region = PlanarRegion::new(vec![ellipse(1.5, 0.8)]).with_hole(vec![ellipse(0.3, 0.5)]);
    let (mut session, id) = part();
    let mut edit = session.edit_part(id.clone()).unwrap();
    let extent = ExtrudeExtent::TwoSided {
        forward: 0.5,
        backward: 1.5,
    };
    let created = extrude(&mut edit, region, extent).into_created().unwrap();
    let lineage = created.lineage().unwrap();
    assert_ne!(lineage.face(side(0, 0)), lineage.face(side(1, 0)));
    let expected = 2.0 * PI * (1.5 * 0.8 - 0.3 * 0.5);
    assert_usable(&mut session, &id, &created, expected);
    // The middle of the solid lies half a unit under the region's plane.
    let view = session.part(id).unwrap();
    let measured = view
        .measure_body(MeasureBodyRequest::new(created.body()))
        .unwrap()
        .into_result()
        .unwrap();
    let centroid = measured.measure().unwrap().centroid().unwrap();
    let off = (centroid - tilted().point_at(1.0, 0.5, -0.5)).norm();
    assert!(off < 1e-11, "{off:e}");
}

/// A line, a circular arc, an elliptical arc and two splines in one loop.
fn mixed() -> (PlanarRegion, f64) {
    let quarter = RegionSegment::Arc {
        to: p(4.0, 1.0),
        center: p(3.0, 1.0),
        ccw: true,
    };
    let round = RegionSegment::EllipticArc {
        to: p(2.0, 2.5),
        center: p(2.0, 1.0),
        axis: Vec2::new(2.0, 0.0),
        other: 1.5,
        ccw: true,
    };
    // One span with both ends given is the Hermite cubic over the chord.
    let hermite = RegionSegment::Through {
        points: vec![p(-1.0, 2.0)],
        tangents: [Some(Vec2::new(-1.0, 0.4)), Some(Vec2::new(-0.5, -1.0))],
    };
    let chord = 9.25_f64.sqrt();
    let third = chord / 3.0;
    let first = [
        (2.0, 2.5),
        (2.0 - third, 2.5 + 0.4 * third),
        (-1.0 + 0.5 * third, 2.0 + third),
        (-1.0, 2.0),
    ];
    let second = [(-1.0, 2.0), (-1.5, 1.0), (0.5, 0.5), (0.0, 0.0)];
    let region = PlanarRegion::new(vec![
        line(3.0, 0.0),
        quarter,
        round,
        hermite,
        bezier(&second[1..]),
    ]);
    // Sectors about their centres, each with the triangles to the origin.
    let twice = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = 0.25 * PI + twice((3.0, 0.0), (3.0, 1.0)) + twice((3.0, 1.0), (4.0, 1.0));
    let oval =
        0.25 * PI * 2.0 * 1.5 + twice((4.0, 1.0), (2.0, 1.0)) + twice((2.0, 1.0), (2.0, 2.5));
    (region, arc + oval + under(first) + under(second))
}

#[test]
fn a_mixed_outline_extrudes_with_a_face_for_every_segment() {
    let (region, area) = mixed();
    let (mut session, id) = part();
    let mut edit = session.edit_part(id.clone()).unwrap();
    let created = extrude(&mut edit, region, ExtrudeExtent::Symmetric(0.7))
        .into_created()
        .unwrap();
    let lineage = created.lineage().unwrap();
    assert_eq!(lineage.faces().len(), 7);
    for segment in 0..5 {
        assert!(lineage.face(side(0, segment)).is_some());
    }
    assert_usable(&mut session, &id, &created, 0.7 * area);
}

/// The right half of an ellipse on the axis, turned about it.
fn half_ellipse() -> PlanarRegion {
    PlanarRegion::new(vec![
        line(0.0, -1.5),
        RegionSegment::EllipticArc {
            to: p(0.0, 1.5),
            center: p(0.0, 0.0),
            axis: Vec2::new(0.8, 0.0),
            other: 1.5,
            ccw: true,
        },
    ])
}

fn revolve(edit: &mut PartEdit<'_>, region: PlanarRegion, extent: RevolveExtent) -> SolidOutcome {
    let axis = [p(0.0, 0.0), p(0.0, 1.0)];
    edit.revolve_region(RevolveRegionRequest::new(tilted(), region, axis, extent))
        .unwrap()
        .into_result()
        .unwrap()
}

#[test]
fn a_half_ellipse_turns_into_an_ellipsoid() {
    let whole = 4.0 / 3.0 * PI * 0.8 * 0.8 * 1.5;
    for (extent, share, faces) in [
        (RevolveExtent::Full, 1.0, 1),
        (RevolveExtent::Angle(-1.2), 1.2 / (2.0 * PI), 3),
    ] {
        let (mut session, id) = part();
        let mut edit = session.edit_part(id.clone()).unwrap();
        let created = revolve(&mut edit, half_ellipse(), extent)
            .into_created()
            .unwrap();
        assert_eq!(face_count(&session, &id, &created.body()), faces);
        assert_usable(&mut session, &id, &created, share * whole);
    }
}

fn fault(outcome: &SolidOutcome) -> (RegionFaultKind, [Option<usize>; 2], [Option<usize>; 2]) {
    match outcome.refusal() {
        Some(SolidRefusal::InvalidRegion(f)) => (f.kind(), f.loops(), f.segments()),
        other => panic!("{other:?}"),
    }
}

#[test]
fn outlines_that_cannot_be_swept_are_refused_by_type() {
    use RegionFaultKind as Kind;
    let (mut session, id) = part();
    let mut edit = session.edit_part(id).unwrap();
    let up = ExtrudeExtent::Forward(1.0);
    // A closed Bézier curve that comes back to its start at an angle.
    let corner = RegionSegment::ClosedSpline {
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        points: vec![p(0.0, 0.0), p(2.0, 0.0), p(0.0, 2.0), p(0.0, 0.0)],
        weights: None,
    };
    let bad_knots = RegionSegment::Spline {
        degree: 3,
        knots: vec![0.0, 1.0],
        points: vec![p(1.0, 1.0), p(0.0, 0.0)],
        weights: None,
    };
    let repeated = RegionSegment::Through {
        points: vec![p(1.0, 1.0), p(1.0, 1.0), p(0.0, 0.0)],
        tangents: [None, None],
    };
    let at = |segment| ([Some(0), None], [Some(segment), None]);
    let one = |outer| PlanarRegion::new(outer);
    let cases = [
        (one(vec![corner]), Kind::SplineCorner, at(0)),
        (
            one(vec![line(2.0, 0.0), bad_knots]),
            Kind::InvalidSpline,
            at(1),
        ),
        (
            one(vec![line(2.0, 0.0), repeated]),
            Kind::InvalidSpline,
            at(1),
        ),
        // Two ellipses that cross, and one beside the other.
        (
            one(vec![ellipse(1.5, 0.8)]).with_hole(vec![ellipse(1.0, 0.9)]),
            Kind::LoopsIntersect,
            ([Some(0), Some(1)], [None; 2]),
        ),
        (
            one(vec![ellipse(1.5, 0.8)]).with_circle_hole(p(5.0, 0.0), 0.5),
            Kind::HoleOutsideOuter,
            ([Some(1), None], [None; 2]),
        ),
        (
            one(vec![ellipse(1.5, 0.8), line(0.0, 0.0)]),
            Kind::CircleNotAlone,
            at(0),
        ),
    ];
    for (region, kind, (loops, segments)) in cases {
        let found = fault(&extrude(&mut edit, region, up));
        assert_eq!(found, (kind, loops, segments));
    }
    let across = revolve(&mut edit, one(vec![ellipse(1.5, 0.8)]), RevolveExtent::Full);
    assert_eq!(fault(&across).0, Kind::CrossesAxis);
    let flat = extrude(&mut edit, half_ellipse(), ExtrudeExtent::Forward(0.0));
    assert_eq!(fault(&flat).0, Kind::InvalidDimension);
}

/// What takes lines and circular arcs only names the first other segment.
#[test]
fn drafts_walls_offsets_and_path_sweeps_refuse_free_form_segments() {
    let (mut session, id) = part();
    let mut edit = session.edit_part(id).unwrap();
    let region = PlanarRegion::polygon(&[p(0.0, 0.0), p(9.0, 0.0), p(9.0, 9.0), p(0.0, 9.0)])
        .with_hole(half_ellipse().outer().to_vec());
    let expected = (
        RegionFaultKind::FreeFormSegment,
        [Some(1), None],
        [Some(1), None],
    );
    let request = || ExtrudeRegionRequest::new(tilted(), region.clone(), 1.0);
    let draft = Draft {
        angle: 0.1,
        plane: build::DraftPlane::Through,
    };
    for request in [request().with_draft(draft), request().with_wall(0.1, 0.1)] {
        let outcome = edit.extrude_region(request).unwrap().into_result().unwrap();
        assert_eq!(fault(&outcome), expected);
    }
    let faults = [
        region.offset(0.1).unwrap_err(),
        region.offset_mitred(0.1).unwrap_err(),
        region.walls(0.1, 0.1).unwrap_err(),
    ];
    for f in faults {
        assert_eq!((f.kind(), f.loops(), f.segments()), expected);
    }
    let stroke = PlanarRegion::stroke(p(0.0, 0.0), &[bezier(&[(1.0, 0.0), (1.0, 1.0)])], 0.1);
    assert_eq!(stroke.unwrap_err().kind(), expected.0);
    let path = vec![SweepPathSegment::Line { length: 1.0 }];
    let swept = edit
        .sweep_region(SweepRegionRequest::new(tilted(), region, path))
        .unwrap()
        .into_result()
        .unwrap();
    let (kind, loops, segments) = expected;
    assert_eq!(
        swept.refusal(),
        Some(&crate::SweepRefusal::InvalidRegion {
            kind,
            loops,
            segments
        })
    );
}

/// An extruded ellipse with its caps, wall and upper rim, and a block that
/// cuts into it.
struct Oval {
    session: Session,
    part: PartId,
    body: BodyId,
    block: BodyId,
    cap: FaceId,
    side: FaceId,
    rim: EdgeId,
}

fn oval() -> Oval {
    let (mut session, part) = part();
    let mut edit = session.edit_part(part.clone()).unwrap();
    let region = PlanarRegion::new(vec![ellipse(1.5, 0.8)]);
    let created = extrude(&mut edit, region, ExtrudeExtent::Forward(2.0))
        .into_created()
        .unwrap();
    let block = edit
        .create_block(BlockRequest::new(tilted(), [1.0; 3]))
        .unwrap()
        .into_result()
        .unwrap()
        .body();
    let lineage = created.lineage().unwrap();
    let rim = EdgeSource::End {
        loop_index: 0,
        segment: 0,
    };
    Oval {
        body: created.body(),
        block,
        cap: lineage.face(FaceSource::EndCap).unwrap(),
        side: lineage.face(side(0, 0)).unwrap(),
        rim: lineage.edge(rim).unwrap(),
        session,
        part,
    }
}

/// Outcome of an operation as text without the opaque handles.
fn told<T: core::fmt::Debug>(outcome: crate::Result<crate::OperationOutcome<T>>) -> String {
    format!("{:?}", outcome.unwrap().into_result().unwrap())
}

macro_rules! refuses {
    ($name:ident, $edit:ident, $o:ident, $call:expr, $refusal:pat) => {
        #[test]
        fn $name() {
            let mut $o = oval();
            let mut $edit = $o.session.edit_part($o.part.clone()).unwrap();
            let outcome = $call.unwrap().into_result().unwrap();
            assert!(matches!(outcome.refusal(), Some($refusal)), "{outcome:?}");
        }
    };
}

// Today's refusals, one operation each: they flip when the operation takes
// spline carriers.
refuses!(
    blending_the_rim_is_refused,
    edit,
    o,
    edit.blend_edges(BlendEdgesRequest::new(
        o.body.clone(),
        vec![o.rim.clone()],
        EdgeBlendShape::Chamfer { distance: 0.1 }
    )),
    crate::BlendRefusal::BodyOutsideDomain
);
refuses!(
    offsetting_the_wall_is_refused,
    edit,
    o,
    edit.offset_faces(OffsetFacesRequest::new(
        o.body.clone(),
        vec![(o.side.clone(), 0.1)]
    )),
    crate::ShellRefusal::NonRepresentableMeeting { .. }
);
refuses!(
    shelling_is_refused,
    edit,
    o,
    edit.shell_body(ShellBodyRequest::new(
        o.body.clone(),
        vec![o.cap.clone()],
        0.1
    )),
    crate::ShellRefusal::NonRepresentableMeeting { .. }
);
refuses!(
    drafting_the_wall_is_refused,
    edit,
    o,
    edit.draft_faces(DraftFacesRequest::new(
        o.body.clone(),
        vec![o.side.clone()],
        tilted().z(),
        tilted(),
        0.1
    )),
    crate::LocalOpRefusal::NotDraftable { .. }
);
refuses!(
    moving_a_cap_is_refused,
    edit,
    o,
    edit.move_faces(MoveFacesRequest::new(
        o.body.clone(),
        vec![o.cap.clone()],
        Transform::translation(tilted().z() * 0.1).unwrap()
    )),
    crate::LocalOpRefusal::NonRepresentableMeeting { .. }
);
/// The oval's box, section, distance and mesh by the formulas of the
/// elliptic cylinder with semi-axes 1.5 and 0.8 about (1, 0.5).
#[test]
fn an_oval_is_meshed_and_answers_queries() {
    let o = oval();
    let view = o.session.part(o.part.clone()).unwrap();
    let area = PI * 1.5 * 0.8;
    // Extents along the sketch axes, the major axis at (0.6, 0.8).
    let half = [(0.6, 0.8), (0.8, 0.6)]
        .map(|(c, s): (f64, f64)| ((1.5 * c).powi(2) + (0.8 * s).powi(2)).sqrt());
    let request = BodyBoundsRequest::new(o.body.clone()).in_frame(tilted());
    let found = view.body_bounds(request).unwrap().into_result().unwrap();
    let bounds = found.bounds().unwrap();
    let low = [1.0 - half[0], 0.5 - half[1], 0.0];
    let high = [1.0 + half[0], 0.5 + half[1], 2.0];
    for k in 0..3 {
        assert!((bounds.min().to_array()[k] - low[k]).abs() < 1e-9);
        assert!((bounds.max().to_array()[k] - high[k]).abs() < 1e-9);
    }

    let across = tilted().with_origin(tilted().point_at(0.0, 0.0, 1.0));
    let request = PlaneSectionRequest::new(o.body.clone(), across);
    let found = view.section_body(request).unwrap().into_result().unwrap();
    let section = found.section().unwrap();
    assert!((section.area() - area).abs() < 1e-8);
    let outer = section.regions()[0].outer();
    let spline = |p: &crate::PlaneSectionPiece| matches!(p, crate::PlaneSectionPiece::Spline(_));
    assert!(outer.iter().all(spline), "{outer:?}");

    let request = BodyInquiryRequest::new(o.body.clone());
    let found = view.inquire_body(request).unwrap().into_result().unwrap();
    // Beyond the end of the major axis.
    let beyond = tilted().point_at(1.0 + 0.6 * 1.9, 0.5 + 0.8 * 1.9, 1.0);
    let near = found.inquiry().unwrap().closest_point(beyond).unwrap();
    assert!((near.distance - 0.4).abs() < 1e-9);
    assert_eq!(near.entity, crate::BoundaryEntity::Face(o.side.clone()));

    let request = MeshBodyRequest::new(o.body.clone(), MeshOptions::new(0.001));
    let found = view.mesh_body(request).unwrap().into_result().unwrap();
    let mesh = found.meshed().unwrap().mesh();
    let volume: f64 = mesh
        .triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions()[i as usize]);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    assert!(volume < 2.0 * area && volume > 1.99 * area, "{volume}");
}

#[test]
fn the_embedding_check_is_undecided() {
    let o = oval();
    let view = o.session.part(o.part.clone()).unwrap();
    let request = BodyEmbeddingRequest::new(o.body.clone());
    let found = told(view.check_body_embedding(request));
    assert!(found.starts_with("Undecided"), "{found}");
}

/// The file is read back as the volume OpenCascade finds in it
/// (`scripts/oracle/occt/step_spline_reference.py`: one valid solid,
/// integrated on small pieces), which is that of the ellipse, `2.4 π`.
#[test]
fn step_export_reads_back() {
    let mut o = oval();
    let view = o.session.part(o.part.clone()).unwrap();
    let outcome = view
        .export_step(ExportStepRequest::new(vec![o.body.clone()]))
        .unwrap()
        .into_result()
        .unwrap();
    let text = outcome.written().expect("written").text().to_owned();
    let other = o.session.create_part();
    let outcome = o
        .session
        .edit_part(other.clone())
        .unwrap()
        .import_step(crate::ImportStepRequest::new(text.as_bytes()))
        .unwrap()
        .into_result()
        .unwrap();
    let body = outcome.imported().expect("imported").bodies()[0].clone();
    near(volume(&o.session, &other, &body), 7.539822368615417);
}

/// Certified properties and distances need a body Full can prove valid.
#[test]
fn certified_properties_and_distances_are_refused() {
    let o = oval();
    let view = o.session.part(o.part.clone()).unwrap();
    let request = crate::BodyPropertiesRequest::new(o.body.clone());
    let found = told(view.body_properties(request));
    assert!(
        found.starts_with("Refused { reason: BodyNotFullValid"),
        "{found}"
    );
    let request = crate::BodyDistanceRequest::new(o.body.clone(), o.block.clone());
    let found = told(view.body_distance(request));
    assert!(
        found.starts_with("Refused { reason: BodyNotFullValid"),
        "{found}"
    );
}

#[test]
fn booleans_are_refused() {
    let mut o = oval();
    let mut edit = o.session.edit_part(o.part.clone()).unwrap();
    for (left, right, operand) in [(&o.body, &o.block, "Left"), (&o.block, &o.body, "Right")] {
        let cut = |strategy| {
            let op = BooleanOperation::Subtract;
            BooleanBodiesRequest::new(op, left.clone(), right.clone()).with_strategy(strategy)
        };
        let general = format!("Refused(General(OperandInvalid {{ operand: {operand} }}))");
        for strategy in [
            BooleanStrategy::General,
            BooleanStrategy::CertifiedThenGeneral,
        ] {
            assert_eq!(told(edit.boolean_bodies(cut(strategy))), general);
        }
        let certified = told(edit.boolean_bodies(cut(BooleanStrategy::Certified)));
        assert!(
            certified.starts_with("Refused(UnsupportedOperand"),
            "{certified}"
        );
    }
    let tools = BooleanToolsRequest::subtract(o.block.clone(), vec![o.body.clone()]);
    let found = told(edit.boolean_tools(tools));
    assert!(found.starts_with("Refused { tool: Some(0)"), "{found}");
}

/// Rigid motions and mirrors work: they carry the splines along.
#[test]
fn transforms_carry_spline_faces() {
    let mut o = oval();
    let mut edit = o.session.edit_part(o.part.clone()).unwrap();
    let motion = Transform::rotation(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.6, 0.8), 0.7);
    let moved = edit
        .transform_body(TransformBodyRequest::new(o.body.clone(), motion.unwrap()))
        .unwrap()
        .into_result()
        .unwrap();
    let mirrored = edit
        .mirror_body(MirrorBodyRequest::new(
            o.body.clone(),
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        ))
        .unwrap()
        .into_result()
        .unwrap();
    for outcome in [moved, mirrored] {
        let created = outcome.into_created().unwrap();
        let [body] = created.bodies() else {
            panic!("one body expected")
        };
        near(volume(&o.session, &o.part, body), 2.0 * PI * 1.5 * 0.8);
    }
}
