//! Face-level and body-level evidence for the general plane-layout proof.
//!
//! Bodies are straight prisms over arbitrary line/arc/circle profiles,
//! assembled through the public analytic shell adapter. Expected volumes are
//! independent closed forms (polygon, sector, and disk areas times height).

use super::general_plane_layout::{PlaneLayoutVerdict, certify_general_plane_layout};
use super::{LoopContainment, LoopLayoutViolation, certify_face_loop_layout};
use crate::analytic_shell::{
    AnalyticEdgeKey, AnalyticFaceKey, AnalyticPcurveUse, AnalyticShellClosedEdge,
    AnalyticShellCurve, AnalyticShellEdge, AnalyticShellFace, AnalyticShellFin, AnalyticShellInput,
    AnalyticShellLoop, AnalyticShellPcurve, AnalyticShellSurface, AnalyticShellVertex,
    AnalyticVertexKey,
};
use crate::body_properties::{
    BodyPropertiesBudgetProfile, BodyPropertiesOutcome, certify_body_properties_in_scope,
};
use crate::check::{
    CheckLevel, CheckOutcome, CheckReport, FaultKind, VerificationGapKind, check_body_report,
};
use crate::entity::{BodyId, EntityRef, FaceDomain, FaceId, Sense};
use crate::geom::SurfaceGeom;
use crate::store::Store;
use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use kcore::operation::{OperationContext, OperationScope, SessionPolicy};
use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Curve, Line};
use kgeom::curve2d::{Circle2d, Line2d};
use kgeom::frame::Frame;
use kgeom::param::ParamRange;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use kgraph::AffineParamMap1d;

/// One profile piece, traversed in top view with the material on its left.
#[derive(Debug, Clone, Copy)]
pub(super) enum Piece {
    /// Straight edge from this vertex to the next piece's start vertex.
    Line(Point2),
    /// Arc of `(center, radius)` from angle `from` to angle `to`;
    /// counterclockwise iff `from < to`. Its end is the next start vertex.
    Arc {
        center: Point2,
        radius: f64,
        from: f64,
        to: f64,
    },
}

/// One closed profile loop.
#[derive(Debug, Clone)]
pub(super) enum ProfileLoop {
    Pieces(Vec<Piece>),
    Circle {
        center: Point2,
        radius: f64,
        ccw: bool,
    },
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn map(scale: f64, offset: f64) -> AffineParamMap1d {
    AffineParamMap1d::new(scale, offset).unwrap()
}

fn flip(sense: Sense) -> Sense {
    if sense.is_forward() {
        Sense::Reversed
    } else {
        Sense::Forward
    }
}

fn polar(center: Point2, radius: f64, angle: f64) -> Point2 {
    let (sin, cos) = kcore::math::sincos(angle);
    Point2::new(center.x + radius * cos, center.y + radius * sin)
}

fn start_vertex(piece: Piece) -> Point2 {
    match piece {
        Piece::Line(point) => point,
        Piece::Arc {
            center,
            radius,
            from,
            ..
        } => polar(center, radius, from),
    }
}

fn plane_line_use(
    edge: AnalyticEdgeKey,
    sense: Sense,
    plane: Plane,
    line: Line,
) -> AnalyticShellFin {
    let origin = plane.frame().to_local(line.origin());
    let direction = line.dir();
    let local = Vec2::new(
        direction.dot(plane.frame().x()),
        direction.dot(plane.frame().y()),
    );
    AnalyticShellFin::new(
        edge,
        sense,
        AnalyticPcurveUse::new(
            AnalyticShellPcurve::Line(Line2d::new(Point2::new(origin.x, origin.y), local).unwrap()),
            map(1.0, 0.0),
        ),
    )
}

fn plane_circle_use(
    edge: AnalyticEdgeKey,
    sense: Sense,
    plane: Plane,
    circle: Circle,
) -> AnalyticShellFin {
    let center = plane.frame().to_local(circle.frame().origin());
    let local_x = Vec2::new(
        circle.frame().x().dot(plane.frame().x()),
        circle.frame().x().dot(plane.frame().y()),
    );
    let local_y = Vec2::new(
        circle.frame().y().dot(plane.frame().x()),
        circle.frame().y().dot(plane.frame().y()),
    );
    let scale = if local_x.perp().dot(local_y) > 0.0 {
        1.0
    } else {
        -1.0
    };
    AnalyticShellFin::new(
        edge,
        sense,
        AnalyticPcurveUse::new(
            AnalyticShellPcurve::Circle(
                Circle2d::new(Point2::new(center.x, center.y), circle.radius(), local_x).unwrap(),
            ),
            map(scale, 0.0),
        ),
    )
}

fn cylinder_line_use(
    edge: AnalyticEdgeKey,
    sense: Sense,
    origin: Point2,
    direction: Vec2,
) -> AnalyticShellFin {
    AnalyticShellFin::new(
        edge,
        sense,
        AnalyticPcurveUse::new(
            AnalyticShellPcurve::Line(Line2d::new(origin, direction).unwrap()),
            map(1.0, 0.0),
        ),
    )
}

#[derive(Default)]
struct Builder {
    vertices: Vec<AnalyticShellVertex>,
    edges: Vec<AnalyticShellEdge>,
    closed: Vec<AnalyticShellClosedEdge>,
    faces: Vec<AnalyticShellFace>,
    top: Vec<AnalyticShellLoop>,
    bottom: Vec<AnalyticShellLoop>,
    next_vertex: u64,
    next_edge: u64,
    next_face: u64,
}

impl Builder {
    fn vertex(&mut self, point: Point3) -> AnalyticVertexKey {
        let key = AnalyticVertexKey::new(self.next_vertex);
        self.next_vertex += 1;
        self.vertices.push(AnalyticShellVertex::new(key, point));
        key
    }

    fn edge_key(&mut self) -> AnalyticEdgeKey {
        let key = AnalyticEdgeKey::new(self.next_edge);
        self.next_edge += 1;
        key
    }

    fn face(
        &mut self,
        surface: AnalyticShellSurface,
        sense: Sense,
        domain: FaceDomain,
        loops: Vec<AnalyticShellLoop>,
    ) {
        let key = AnalyticFaceKey::new(self.next_face);
        self.next_face += 1;
        self.faces
            .push(AnalyticShellFace::new(key, surface, sense, domain, loops));
    }
}

/// Straight prism over `loops` from z = 0 to z = `height`.
pub(super) fn prism(loops: &[ProfileLoop], height: f64) -> AnalyticShellInput {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let top_plane = Plane::new(Frame::world().with_origin(Point3::new(0.0, 0.0, height)));
    let bottom_plane =
        Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), -z, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let mut builder = Builder::default();
    let mut extent = 1.0_f64;
    for loop_ in loops {
        match loop_ {
            ProfileLoop::Pieces(pieces) => {
                for &piece in pieces {
                    let vertex = start_vertex(piece);
                    extent = extent.max(vertex.x.abs()).max(vertex.y.abs());
                    if let Piece::Arc { center, radius, .. } = piece {
                        extent = extent
                            .max(center.x.abs() + radius)
                            .max(center.y.abs() + radius);
                    }
                }
                add_piece_loop(&mut builder, pieces, height, top_plane, bottom_plane);
            }
            &ProfileLoop::Circle {
                center,
                radius,
                ccw,
            } => {
                extent = extent
                    .max(center.x.abs() + radius)
                    .max(center.y.abs() + radius);
                add_circle_loop(&mut builder, center, radius, ccw, height);
            }
        }
    }
    let cap_domain = || {
        let bound = extent + 1.0;
        FaceDomain::from_bounds(-bound, bound, -bound, bound).unwrap()
    };
    let top = core::mem::take(&mut builder.top);
    let bottom = core::mem::take(&mut builder.bottom);
    builder.face(
        AnalyticShellSurface::Plane(top_plane),
        Sense::Forward,
        cap_domain(),
        top,
    );
    builder.face(
        AnalyticShellSurface::Plane(bottom_plane),
        Sense::Forward,
        cap_domain(),
        bottom,
    );
    AnalyticShellInput::new(builder.vertices, builder.edges, builder.faces)
        .with_closed_edges(builder.closed)
}

/// Shared vertices, rulings, and cap planes of one prism side loop.
struct Ring {
    bottom: Vec<Point3>,
    bottom_keys: Vec<AnalyticVertexKey>,
    top_keys: Vec<AnalyticVertexKey>,
    rulings: Vec<(AnalyticEdgeKey, Line)>,
    height: f64,
    top_plane: Plane,
    bottom_plane: Plane,
}

type CapFins = (Vec<AnalyticShellFin>, Vec<AnalyticShellFin>);

fn add_piece_loop(
    builder: &mut Builder,
    pieces: &[Piece],
    height: f64,
    top_plane: Plane,
    bottom_plane: Plane,
) {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let count = pieces.len();
    let bottom = pieces
        .iter()
        .map(|&piece| {
            let point = start_vertex(piece);
            Point3::new(point.x, point.y, 0.0)
        })
        .collect::<Vec<_>>();
    let bottom_keys = bottom
        .iter()
        .map(|&point| builder.vertex(point))
        .collect::<Vec<_>>();
    let top_keys = bottom
        .iter()
        .map(|&point| builder.vertex(point + z * height))
        .collect::<Vec<_>>();
    let mut rulings = Vec::with_capacity(count);
    for index in 0..count {
        let key = builder.edge_key();
        let line = Line::new(bottom[index], z).unwrap();
        builder.edges.push(AnalyticShellEdge::new(
            key,
            [bottom_keys[index], top_keys[index]],
            AnalyticShellCurve::Line(line),
            ParamRange::new(0.0, height),
        ));
        rulings.push((key, line));
    }
    let ring = Ring {
        bottom,
        bottom_keys,
        top_keys,
        rulings,
        height,
        top_plane,
        bottom_plane,
    };
    let mut fins: CapFins = (Vec::with_capacity(count), Vec::with_capacity(count));
    for (index, &piece) in pieces.iter().enumerate() {
        let next = (index + 1) % count;
        match piece {
            Piece::Line(_) => add_line_piece(builder, &ring, [index, next], &mut fins),
            Piece::Arc {
                center,
                radius,
                from,
                to,
            } => add_arc_piece(
                builder,
                &ring,
                [index, next],
                (center, radius, from, to),
                &mut fins,
            ),
        }
    }
    fins.1.reverse();
    builder.top.push(AnalyticShellLoop::new(fins.0));
    builder.bottom.push(AnalyticShellLoop::new(fins.1));
}

fn add_line_piece(
    builder: &mut Builder,
    ring: &Ring,
    [index, next]: [usize; 2],
    fins: &mut CapFins,
) {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let Ring {
        bottom,
        bottom_keys,
        top_keys,
        rulings,
        height,
        top_plane,
        bottom_plane,
    } = ring;
    let height = *height;
    let (top_plane, bottom_plane) = (*top_plane, *bottom_plane);
    let (bottom_key, top_key) = (builder.edge_key(), builder.edge_key());
    let delta = bottom[next] - bottom[index];
    let length = delta.norm();
    let bottom_line = Line::new(bottom[index], delta).unwrap();
    let top_line = Line::new(bottom[index] + z * height, delta).unwrap();
    for (key, line, keys) in [
        (
            bottom_key,
            bottom_line,
            [bottom_keys[index], bottom_keys[next]],
        ),
        (top_key, top_line, [top_keys[index], top_keys[next]]),
    ] {
        builder.edges.push(AnalyticShellEdge::new(
            key,
            keys,
            AnalyticShellCurve::Line(line),
            ParamRange::new(0.0, length),
        ));
    }
    fins.0
        .push(plane_line_use(top_key, Sense::Forward, top_plane, top_line));
    fins.1.push(plane_line_use(
        bottom_key,
        Sense::Reversed,
        bottom_plane,
        bottom_line,
    ));
    let direction = bottom_line.dir();
    let normal = Vec3::new(direction.y, -direction.x, 0.0);
    let side = Plane::new(Frame::new(bottom[index], normal, direction).unwrap());
    let side_loop = AnalyticShellLoop::new(vec![
        plane_line_use(bottom_key, Sense::Forward, side, bottom_line),
        plane_line_use(rulings[next].0, Sense::Forward, side, rulings[next].1),
        plane_line_use(top_key, Sense::Reversed, side, top_line),
        plane_line_use(rulings[index].0, Sense::Reversed, side, rulings[index].1),
    ]);
    builder.face(
        AnalyticShellSurface::Plane(side),
        Sense::Forward,
        FaceDomain::from_bounds(-1.0, length + 1.0, -1.0, height + 1.0).unwrap(),
        vec![side_loop],
    );
}

fn add_arc_piece(
    builder: &mut Builder,
    ring: &Ring,
    [index, next]: [usize; 2],
    (center, radius, from, to): (Point2, f64, f64, f64),
    fins: &mut CapFins,
) {
    let Ring {
        bottom: _,
        bottom_keys,
        top_keys,
        rulings,
        height,
        top_plane,
        bottom_plane,
    } = ring;
    let height = *height;
    let (top_plane, bottom_plane) = (*top_plane, *bottom_plane);
    let (bottom_key, top_key) = (builder.edge_key(), builder.edge_key());
    let ccw = from < to;
    let (lo, hi) = (from.min(to), from.max(to));
    let base = Frame::world().with_origin(Point3::new(center.x, center.y, 0.0));
    let top_frame = base.with_origin(Point3::new(center.x, center.y, height));
    let bottom_circle = Circle::new(base, radius).unwrap();
    let top_circle = Circle::new(top_frame, radius).unwrap();
    let (lo_index, hi_index) = if ccw { (index, next) } else { (next, index) };
    for (key, circle, keys) in [
        (
            bottom_key,
            bottom_circle,
            [bottom_keys[lo_index], bottom_keys[hi_index]],
        ),
        (
            top_key,
            top_circle,
            [top_keys[lo_index], top_keys[hi_index]],
        ),
    ] {
        builder.edges.push(AnalyticShellEdge::new(
            key,
            keys,
            AnalyticShellCurve::Circle(circle),
            ParamRange::new(lo, hi),
        ));
    }
    let travel = if ccw { Sense::Forward } else { Sense::Reversed };
    fins.0
        .push(plane_circle_use(top_key, travel, top_plane, top_circle));
    fins.1.push(plane_circle_use(
        bottom_key,
        flip(travel),
        bottom_plane,
        bottom_circle,
    ));
    let ruling = |key, sense, longitude| {
        cylinder_line_use(key, sense, p(longitude, 0.0), Vec2::new(0.0, 1.0))
    };
    let arc = |key, sense, level| cylinder_line_use(key, sense, p(0.0, level), Vec2::new(1.0, 0.0));
    let (lo_ruling, hi_ruling) = (rulings[lo_index].0, rulings[hi_index].0);
    let side_loop = if ccw {
        vec![
            ruling(lo_ruling, Sense::Reversed, lo),
            arc(bottom_key, Sense::Forward, 0.0),
            ruling(hi_ruling, Sense::Forward, hi),
            arc(top_key, Sense::Reversed, height),
        ]
    } else {
        vec![
            ruling(lo_ruling, Sense::Forward, lo),
            arc(top_key, Sense::Forward, height),
            ruling(hi_ruling, Sense::Reversed, hi),
            arc(bottom_key, Sense::Reversed, 0.0),
        ]
    };
    builder.face(
        AnalyticShellSurface::Cylinder(Cylinder::new(base, radius).unwrap()),
        travel,
        FaceDomain::from_bounds(lo, hi, 0.0, height).unwrap(),
        vec![AnalyticShellLoop::new(side_loop)],
    );
}

fn add_circle_loop(builder: &mut Builder, center: Point2, radius: f64, ccw: bool, height: f64) {
    let base = Frame::world().with_origin(Point3::new(center.x, center.y, 0.0));
    let top_frame = base.with_origin(Point3::new(center.x, center.y, height));
    let bottom_circle = Circle::new(base, radius).unwrap();
    let top_circle = Circle::new(top_frame, radius).unwrap();
    let (bottom_key, top_key) = (builder.edge_key(), builder.edge_key());
    let full = bottom_circle.param_range();
    builder.closed.push(AnalyticShellClosedEdge::new(
        bottom_key,
        AnalyticShellCurve::Circle(bottom_circle),
        full,
    ));
    builder.closed.push(AnalyticShellClosedEdge::new(
        top_key,
        AnalyticShellCurve::Circle(top_circle),
        full,
    ));
    let travel = if ccw { Sense::Forward } else { Sense::Reversed };
    let cap_use = |edge, sense, center: Point2, scale, offset| {
        AnalyticShellFin::new(
            edge,
            sense,
            AnalyticPcurveUse::new(
                AnalyticShellPcurve::Circle(
                    Circle2d::new(center, radius, Vec2::new(1.0, 0.0)).unwrap(),
                ),
                map(scale, offset),
            )
            .with_closure_winding([0, 0]),
        )
    };
    builder.top.push(AnalyticShellLoop::new(vec![cap_use(
        top_key, travel, center, 1.0, 0.0,
    )]));
    builder.bottom.push(AnalyticShellLoop::new(vec![cap_use(
        bottom_key,
        flip(travel),
        p(center.x, -center.y),
        -1.0,
        TAU,
    )]));
    let ring = |edge, sense, level| {
        AnalyticShellFin::new(
            edge,
            sense,
            AnalyticPcurveUse::new(
                AnalyticShellPcurve::Line(Line2d::new(p(0.0, level), Vec2::new(1.0, 0.0)).unwrap()),
                map(1.0, 0.0),
            )
            .with_closure_winding([1, 0]),
        )
    };
    builder.face(
        AnalyticShellSurface::Cylinder(Cylinder::new(base, radius).unwrap()),
        travel,
        FaceDomain::from_bounds(0.0, TAU, 0.0, height).unwrap(),
        vec![
            AnalyticShellLoop::new(vec![ring(bottom_key, travel, 0.0)]),
            AnalyticShellLoop::new(vec![ring(top_key, flip(travel), height)]),
        ],
    );
}

/// Counterclockwise polygon or clockwise hole from vertices.
pub(super) fn polygon(points: &[[f64; 2]]) -> ProfileLoop {
    ProfileLoop::Pieces(points.iter().map(|&[x, y]| Piece::Line(p(x, y))).collect())
}

pub(super) fn hole_circle(x: f64, y: f64, radius: f64) -> ProfileLoop {
    ProfileLoop::Circle {
        center: p(x, y),
        radius,
        ccw: false,
    }
}

/// Clockwise slot hole: two horizontal lines and two semicircular ends.
fn slot_hole(left: f64, right: f64, y: f64, radius: f64) -> ProfileLoop {
    ProfileLoop::Pieces(vec![
        Piece::Line(p(left, y + radius)),
        Piece::Arc {
            center: p(right, y),
            radius,
            from: 2.5 * PI,
            to: 1.5 * PI,
        },
        Piece::Line(p(right, y - radius)),
        Piece::Arc {
            center: p(left, y),
            radius,
            from: 1.5 * PI,
            to: FRAC_PI_2,
        },
    ])
}

struct Built<'s> {
    store: &'s Store,
    body: BodyId,
    caps: [FaceId; 2],
}

/// Assemble the prism in a transaction and run `inspect` on the candidate
/// before the transaction rolls back.
fn with_built<R>(loops: &[ProfileLoop], height: f64, inspect: impl FnOnce(&Built<'_>) -> R) -> R {
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let output = transaction
        .assemble_analytic_shell(&prism(loops, height), 1.0e-12)
        .unwrap();
    let store = transaction.store();
    let caps = store
        .get(output.shell())
        .unwrap()
        .faces
        .iter()
        .copied()
        .filter(|&face| {
            let face = store.get(face).unwrap();
            face.loops.len() == loops.len()
                && matches!(store.get(face.surface).unwrap(), SurfaceGeom::Plane(_))
        })
        .collect::<Vec<_>>();
    let built = Built {
        store,
        body: output.body(),
        caps: [caps[0], caps[1]],
    };
    inspect(&built)
}

fn full(built: &Built<'_>) -> CheckReport {
    check_body_report(built.store, built.body, CheckLevel::Full).unwrap()
}

fn certified_volume(built: &Built<'_>) -> (f64, f64) {
    let session = SessionPolicy::v1();
    let context = OperationContext::new(&session, Tolerances::default())
        .unwrap()
        .with_family_budget_defaults(BodyPropertiesBudgetProfile::v1_defaults());
    let mut scope = OperationScope::new(&context);
    match certify_body_properties_in_scope(built.store, built.body, &mut scope).unwrap() {
        BodyPropertiesOutcome::Certified { properties, .. } => {
            (properties.volume().lower(), properties.volume().upper())
        }
        BodyPropertiesOutcome::Refused { reason, full_check } => {
            panic!("volume refused: {reason:?} {full_check:?}")
        }
    }
}

/// Whether a proof that existed before the general layout proof already
/// certifies this face.
fn specialized_layout_certifies(store: &Store, face: FaceId) -> bool {
    super::certify_loop_containment(store, &store.get(face).unwrap().loops).unwrap()
        == LoopContainment::Certified
        || super::certify_convex_polygon_circle_face(store, face).unwrap()
        || super::certify_analytic_face_layout(store, face).unwrap()
}

fn assert_valid_with_volume(
    name: &str,
    loops: &[ProfileLoop],
    height: f64,
    area: f64,
    previously_certified: bool,
) {
    with_built(loops, height, |built| {
        for cap in built.caps {
            assert_eq!(
                specialized_layout_certifies(built.store, cap),
                previously_certified,
                "{name}: specialized proofs"
            );
            assert!(
                matches!(
                    certify_general_plane_layout(built.store, cap).unwrap(),
                    PlaneLayoutVerdict::Embedded {
                        misoriented: None,
                        ..
                    }
                ),
                "{name}: general layout"
            );
            assert_eq!(
                certify_face_loop_layout(built.store, cap).unwrap(),
                LoopContainment::Certified,
                "{name}"
            );
        }
        let report = full(built);
        assert_eq!(report.outcome(), CheckOutcome::Valid, "{name}: {report:?}");
        let (lower, upper) = certified_volume(built);
        let expected = area * height;
        let slack = 1.0e-9 * expected.abs().max(1.0);
        assert!(
            lower - slack <= expected && expected <= upper + slack,
            "{name}: volume [{lower}, {upper}] vs closed form {expected}"
        );
    });
}

fn l_shape() -> ProfileLoop {
    polygon(&[
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.5],
        [1.5, 1.5],
        [1.5, 4.0],
        [0.0, 4.0],
    ])
}

fn rounded_rectangle(width: f64, height: f64, radius: f64) -> ProfileLoop {
    let corner = |x, y, from: f64| Piece::Arc {
        center: p(x, y),
        radius,
        from,
        to: from + FRAC_PI_2,
    };
    ProfileLoop::Pieces(vec![
        Piece::Line(p(radius, 0.0)),
        corner(width - radius, radius, 1.5 * PI),
        Piece::Line(p(width, radius)),
        corner(width - radius, height - radius, 0.0),
        Piece::Line(p(width - radius, height)),
        corner(radius, height - radius, FRAC_PI_2),
        Piece::Line(p(0.0, height - radius)),
        corner(radius, radius, PI),
    ])
}

/// Annular sector from 45 to 315 degrees: a non-convex "C" with arc sides.
fn c_shape(inner: f64, outer: f64) -> ProfileLoop {
    let origin = p(0.0, 0.0);
    ProfileLoop::Pieces(vec![
        Piece::Arc {
            center: origin,
            radius: outer,
            from: FRAC_PI_4,
            to: 7.0 * FRAC_PI_4,
        },
        Piece::Line(polar(origin, outer, 7.0 * FRAC_PI_4)),
        Piece::Arc {
            center: origin,
            radius: inner,
            from: 7.0 * FRAC_PI_4,
            to: FRAC_PI_4,
        },
        Piece::Line(polar(origin, inner, FRAC_PI_4)),
    ])
}

#[test]
fn general_layouts_are_full_valid_with_closed_form_volume() {
    let disk = |radius: f64| PI * radius * radius;
    let slot = |length: f64, radius: f64| 2.0 * radius * length + disk(radius);
    // The flag records whether a pre-existing specialized proof already
    // certified the face; every case is also asserted against the general
    // proof directly.
    let cases: Vec<(&str, Vec<ProfileLoop>, f64, bool)> = vec![
        (
            "L-shape with circular hole",
            vec![l_shape(), hole_circle(0.75, 3.0, 0.5)],
            9.75 - disk(0.5),
            false,
        ),
        (
            "rectangle with slot hole",
            vec![
                polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 3.0], [0.0, 3.0]]),
                slot_hole(1.5, 3.5, 1.5, 0.5),
            ],
            15.0 - slot(2.0, 0.5),
            true,
        ),
        (
            "L-shape with slot and circular holes",
            vec![
                l_shape(),
                slot_hole(2.2, 3.3, 0.75, 0.4),
                hole_circle(0.75, 3.0, 0.5),
            ],
            9.75 - slot(1.1, 0.4) - disk(0.5),
            false,
        ),
        (
            "rounded rectangle with two circular holes",
            vec![
                rounded_rectangle(6.0, 4.0, 0.75),
                hole_circle(2.0, 2.0, 0.8),
                hole_circle(4.2, 2.0, 0.6),
            ],
            24.0 - (4.0 - PI) * 0.75 * 0.75 - disk(0.8) - disk(0.6),
            false,
        ),
        (
            "full-circle outer with polygonal and arc-bearing holes",
            vec![
                ProfileLoop::Circle {
                    center: p(0.0, 0.0),
                    radius: 3.0,
                    ccw: true,
                },
                polygon(&[[0.5, 0.5], [0.5, 1.5], [1.5, 1.5], [1.5, 0.5]]),
                ProfileLoop::Pieces(vec![
                    Piece::Line(p(-1.8, -1.0)),
                    Piece::Arc {
                        center: p(-1.0, -1.0),
                        radius: 0.8,
                        from: TAU,
                        to: PI,
                    },
                ]),
            ],
            disk(3.0) - 1.0 - 0.5 * disk(0.8),
            true,
        ),
        (
            "C shape with a hole in each lobe",
            vec![
                c_shape(2.0, 4.0),
                hole_circle(0.0, 3.0, 0.5),
                slot_hole(-3.3, -2.7, 0.0, 0.4),
                polygon(&[[-0.4, -3.4], [-0.4, -2.6], [0.4, -2.6], [0.4, -3.4]]),
            ],
            0.75 * PI * (16.0 - 4.0) - disk(0.5) - slot(0.6, 0.4) - 0.64,
            false,
        ),
    ];
    for (name, loops, area, previously_certified) in cases {
        assert_valid_with_volume(name, &loops, 1.25, area, previously_certified);
    }
}

fn faults_of(report: &CheckReport) -> Vec<(EntityRef, FaultKind)> {
    report
        .faults
        .iter()
        .map(|fault| (fault.entity, fault.kind))
        .collect()
}

#[test]
fn proven_layout_violations_are_invalid_faults() {
    let rectangle = || polygon(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]);
    let cases: Vec<(&str, Vec<ProfileLoop>, LoopLayoutViolation)> = vec![
        (
            "hole crossing the outer boundary",
            vec![rectangle(), hole_circle(4.0, 1.5, 0.5)],
            LoopLayoutViolation::BoundaryContact,
        ),
        (
            "hole outside the outer loop",
            vec![rectangle(), hole_circle(6.0, 1.5, 0.5)],
            LoopLayoutViolation::NoUniqueOuter,
        ),
        (
            "hole inside another hole",
            vec![
                rectangle(),
                polygon(&[[1.0, 0.5], [1.0, 2.5], [3.0, 2.5], [3.0, 0.5]]),
                hole_circle(2.0, 1.5, 0.3),
            ],
            LoopLayoutViolation::NestedHole,
        ),
        (
            "overlapping holes",
            vec![
                rectangle(),
                hole_circle(1.5, 1.5, 0.6),
                hole_circle(2.2, 1.5, 0.6),
            ],
            LoopLayoutViolation::BoundaryContact,
        ),
        (
            "hole exactly tangent to the outer line",
            vec![rectangle(), hole_circle(3.5, 1.5, 0.5)],
            LoopLayoutViolation::BoundaryContact,
        ),
    ];
    for (name, loops, violation) in cases {
        with_built(&loops, 1.0, |built| {
            for cap in built.caps {
                assert_eq!(
                    certify_face_loop_layout(built.store, cap).unwrap(),
                    LoopContainment::Violated(violation),
                    "{name}"
                );
            }
            let report = full(built);
            assert_eq!(
                report.outcome(),
                CheckOutcome::Invalid,
                "{name}: {report:?}"
            );
            let faults = faults_of(&report);
            for cap in built.caps {
                assert!(
                    faults.contains(&(EntityRef::Face(cap), FaultKind::FaceLoopLayout)),
                    "{name}: {faults:?}"
                );
            }
        });
    }
}

/// A hole vertex placed on the outer line is a contact only up to the
/// rounding of the authored hole pcurves, so no exact contact is provable:
/// the result is the explicit containment gap, never `Valid` or a fault.
#[test]
fn rounded_vertex_contact_is_the_containment_gap() {
    let loops = [
        polygon(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]),
        polygon(&[[1.0, 1.0], [1.0, 2.0], [4.0, 1.5]]),
    ];
    with_built(&loops, 1.0, |built| {
        for cap in built.caps {
            assert_eq!(
                certify_face_loop_layout(built.store, cap).unwrap(),
                LoopContainment::Indeterminate
            );
        }
        let report = full(built);
        assert_eq!(report.outcome(), CheckOutcome::Indeterminate, "{report:?}");
        for cap in built.caps {
            assert!(
                report
                    .gaps
                    .iter()
                    .any(|gap| gap.entity == EntityRef::Face(cap)
                        && gap.kind == VerificationGapKind::LoopContainment)
            );
        }
    });
}

#[test]
fn wrong_hole_orientation_is_an_orientation_fault() {
    let misoriented = ProfileLoop::Circle {
        center: p(0.75, 3.0),
        radius: 0.5,
        ccw: true,
    };
    with_built(&[l_shape(), misoriented], 1.0, |built| {
        for cap in built.caps {
            let loops = &built.store.get(cap).unwrap().loops;
            assert_eq!(
                certify_general_plane_layout(built.store, cap).unwrap(),
                PlaneLayoutVerdict::Embedded {
                    outer: loops[0],
                    misoriented: Some(loops[1]),
                }
            );
            assert_eq!(
                certify_face_loop_layout(built.store, cap).unwrap(),
                LoopContainment::Violated(LoopLayoutViolation::WrongOrientation(loops[1]))
            );
        }
        let report = full(built);
        assert_eq!(report.outcome(), CheckOutcome::Invalid, "{report:?}");
        let faults = faults_of(&report);
        for cap in built.caps {
            let hole = built.store.get(cap).unwrap().loops[1];
            assert!(
                faults.contains(&(EntityRef::Loop(hole), FaultKind::WrongLoopOrientation)),
                "{faults:?}"
            );
        }
    });
}

#[test]
fn adversarial_numerics_match_exact_geometry() {
    // Each outer is tried with holes near its x = 4 edge at y = 0.75. The
    // rectangle reaches the convex-polygon/circle proof first; the L-shape
    // reaches only the general proof.
    let rectangle = || polygon(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]]);
    let near = |x: f64, radius: f64| hole_circle(x, 0.75, radius);
    let cases: Vec<(&str, ProfileLoop, CheckOutcome)> = vec![
        // One ulp of clearance: truly disjoint, so a fault is wrong.
        (
            "1-ulp clearance",
            near(3.5_f64.next_down(), 0.5),
            CheckOutcome::Valid,
        ),
        // One ulp of penetration: truly crossing, so Valid is wrong.
        (
            "1-ulp penetration",
            near(3.5_f64.next_up(), 0.5),
            CheckOutcome::Invalid,
        ),
        // Exact tangency to the x = 4 line.
        ("exact tangency", near(3.5, 0.5), CheckOutcome::Invalid),
        // Tiny holes at 1e5 and 1e2 times linear resolution.
        ("radius 1e-3", near(2.0, 1.0e-3), CheckOutcome::Valid),
        ("radius 1e-6", near(1.0, 1.0e-6), CheckOutcome::Valid),
        // A tiny hole whose clearance to the edge is below resolution.
        (
            "sub-resolution clearance",
            near(4.0 - 2.0e-9 - 1.0e-6, 1.0e-6),
            CheckOutcome::Valid,
        ),
    ];
    for (name, hole, expected) in cases {
        for (outer_name, outer) in [("rectangle", rectangle()), ("L-shape", l_shape())] {
            let outcome = with_built(&[outer, hole.clone()], 1.0, |built| full(built).outcome());
            assert_eq!(outcome, expected, "{name} in {outer_name}");
        }
    }
    // Externally tangent holes touch at exactly one point.
    let outcome = with_built(
        &[
            l_shape(),
            hole_circle(0.75, 2.0, 0.5),
            hole_circle(0.75, 3.0, 0.5),
        ],
        1.0,
        |built| full(built).outcome(),
    );
    assert_eq!(outcome, CheckOutcome::Invalid);

    // Large coordinates near the +/-500 m size box keep the full proof.
    let offset = |x: f64, y: f64| p(x + 490.0, y - 494.0);
    let far = vec![
        ProfileLoop::Pieces(
            [
                [0.0, 0.0],
                [4.0, 0.0],
                [4.0, 1.5],
                [1.5, 1.5],
                [1.5, 4.0],
                [0.0, 4.0],
            ]
            .iter()
            .map(|&[x, y]| Piece::Line(offset(x, y)))
            .collect(),
        ),
        ProfileLoop::Circle {
            center: offset(0.75, 3.0),
            radius: 0.5,
            ccw: false,
        },
    ];
    assert_valid_with_volume("far L-shape", &far, 1.0, 9.75 - PI * 0.25, false);
}
