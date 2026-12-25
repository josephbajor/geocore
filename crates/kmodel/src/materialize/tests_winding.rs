//! Winding loops: bounded loops that go once around a cylinder axis.

use core::f64::consts::{PI, TAU};

use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Point3;
use ktopo::entity::Sense::{self, Forward, Reversed};
use ktopo::store::Store;

use super::tests::{Expect, Lcg, oracle};
use super::{LoweringTier, materialize_with_report};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::check_brep;

/// Hand-assembly helper for neutral forms.
#[derive(Default)]
pub(crate) struct Form {
    pub(crate) brep: Brep,
}

impl Form {
    pub(crate) fn vertex(&mut self, point: Point3) -> VertexIx {
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(self.brep.vertices.len() - 1)
    }

    pub(crate) fn surface(&mut self, surface: BrepSurface) -> SurfaceIx {
        self.brep.surfaces.push(surface);
        SurfaceIx(self.brep.surfaces.len() - 1)
    }

    pub(crate) fn curve(&mut self, curve: BrepCurve) -> CurveIx {
        self.brep.curves.push(curve);
        CurveIx(self.brep.curves.len() - 1)
    }

    fn edge(&mut self, curve: CurveIx, span: EdgeSpan) -> EdgeIx {
        self.brep.edges.push(BrepEdge {
            curve,
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.brep.edges.len() - 1)
    }

    /// Arc of circle carrier `curve` over `(lo, hi)` between `ends`.
    pub(crate) fn arc(&mut self, curve: CurveIx, lo: f64, hi: f64, ends: [VertexIx; 2]) -> EdgeIx {
        self.edge(
            curve,
            EdgeSpan::Bounded {
                range: (lo, hi),
                vertices: ends,
            },
        )
    }

    /// Complete circle `curve`.
    pub(crate) fn ring(&mut self, curve: CurveIx) -> EdgeIx {
        self.edge(curve, EdgeSpan::Ring)
    }

    /// Straight edge between two existing vertices on its own carrier.
    pub(crate) fn segment(&mut self, from: VertexIx, to: VertexIx) -> EdgeIx {
        let (a, b) = (
            self.brep.vertices[from.0].point,
            self.brep.vertices[to.0].point,
        );
        let curve = self.curve(BrepCurve::Line(Line::new(a, b - a).unwrap()));
        self.edge(
            curve,
            EdgeSpan::Bounded {
                range: (0.0, (b - a).norm()),
                vertices: [from, to],
            },
        )
    }

    pub(crate) fn face(
        &mut self,
        surface: SurfaceIx,
        sense: Sense,
        loops: &[&[(EdgeIx, Sense)]],
    ) -> FaceIx {
        self.brep.faces.push(BrepFace {
            surface,
            sense,
            loops: loops
                .iter()
                .map(|uses| BrepLoop {
                    uses: uses
                        .iter()
                        .map(|&(edge, sense)| EdgeUse { edge, sense })
                        .collect(),
                })
                .collect(),
            sources: Vec::new(),
        });
        FaceIx(self.brep.faces.len() - 1)
    }

    /// One solid whose exterior shell is every face, in order.
    pub(crate) fn solid(mut self) -> Brep {
        let faces = (0..self.brep.faces.len()).map(FaceIx).collect();
        self.brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        self.brep
    }
}

/// Circle of radius `r` at height `z` of `frame`.
fn level(frame: &Frame, z: f64) -> Frame {
    frame.with_origin(frame.point_at(0.0, 0.0, z))
}

fn rim_point(frame: &Frame, r: f64, angle: f64, z: f64) -> Point3 {
    let (sin, cos) = kcore::math::sincos(angle);
    frame.point_at(r * cos, r * sin, z)
}

/// A rim of a cylinder: a ring, or arcs between vertices at `cuts`
/// (increasing, within one turn). Returns `(edges, vertices)`; arcs run
/// `cuts[i] → cuts[i+1]` with the last wrapping by a turn.
fn rim(
    form: &mut Form,
    frame: &Frame,
    r: f64,
    z: f64,
    cuts: &[f64],
) -> (Vec<EdgeIx>, Vec<VertexIx>) {
    let circle = form.curve(BrepCurve::Circle(Circle::new(level(frame, z), r).unwrap()));
    if cuts.is_empty() {
        return (vec![form.ring(circle)], Vec::new());
    }
    let vertices: Vec<VertexIx> = cuts
        .iter()
        .map(|&angle| form.vertex(rim_point(frame, r, angle, z)))
        .collect();
    let edges = (0..cuts.len())
        .map(|i| {
            let next = (i + 1) % cuts.len();
            let hi = if next == 0 { cuts[0] + TAU } else { cuts[next] };
            form.arc(circle, cuts[i], hi, [vertices[i], vertices[next]])
        })
        .collect();
    (edges, vertices)
}

fn uses(edges: &[EdgeIx], sense: Sense) -> Vec<(EdgeIx, Sense)> {
    let mut list: Vec<(EdgeIx, Sense)> = edges.iter().map(|&e| (e, sense)).collect();
    if sense == Reversed {
        list.reverse();
    }
    list
}

/// A capped cylinder whose bottom and top rims are cut at the given angles.
pub(crate) fn split_cylinder(frame: &Frame, r: f64, h: f64, bottom: &[f64], top: &[f64]) -> Brep {
    let mut form = Form::default();
    let (low, _) = rim(&mut form, frame, r, 0.0, bottom);
    let (high, _) = rim(&mut form, frame, r, h, top);
    let bottom_plane = form.surface(BrepSurface::Plane(Plane::new(*frame)));
    let top_plane = form.surface(BrepSurface::Plane(Plane::new(level(frame, h))));
    let band = form.surface(BrepSurface::Cylinder(Cylinder::new(*frame, r).unwrap()));
    form.face(bottom_plane, Reversed, &[&uses(&low, Reversed)]);
    form.face(top_plane, Forward, &[&uses(&high, Forward)]);
    form.face(
        band,
        Forward,
        &[&uses(&low, Forward), &uses(&high, Reversed)],
    );
    form.solid()
}

/// A capped cylinder with a sector notch `[alpha, beta] × [h - depth, h]`
/// cut from its top rim: radial walls through the axis, a notch floor, and
/// a band whose top loop is `arc + ruling down + lower arc + ruling up`.
pub(crate) fn notched_cylinder(frame: &Frame, r: f64, h: f64, notch: (f64, f64, f64)) -> Brep {
    let (alpha, beta, depth) = notch;
    let floor = h - depth;
    let mut form = Form::default();
    let ring_curve = form.curve(BrepCurve::Circle(Circle::new(*frame, r).unwrap()));
    let ring = form.ring(ring_curve);
    let a_top = form.vertex(rim_point(frame, r, alpha, h));
    let b_top = form.vertex(rim_point(frame, r, beta, h));
    let c_top = form.vertex(frame.point_at(0.0, 0.0, h));
    let a_low = form.vertex(rim_point(frame, r, alpha, floor));
    let b_low = form.vertex(rim_point(frame, r, beta, floor));
    let c_low = form.vertex(frame.point_at(0.0, 0.0, floor));
    let top_circle = form.curve(BrepCurve::Circle(Circle::new(level(frame, h), r).unwrap()));
    let low_circle = form.curve(BrepCurve::Circle(
        Circle::new(level(frame, floor), r).unwrap(),
    ));
    let big = form.arc(top_circle, beta, alpha + TAU, [b_top, a_top]);
    let small = form.arc(low_circle, alpha, beta, [a_low, b_low]);
    let ruling_a = form.segment(a_low, a_top);
    let ruling_b = form.segment(b_low, b_top);
    let top_a = form.segment(c_top, a_top);
    let top_b = form.segment(c_top, b_top);
    let low_a = form.segment(c_low, a_low);
    let low_b = form.segment(c_low, b_low);
    let axis = form.segment(c_low, c_top);

    let bottom_plane = form.surface(BrepSurface::Plane(Plane::new(*frame)));
    let top_plane = form.surface(BrepSurface::Plane(Plane::new(level(frame, h))));
    let floor_plane = form.surface(BrepSurface::Plane(Plane::new(level(frame, floor))));
    let wall = |angle: f64, into_notch: f64| {
        let (sin, cos) = kcore::math::sincos(angle);
        let tangent = frame.x() * -sin + frame.y() * cos;
        Plane::new(
            Frame::new(
                frame.point_at(0.0, 0.0, floor),
                tangent * into_notch,
                frame.z(),
            )
            .unwrap(),
        )
    };
    let wall_a = form.surface(BrepSurface::Plane(wall(alpha, 1.0)));
    let wall_b = form.surface(BrepSurface::Plane(wall(beta, -1.0)));
    let band = form.surface(BrepSurface::Cylinder(Cylinder::new(*frame, r).unwrap()));

    form.face(bottom_plane, Reversed, &[&[(ring, Reversed)]]);
    form.face(
        top_plane,
        Forward,
        &[&[(big, Forward), (top_a, Reversed), (top_b, Forward)]],
    );
    form.face(
        floor_plane,
        Forward,
        &[&[(small, Forward), (low_b, Reversed), (low_a, Forward)]],
    );
    form.face(
        wall_a,
        Forward,
        &[&[
            (axis, Forward),
            (top_a, Forward),
            (ruling_a, Reversed),
            (low_a, Reversed),
        ]],
    );
    form.face(
        wall_b,
        Forward,
        &[&[
            (low_b, Forward),
            (ruling_b, Forward),
            (top_b, Reversed),
            (axis, Reversed),
        ]],
    );
    form.face(
        band,
        Forward,
        &[
            &[(ring, Forward)],
            &[
                (big, Reversed),
                (ruling_b, Reversed),
                (small, Reversed),
                (ruling_a, Forward),
            ],
        ],
    );
    form.solid()
}

fn frames() -> Vec<Frame> {
    let mut lcg = Lcg(0xc0ffee);
    let mut frames = vec![Frame::world()];
    frames.extend((0..3).map(|_| lcg.frame()));
    frames
}

fn general(brep: &Brep, expect: Expect) {
    check_brep(brep, Tolerances::default()).unwrap();
    let measured = oracle(brep, &[expect]);
    assert_eq!(measured[0].tier, LoweringTier::General);
}

#[test]
fn a_rim_split_into_two_arcs_winds_once_around_the_band() {
    let (r, h) = (1.25, 2.0);
    let expect = Expect {
        volume: PI * r * r * h,
        curved_area: TAU * r * h,
    };
    for frame in frames() {
        general(&split_cylinder(&frame, r, h, &[], &[0.0, PI]), expect);
        general(&split_cylinder(&frame, r, h, &[], &[0.7, 2.9]), expect);
        general(&split_cylinder(&frame, r, h, &[], &[1.0, 3.0, 5.0]), expect);
    }
}

#[test]
fn both_rims_split_at_different_angles_wind_without_a_common_cut() {
    let (r, h) = (0.8, 1.5);
    let expect = Expect {
        volume: PI * r * r * h,
        curved_area: TAU * r * h,
    };
    for frame in frames() {
        // Shared cut angle: one full-period window holds every use.
        general(
            &split_cylinder(&frame, r, h, &[0.5, 2.0], &[0.5, 4.0]),
            expect,
        );
        // Disjoint cut angles: every window crosses some use.
        general(
            &split_cylinder(&frame, r, h, &[0.0, PI], &[0.5 * PI, 1.5 * PI]),
            expect,
        );
        let brep = split_cylinder(&frame, r, h, &[0.3, 2.3, 4.3], &[1.1, 3.6]);
        general(&brep, expect);
        let mut store = Store::new();
        let mut transaction = store.transaction().unwrap();
        let lowered =
            materialize_with_report(&mut transaction, &brep, Tolerances::default()).unwrap();
        let band = transaction.store().faces_of_body(lowered[0].body).unwrap()[2];
        assert_eq!(transaction.store().get(band).unwrap().domain, None);
    }
}

#[test]
fn a_rectangular_notch_in_the_rim_closes_with_walls_and_floor() {
    let (r, h) = (1.5, 2.0);
    for frame in frames() {
        for &(alpha, beta, depth) in &[(0.4, 1.9, 0.5), (5.5, 7.0, 1.2), (2.0, 4.5, 0.25)] {
            let sector = 0.5 * (beta - alpha) * r * r * depth;
            let expect = Expect {
                volume: PI * r * r * h - sector,
                curved_area: TAU * r * h,
            };
            general(
                &notched_cylinder(&frame, r, h, (alpha, beta, depth)),
                expect,
            );
        }
    }
}

/// What each consumer does with winding faces, measured in the world frame:
/// `(Full outcome is Valid, body properties certified)`. Fast, tessellation,
/// extraction and X_T round trip are asserted by `oracle` above.
#[test]
fn winding_face_consumers_are_measured() {
    use ktopo::check::CheckOutcome;
    use ktopo::transaction::FullCommitRequirement;
    let frame = Frame::world();
    let forms = [
        (
            "one rim split",
            split_cylinder(&frame, 1.25, 2.0, &[], &[0.7, 2.9]),
        ),
        (
            "both rims split, shared angle",
            split_cylinder(&frame, 0.8, 1.5, &[0.5, 2.0], &[0.5, 4.0]),
        ),
        (
            "both rims split, disjoint angles",
            split_cylinder(&frame, 0.8, 1.5, &[0.0, PI], &[0.5 * PI, 1.5 * PI]),
        ),
        ("notch", notched_cylinder(&frame, 1.5, 2.0, (0.4, 1.9, 0.5))),
    ];
    let mut measured = Vec::new();
    for (name, brep) in &forms {
        let mut store = Store::new();
        let mut transaction = store.transaction().unwrap();
        let lowered =
            materialize_with_report(&mut transaction, brep, Tolerances::default()).unwrap();
        let body = lowered[0].body;
        let decision = transaction
            .commit_full(&[body], FullCommitRequirement::AllowIndeterminate)
            .unwrap();
        assert!(decision.is_committed(), "{name}");
        let full = decision
            .checks()
            .iter()
            .find(|check| check.body() == body)
            .map_or(CheckOutcome::Valid, |check| check.report().outcome());
        let properties = super::tests::certified(&store, body).is_some();
        measured.push((*name, full == CheckOutcome::Valid, properties));
    }
    assert_eq!(
        measured,
        vec![
            ("one rim split", false, false),
            ("both rims split, shared angle", false, false),
            ("both rims split, disjoint angles", false, false),
            ("notch", false, false),
        ]
    );
}
