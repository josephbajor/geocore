//! Bodies with intersection-curve edges through every facade operation.
//!
//! No facade operation builds such a body yet, so two solids are described
//! in the neutral form here and committed through [`super::commit_neutral`]:
//! a shaft with a bore across it (two closed section edges) and a frustum
//! cut parallel to its axis (two open ones, on one hyperbola). Their
//! volumes, areas and centroids are independent one-dimensional integrals.

use kmodel::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use kmodel::ssi::{Component, SsiCurve, components, query::param_of};
use ktopo::entity::Sense;

use super::{Lowered, commit_neutral};
use crate::{
    BlockRequest, BodyBoundsRequest, BodyClashOutcome, BodyClashRequest, BodyDistanceOutcome,
    BodyDistanceRequest, BodyId, BodyPropertiesOutcome, BodyPropertiesRequest,
    BodyTessellationBudgetProfile, BooleanBodiesRequest, BooleanOperation, BooleanOutcome,
    BooleanResult, BooleanStrategy, CheckBodyRequest, CheckLevel, CheckOutcome,
    ClassifyPointInBodyRequest, CopyBodyRequest, CylinderRequest, DeleteBodyRequest,
    ExportStepRequest, ExportXtRequest, Frame, ImportXtRequest, Kernel, LinearPatternRequest,
    MeasureBodyRequest, MeshBodyRequest, MeshOptions, MirrorBodyRequest, OperationSettings, PartId,
    PlaneSectionRequest, Point3, PointBodyVerdict, ScaleBodyRequest, Session, TessOptions,
    TessellateBodyRequest, Transform, TransformBodyRequest, Vec3,
};
use kgeom::curve::{Circle, Line};
use kgeom::surface::{Cone, Cylinder, Plane};

pub(crate) const PI: f64 = core::f64::consts::PI;
pub(crate) const TAU: f64 = core::f64::consts::TAU;

/// What the integrals and the dimensions of a solid say about it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Mass {
    volume: f64,
    area: f64,
    centroid: Point3,
    /// Corners of the tight box in the solid's own frame.
    bounds: [[f64; 3]; 2],
    /// Height of a cross-section and its area.
    section: (f64, f64),
    /// Whether the section edges are closed.
    closed: bool,
}

impl Mass {
    fn at(self, centroid: Point3) -> Self {
        Self { centroid, ..self }
    }
}

/// A solid all of whose edges are convex, so each use's direction follows
/// from the outward normals of the edge's two faces.
struct Builder {
    place: Frame,
    brep: Brep,
}

impl Builder {
    fn new(place: Frame) -> Self {
        Self {
            place,
            brep: Brep::default(),
        }
    }

    fn vector(&self, v: [f64; 3]) -> Vec3 {
        self.place.x() * v[0] + self.place.y() * v[1] + self.place.z() * v[2]
    }

    fn point(&self, p: [f64; 3]) -> Point3 {
        self.place.origin() + self.vector(p)
    }

    fn frame(&self, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(self.point(origin), self.vector(z), self.vector(x)).unwrap()
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexIx {
        self.brep.vertices.push(BrepVertex {
            point: self.point(p),
            source: None,
        });
        VertexIx(self.brep.vertices.len() - 1)
    }

    fn edge(&mut self, curve: BrepCurve, span: EdgeSpan) -> EdgeIx {
        self.brep.curves.push(curve);
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(self.brep.curves.len() - 1),
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.brep.edges.len() - 1)
    }

    fn ring(&mut self, frame: Frame, radius: f64) -> EdgeIx {
        let circle = Circle::new(frame, radius).unwrap();
        self.edge(BrepCurve::Circle(circle), EdgeSpan::Ring)
    }

    fn segment(&mut self, a: VertexIx, b: VertexIx) -> EdgeIx {
        let [p, q] = [a, b].map(|v| self.brep.vertices[v.0].point);
        let line = Line::new(p, q - p).unwrap();
        let span = EdgeSpan::Bounded {
            range: (0.0, (q - p).norm()),
            vertices: [a, b],
        };
        self.edge(BrepCurve::Line(line), span)
    }

    /// Faces as (surface, outward along its normal, loops), over all edges.
    fn finish(mut self, faces: Vec<(BrepSurface, bool, Vec<Vec<EdgeIx>>)>) -> Brep {
        let outward = |(surface, along, _): &(BrepSurface, bool, _), p: Point3| {
            normal(surface, p) * if *along { 1.0 } else { -1.0 }
        };
        for face in &faces {
            let mut loops = Vec::new();
            for edges in &face.2 {
                let mut uses: Vec<EdgeUse> = Vec::new();
                for &edge in edges {
                    let record = &self.brep.edges[edge.0];
                    let middle = match record.span {
                        EdgeSpan::Bounded { range, .. } => 0.5 * (range.0 + range.1),
                        EdgeSpan::Ring => 1.0,
                    };
                    let curve = &self.brep.curves[record.curve.0];
                    let p = curve.eval(middle);
                    let tangent = curve.eval(middle + 1e-4) - curve.eval(middle - 1e-4);
                    let other = faces
                        .iter()
                        .find(|f| {
                            !core::ptr::eq(*f, face) && f.2.iter().flatten().any(|&e| e == edge)
                        })
                        .unwrap();
                    // Into the face is away from the convex neighbour.
                    let inward = outward(face, p).cross(tangent).dot(outward(other, p)) < 0.0;
                    let sense = if inward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    uses.push(EdgeUse { edge, sense });
                }
                loops.push(BrepLoop {
                    uses: self.chained(uses),
                });
            }
            self.brep.surfaces.push(face.0);
            self.brep.faces.push(BrepFace {
                surface: SurfaceIx(self.brep.surfaces.len() - 1),
                sense: if face.1 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                loops,
                sources: Vec::new(),
            });
        }
        self.brep.solids.push(BrepSolid {
            outer: BrepShell {
                faces: (0..self.brep.faces.len()).map(FaceIx).collect(),
            },
            cavities: Vec::new(),
        });
        self.brep
    }

    /// Directed uses in the order they follow each other.
    fn chained(&self, mut uses: Vec<EdgeUse>) -> Vec<EdgeUse> {
        let ends = |use_: &EdgeUse| match (self.brep.edges[use_.edge.0].span, use_.sense) {
            (
                EdgeSpan::Bounded {
                    vertices: [a, b], ..
                },
                Sense::Forward,
            ) => (a, b),
            (
                EdgeSpan::Bounded {
                    vertices: [a, b], ..
                },
                Sense::Reversed,
            ) => (b, a),
            (EdgeSpan::Ring, _) => (VertexIx(usize::MAX), VertexIx(usize::MAX)),
        };
        for k in 1..uses.len() {
            let end = ends(&uses[k - 1]).1;
            let next = (k..uses.len()).find(|&j| ends(&uses[j]).0 == end).unwrap();
            uses.swap(k, next);
        }
        uses
    }
}

/// Unit normal of the surface's natural side.
fn normal(surface: &BrepSurface, p: Point3) -> Vec3 {
    let radial = |f: &Frame| {
        let q = p - f.origin();
        (q - f.z() * q.dot(f.z())).normalized().unwrap()
    };
    match surface {
        BrepSurface::Plane(s) => s.frame().z(),
        BrepSurface::Cylinder(s) => radial(s.frame()),
        BrepSurface::Cone(s) => {
            let (sin, cos) = kcore::math::sincos(s.half_angle());
            radial(s.frame()) * cos - s.frame().z() * sin
        }
        _ => unreachable!("not used here"),
    }
}

fn curves(a: &BrepSurface, b: &BrepSurface) -> Vec<SsiCurve> {
    let section = components(a, b).unwrap();
    section
        .components
        .into_iter()
        .filter_map(|c| match c {
            Component::Curve(curve) => Some(curve),
            _ => None,
        })
        .collect()
}

/// `∫ f` over a period by the trapezoid rule (spectral for these).
pub(crate) fn periodic(f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 256;
    (0..N).map(|k| f(TAU * k as f64 / N as f64)).sum::<f64>() * TAU / N as f64
}

/// `∫ f` over `[0, h]` by Simpson's rule.
pub(crate) fn simpson(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 4_000;
    let step = h / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                _ if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(step * k as f64)
        })
        .sum::<f64>()
        * step
        / 3.0
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const DOWN: [f64; 3] = [0.0, 0.0, -1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];

/// Shaft of radius 1 and height 4 with a bore of radius 0.5 across it.
pub(crate) fn bored_shaft(place: Frame) -> (Brep, Mass) {
    let (r, h) = (0.5, 4.0);
    let mut b = Builder::new(place);
    let shaft = BrepSurface::Cylinder(Cylinder::new(b.frame([0.0; 3], UP, X), 1.0).unwrap());
    let bore = BrepSurface::Cylinder(Cylinder::new(b.frame([0.0, 0.0, 0.5 * h], X, Y), r).unwrap());
    let bottom = b.ring(b.frame([0.0; 3], UP, X), 1.0);
    let top = b.ring(b.frame([0.0, 0.0, h], UP, X), 1.0);
    let mouths: Vec<EdgeIx> = curves(&shaft, &bore)
        .into_iter()
        .map(|c| b.edge(BrepCurve::Intersection(c), EdgeSpan::Ring))
        .collect();
    let [left, right] = mouths[..] else {
        panic!("two mouths expected")
    };
    let base = BrepSurface::Plane(Plane::new(b.frame([0.0; 3], DOWN, X)));
    let lid = BrepSurface::Plane(Plane::new(b.frame([0.0, 0.0, h], UP, X)));
    let centroid = b.point([0.0, 0.0, 0.5 * h]);
    let brep = b.finish(vec![
        (
            shaft,
            true,
            vec![vec![bottom], vec![top], vec![left], vec![right]],
        ),
        (bore, false, vec![vec![left], vec![right]]),
        (base, true, vec![vec![bottom]]),
        (lid, true, vec![vec![top]]),
    ]);
    // Chords of the shaft along the bore, over the bore's cross-section.
    let chord = |t: f64| {
        let y = r * kcore::math::sincos(t).0;
        (1.0 - y * y).sqrt()
    };
    let cos2 = |t: f64| kcore::math::sincos(t).1.powi(2);
    let mass = Mass {
        volume: PI * h - periodic(|t| 2.0 * r * r * cos2(t) * chord(t)),
        area: TAU * h + TAU + periodic(|t| 2.0 * r * chord(t))
            - periodic(|t| 2.0 * r * r * cos2(t) / chord(t)),
        centroid,
        bounds: [[-1.0, -1.0, 0.0], [1.0, 1.0, h]],
        // The disc less the strip |y| < 1/2.
        section: (0.5 * h, PI - PI / 3.0 - 0.75_f64.sqrt()),
        closed: true,
    };
    (brep, mass)
}

/// Frustum of radii 1.5 and 1 and height 2, kept where `x ≤ 0.6`.
pub(crate) fn cut_cone(place: Frame) -> (Brep, Mass) {
    let (r0, r1, h, d) = (1.5_f64, 1.0_f64, 2.0_f64, 0.6_f64);
    let mut b = Builder::new(place);
    let slope = (r0 - r1) / h;
    let half_angle = kcore::math::atan2(r0 - r1, h);
    let cone =
        BrepSurface::Cone(Cone::new(b.frame([0.0, 0.0, h], DOWN, X), r1, half_angle).unwrap());
    let cut = BrepSurface::Plane(Plane::new(b.frame([d, 0.0, 0.0], X, Y)));
    let half = |r: f64| (r * r - d * d).sqrt();
    let corner =
        |b: &mut Builder, z: f64, r: f64| [-1.0, 1.0].map(|side| b.vertex([d, side * half(r), z]));
    let low = corner(&mut b, 0.0, r0);
    let high = corner(&mut b, h, r1);
    let arc = |b: &mut Builder, z: f64, r: f64, [from, to]: [VertexIx; 2]| {
        let start = kcore::math::atan2(half(r), d);
        let circle = Circle::new(b.frame([0.0, 0.0, z], UP, X), r).unwrap();
        let span = EdgeSpan::Bounded {
            range: (start, TAU - start),
            vertices: [to, from],
        };
        b.edge(BrepCurve::Circle(circle), span)
    };
    let base_arc = arc(&mut b, 0.0, r0, low);
    let top_arc = arc(&mut b, h, r1, high);
    let base_chord = b.segment(low[0], low[1]);
    let top_chord = b.segment(high[0], high[1]);
    let sides = [0, 1].map(|k| {
        let [p, q] = [low[k], high[k]].map(|v| b.brep.vertices[v.0].point);
        let (curve, s, t) = curves(&cone, &cut)
            .into_iter()
            .find_map(|c| Some((c, param_of(&c, p).ok()?, param_of(&c, q).ok()?)))
            .unwrap();
        let (range, vertices) = if s < t {
            ((s, t), [low[k], high[k]])
        } else {
            ((t, s), [high[k], low[k]])
        };
        b.edge(
            BrepCurve::Intersection(curve),
            EdgeSpan::Bounded { range, vertices },
        )
    });
    let base = BrepSurface::Plane(Plane::new(b.frame([0.0; 3], DOWN, X)));
    let lid = BrepSurface::Plane(Plane::new(b.frame([0.0, 0.0, h], UP, X)));
    let place = b.place;
    let brep = b.finish(vec![
        (
            cone,
            true,
            vec![vec![base_arc, sides[0], top_arc, sides[1]]],
        ),
        (
            cut,
            true,
            vec![vec![base_chord, sides[1], top_chord, sides[0]]],
        ),
        (base, true, vec![vec![base_arc, base_chord]]),
        (lid, true, vec![vec![top_arc, top_chord]]),
    ]);
    // Slices: a disc less the segment beyond the cut.
    let radius = |z: f64| r0 - slope * z;
    let angle = |r: f64| kcore::math::atan2(half(r), d);
    let slice = |r: f64| (PI - angle(r)) * r * r + d * half(r);
    let volume = simpson(h, |z| slice(radius(z)));
    let moment_z = simpson(h, |z| z * slice(radius(z)));
    // ∫ x over the slice is that of the removed segment, reversed.
    let moment_x = simpson(h, |z| -2.0 / 3.0 * half(radius(z)).powi(3));
    let slant = (1.0 + slope * slope).sqrt();
    let area = slice(r0)
        + slice(r1)
        + simpson(h, |z| 2.0 * half(radius(z)))
        + simpson(h, |z| 2.0 * (PI - angle(radius(z))) * radius(z) * slant);
    let mass = Mass {
        volume,
        area,
        centroid: place.origin()
            + place.x() * (moment_x / volume)
            + place.z() * (moment_z / volume),
        bounds: [[-r0, -r0, 0.0], [d, r0, h]],
        section: (0.5 * h, slice(radius(0.5 * h))),
        closed: false,
    };
    (brep, mass)
}

pub(crate) fn places() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(3.0, -2.0, 1.5),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, 1.0, -2.0),
        )
        .unwrap(),
    ]
}

/// One session with one part.
pub(crate) struct Bench {
    pub(crate) session: Session,
    pub(crate) part: PartId,
}

macro_rules! edit {
    ($bench:expr, $method:ident, $request:expr) => {{
        let part = $bench.part.clone();
        let mut edit = $bench.session.edit_part(part).unwrap();
        edit.$method($request).unwrap().into_result()
    }};
}

macro_rules! read {
    ($bench:expr, $method:ident, $request:expr) => {{
        let view = $bench.session.part($bench.part.clone()).unwrap();
        view.$method($request).unwrap().into_result()
    }};
}

impl Bench {
    pub(crate) fn new() -> Self {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        Self { session, part }
    }

    /// Commit and require the Full attempt to have ended open, not faulted.
    pub(crate) fn commit(&mut self, brep: &Brep) -> (BodyId, ktopo::transaction::Journal) {
        match commit_neutral(&mut self.session, &self.part, brep).unwrap() {
            Lowered::Committed {
                bodies,
                journal,
                checks,
            } => {
                let [check] = &checks[..] else {
                    panic!("the Full attempt should fit the default budget")
                };
                let outcome = check.report().outcome();
                assert_eq!(outcome, ktopo::check::CheckOutcome::Indeterminate);
                (BodyId::new(self.part.clone(), bodies[0]), journal)
            }
            Lowered::LoweringRejected(_) => panic!("lowering rejected"),
            Lowered::FastFaults(count) => panic!("{count} Fast faults"),
            Lowered::FullFaults(checks) => panic!("{checks:?}"),
        }
    }

    fn check(&self, body: &BodyId) -> [CheckOutcome; 2] {
        [CheckLevel::Fast, CheckLevel::Full].map(|level| {
            let request = CheckBodyRequest::new(body.clone(), level);
            read!(self, check_body, request).unwrap().outcome()
        })
    }

    fn counts(&self, body: &BodyId) -> [usize; 3] {
        let view = self.session.part(self.part.clone()).unwrap();
        let body = view.body(body.clone()).unwrap();
        [
            body.faces().unwrap().count(),
            body.edges().unwrap().count(),
            body.vertices().unwrap().count(),
        ]
    }

    /// Measures against the oracle; the largest relative error.
    fn assert_mass(&self, body: &BodyId, mass: &Mass) -> f64 {
        let outcome = read!(self, measure_body, MeasureBodyRequest::new(body.clone())).unwrap();
        let got = outcome.measure().unwrap_or_else(|| panic!("{outcome:?}"));
        let error = (got.volume() / mass.volume - 1.0)
            .abs()
            .max((got.surface_area() / mass.area - 1.0).abs())
            .max((got.centroid().unwrap() - mass.centroid).norm() / mass.volume.cbrt());
        assert!(error < 1e-10, "{got:?} against {mass:?}");
        error
    }
}

/// One case per solid and placement; `Bench` work runs on the stack the
/// facade guarantees to small hosts (`stack_budget`: 256 KiB in debug).
fn on_small_stack(case: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .name("section_edges".to_owned())
        .stack_size(if cfg!(debug_assertions) { 256 } else { 128 } * 1024)
        .spawn(case)
        .unwrap()
        .join()
        .unwrap_or_else(|_| panic!("failed on a bounded stack"));
}

type Fixture = fn(Frame) -> (Brep, Mass);

/// `Part::tessellate_body` shares its name with a frozen legacy entry point;
/// the explicit test module tells `scripts/legacy_api_contract.py` apart.
#[cfg(test)]
mod mesh {
    use super::*;

    pub(super) fn certified_volume(bench: &Bench, body: &BodyId) -> f64 {
        let settings = OperationSettings::new()
            .with_budget_overrides(BodyTessellationBudgetProfile::bounded_v1());
        let options = TessOptions {
            chord_tol: 1e-2,
            max_edge_len: None,
        };
        let request = TessellateBodyRequest::new(body.clone(), options).with_settings(settings);
        read!(bench, tessellate_body, request)
            .unwrap()
            .enclosed_volume()
    }
}

/// Inquiries and exchange. An operation that does not handle such a body
/// yet must refuse by type; when it answers, the answer must be right.
fn inquire(fixture: Fixture, place: Frame) {
    let (brep, mass) = fixture(place);
    let mut bench = Bench::new();
    let (body, _) = bench.commit(&brep);
    assert_eq!(
        bench.check(&body),
        [CheckOutcome::Valid, CheckOutcome::Indeterminate]
    );
    println!("measures {:.1e}", bench.assert_mass(&body, &mass));

    let request = BodyBoundsRequest::new(body.clone()).in_frame(place);
    let outcome = read!(bench, body_bounds, request).unwrap();
    println!("bounds: {:?}", outcome.refusal());
    if let Some(found) = outcome.bounds() {
        let [low, high] = mass.bounds;
        assert!((found.min() - Point3::from_array(low)).norm() < 1e-6);
        assert!((found.max() - Point3::from_array(high)).norm() < 1e-6);
    }

    let (height, area) = mass.section;
    let plane = place.with_origin(place.origin() + place.z() * height);
    let request = PlaneSectionRequest::new(body.clone(), plane);
    let outcome = read!(bench, section_body, request).unwrap();
    println!("plane section: {:?}", outcome.refusal());
    if let Some(section) = outcome.section() {
        assert!((section.area() / area - 1.0).abs() < 1e-9);
    }

    let outside = place.origin() - place.z();
    let request = ClassifyPointInBodyRequest::new(body.clone(), outside);
    let verdict = read!(bench, classify_point_in_body, request).unwrap();
    println!("point: {:?}", verdict.verdict());
    assert!(matches!(
        verdict.verdict(),
        PointBodyVerdict::Exterior | PointBodyVerdict::Indeterminate { .. }
    ));

    let request = BodyPropertiesRequest::new(body.clone());
    let properties = read!(bench, body_properties, request).unwrap();
    assert!(
        matches!(&properties, BodyPropertiesOutcome::Refused { .. }),
        "certified properties need a Full-valid body: {properties:?}"
    );

    let volume = mesh::certified_volume(&bench, &body);
    assert!((volume / mass.volume - 1.0).abs() < 1e-2);

    let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(1e-2));
    let outcome = read!(bench, mesh_body, request).unwrap();
    println!("mesh_body: {:?}", outcome.refusal());
    if let Some(meshed) = outcome.meshed() {
        let volume = meshed.mesh().enclosed_volume();
        assert!((volume / mass.volume - 1.0).abs() < 1e-2);
    }

    let request = ExportStepRequest::new(vec![body.clone()]);
    let outcome = read!(bench, export_step, request).unwrap();
    println!("STEP export: {:?}", outcome.refusal());

    let exported = read!(bench, export_xt, ExportXtRequest::new(body.clone())).unwrap();
    let request = ImportXtRequest::new(exported.bytes());
    match edit!(bench, import_xt, request) {
        Ok(imported) => {
            let [back] = imported.bodies() else {
                panic!("one body expected")
            };
            assert_eq!(bench.check(back)[0], CheckOutcome::Valid);
            assert_eq!(bench.counts(back), bench.counts(&body));
            println!("X_T round trip {:.1e}", bench.assert_mass(back, &mass));
        }
        // Known gap of the X_T reader: a closed B-spline edge.
        Err(error) => {
            assert!(mass.closed, "{error:?}");
            println!("X_T import: {error:?}");
            assert!(format!("{error:?}").contains("edge parameter bounds"));
        }
    }
}

/// Copies, transforms and deletion, with the source untouched.
fn edit(fixture: Fixture, place: Frame) {
    let (brep, mass) = fixture(place);
    let mut bench = Bench::new();
    let (body, _) = bench.commit(&brep);
    let counts = bench.counts(&body);
    let check = |bench: &Bench, copy: &BodyId, mass: &Mass| {
        assert_ne!(*copy, body);
        assert_eq!(bench.check(copy)[0], CheckOutcome::Valid);
        assert_eq!(bench.counts(copy), counts);
        println!("measures {:.1e}", bench.assert_mass(copy, mass));
    };

    let far = places()[1];
    let copy = edit!(
        bench,
        copy_body_rigid,
        CopyBodyRequest::new(body.clone(), far)
    )
    .unwrap();
    let c = mass.centroid;
    let placed = far.origin() + far.x() * c.x + far.y() * c.y + far.z() * c.z;
    check(&bench, &copy.body(), &mass.at(placed));

    let step = Vec3::new(9.0, 0.5, -2.0);
    let request = TransformBodyRequest::new(body.clone(), Transform::translation(step).unwrap());
    let moved = edit!(bench, transform_body, request).unwrap();
    check(&bench, &moved.body().unwrap(), &mass.at(c + step));

    let request = MirrorBodyRequest::new(body.clone(), c, place.x());
    let mirrored = edit!(bench, mirror_body, request).unwrap();
    check(&bench, &mirrored.body().unwrap(), &mass);

    let request = ScaleBodyRequest::new(body.clone(), c, 2.0);
    let scaled = edit!(bench, scale_body, request).unwrap();
    let double = Mass {
        volume: 8.0 * mass.volume,
        area: 4.0 * mass.area,
        ..mass
    };
    check(&bench, &scaled.body().unwrap(), &double);

    let deleted = edit!(bench, delete_body, DeleteBodyRequest::new(copy.body())).unwrap();
    assert_eq!(
        [
            deleted.faces().len(),
            deleted.edges().len(),
            deleted.vertices().len()
        ],
        counts
    );
    let view = bench.session.part(bench.part.clone()).unwrap();
    assert!(view.body(copy.body()).is_err());
    bench.assert_mass(&body, &mass);
}

/// Two-body operations: typed refusals or answers, operands untouched.
fn pair(fixture: Fixture, place: Frame) {
    let (brep, mass) = fixture(place);
    let mut bench = Bench::new();
    let (left, _) = bench.commit(&brep);
    let (right, _) = bench.commit(&brep);
    let request = BodyDistanceRequest::new(left.clone(), right.clone());
    let distance = read!(bench, body_distance, request).unwrap();
    assert!(matches!(distance, BodyDistanceOutcome::Refused { .. }));
    let request = BodyClashRequest::new(left.clone(), right.clone(), 0.1);
    let clash = read!(bench, body_clash, request).unwrap();
    assert!(matches!(clash, BodyClashOutcome::Refused { .. }));
    let request = BooleanBodiesRequest::new(BooleanOperation::Unite, left.clone(), right)
        .with_strategy(BooleanStrategy::General);
    match edit!(bench, boolean_bodies, request).unwrap() {
        BooleanOutcome::Success(BooleanResult::Created(created)) => {
            bench.assert_mass(&created.bodies()[0], &mass);
        }
        other => println!("general Boolean: {other:?}"),
    }
    bench.assert_mass(&left, &mass);
}

/// The facade has no undo; what stands for it is the transaction. A rolled
/// back deletion restores the body, and the same requests replayed in a
/// fresh session give the same journals and the same file.
fn replay(fixture: Fixture, place: Frame) {
    let (brep, mass) = fixture(place);
    let run = || {
        let mut bench = Bench::new();
        let (body, journal) = bench.commit(&brep);
        let text = read!(bench, export_xt, ExportXtRequest::new(body.clone()))
            .unwrap()
            .into_text();
        (bench, body, journal, text)
    };
    let (mut bench, body, journal, text) = run();
    let (.., again, copy) = run();
    assert!(journal == again && text == copy);

    let raw = body.raw();
    let edit = bench.session.edit_part(bench.part.clone()).unwrap();
    let mut transaction = edit.state.store.transaction().unwrap();
    transaction.delete_body(raw).unwrap();
    assert!(transaction.store().get(raw).is_err());
    transaction.rollback().unwrap();
    assert_eq!(bench.check(&body)[0], CheckOutcome::Valid);
    bench.assert_mass(&body, &mass);
    let restored = read!(bench, export_xt, ExportXtRequest::new(body)).unwrap();
    assert_eq!(restored.text(), text);
}

#[test]
fn a_bored_shaft_answers_or_refuses_every_inquiry() {
    on_small_stack(|| inquire(bored_shaft, places()[1]));
}

#[test]
fn a_cut_cone_answers_or_refuses_every_inquiry() {
    on_small_stack(|| inquire(cut_cone, places()[1]));
}

#[test]
fn a_bored_shaft_is_copied_transformed_and_deleted() {
    on_small_stack(|| edit(bored_shaft, places()[0]));
}

#[test]
fn a_cut_cone_is_copied_transformed_and_deleted() {
    on_small_stack(|| edit(cut_cone, places()[1]));
}

#[test]
fn pairs_of_section_edged_bodies_are_refused_by_type() {
    on_small_stack(|| pair(bored_shaft, places()[0]));
    on_small_stack(|| pair(cut_cone, places()[1]));
}

#[test]
fn section_edged_bodies_replay_and_roll_back() {
    on_small_stack(|| replay(bored_shaft, places()[1]));
    on_small_stack(|| replay(cut_cone, places()[0]));
}

/// Time one more create, delete, transform and Boolean in a part that
/// already holds many small bodies. Run it in a release build:
/// `cargo test --release -p kernel --lib commit_cost -- --ignored --nocapture`.
#[test]
#[ignore = "benchmark: prints a table, asserts nothing about time"]
fn commit_cost_by_part_size() {
    const REPEATS: usize = 7;
    let created = |outcome: BooleanOutcome| match outcome {
        BooleanOutcome::Success(BooleanResult::Created(made)) => made.bodies()[0].clone(),
        other => panic!("{other:?}"),
    };
    println!("bodies   create   delete transform  boolean  [ms, best of {REPEATS}]");
    for rows in [1, 4, 16, 64] {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut edit = session.edit_part(part).unwrap();
        let cylinder = |x: f64, y: f64| {
            let place = Frame::world().with_origin(Point3::new(x, y, 0.0));
            CylinderRequest::new(place, 0.25, 1.0)
        };
        for row in 0..rows {
            let made = edit.create_cylinder(cylinder(0.0, f64::from(row)));
            let source = made.unwrap().into_result().unwrap().body();
            let row = LinearPatternRequest::new(source, Vec3::new(1.0, 0.0, 0.0), 1.0, 100);
            let made = edit.pattern_body_linear(row).unwrap().into_result();
            assert_eq!(made.unwrap().bodies().len(), 99);
        }
        let block = |edit: &mut crate::PartEdit<'_>, x: f64| {
            let place = Frame::world().with_origin(Point3::new(x, -9.0, 0.0));
            let request = BlockRequest::new(place, [2.0, 2.0, 2.0]);
            let made = edit.create_block(request).unwrap();
            made.into_result().unwrap().body()
        };
        let pair = [block(&mut edit, 0.0), block(&mut edit, 1.0)];
        let mut best = [f64::INFINITY; 4];
        let mut timed = |slot: usize, start: std::time::Instant| {
            best[slot] = best[slot].min(start.elapsed().as_secs_f64() * 1e3);
        };
        for _ in 0..REPEATS {
            let start = std::time::Instant::now();
            let made = edit.create_cylinder(cylinder(-9.0, 0.0)).unwrap();
            timed(0, start);
            let body = made.into_result().unwrap().body();

            let shift = Transform::translation(Vec3::new(0.0, 0.0, 9.0)).unwrap();
            let request = TransformBodyRequest::new(body.clone(), shift);
            let start = std::time::Instant::now();
            let made = edit.transform_body(request).unwrap();
            timed(2, start);
            let moved = made.into_result().unwrap().body().unwrap();

            let request = BooleanBodiesRequest::new(
                BooleanOperation::Unite,
                pair[0].clone(),
                pair[1].clone(),
            )
            .with_strategy(BooleanStrategy::General);
            let start = std::time::Instant::now();
            let made = edit.boolean_bodies(request).unwrap();
            timed(3, start);
            let united = created(made.into_result().unwrap());

            for doomed in [body, moved, united] {
                let start = std::time::Instant::now();
                let gone = edit.delete_body(DeleteBodyRequest::new(doomed)).unwrap();
                timed(1, start);
                gone.into_result().unwrap();
            }
        }
        let [create, delete, transform, boolean] = best;
        println!(
            "{:>6} {create:>8.3} {delete:>8.3} {transform:>9.3} {boolean:>8.3}",
            rows * 100
        );
    }
}
