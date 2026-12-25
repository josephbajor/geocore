//! Transform invariants against closed forms and independently computed
//! images: measures scale as `s³`/`s²`, centroids map to image points,
//! counts and lineage are unchanged, and every image passes `check_brep`.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec3};

use super::{Transform, TransformError, transform};
use crate::boolean::{BoolOp, boolean, point_in_brep};
use crate::brep::{Brep, BrepCurve, CurveIx, EdgeSpan};
use crate::build::{self, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::check::check_brep;
use crate::measure::{MassProperties, mass_properties};

pub(super) fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

pub(super) fn frame(origin: Vec3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(origin, z, x).unwrap()
}

/// The world frame and a general tilted, offset frame.
pub(super) fn frames() -> [(&'static str, Frame); 2] {
    [
        ("world", Frame::world()),
        (
            "tilted",
            frame(v3(0.3, -0.2, 0.1), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0)),
        ),
    ]
}

/// Placement data in local coordinates of a frame, with every local `y`
/// multiplied by `m` (`m = -1` builds the mirror image in the local
/// `y = 0` plane when the frame itself is the mirrored, re-handed frame).
pub(super) struct Local {
    pub frame: Frame,
    pub m: f64,
}

impl Local {
    pub fn p(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.frame.point_at(x, self.m * y, z)
    }
    pub fn d(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.frame.x() * x + self.frame.y() * (self.m * y) + self.frame.z() * z
    }
    fn q(&self, x: f64, y: f64) -> Point2 {
        Point2::new(x, self.m * y)
    }
    /// Frame at a local point with local axis `z` and local x hint.
    pub fn at(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        frame(
            self.p(o[0], o[1], o[2]),
            self.d(z[0], z[1], z[2]),
            self.d(x[0], x[1], x[2]),
        )
    }
    fn line(&self, x: f64, y: f64) -> ProfileSegment {
        ProfileSegment::Line { to: self.q(x, y) }
    }
    fn arc(&self, to: [f64; 2], center: [f64; 2], ccw: bool) -> ProfileSegment {
        ProfileSegment::Arc {
            to: self.q(to[0], to[1]),
            center: self.q(center[0], center[1]),
            // Flipping y turns counter-clockwise arcs clockwise.
            ccw: ccw == (self.m > 0.0),
        }
    }
}

/// One test solid: a name, its generator, and a local sampling box.
pub(super) struct Shape {
    pub name: &'static str,
    pub build: fn(&Local) -> Brep,
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// Whether the general Boolean engine decides this solid: its
    /// difference with an identical copy, and point membership.
    pub engine_decides: bool,
}

fn l_prism(l: &Local) -> Brep {
    let profile = Profile {
        outer: vec![
            l.line(4.0, 0.0),
            l.line(4.0, 1.5),
            l.line(1.5, 1.5),
            l.line(1.5, 3.0),
            l.line(0.0, 3.0),
            l.line(0.0, 0.0),
        ],
        holes: vec![vec![ProfileSegment::Circle {
            center: l.q(2.8, 0.7),
            radius: 0.4,
        }]],
    };
    build::extrude_profile(&l.frame, &profile, 2.0).unwrap()
}

/// The meridian profile of [`partial_revolve`], about the local `y` axis.
fn meridian(l: &Local) -> Profile {
    Profile {
        outer: vec![
            l.line(3.0, 0.0),
            l.arc([3.0, 1.2], [3.0, 0.6], true),
            l.line(1.5, 1.2),
            l.line(1.5, 2.0),
            l.line(1.0, 2.0),
            l.line(1.0, 0.0),
        ],
        holes: Vec::new(),
    }
}

pub(super) const REVOLVE_ANGLE: f64 = 2.2;

fn partial_revolve(l: &Local) -> Brep {
    let axis = RevolveAxis {
        origin: l.q(0.0, 0.0),
        direction: kgeom::vec::Vec2::new(0.0, l.m),
    };
    // A reflection reverses the turning sense about the mirrored axis.
    build::revolve_profile(
        &l.frame,
        &meridian(l),
        axis,
        RevolveSweep::Angle(REVOLVE_ANGLE * l.m),
    )
    .unwrap()
}

/// A partial turn of a sphere-arc meridian with a cone and a disc, about
/// the local `y` axis.
fn ball_revolve(l: &Local) -> Brep {
    let profile = Profile {
        outer: vec![
            l.arc([1.2, 0.5], [0.0, 0.0], true),
            l.line(0.6, 0.9),
            l.line(0.0, 0.9),
            l.line(0.0, -1.3),
        ],
        holes: Vec::new(),
    };
    let axis = RevolveAxis {
        origin: l.q(0.0, 0.0),
        direction: kgeom::vec::Vec2::new(0.0, l.m),
    };
    build::revolve_profile(
        &l.frame,
        &profile,
        axis,
        RevolveSweep::Angle(REVOLVE_ANGLE * l.m),
    )
    .unwrap()
}

fn frustum(l: &Local) -> Brep {
    build::cone(
        &l.at([1.0, 0.5, 0.0], [0.2, -0.3, 1.0], [1.0, 0.0, 0.0]),
        1.5,
        0.7,
        2.0,
    )
    .unwrap()
}

fn torus_slice(l: &Local) -> Brep {
    let ring = build::torus(&l.frame, 3.0, 0.8).unwrap();
    // A quarter between two planes through the axis, cut by two planes
    // across it at unequal heights.
    let quarter = build::block(
        &l.at([2.5, 2.5, 0.1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [5.0, 5.0, 0.8],
    )
    .unwrap();
    boolean(&ring, &quarter, BoolOp::Intersect).unwrap()
}

fn bored_ball(l: &Local) -> Brep {
    let ball = build::sphere(&l.frame.with_origin(l.p(0.5, 0.2, 0.0)), 1.3).unwrap();
    let axis = [0.3, 0.2, 1.0];
    let drill = build::cylinder(
        &l.at(
            [0.5 - 0.3 * 3.0, 0.2 - 0.2 * 3.0, -3.0],
            axis,
            [1.0, 0.0, 0.0],
        ),
        0.45,
        6.0,
    )
    .unwrap();
    boolean(&ball, &drill, BoolOp::Subtract).unwrap()
}

fn oblique_cut(l: &Local) -> Brep {
    let shaft = build::cylinder(
        &l.at([0.4, -0.3, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        1.1,
        4.0,
    )
    .unwrap();
    let slab = build::block(
        &l.at([0.4, -0.3, 2.0], [0.4, 0.25, 1.0], [1.0, 0.0, -0.4]),
        [12.0, 12.0, 1.2],
    )
    .unwrap();
    boolean(&shaft, &slab, BoolOp::Intersect).unwrap()
}

/// The chiral or off-centre solids every transform test runs on.
pub(super) fn shapes() -> [Shape; 7] {
    [
        Shape {
            name: "L prism with an off-centre hole",
            build: l_prism,
            lo: [-0.5, -0.5, -0.5],
            hi: [4.5, 3.5, 2.5],
            engine_decides: true,
        },
        Shape {
            name: "partial revolve with a torus arc",
            build: partial_revolve,
            lo: [-3.7, -0.3, -3.7],
            hi: [3.7, 2.3, 3.7],
            // The engine refuses point membership in, and the difference
            // with an identical copy of, a partial turn whose end faces
            // carry arcs ("curve near tangent to surface").
            engine_decides: false,
        },
        Shape {
            name: "partial revolve with a sphere arc",
            build: ball_revolve,
            lo: [-1.4, -1.4, -1.4],
            hi: [1.4, 1.0, 1.4],
            engine_decides: false,
        },
        Shape {
            name: "frustum",
            build: frustum,
            lo: [-1.0, -1.5, -0.3],
            hi: [3.0, 2.5, 2.3],
            engine_decides: true,
        },
        Shape {
            name: "torus slice",
            build: torus_slice,
            lo: [-0.2, -0.2, -0.4],
            hi: [4.0, 4.0, 0.7],
            engine_decides: true,
        },
        Shape {
            name: "bored ball",
            build: bored_ball,
            lo: [-1.0, -1.3, -1.5],
            hi: [2.0, 1.7, 1.5],
            engine_decides: true,
        },
        Shape {
            name: "oblique-cut cylinder",
            build: oblique_cut,
            lo: [-1.0, -1.7, 0.0],
            hi: [1.8, 1.1, 4.0],
            engine_decides: true,
        },
    ]
}

/// An irregular 3 × 3 × 3 grid of model-space points in a shape's local box.
pub(super) fn samples(shape: &Shape, local: &Local) -> Vec<Vec3> {
    let t = |axis: usize, f: f64| shape.lo[axis] + f * (shape.hi[axis] - shape.lo[axis]);
    let mut points = Vec::new();
    for i in [0.21, 0.52, 0.79] {
        for j in [0.17, 0.48, 0.83] {
            for k in [0.23, 0.55, 0.86] {
                points.push(local.p(t(0, i), t(1, j), t(2, k)));
            }
        }
    }
    points
}

pub(super) fn props(brep: &Brep) -> MassProperties {
    mass_properties(brep).unwrap()
}

pub(super) fn close(actual: f64, expected: f64, rel: f64) -> bool {
    (actual - expected).abs() <= rel * expected.abs().max(1.0)
}

/// Mirror of a point in the plane through `q` with unit normal `n`,
/// computed independently of [`Transform`].
pub(super) fn reflect_point(p: Vec3, q: Vec3, n: Vec3) -> Vec3 {
    p - n * (2.0 * (p - q).dot(n))
}

pub(super) fn reflect_vector(v: Vec3, n: Vec3) -> Vec3 {
    v - n * (2.0 * v.dot(n))
}

fn counts(brep: &Brep) -> [usize; 6] {
    [
        brep.surfaces.len(),
        brep.curves.len(),
        brep.vertices.len(),
        brep.edges.len(),
        brep.faces.len(),
        brep.solids.len(),
    ]
}

/// The transforms of the invariant table: name, transform, scale, and the
/// independent image of a point.
/// An independently computed point map.
type PointMap = Box<dyn Fn(Vec3) -> Vec3>;

fn transforms() -> Vec<(&'static str, Transform, f64, PointMap)> {
    let (q, n) = (v3(0.7, -1.1, 0.4), v3(0.48, 0.6, 0.64));
    let axis_point = v3(-0.5, 0.25, 1.0);
    let axis = v3(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let angle = 1.1_f64;
    let center = v3(2.0, -1.0, 0.5);
    let rotate = move |p: Vec3| {
        // Rodrigues about a unit axis, with sin/cos from kcore.
        let (s, c) = kcore::math::sincos(angle);
        let r = p - axis_point;
        axis_point + r * c + axis.cross(r) * s + axis * (axis.dot(r) * (1.0 - c))
    };
    let mirror = move |p: Vec3| reflect_point(p, q, n);
    let scale = move |p: Vec3| center + (p - center) * 1.75;
    let rotation = Transform::rotation(axis_point, axis * 3.0, angle).unwrap();
    let reflection = Transform::reflection(q, n * 2.0).unwrap();
    let scaling = Transform::scaling(center, 1.75).unwrap();
    vec![
        ("rotation", rotation, 1.0, Box::new(rotate)),
        ("reflection", reflection, 1.0, Box::new(mirror)),
        ("scaling", scaling, 1.75, Box::new(scale)),
        (
            "rotation, reflection, scaling",
            rotation.then(&reflection).unwrap().then(&scaling).unwrap(),
            1.75,
            Box::new(move |p| scale(mirror(rotate(p)))),
        ),
    ]
}

#[test]
fn similarity_images_keep_counts_lineage_conventions_and_scaled_measures() {
    for (frame_name, frame) in frames() {
        for shape in shapes() {
            let source = (shape.build)(&Local { frame, m: 1.0 });
            check_brep(&source, Tolerances::default()).unwrap();
            let before = props(&source);
            for (name, t, s, image) in transforms() {
                let what = format!("{frame_name} {}: {name}", shape.name);
                let mapped = transform(&source, &t).unwrap();
                check_brep(&mapped, Tolerances::default())
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(counts(&mapped), counts(&source), "{what}");
                assert_eq!(mapped.solids, source.solids, "{what}");
                let after = props(&mapped);
                assert!(
                    close(after.volume, before.volume * s * s * s, 1e-11),
                    "{what}: volume {} vs {}",
                    after.volume,
                    before.volume * s * s * s
                );
                assert!(
                    close(after.area, before.area * s * s, 1e-11),
                    "{what}: area {} vs {}",
                    after.area,
                    before.area * s * s
                );
                let centroid = image(before.centroid);
                assert!(
                    (after.centroid - centroid).norm() <= 1e-10,
                    "{what}: centroid {:?} vs {centroid:?}",
                    after.centroid
                );
                // Vertices map to their independent images, lineage carries.
                for (a, b) in source.vertices.iter().zip(&mapped.vertices) {
                    assert!((image(a.point) - b.point).norm() <= 1e-12 * 16.0, "{what}");
                    assert_eq!(a.source, b.source);
                }
                for (a, b) in source.edges.iter().zip(&mapped.edges) {
                    assert_eq!(a.sources, b.sources);
                    assert_eq!(a.curve, b.curve);
                }
                for (a, b) in source.faces.iter().zip(&mapped.faces) {
                    assert_eq!((a.sources.clone(), a.sense), (b.sources.clone(), b.sense));
                    assert_eq!(a.loops.len(), b.loops.len());
                }
                // Every carrier point maps onto the image carrier: edge
                // midpoints of the source land on the image edge.
                for (index, edge) in source.edges.iter().enumerate() {
                    let EdgeSpan::Bounded { range, .. } = edge.span else {
                        continue;
                    };
                    let EdgeSpan::Bounded { range: r, .. } = mapped.edges[index].span else {
                        panic!("{what}: a bounded edge became a ring");
                    };
                    let mid = crate::check::eval_curve(
                        &source.curves[edge.curve.0],
                        0.5 * (range.0 + range.1),
                    );
                    let mapped_mid =
                        crate::check::eval_curve(&mapped.curves[edge.curve.0], 0.5 * (r.0 + r.1));
                    assert!(
                        (image(mid) - mapped_mid).norm() <= 1e-11,
                        "{what}: edge {index} midpoint"
                    );
                }
            }
        }
    }
}

#[test]
fn reflections_reverse_edges_and_loops_and_rotations_do_not() {
    let source = partial_revolve(&Local {
        frame: frames()[1].1,
        m: 1.0,
    });
    let mirror = Transform::reflection(v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)).unwrap();
    let mirrored = transform(&source, &mirror).unwrap();
    for (a, b) in source.edges.iter().zip(&mirrored.edges) {
        match (a.span, b.span) {
            (
                EdgeSpan::Bounded {
                    vertices: [a0, a1], ..
                },
                EdgeSpan::Bounded {
                    vertices: [b0, b1],
                    range,
                },
            ) => {
                assert_eq!([b0, b1], [a1, a0]);
                if matches!(mirrored.curves[b.curve.0], BrepCurve::Circle(_)) {
                    assert!((0.0..core::f64::consts::TAU).contains(&range.0));
                }
            }
            (EdgeSpan::Ring, EdgeSpan::Ring) => {}
            spans => panic!("span kind changed: {spans:?}"),
        }
    }
    for (a, b) in source.faces.iter().zip(&mirrored.faces) {
        for (la, lb) in a.loops.iter().zip(&b.loops) {
            let reversed: Vec<_> = la.uses.iter().rev().copied().collect();
            assert_eq!(lb.uses, reversed);
        }
    }
    // Every carrier frame stays right-handed.
    for curve in &mirrored.curves {
        if let BrepCurve::Circle(circle) = curve {
            let f = circle.frame();
            assert!((f.x().cross(f.y()) - f.z()).norm() < 1e-14);
        }
    }
    let turned = Transform::rotation(v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 1.0), 0.4).unwrap();
    let rotated = transform(&source, &turned).unwrap();
    for (a, b) in source.faces.iter().zip(&rotated.faces) {
        assert_eq!(a.loops, b.loops);
    }
}

#[test]
fn composition_and_inverse_agree_with_pointwise_application() {
    let samples = [v3(0.0, 0.0, 0.0), v3(1.5, -2.0, 0.25), v3(-3.0, 4.0, 7.0)];
    let a = Transform::rotation(v3(1.0, 2.0, 3.0), v3(0.0, 0.6, 0.8), 2.0).unwrap();
    let b = Transform::reflection(v3(-1.0, 0.5, 0.0), v3(1.0, 1.0, 0.0)).unwrap();
    let c = Transform::scaling(v3(0.5, 0.5, 0.5), 0.2).unwrap();
    let d = Transform::translation(v3(3.0, -1.0, 2.0)).unwrap();
    let chain = a.then(&b).unwrap().then(&c).unwrap().then(&d).unwrap();
    assert!(chain.reverses_orientation());
    assert!(!a.then(&b).unwrap().then(&b).unwrap().reverses_orientation());
    assert!(close(chain.scale(), 0.2, 0.0));
    let inverse = chain.inverse().unwrap();
    for p in samples {
        let direct = d.point(c.point(b.point(a.point(p))));
        assert!((chain.point(p) - direct).norm() <= 1e-13);
        assert!((inverse.point(chain.point(p)) - p).norm() <= 1e-13);
        // Mirroring twice is the identity.
        assert!((b.point(b.point(p)) - p).norm() <= 1e-14);
    }
    let placed = frames()[1].1;
    let placement = Transform::placement(&placed).unwrap();
    assert!(placement.is_rigid());
    for p in samples {
        assert!((placement.point(p) - placed.point_at(p.x, p.y, p.z)).norm() <= 1e-14);
    }
    assert_eq!(
        Transform::identity().point(v3(1.0, 2.0, 3.0)),
        v3(1.0, 2.0, 3.0)
    );
}

#[test]
fn invalid_parameters_and_unrepresentable_images_are_typed_refusals() {
    let o = v3(0.0, 0.0, 0.0);
    let nan = v3(f64::NAN, 0.0, 0.0);
    let x = v3(1.0, 0.0, 0.0);
    let cases = [
        (Transform::translation(nan), TransformError::NonFinite),
        (Transform::reflection(nan, x), TransformError::NonFinite),
        (Transform::reflection(o, o), TransformError::ZeroDirection),
        (
            Transform::reflection(o, v3(f64::INFINITY, 0.0, 0.0)),
            TransformError::NonFinite,
        ),
        (
            Transform::rotation(o, o, 1.0),
            TransformError::ZeroDirection,
        ),
        (
            Transform::rotation(o, x, f64::NAN),
            TransformError::NonFinite,
        ),
        (Transform::scaling(o, 0.0), TransformError::DegenerateScale),
        (Transform::scaling(o, -2.0), TransformError::DegenerateScale),
        (
            Transform::scaling(o, f64::INFINITY),
            TransformError::DegenerateScale,
        ),
        (
            Transform::scaling(o, f64::NAN),
            TransformError::DegenerateScale,
        ),
        (
            Transform::scaling(o, 1e-310),
            TransformError::DegenerateScale,
        ),
        (Transform::scaling(nan, 2.0), TransformError::NonFinite),
    ];
    for (index, (result, error)) in cases.into_iter().enumerate() {
        assert_eq!(result, Err(error), "case {index}");
    }
    // Compositions and inverses that leave the float range are refused.
    let huge = Transform::scaling(o, 1e200).unwrap();
    assert_eq!(huge.then(&huge), Err(TransformError::DegenerateScale));
    let tiny = Transform::scaling(o, 1e-200).unwrap();
    assert_eq!(tiny.then(&tiny), Err(TransformError::DegenerateScale));
    let far = Transform::translation(v3(1e308, 0.0, 0.0)).unwrap();
    assert_eq!(
        far.then(&Transform::scaling(o, 10.0).unwrap()),
        Err(TransformError::NonFinite)
    );

    let block = build::block(&Frame::world(), [4.0, 4.0, 4.0]).unwrap();
    let ball = build::sphere(&Frame::world(), 4.0).unwrap();
    for brep in [&block, &ball] {
        assert_eq!(
            transform(brep, &Transform::scaling(o, 1e308).unwrap()),
            Err(TransformError::ImageNotRepresentable)
        );
    }
    let mut dangling = block.clone();
    dangling.edges[0].curve = CurveIx(99);
    assert_eq!(
        transform(&dangling, &Transform::identity()),
        Err(TransformError::DanglingIndex)
    );
    // An empty form maps to an empty form.
    assert_eq!(transform(&Brep::default(), &huge), Ok(Brep::default()));
}

#[test]
fn unit_conversion_scales_round_trip_with_exact_measures() {
    // A part 0.4 long in metres is 400 in millimetres: inside the size box
    // both ways.
    for (frame_name, frame) in frames() {
        for shape in shapes() {
            let source = (shape.build)(&Local { frame, m: 1.0 });
            let small = transform(
                &source,
                &Transform::scaling(v3(0.0, 0.0, 0.0), 0.1).unwrap(),
            )
            .unwrap();
            let before = props(&small);
            let mm =
                transform(&small, &Transform::scaling(v3(0.0, 0.0, 0.0), 1e3).unwrap()).unwrap();
            let back =
                transform(&mm, &Transform::scaling(v3(0.0, 0.0, 0.0), 1e-3).unwrap()).unwrap();
            let what = format!("{frame_name} {}", shape.name);
            for (brep, s) in [(&mm, 1e3), (&back, 1.0)] {
                check_brep(brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let p = props(brep);
                assert!(close(p.volume, before.volume * s * s * s, 1e-11), "{what}");
                assert!(close(p.area, before.area * s * s, 1e-11), "{what}");
                assert!(
                    (p.centroid - before.centroid * s).norm() <= 1e-12 * s.max(1.0) * 8.0,
                    "{what}: {:?} vs {:?}",
                    p.centroid,
                    before.centroid * s
                );
            }
            // Membership of sample points scales with the part.
            let local = Local { frame, m: 1.0 };
            for p in samples(&shape, &local) {
                let Ok(verdict) = point_in_brep(&source, p) else {
                    continue;
                };
                assert_eq!(point_in_brep(&mm, p * 100.0), Ok(verdict), "{what}");
                assert_eq!(point_in_brep(&back, p * 0.1), Ok(verdict), "{what}");
            }
        }
    }
}

#[test]
fn mirror_then_unite_across_a_face_plane_doubles_the_solid() {
    for (frame_name, frame) in frames() {
        // The L prism's x = 0 face, area 3 × 2.
        let prism = l_prism(&Local { frame, m: 1.0 });
        let mirror = Transform::reflection(frame.origin(), frame.x()).unwrap();
        let mirrored = transform(&prism, &mirror).unwrap();
        let union = boolean(&prism, &mirrored, BoolOp::Unite).unwrap();
        check_brep(&union, Tolerances::default()).unwrap();
        assert_eq!(union.solids.len(), 1, "{frame_name}");
        let (one, two) = (props(&prism), props(&union));
        assert!(close(two.volume, 2.0 * one.volume, 1e-11), "{frame_name}");
        assert!(
            close(two.area, 2.0 * one.area - 2.0 * 6.0, 1e-11),
            "{frame_name}"
        );

        // A half-disc prism mirrored in its flat face is a whole cylinder.
        let half = build::extrude_profile(
            &frame,
            &Profile {
                outer: vec![
                    ProfileSegment::Arc {
                        to: Point2::new(-1.0, 0.0),
                        center: Point2::new(0.0, 0.0),
                        ccw: true,
                    },
                    ProfileSegment::Line {
                        to: Point2::new(1.0, 0.0),
                    },
                ],
                holes: Vec::new(),
            },
            2.5,
        )
        .unwrap();
        let mirror = Transform::reflection(frame.origin(), frame.y()).unwrap();
        let whole = boolean(&half, &transform(&half, &mirror).unwrap(), BoolOp::Unite)
            .unwrap_or_else(|e| panic!("{frame_name}: {e:?}"));
        let cylinder = build::cylinder(&frame, 1.0, 2.5).unwrap();
        assert_eq!(whole.solids.len(), 1, "{frame_name}");
        assert_coincide(&whole, &cylinder, frame_name);

        // A partial revolve mirrored in its starting end face turns twice as
        // far. The oracle is the same meridian revolved through 2θ from a
        // frame turned by −θ about the axis, computed here independently of
        // `Transform`: R_y(φ) x = cos φ x − sin φ z.
        let segment = sector_through(&frame, REVOLVE_ANGLE);
        let mirror = Transform::reflection(frame.origin(), frame.z()).unwrap();
        let union = boolean(
            &segment,
            &transform(&segment, &mirror).unwrap(),
            BoolOp::Unite,
        )
        .unwrap_or_else(|e| panic!("{frame_name}: {e:?}"));
        assert_eq!(union.solids.len(), 1, "{frame_name}");
        assert!(close(
            props(&union).volume,
            2.0 * props(&segment).volume,
            1e-11
        ));
        let (sin, cos) = kcore::math::sincos(-REVOLVE_ANGLE);
        let start = Frame::new(
            frame.origin(),
            frame.x() * sin + frame.z() * cos,
            frame.x() * cos - frame.z() * sin,
        )
        .unwrap();
        assert_coincide(
            &union,
            &sector_through(&start, 2.0 * REVOLVE_ANGLE),
            frame_name,
        );
    }
}

/// A rectangle with one sloped side revolved about `frame`'s `y` axis.
fn sector_through(frame: &Frame, angle: f64) -> Brep {
    let corners = [(1.0, 0.0), (3.0, 0.0), (2.5, 1.2), (1.0, 1.2)];
    let profile = Profile {
        outer: corners
            .map(|(x, y)| ProfileSegment::Line {
                to: Point2::new(x, y),
            })
            .to_vec(),
        holes: Vec::new(),
    };
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: kgeom::vec::Vec2::new(0.0, 1.0),
    };
    build::revolve_profile(frame, &profile, axis, RevolveSweep::Angle(angle)).unwrap()
}

/// Equal exact measures and empty Boolean differences in both directions.
fn assert_coincide(a: &Brep, b: &Brep, what: &str) {
    let (p, q) = (props(a), props(b));
    assert!(
        close(p.volume, q.volume, 1e-11),
        "{what}: {} vs {}",
        p.volume,
        q.volume
    );
    assert!(
        close(p.area, q.area, 1e-11),
        "{what}: {} vs {}",
        p.area,
        q.area
    );
    assert!((p.centroid - q.centroid).norm() <= 1e-10, "{what}");
    for (x, y) in [(a, b), (b, a)] {
        let rest = boolean(x, y, BoolOp::Subtract).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(
            rest.solids.is_empty(),
            "{what}: {} solids left",
            rest.solids.len()
        );
    }
}

#[test]
fn a_circular_pattern_of_sectors_unites_into_a_ring() {
    let count = 6;
    let step = 2.0 * PI / count as f64;
    let (inner, outer, height) = (1.0, 2.5, 1.2);
    for (frame_name, frame) in frames() {
        let rectangle = Profile {
            outer: [(inner, 0.0), (outer, 0.0), (outer, height), (inner, height)]
                .map(|(x, y)| ProfileSegment::Line {
                    to: Point2::new(x, y),
                })
                .to_vec(),
            holes: Vec::new(),
        };
        let sector = build::revolve_profile(
            &frame,
            &rectangle,
            RevolveAxis {
                origin: Point2::new(0.0, 0.0),
                direction: kgeom::vec::Vec2::new(0.0, 1.0),
            },
            // A slight overlap keeps neighbours from meeting flush only.
            RevolveSweep::Angle(step + 0.1),
        )
        .unwrap();
        let mut ring = sector.clone();
        for k in 1..count {
            let turn = Transform::rotation(frame.origin(), frame.y(), step * k as f64).unwrap();
            let copy = transform(&sector, &turn).unwrap();
            ring = boolean(&ring, &copy, BoolOp::Unite)
                .unwrap_or_else(|e| panic!("{frame_name}: instance {k}: {e:?}"));
        }
        check_brep(&ring, Tolerances::default()).unwrap();
        assert_eq!(ring.solids.len(), 1, "{frame_name}");
        let expected = PI * (outer * outer - inner * inner) * height;
        let p = props(&ring);
        assert!(
            close(p.volume, expected, 1e-11),
            "{frame_name}: {} vs {expected}",
            p.volume
        );
        let area = 2.0 * PI * (outer * outer - inner * inner) + 2.0 * PI * (outer + inner) * height;
        assert!(
            close(p.area, area, 1e-11),
            "{frame_name}: {} vs {area}",
            p.area
        );
        // The ring's centroid is on the axis at half height.
        let centroid = frame.point_at(0.0, 0.5 * height, 0.0);
        assert!((p.centroid - centroid).norm() <= 1e-10, "{frame_name}");
    }
}
