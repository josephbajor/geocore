//! Closed-form oracles for the measured terms.
//!
//! Every solid here is assembled by hand in the neutral form, validated by
//! `check_brep`, and compared with volume, area, and centroid formulas
//! derived independently of the integration (caps and zones, Pappus,
//! apex-cone differences, projection of conical area). Each solid is
//! measured in a world frame and in a tilted, displaced one.

use super::*;
use crate::brep::{
    BrepEdge, BrepLoop, BrepShell, BrepSolid, BrepVertex, CurveIx, EdgeIx, EdgeUse, SurfaceIx,
    VertexIx,
};
use crate::build;
use crate::check::check_brep;
use kcore::math::atan;
use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::Point3;
use ktopo::entity::Sense::{Forward, Reversed};

const PI: f64 = core::f64::consts::PI;

/// Hand assembly of one solid.
#[derive(Default)]
pub(crate) struct Shape(pub(crate) Brep);

impl Shape {
    pub(crate) fn surface(&mut self, surface: BrepSurface) -> usize {
        self.0.surfaces.push(surface);
        self.0.surfaces.len() - 1
    }

    pub(crate) fn plane(&mut self, frame: Frame) -> usize {
        self.surface(BrepSurface::Plane(Plane::new(frame)))
    }

    pub(crate) fn curve(&mut self, curve: BrepCurve) -> usize {
        self.0.curves.push(curve);
        self.0.curves.len() - 1
    }

    pub(crate) fn vertex(&mut self, point: Point3) -> usize {
        self.0.vertices.push(BrepVertex {
            point,
            source: None,
        });
        self.0.vertices.len() - 1
    }

    pub(crate) fn edge(&mut self, curve: usize, span: EdgeSpan) -> usize {
        self.0.edges.push(BrepEdge {
            curve: CurveIx(curve),
            span,
            sources: Vec::new(),
        });
        self.0.edges.len() - 1
    }

    /// A complete circle or ellipse.
    pub(crate) fn ring(&mut self, curve: BrepCurve) -> usize {
        let curve = self.curve(curve);
        self.edge(curve, EdgeSpan::Ring)
    }

    /// A bounded span of `curve` between two vertices.
    pub(crate) fn span(&mut self, curve: BrepCurve, range: (f64, f64), ends: [usize; 2]) -> usize {
        let curve = self.curve(curve);
        self.edge(
            curve,
            EdgeSpan::Bounded {
                range,
                vertices: ends.map(VertexIx),
            },
        )
    }

    pub(crate) fn face(&mut self, surface: usize, sense: Sense, loops: &[&[(usize, Sense)]]) {
        self.0.faces.push(BrepFace {
            surface: SurfaceIx(surface),
            sense,
            loops: loops
                .iter()
                .map(|uses| BrepLoop {
                    uses: uses
                        .iter()
                        .map(|&(edge, sense)| EdgeUse {
                            edge: EdgeIx(edge),
                            sense,
                        })
                        .collect(),
                })
                .collect(),
            sources: Vec::new(),
        });
    }

    /// Close the faces into one solid that satisfies the conventions.
    pub(crate) fn solid(mut self) -> Brep {
        self.0.solids.push(BrepSolid {
            outer: BrepShell {
                faces: (0..self.0.faces.len()).map(FaceIx).collect(),
            },
            cavities: Vec::new(),
        });
        check_brep(&self.0, Tolerances::default()).expect("hand-built solid is valid");
        self.0
    }
}

const WORLD_SPIN: ([f64; 3], [f64; 3]) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);

pub(crate) fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap(),
    ]
}

/// Direction with local components `v` in `base`.
pub(crate) fn dir(base: &Frame, v: [f64; 3]) -> Vec3 {
    base.x() * v[0] + base.y() * v[1] + base.z() * v[2]
}

/// Frame at local point `o` with local axis `z` and x hint `x`.
pub(crate) fn sub(base: &Frame, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(base.point_at(o[0], o[1], o[2]), dir(base, z), dir(base, x)).unwrap()
}

pub(crate) fn circle(frame: Frame, radius: f64) -> BrepCurve {
    BrepCurve::Circle(Circle::new(frame, radius).unwrap())
}

pub(crate) fn line(from: Point3, toward: Vec3) -> BrepCurve {
    BrepCurve::Line(Line::new(from, toward).unwrap())
}

/// A unit vector and one perpendicular to it, in local components.
pub(crate) fn axis_pair(n: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let length = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    let n = n.map(|c| c / length);
    let hint = if n[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    (n, hint)
}

/// Compare volume, area, and (when given, in `base` coordinates) centroid.
fn expect(
    what: &str,
    brep: &Brep,
    base: &Frame,
    volume: f64,
    area: f64,
    centroid: Option<[f64; 3]>,
) {
    let measured = mass_properties(brep).unwrap_or_else(|error| panic!("{what}: {error:?}"));
    let relative = |actual: f64, expected: f64| (actual - expected).abs() / expected.abs();
    assert!(
        relative(measured.volume, volume) < 1e-12,
        "{what}: volume {} vs {volume}",
        measured.volume
    );
    assert!(
        relative(measured.area, area) < 1e-12,
        "{what}: area {} vs {area}",
        measured.area
    );
    if let Some(c) = centroid {
        let expected = base.point_at(c[0], c[1], c[2]);
        let scale = expected.norm() + area.sqrt();
        assert!(
            (measured.centroid - expected).norm() < 1e-12 * scale,
            "{what}: centroid {:?} vs {expected:?}",
            measured.centroid
        );
    }
    assert_eq!(volume_of(brep), measured.volume, "{what}: volume() differs");
}

fn volume_of(brep: &Brep) -> f64 {
    volume(brep).expect("volume")
}

#[test]
fn whole_spheres_tori_and_frusta_match_closed_forms() {
    for base in frames() {
        let (r, major, minor) = (1.5, 3.0, 0.75);
        expect(
            "sphere",
            &build::sphere(&base, r).unwrap(),
            &base,
            4.0 / 3.0 * PI * r * r * r,
            4.0 * PI * r * r,
            Some([0.0; 3]),
        );
        expect(
            "torus",
            &build::torus(&base, major, minor).unwrap(),
            &base,
            2.0 * PI * PI * major * minor * minor,
            4.0 * PI * PI * major * minor,
            Some([0.0; 3]),
        );
        for (rb, rt, h) in [
            (2.0_f64, 0.5_f64, 3.0_f64),
            (0.5, 2.0, 3.0),
            (1.0, 1.2, 0.4),
        ] {
            let q = rb * rb + rb * rt + rt * rt;
            let slant = (h * h + (rb - rt) * (rb - rt)).sqrt();
            expect(
                "frustum",
                &build::cone(&base, rb, rt, h).unwrap(),
                &base,
                PI * h / 3.0 * q,
                PI * (rb * rb + rt * rt) + PI * (rb + rt) * slant,
                Some([
                    0.0,
                    0.0,
                    h / 4.0 * (rb * rb + 2.0 * rb * rt + 3.0 * rt * rt) / q,
                ]),
            );
        }
    }
}

/// The part of a sphere of radius `r` beyond the plane at signed distance
/// `d` from its centre along local direction `n`, with the sphere's stored
/// frame turned by `spin` so that its poles fall in different places.
pub(crate) fn spherical_cap(
    base: &Frame,
    r: f64,
    n: [f64; 3],
    d: f64,
    spin: ([f64; 3], [f64; 3]),
) -> Brep {
    let (n, hint) = axis_pair(n);
    let mut s = Shape::default();
    let ball = s.surface(BrepSurface::Sphere(
        Sphere::new(sub(base, [0.0; 3], spin.0, spin.1), r).unwrap(),
    ));
    let cut = sub(base, n.map(|c| c * d), n, hint);
    let plane = s.plane(cut);
    let rim = s.ring(circle(cut, (r * r - d * d).sqrt()));
    // Seen from outside, the cap lies to the left of its rim run
    // counterclockwise about `n`; the cut face looks along `-n`.
    s.face(ball, Forward, &[&[(rim, Forward)]]);
    s.face(plane, Reversed, &[&[(rim, Reversed)]]);
    s.solid()
}

#[test]
fn spherical_caps_in_every_direction_match_the_cap_formulas() {
    let r = 1.3;
    let directions = [
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
        [1.0, 2.0, 2.0],
        [-2.0, 1.0, 2.0],
        [1.0, 1.0, 1.0],
        [0.3, -0.9, 0.1],
    ];
    let spins = [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]),
        ([-0.3, 0.9, 0.2], [1.0, 0.1, 0.0]),
    ];
    for base in frames() {
        for n in directions {
            for spin in spins {
                // Small caps, the hemisphere, and caps larger than it.
                for d in [0.95 * r, 0.3 * r, 0.0, -0.4 * r, -0.9 * r] {
                    let h = r - d;
                    let volume = PI * h * h * (3.0 * r - h) / 3.0;
                    let area = 2.0 * PI * r * h + PI * (r * r - d * d);
                    let along = 3.0 * (2.0 * r - h) * (2.0 * r - h) / (4.0 * (3.0 * r - h));
                    let (unit, _) = axis_pair(n);
                    expect(
                        &format!("cap n={n:?} d={d}"),
                        &spherical_cap(&base, r, n, d, spin),
                        &base,
                        volume,
                        area,
                        Some(unit.map(|c| c * along)),
                    );
                }
            }
        }
    }
}

#[test]
fn spherical_zone_and_lens_match_closed_forms() {
    for base in frames() {
        // Zone between two parallel planes.
        let (r, d1, d2) = (1.3, -0.4, 0.6);
        let (n, hint) = axis_pair([1.0, -2.0, 2.0]);
        let mut s = Shape::default();
        let ball = s.surface(BrepSurface::Sphere(Sphere::new(base, r).unwrap()));
        let (low, high) = (
            sub(&base, n.map(|c| c * d1), n, hint),
            sub(&base, n.map(|c| c * d2), n, hint),
        );
        let (a1, a2) = ((r * r - d1 * d1).sqrt(), (r * r - d2 * d2).sqrt());
        let (bottom, top) = (s.plane(low), s.plane(high));
        let (rim1, rim2) = (s.ring(circle(low, a1)), s.ring(circle(high, a2)));
        s.face(ball, Forward, &[&[(rim1, Forward)], &[(rim2, Reversed)]]);
        s.face(bottom, Reversed, &[&[(rim1, Reversed)]]);
        s.face(top, Forward, &[&[(rim2, Forward)]]);
        let h = d2 - d1;
        expect(
            "zone",
            &s.solid(),
            &base,
            PI * h / 6.0 * (3.0 * a1 * a1 + 3.0 * a2 * a2 + h * h),
            2.0 * PI * r * h + PI * (a1 * a1 + a2 * a2),
            None,
        );

        // Lens: two caps on one circle. Sphere 1 at the origin, sphere 2 at
        // distance `d` along `n`.
        let (r1, r2, d) = (1.3, 0.9, 1.46_f64.sqrt());
        let p = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
        let mut s = Shape::default();
        let first = s.surface(BrepSurface::Sphere(Sphere::new(base, r1).unwrap()));
        let second = s.surface(BrepSurface::Sphere(
            Sphere::new(
                sub(&base, n.map(|c| c * d), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                r2,
            )
            .unwrap(),
        ));
        let rim = s.ring(circle(
            sub(&base, n.map(|c| c * p), n, hint),
            (r1 * r1 - p * p).sqrt(),
        ));
        // The cap of sphere 1 points along `n`, that of sphere 2 against it.
        s.face(first, Forward, &[&[(rim, Forward)]]);
        s.face(second, Forward, &[&[(rim, Reversed)]]);
        let (h1, h2) = (r1 - p, r2 - (d - p));
        expect(
            "lens",
            &s.solid(),
            &base,
            PI * (r1 + r2 - d)
                * (r1 + r2 - d)
                * (d * d + 2.0 * d * (r1 + r2) - 3.0 * (r1 - r2) * (r1 - r2))
                / (12.0 * d),
            2.0 * PI * (r1 * h1 + r2 * h2),
            None,
        );
    }
}

#[test]
fn sphere_octant_bounded_by_three_great_arcs_matches_closed_forms() {
    for base in frames() {
        let r = 1.7;
        let mut s = Shape::default();
        let ball = s.surface(BrepSurface::Sphere(
            // A stored frame unrelated to the octant's planes.
            Sphere::new(sub(&base, [0.0; 3], [0.6, 0.0, 0.8], [0.0, 1.0, 0.0]), r).unwrap(),
        ));
        let centre = s.vertex(base.point_at(0.0, 0.0, 0.0));
        let px = s.vertex(base.point_at(r, 0.0, 0.0));
        let py = s.vertex(base.point_at(0.0, r, 0.0));
        let pz = s.vertex(base.point_at(0.0, 0.0, r));
        let quarter = (0.0, 0.5 * PI);
        // Each arc runs counterclockwise about the third axis.
        let frame_xy = sub(&base, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let frame_yz = sub(&base, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let frame_zx = sub(&base, [0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let xy = s.span(circle(frame_xy, r), quarter, [px, py]);
        let yz = s.span(circle(frame_yz, r), quarter, [py, pz]);
        let zx = s.span(circle(frame_zx, r), quarter, [pz, px]);
        let origin = base.point_at(0.0, 0.0, 0.0);
        let cx = s.span(line(origin, base.x()), (0.0, r), [centre, px]);
        let cy = s.span(line(origin, base.y()), (0.0, r), [centre, py]);
        let cz = s.span(line(origin, base.z()), (0.0, r), [centre, pz]);
        s.face(
            ball,
            Forward,
            &[&[(xy, Forward), (yz, Forward), (zx, Forward)]],
        );
        let (plane_xy, plane_yz, plane_zx) =
            (s.plane(frame_xy), s.plane(frame_yz), s.plane(frame_zx));
        // Each flat face looks against its plane's normal.
        s.face(
            plane_xy,
            Reversed,
            &[&[(cy, Forward), (xy, Reversed), (cx, Reversed)]],
        );
        s.face(
            plane_yz,
            Reversed,
            &[&[(cz, Forward), (yz, Reversed), (cy, Reversed)]],
        );
        s.face(
            plane_zx,
            Reversed,
            &[&[(cx, Forward), (zx, Reversed), (cz, Reversed)]],
        );
        expect(
            "octant",
            &s.solid(),
            &base,
            PI * r * r * r / 6.0,
            0.5 * PI * r * r + 0.75 * PI * r * r,
            Some([0.375 * r; 3]),
        );
    }
}

/// The part of a torus on one side of the plane `z = cut` perpendicular to
/// its axis.
pub(crate) fn torus_slice(base: &Frame, major: f64, minor: f64, cut: f64, upper: bool) -> Brep {
    let mut s = Shape::default();
    let ring = s.surface(BrepSurface::Torus(Torus::new(*base, major, minor).unwrap()));
    let level = sub(base, [0.0, 0.0, cut], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = s.plane(level);
    let w = (minor * minor - cut * cut).sqrt();
    let outer = s.ring(circle(level, major + w));
    let inner = s.ring(circle(level, major - w));
    if upper {
        s.face(ring, Forward, &[&[(outer, Forward)], &[(inner, Reversed)]]);
        s.face(
            plane,
            Reversed,
            &[&[(outer, Reversed)], &[(inner, Forward)]],
        );
    } else {
        s.face(ring, Forward, &[&[(outer, Reversed)], &[(inner, Forward)]]);
        s.face(plane, Forward, &[&[(outer, Forward)], &[(inner, Reversed)]]);
    }
    s.solid()
}

#[test]
fn torus_slices_perpendicular_to_the_axis_match_pappus() {
    let (major, minor) = (1.6_f64, 0.5_f64);
    for base in frames() {
        for cut in [0.0_f64, 0.2, -0.35, 0.45] {
            let w = (minor * minor - cut * cut).sqrt();
            // The tube disc above the cut is a circular segment whose
            // centroid stays at distance `major` from the axis.
            let segment = minor * minor * kcore::math::atan2(w, cut) - cut * w;
            let band = 2.0 * PI * minor * major * (PI - 2.0 * kcore::math::atan2(cut, w));
            let annulus = 4.0 * PI * major * w;
            let whole_volume = 2.0 * PI * PI * major * minor * minor;
            let whole_area = 4.0 * PI * PI * major * minor;
            expect(
                &format!("torus above z={cut}"),
                &torus_slice(&base, major, minor, cut, true),
                &base,
                2.0 * PI * major * segment,
                band + annulus,
                None,
            );
            expect(
                &format!("torus below z={cut}"),
                &torus_slice(&base, major, minor, cut, false),
                &base,
                whole_volume - 2.0 * PI * major * segment,
                whole_area - band + annulus,
                None,
            );
        }
        // The symmetric half has its centroid at the half disc's height.
        expect(
            "upper half torus",
            &torus_slice(&base, major, minor, 0.0, true),
            &base,
            PI * PI * major * minor * minor,
            2.0 * PI * PI * major * minor + 4.0 * PI * major * minor,
            Some([0.0, 0.0, 4.0 * minor / (3.0 * PI)]),
        );
    }
}

/// The half `y >= 0` of a torus: its two tube circles lie in the plane
/// `y = 0`.
pub(crate) fn half_torus(base: &Frame, major: f64, minor: f64) -> Brep {
    let mut s = Shape::default();
    let ring = s.surface(BrepSurface::Torus(Torus::new(*base, major, minor).unwrap()));
    let near = sub(base, [major, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let far = sub(base, [-major, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let (disc_near, disc_far) = (s.plane(near), s.plane(far));
    let (rim_near, rim_far) = (s.ring(circle(near, minor)), s.ring(circle(far, minor)));
    s.face(
        ring,
        Forward,
        &[&[(rim_near, Forward)], &[(rim_far, Forward)]],
    );
    s.face(disc_near, Reversed, &[&[(rim_near, Reversed)]]);
    s.face(disc_far, Reversed, &[&[(rim_far, Reversed)]]);
    s.solid()
}

#[test]
fn half_torus_cut_through_its_axis_matches_closed_forms() {
    let (major, minor) = (1.6, 0.5);
    for base in frames() {
        expect(
            "half torus",
            &half_torus(&base, major, minor),
            &base,
            PI * PI * major * minor * minor,
            2.0 * PI * PI * major * minor + 2.0 * PI * minor * minor,
            Some([
                0.0,
                2.0 * major / PI + minor * minor / (2.0 * PI * major),
                0.0,
            ]),
        );
    }
}

#[test]
fn half_frustum_cut_through_its_axis_matches_closed_forms() {
    let (rb, rt, h) = (0.6, 1.4, 2.0);
    for base in frames() {
        let mut s = Shape::default();
        let side = s.surface(BrepSurface::Cone(
            Cone::new(base, rb, atan((rt - rb) / h)).unwrap(),
        ));
        let top_frame = sub(&base, [0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let (bottom, top) = (s.plane(base), s.plane(top_frame));
        let cut = s.plane(sub(&base, [0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]));
        let a = s.vertex(base.point_at(rb, 0.0, 0.0));
        let b = s.vertex(base.point_at(-rb, 0.0, 0.0));
        let c = s.vertex(base.point_at(rt, 0.0, h));
        let d = s.vertex(base.point_at(-rt, 0.0, h));
        let slant = ((rt - rb) * (rt - rb) + h * h).sqrt();
        let base_arc = s.span(circle(base, rb), (0.0, PI), [a, b]);
        let top_arc = s.span(circle(top_frame, rt), (0.0, PI), [c, d]);
        let ac = s.span(
            line(base.point_at(rb, 0.0, 0.0), dir(&base, [rt - rb, 0.0, h])),
            (0.0, slant),
            [a, c],
        );
        let bd = s.span(
            line(base.point_at(-rb, 0.0, 0.0), dir(&base, [rb - rt, 0.0, h])),
            (0.0, slant),
            [b, d],
        );
        let ba = s.span(
            line(base.point_at(-rb, 0.0, 0.0), base.x()),
            (0.0, 2.0 * rb),
            [b, a],
        );
        let dc = s.span(
            line(base.point_at(-rt, 0.0, h), base.x()),
            (0.0, 2.0 * rt),
            [d, c],
        );
        s.face(
            side,
            Forward,
            &[&[
                (base_arc, Forward),
                (bd, Forward),
                (top_arc, Reversed),
                (ac, Reversed),
            ]],
        );
        s.face(bottom, Reversed, &[&[(ba, Reversed), (base_arc, Reversed)]]);
        s.face(top, Forward, &[&[(top_arc, Forward), (dc, Forward)]]);
        s.face(
            cut,
            Reversed,
            &[&[(ba, Forward), (ac, Forward), (dc, Reversed), (bd, Reversed)]],
        );
        expect(
            "half frustum",
            &s.solid(),
            &base,
            PI * h / 6.0 * (rb * rb + rb * rt + rt * rt),
            0.5 * PI * (rb + rt) * slant + 0.5 * PI * (rb * rb + rt * rt) + (rb + rt) * h,
            None,
        );
    }
}

/// A cylinder of radius `r` about `base.z` from its base to the plane
/// through the axis at height `zc` whose normal is tilted by `degrees`
/// toward local `+x`: the top rim is an ellipse.
pub(crate) fn bevelled_cylinder(base: &Frame, r: f64, zc: f64, degrees: f64) -> Brep {
    let (sin, cos) = sincos(degrees.to_radians());
    let (normal, along) = ([sin, 0.0, cos], [cos, 0.0, -sin]);
    let mut s = Shape::default();
    let wall = s.surface(BrepSurface::Cylinder(Cylinder::new(*base, r).unwrap()));
    let cut = sub(base, [0.0, 0.0, zc], normal, along);
    let (bottom, top) = (s.plane(*base), s.plane(cut));
    let rim = s.ring(circle(*base, r));
    let section = s.ring(BrepCurve::Ellipse(Ellipse::new(cut, r / cos, r).unwrap()));
    s.face(bottom, Reversed, &[&[(rim, Reversed)]]);
    s.face(wall, Forward, &[&[(rim, Forward)], &[(section, Reversed)]]);
    s.face(top, Forward, &[&[(section, Forward)]]);
    s.solid()
}

#[test]
fn oblique_cuts_of_cylinders_and_cones_match_closed_forms() {
    for base in frames() {
        for degrees in [12.0_f64, 25.0, 40.0] {
            let (sin, cos) = sincos(degrees.to_radians());
            let normal = [sin, 0.0, cos];
            let along = [cos, 0.0, -sin];

            // Cylinder of radius `r` from its base to the oblique plane
            // through the axis at height `zc`.
            let (r, zc) = (1.1, 3.0);
            // By symmetry about the axis the wall averages to height `zc`.
            expect(
                &format!("bevelled cylinder {degrees}"),
                &bevelled_cylinder(&base, r, zc, degrees),
                &base,
                PI * r * r * zc,
                PI * r * r + 2.0 * PI * r * zc + PI * r * r / cos,
                None,
            );

            // Cylinder between two oblique planes: both rims are ellipses.
            let mut s = Shape::default();
            let wall = s.surface(BrepSurface::Cylinder(Cylinder::new(base, r).unwrap()));
            let (low, high) = (
                sub(&base, [0.0, 0.0, 1.0], normal, along),
                sub(&base, [0.0, 0.0, 2.2], [-sin, 0.0, cos], [cos, 0.0, sin]),
            );
            let (bottom, top) = (s.plane(low), s.plane(high));
            let lower = s.ring(BrepCurve::Ellipse(Ellipse::new(low, r / cos, r).unwrap()));
            let upper = s.ring(BrepCurve::Ellipse(Ellipse::new(high, r / cos, r).unwrap()));
            s.face(bottom, Reversed, &[&[(lower, Reversed)]]);
            s.face(wall, Forward, &[&[(lower, Forward)], &[(upper, Reversed)]]);
            s.face(top, Forward, &[&[(upper, Forward)]]);
            expect(
                &format!("cylinder wedge {degrees}"),
                &s.solid(),
                &base,
                PI * r * r * 1.2,
                2.0 * PI * r * r / cos + 2.0 * PI * r * 1.2,
                None,
            );

            // Widening cone `rho = rb + k z` from its base to the oblique
            // plane through the axis at height `zc`.
            let (rb, k, zc) = (0.8, 0.3, 1.5);
            let t = sin / cos;
            let reach = rb + k * zc;
            // Section points in the tilt direction, toward `+x` and `-x`.
            let (x1, x2) = (reach / (1.0 + k * t), -reach / (1.0 - k * t));
            let xc = 0.5 * (x1 + x2);
            let centre = [xc, 0.0, zc - xc * t];
            let semi_tilt = 0.5 * (x1 - x2) / cos;
            let rho_centre = rb + k * centre[2];
            let semi_cross = (rho_centre * rho_centre - xc * xc).sqrt();
            assert!(
                semi_tilt > semi_cross,
                "the tilt direction is the major axis"
            );
            let section_area = PI * semi_tilt * semi_cross;
            let mut s = Shape::default();
            let side = s.surface(BrepSurface::Cone(Cone::new(base, rb, atan(k)).unwrap()));
            let cut = sub(&base, centre, normal, along);
            let (bottom, top) = (s.plane(base), s.plane(cut));
            let rim = s.ring(circle(base, rb));
            let section = s.ring(BrepCurve::Ellipse(
                Ellipse::new(cut, semi_tilt, semi_cross).unwrap(),
            ));
            s.face(bottom, Reversed, &[&[(rim, Reversed)]]);
            s.face(side, Forward, &[&[(rim, Forward)], &[(section, Reversed)]]);
            s.face(top, Forward, &[&[(section, Forward)]]);
            // Apex at `z = -rb / k`. A cone over a planar base has a third
            // of base times height, and conical area projects onto the
            // plane perpendicular to the axis with factor `sin(alpha)`.
            let apex_to_plane = (zc + rb / k) * cos;
            let volume = section_area * apex_to_plane / 3.0 - PI * rb * rb * (rb / k) / 3.0;
            let sin_alpha = k / (1.0 + k * k).sqrt();
            let lateral = (section_area * cos - PI * rb * rb) / sin_alpha;
            expect(
                &format!("oblique cone {degrees}"),
                &s.solid(),
                &base,
                volume,
                PI * rb * rb + lateral + section_area,
                None,
            );
        }
    }
}

#[test]
fn cone_faces_that_contain_the_apex_match_closed_forms() {
    for base in frames() {
        for (rb, h) in [(1.0_f64, 2.0_f64), (2.5, 0.4), (0.2, 3.0)] {
            // A full cone standing on its base: the carrier's axis points
            // from the base away from the apex.
            let mut s = Shape::default();
            let down = sub(&base, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
            let side = s.surface(BrepSurface::Cone(
                Cone::new(down, rb, atan(rb / h)).unwrap(),
            ));
            let bottom = s.plane(base);
            let rim = s.ring(circle(base, rb));
            s.face(side, Forward, &[&[(rim, Forward)]]);
            s.face(bottom, Reversed, &[&[(rim, Reversed)]]);
            // The conventions are checked on the faces alone: whether a
            // vertex is wanted at the apex is not this module's business.
            s.0.solids.push(BrepSolid {
                outer: BrepShell {
                    faces: vec![FaceIx(0), FaceIx(1)],
                },
                cavities: Vec::new(),
            });
            expect(
                &format!("cone rb={rb} h={h}"),
                &s.0,
                &base,
                PI * rb * rb * h / 3.0,
                PI * rb * rb + PI * rb * (rb * rb + h * h).sqrt(),
                Some([0.0, 0.0, h / 4.0]),
            );

            // The same tip cut by an oblique plane: an elliptical base.
            // Tilted well short of the cone's own slope, so the section
            // stays an ellipse.
            let k = rb / h;
            let t = 0.4 / k;
            let cos = 1.0 / (1.0 + t * t).sqrt();
            let sin = t * cos;
            // Cone `rho = k (h - z)`, plane `z = zc - x t`.
            let zc = 0.35 * h;
            let (x1, x2) = (k * (h - zc) / (1.0 - k * t), -k * (h - zc) / (1.0 + k * t));
            let xc = 0.5 * (x1 + x2);
            let centre = [xc, 0.0, zc - xc * t];
            let semi_tilt = 0.5 * (x1 - x2) / cos;
            let rho_centre = k * (h - centre[2]);
            let semi_cross = (rho_centre * rho_centre - xc * xc).sqrt();
            let (major, minor, x_axis) = if semi_tilt >= semi_cross {
                (semi_tilt, semi_cross, [cos, 0.0, -sin])
            } else {
                (semi_cross, semi_tilt, [0.0, 1.0, 0.0])
            };
            let cut = sub(&base, centre, [sin, 0.0, cos], x_axis);
            let mut s = Shape::default();
            let side = s.surface(BrepSurface::Cone(Cone::new(down, rb, atan(k)).unwrap()));
            let plane = s.plane(cut);
            let section = s.ring(BrepCurve::Ellipse(Ellipse::new(cut, major, minor).unwrap()));
            s.face(side, Forward, &[&[(section, Forward)]]);
            s.face(plane, Reversed, &[&[(section, Reversed)]]);
            s.0.solids.push(BrepSolid {
                outer: BrepShell {
                    faces: vec![FaceIx(0), FaceIx(1)],
                },
                cavities: Vec::new(),
            });
            let section_area = PI * major * minor;
            let apex_to_plane = (h - zc) * cos;
            let sin_alpha = k / (1.0 + k * k).sqrt();
            expect(
                &format!("oblique tip rb={rb} h={h}"),
                &s.0,
                &base,
                section_area * apex_to_plane / 3.0,
                section_area + section_area * cos / sin_alpha,
                None,
            );
        }
    }
}

#[test]
fn inward_facing_curved_faces_match_closed_forms() {
    for base in frames() {
        // A cylinder with a countersunk through hole (a reversed cone
        // band), and a half-torus groove around its outside.
        let (r, h) = (2.0_f64, 1.5_f64);
        let (hole_low, hole_high) = (0.4_f64, 1.1_f64);
        let (groove, level) = (0.3_f64, 0.8_f64);
        let mut s = Shape::default();
        let top_frame = sub(&base, [0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let (bottom, top) = (s.plane(base), s.plane(top_frame));
        let wall = s.surface(BrepSurface::Cylinder(Cylinder::new(base, r).unwrap()));
        let sink = s.surface(BrepSurface::Cone(
            Cone::new(base, hole_low, atan((hole_high - hole_low) / h)).unwrap(),
        ));
        let ring_frame = sub(&base, [0.0, 0.0, level], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let channel = s.surface(BrepSurface::Torus(
            Torus::new(ring_frame, r, groove).unwrap(),
        ));
        let rim_low = s.ring(circle(base, r));
        let rim_high = s.ring(circle(top_frame, r));
        let hole_bottom = s.ring(circle(base, hole_low));
        let hole_top = s.ring(circle(top_frame, hole_high));
        let below = sub(
            &base,
            [0.0, 0.0, level - groove],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        );
        let above = sub(
            &base,
            [0.0, 0.0, level + groove],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        );
        let (lip_low, lip_high) = (s.ring(circle(below, r)), s.ring(circle(above, r)));
        s.face(
            bottom,
            Reversed,
            &[&[(rim_low, Reversed)], &[(hole_bottom, Forward)]],
        );
        s.face(
            top,
            Forward,
            &[&[(rim_high, Forward)], &[(hole_top, Reversed)]],
        );
        s.face(
            wall,
            Forward,
            &[&[(rim_low, Forward)], &[(lip_low, Reversed)]],
        );
        s.face(
            wall,
            Forward,
            &[&[(lip_high, Forward)], &[(rim_high, Reversed)]],
        );
        s.face(
            sink,
            Reversed,
            &[&[(hole_bottom, Reversed)], &[(hole_top, Forward)]],
        );
        s.face(
            channel,
            Reversed,
            &[&[(lip_low, Forward)], &[(lip_high, Reversed)]],
        );
        let hole =
            PI * h / 3.0 * (hole_low * hole_low + hole_low * hole_high + hole_high * hole_high);
        // Pappus on the half disc inside the cylinder radius.
        let groove_volume = 0.5 * PI * groove * groove * 2.0 * PI * (r - 4.0 * groove / (3.0 * PI));
        let groove_area = 2.0 * PI * groove * (PI * r - 2.0 * groove);
        let slant = (h * h + (hole_high - hole_low) * (hole_high - hole_low)).sqrt();
        expect(
            "countersunk grooved cylinder",
            &s.solid(),
            &base,
            PI * r * r * h - hole - groove_volume,
            2.0 * PI * r * r - PI * (hole_low * hole_low + hole_high * hole_high)
                + 2.0 * PI * r * (h - 2.0 * groove)
                + PI * (hole_low + hole_high) * slant
                + groove_area,
            None,
        );

        // A block with a spherical pocket in its top face and a spherical
        // void inside: reversed sphere faces with one loop and with none.
        let (half, depth) = (2.0_f64, 3.0_f64);
        let (ball, sunk) = (0.9_f64, 0.35_f64);
        let void = 0.5_f64;
        let block = build::block(
            &sub(
                &base,
                [0.0, 0.0, 0.5 * depth],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ),
            [2.0 * half, 2.0 * half, depth],
        )
        .unwrap();
        let top_point = base.point_at(0.0, 0.0, depth);
        let top = (0..block.faces.len())
            .find(|&face| match &block.surfaces[block.faces[face].surface.0] {
                BrepSurface::Plane(plane) => {
                    plane.frame().z().cross(base.z()).norm() < 1e-9
                        && (plane.frame().origin() - top_point).dot(base.z()).abs() < 1e-9
                }
                _ => false,
            })
            .expect("top face of the block");
        // Pocket: the part of a sphere centred `sunk` above the top face
        // that lies below it.
        let mut s = Shape(block);
        let pocket = s.surface(BrepSurface::Sphere(
            Sphere::new(
                sub(
                    &base,
                    [0.3, -0.2, depth + sunk],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                ),
                ball,
            )
            .unwrap(),
        ));
        let mouth_radius = (ball * ball - sunk * sunk).sqrt();
        let mouth = s.ring(circle(
            sub(&base, [0.3, -0.2, depth], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mouth_radius,
        ));
        // A hole runs clockwise seen from outside, here from above.
        s.0.faces[top].loops.push(BrepLoop {
            uses: vec![EdgeUse {
                edge: EdgeIx(mouth),
                sense: Reversed,
            }],
        });
        s.face(pocket, Reversed, &[&[(mouth, Forward)]]);
        let hollow = s.surface(BrepSurface::Sphere(
            Sphere::new(
                sub(&base, [-0.9, 0.8, 1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                void,
            )
            .unwrap(),
        ));
        s.face(hollow, Reversed, &[]);
        let mut brep = s.0;
        let outer: Vec<FaceIx> = (0..brep.faces.len() - 1).map(FaceIx).collect();
        brep.solids[0].outer.faces = outer;
        brep.solids[0].cavities.push(BrepShell {
            faces: vec![FaceIx(brep.faces.len() - 1)],
        });
        check_brep(&brep, Tolerances::default()).expect("pocketed block is valid");
        let cap_height = ball - sunk;
        let pocket_volume = PI * cap_height * cap_height * (3.0 * ball - cap_height) / 3.0;
        let void_volume = 4.0 / 3.0 * PI * void * void * void;
        expect(
            "pocketed hollow block",
            &brep,
            &base,
            4.0 * half * half * depth - pocket_volume - void_volume,
            8.0 * half * half + 8.0 * half * depth - PI * mouth_radius * mouth_radius
                + 2.0 * PI * ball * cap_height
                + 4.0 * PI * void * void,
            None,
        );
    }
}

#[test]
fn boundaries_the_charts_cannot_integrate_are_refused() {
    // A cone face with no loop is not a closed surface.
    let mut open = build::cone(&Frame::world(), 1.0, 0.5, 1.0).unwrap();
    open.faces[2].loops.clear();
    assert_eq!(
        face_terms(&open, 2),
        Err(MeasureError::UnsupportedEdge { face: 2 })
    );

    // A planar face whose ellipse is not in its plane.
    let mut tilted = Shape::default();
    let plane = tilted.plane(Frame::world());
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let rim = tilted.ring(BrepCurve::Ellipse(Ellipse::new(frame, 2.0, 1.0).unwrap()));
    tilted.face(plane, Forward, &[&[(rim, Forward)]]);
    assert_eq!(
        face_terms(&tilted.0, 0),
        Err(MeasureError::UnsupportedEdge { face: 0 })
    );
    assert_eq!(face_terms(&tilted.0, 7), Err(MeasureError::InvalidIndex));

    // An edge that is not on the face's surface: the rim of a cap moved off
    // its sphere.
    let mut moved = spherical_cap(&Frame::world(), 1.3, [0.0, 0.0, 1.0], 0.3, WORLD_SPIN);
    let BrepCurve::Circle(rim) = moved.curves[0] else {
        unreachable!()
    };
    moved.curves[0] = circle(*rim.frame(), rim.radius() + 1e-3);
    assert_eq!(
        face_terms(&moved, 0),
        Err(MeasureError::UnsupportedEdge { face: 0 })
    );
}

/// A cone carrier is the whole double cone. Re-framing it from the other
/// side of the apex (origin reflected through the apex, axis reversed)
/// leaves the surface, the face and its outward side unchanged, so the
/// face, now on the far nappe of its carrier, measures the same.
#[test]
fn a_cone_face_on_the_far_nappe_of_its_carrier_measures_the_same() {
    for frame in frames() {
        let upright = build::cone(&frame, 1.0, 0.5, 1.0).unwrap();
        let mut far = upright.clone();
        let lateral = far
            .faces
            .iter()
            .position(|face| matches!(far.surfaces[face.surface.0], BrepSurface::Cone(_)))
            .unwrap();
        let slot = far.faces[lateral].surface.0;
        let BrepSurface::Cone(cone) = far.surfaces[slot] else {
            unreachable!()
        };
        let apex = cone.apex();
        let reflected = Frame::new(
            apex + (apex - cone.frame().origin()),
            -cone.frame().z(),
            cone.frame().x(),
        )
        .unwrap();
        far.surfaces[slot] =
            BrepSurface::Cone(Cone::new(reflected, cone.radius(), cone.half_angle()).unwrap());
        check_brep(&far, Tolerances::default()).unwrap();
        let (direct, other) = (
            face_terms(&upright, lateral).unwrap(),
            face_terms(&far, lateral).unwrap(),
        );
        assert!((other.area - direct.area).abs() <= 1e-13 * direct.area);
        assert!((other.volume - direct.volume).abs() <= 1e-13);
        let (a, b) = (
            mass_properties(&upright).unwrap(),
            mass_properties(&far).unwrap(),
        );
        assert!((a.volume - b.volume).abs() <= 1e-13 * a.volume);
        assert!((a.centroid - b.centroid).norm() <= 1e-13);
        for i in 0..3 {
            for j in 0..3 {
                assert!((a.inertia_origin[i][j] - b.inertia_origin[i][j]).abs() <= 1e-12);
            }
        }
    }
}
