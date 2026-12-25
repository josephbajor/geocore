//! Sweep oracles: Pappus–Guldin per path piece.
//!
//! A region with area `A` carried along a line of length `L` sweeps `A L`;
//! turned through `θ` about an axis in its plane it sweeps `θ ∫ρ dA`, and
//! its boundary sweeps `L P` and `θ ∮ρ ds`. The first moment of each piece
//! (hence the centroid) follows from `∫ρ² dA` and `∫ρh dA`. The region
//! integrals are computed here by hand from polygon, disc and half-disc
//! formulas; the moving frame is walked with explicit orthonormal bases,
//! independently of the generator's rotations.

use core::f64::consts::PI;

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use super::{
    BuildError, PathPiece, Profile, ProfileSegment, RevolveAxis, RevolveSweep, extrude_profile,
    revolve_profile, sweep_profile,
};
use crate::brep::{Brep, BrepSurface};
use crate::check::check_brep;
use crate::measure::mass_properties;

/// Area integrals `A`, `∫p dA`, `∫p pᵀ dA` and boundary integrals `P`,
/// `∮p ds` of a planar region.
#[derive(Clone, Copy, Default, Debug)]
struct Region {
    area: f64,
    s: [f64; 2],
    /// `[∫x², ∫xy, ∫y²]`.
    t: [f64; 3],
    perimeter: f64,
    b: [f64; 2],
}

impl Region {
    /// Polygon area terms (either orientation) and its full boundary.
    fn polygon(points: &[(f64, f64)]) -> Region {
        let mut out = Region::default();
        for (index, &(x0, y0)) in points.iter().enumerate() {
            let (x1, y1) = points[(index + 1) % points.len()];
            let cross = x0 * y1 - x1 * y0;
            out.area += cross / 2.0;
            out.s[0] += (x0 + x1) * cross / 6.0;
            out.s[1] += (y0 + y1) * cross / 6.0;
            out.t[0] += (x0 * x0 + x0 * x1 + x1 * x1) * cross / 12.0;
            out.t[1] += (x0 * y1 + 2.0 * x0 * y0 + 2.0 * x1 * y1 + x1 * y0) * cross / 24.0;
            out.t[2] += (y0 * y0 + y0 * y1 + y1 * y1) * cross / 12.0;
        }
        if out.area < 0.0 {
            out.area = -out.area;
            out.s = [-out.s[0], -out.s[1]];
            out.t = [-out.t[0], -out.t[1], -out.t[2]];
        }
        out.with_lines(points, true)
    }

    /// Add the straight boundary through `points` (closed when `closed`).
    fn with_lines(mut self, points: &[(f64, f64)], closed: bool) -> Region {
        let count = if closed {
            points.len()
        } else {
            points.len() - 1
        };
        for index in 0..count {
            let (x0, y0) = points[index];
            let (x1, y1) = points[(index + 1) % points.len()];
            let length = ((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)).sqrt();
            self.perimeter += length;
            self.b[0] += length * (x0 + x1) / 2.0;
            self.b[1] += length * (y0 + y1) / 2.0;
        }
        self
    }

    /// Add the circular boundary arc about `c` of radius `r` from polar
    /// angle `from` to `to` (`from < to`).
    fn with_arc(mut self, c: (f64, f64), r: f64, from: f64, to: f64) -> Region {
        let (s0, c0) = sincos(from);
        let (s1, c1) = sincos(to);
        let length = r * (to - from);
        self.perimeter += length;
        self.b[0] += c.0 * length + r * r * (s1 - s0);
        self.b[1] += c.1 * length + r * r * (c0 - c1);
        self
    }

    /// Area terms of a disc, no boundary.
    fn disc_area(c: (f64, f64), r: f64) -> Region {
        let area = PI * r * r;
        let polar = PI * r * r * r * r / 4.0;
        Region {
            area,
            s: [area * c.0, area * c.1],
            t: [
                area * c.0 * c.0 + polar,
                area * c.0 * c.1,
                area * c.1 * c.1 + polar,
            ],
            ..Region::default()
        }
    }

    /// A disc with its circle.
    fn disc(c: (f64, f64), r: f64) -> Region {
        Region::disc_area(c, r).with_arc(c, r, 0.0, 2.0 * PI)
    }

    /// Area terms of the half disc about `c` on the side of unit `e`.
    fn half_disc_area(c: (f64, f64), r: f64, e: (f64, f64)) -> Region {
        let area = PI * r * r / 2.0;
        let first = 2.0 * r * r * r / 3.0;
        let (qx, qy) = (first * e.0, first * e.1);
        let polar = PI * r * r * r * r / 8.0;
        Region {
            area,
            s: [area * c.0 + qx, area * c.1 + qy],
            t: [
                area * c.0 * c.0 + 2.0 * c.0 * qx + polar,
                area * c.0 * c.1 + c.0 * qy + c.1 * qx,
                area * c.1 * c.1 + 2.0 * c.1 * qy + polar,
            ],
            ..Region::default()
        }
    }

    /// Area terms of the sector about `c` of radius `r` from polar angle
    /// `from` to `to` (`from < to`), no boundary.
    fn sector_area(c: (f64, f64), r: f64, from: f64, to: f64) -> Region {
        let (s0, c0) = sincos(from);
        let (s1, c1) = sincos(to);
        let (s20, _) = sincos(2.0 * from);
        let (s21, _) = sincos(2.0 * to);
        let span = to - from;
        let area = r * r * span / 2.0;
        let (qx, qy) = (r * r * r / 3.0 * (s1 - s0), r * r * r / 3.0 * (c0 - c1));
        let quartic = r * r * r * r / 4.0;
        let (xx, yy) = (
            quartic * (span / 2.0 + (s21 - s20) / 4.0),
            quartic * (span / 2.0 - (s21 - s20) / 4.0),
        );
        let xy = quartic * (s1 * s1 - s0 * s0) / 2.0;
        Region {
            area,
            s: [area * c.0 + qx, area * c.1 + qy],
            t: [
                area * c.0 * c.0 + 2.0 * c.0 * qx + xx,
                area * c.0 * c.1 + c.0 * qy + c.1 * qx + xy,
                area * c.1 * c.1 + 2.0 * c.1 * qy + yy,
            ],
            ..Region::default()
        }
    }

    /// Area terms of `self` and `other` together; boundaries add.
    fn plus(self, other: Region) -> Region {
        Region {
            area: self.area + other.area,
            s: [self.s[0] + other.s[0], self.s[1] + other.s[1]],
            t: [
                self.t[0] + other.t[0],
                self.t[1] + other.t[1],
                self.t[2] + other.t[2],
            ],
            perimeter: self.perimeter + other.perimeter,
            b: [self.b[0] + other.b[0], self.b[1] + other.b[1]],
        }
    }

    /// `self` with `hole` removed; the hole's boundary is added.
    fn minus(self, hole: Region) -> Region {
        Region {
            area: self.area - hole.area,
            s: [self.s[0] - hole.s[0], self.s[1] - hole.s[1]],
            t: [
                self.t[0] - hole.t[0],
                self.t[1] - hole.t[1],
                self.t[2] - hole.t[2],
            ],
            perimeter: self.perimeter + hole.perimeter,
            b: [self.b[0] + hole.b[0], self.b[1] + hole.b[1]],
        }
    }

    fn dot_s(&self, d: Vec2) -> f64 {
        self.s[0] * d.x + self.s[1] * d.y
    }

    /// `∫(p·a)(p·b) dA`.
    fn quad(&self, a: Vec2, b: Vec2) -> f64 {
        self.t[0] * a.x * b.x + self.t[1] * (a.x * b.y + a.y * b.x) + self.t[2] * a.y * b.y
    }
}

/// A profile with its oracle integrals.
struct Shape {
    name: &'static str,
    profile: Profile,
    region: Region,
}

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

fn arc(x: f64, y: f64, c: (f64, f64)) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(c.0, c.1),
        ccw: true,
    }
}

fn polygon_shape(name: &'static str, points: &[(f64, f64)]) -> Shape {
    // Each segment ends at the next point.
    let outer = points
        .iter()
        .cycle()
        .skip(1)
        .take(points.len())
        .map(|&(x, y)| line(x, y))
        .collect();
    Shape {
        name,
        profile: Profile {
            outer,
            holes: Vec::new(),
        },
        region: Region::polygon(points),
    }
}

fn rectangle() -> Shape {
    polygon_shape(
        "rectangle",
        &[(-0.3, -0.2), (0.5, -0.2), (0.5, 0.4), (-0.3, 0.4)],
    )
}

fn bar() -> Shape {
    polygon_shape("bar", &[(-0.3, -0.1), (0.5, -0.1), (0.5, 0.2), (-0.3, 0.2)])
}

fn l_shape() -> Shape {
    let points = [
        (0.0, 0.0),
        (0.6, 0.0),
        (0.6, 0.2),
        (0.2, 0.2),
        (0.2, 0.5),
        (0.0, 0.5),
    ];
    let shifted: Vec<(f64, f64)> = points.iter().map(|&(x, y)| (x - 0.25, y - 0.15)).collect();
    polygon_shape("L", &shifted)
}

/// Stadium about `(cx, cy)`: half length `h` along x, radius `r`.
fn stadium(cx: f64, cy: f64, h: f64, r: f64) -> Shape {
    let (left, right) = ((cx - h, cy), (cx + h, cy));
    let region = Region::polygon(&[
        (cx - h, cy - r),
        (cx + h, cy - r),
        (cx + h, cy + r),
        (cx - h, cy + r),
    ]);
    let region = Region {
        perimeter: 0.0,
        b: [0.0, 0.0],
        ..region
    }
    .plus(Region::half_disc_area(right, r, (1.0, 0.0)))
    .plus(Region::half_disc_area(left, r, (-1.0, 0.0)))
    .with_lines(&[(cx - h, cy - r), (cx + h, cy - r)], false)
    .with_lines(&[(cx + h, cy + r), (cx - h, cy + r)], false)
    .with_arc(right, r, -0.5 * PI, 0.5 * PI)
    .with_arc(left, r, 0.5 * PI, 1.5 * PI);
    Shape {
        name: "stadium",
        profile: Profile {
            outer: vec![
                line(cx + h, cy - r),
                arc(cx + h, cy + r, right),
                line(cx - h, cy + r),
                arc(cx - h, cy - r, left),
            ],
            holes: Vec::new(),
        },
        region,
    }
}

/// A rectangle `[x0, x1] × [y0, y1]` whose right side is a half disc.
fn d_shape(x0: f64, x1: f64, y0: f64, y1: f64) -> Shape {
    let (cy, r) = (0.5 * (y0 + y1), 0.5 * (y1 - y0));
    let region = Region {
        perimeter: 0.0,
        b: [0.0, 0.0],
        ..Region::polygon(&[(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    }
    .plus(Region::half_disc_area((x1, cy), r, (1.0, 0.0)))
    .with_lines(&[(x1, y1), (x0, y1), (x0, y0), (x1, y0)], false)
    .with_arc((x1, cy), r, -0.5 * PI, 0.5 * PI);
    Shape {
        name: "D",
        profile: Profile {
            outer: vec![
                line(x1, y0),
                arc(x1, y1, (x1, cy)),
                line(x0, y1),
                line(x0, y0),
            ],
            holes: Vec::new(),
        },
        region,
    }
}

fn circle_shape(c: (f64, f64), r: f64) -> Shape {
    Shape {
        name: "circle",
        profile: Profile {
            outer: vec![ProfileSegment::Circle {
                center: Point2::new(c.0, c.1),
                radius: r,
            }],
            holes: Vec::new(),
        },
        region: Region::disc(c, r),
    }
}

fn tube_shape(c: (f64, f64), outer: f64, inner: f64) -> Shape {
    let circle = |r: f64| {
        vec![ProfileSegment::Circle {
            center: Point2::new(c.0, c.1),
            radius: r,
        }]
    };
    Shape {
        name: "tube",
        profile: Profile {
            outer: circle(outer),
            holes: vec![circle(inner)],
        },
        region: Region::disc(c, outer).minus(Region::disc(c, inner)),
    }
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(3.0, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap()
}

fn frames() -> [Frame; 2] {
    [Frame::world(), tilted()]
}

fn line_piece(length: f64) -> PathPiece {
    PathPiece::Line { length }
}

fn arc_piece(radius: f64, angle: f64, toward: (f64, f64)) -> PathPiece {
    PathPiece::Arc {
        radius,
        angle,
        toward: Vec2::new(toward.0, toward.1),
    }
}

/// What a sweep must measure.
#[derive(Debug)]
struct Expected {
    volume: f64,
    area: f64,
    centroid: Point3,
}

/// Walk the moving frame `(o, u, v, t)` with explicit bases and sum the
/// Pappus terms of every piece.
fn pappus(frame: &Frame, region: &Region, path: &[PathPiece]) -> Expected {
    let (mut o, mut u, mut v, mut t) = (frame.origin(), frame.x(), frame.y(), frame.z());
    let start = (o, t);
    let (mut volume, mut lateral, mut moment) = (0.0, 0.0, Vec3::new(0.0, 0.0, 0.0));
    for piece in path {
        match *piece {
            PathPiece::Line { length } => {
                volume += region.area * length;
                lateral += region.perimeter * length;
                moment = moment
                    + (o + t * (0.5 * length)) * (region.area * length)
                    + (u * region.s[0] + v * region.s[1]) * length;
                o += t * length;
            }
            PathPiece::Arc {
                radius,
                angle,
                toward,
            } => {
                let d = toward * (1.0 / toward.norm());
                let n2 = d.perp();
                let w = u * d.x + v * d.y;
                let n = u * n2.x + v * n2.y;
                let center = o + w * radius;
                let (e1, e2) = (-w, t);
                let m1 = radius * region.area - region.dot_s(d);
                let m2 = radius * radius * region.area - 2.0 * radius * region.dot_s(d)
                    + region.quad(d, d);
                let mh = radius * region.dot_s(n2) - region.quad(d, n2);
                let (sin, cos) = sincos(angle);
                volume += angle * m1;
                lateral +=
                    angle * (radius * region.perimeter - (region.b[0] * d.x + region.b[1] * d.y));
                moment = moment
                    + center * (angle * m1)
                    + e1 * (m2 * sin)
                    + e2 * (m2 * (1.0 - cos))
                    + n * (angle * mh);
                // New radial direction from the centre and new heading.
                let radial = e1 * cos + e2 * sin;
                o = center + radial * radius;
                t = e2 * cos - e1 * sin;
                let w = -radial;
                u = w * d.x - n * d.y;
                v = w * d.y + n * d.x;
            }
        }
    }
    let closed = (o - start.0).norm() < 1e-9 && (t - start.1).norm() < 1e-9;
    Expected {
        volume,
        area: lateral + if closed { 0.0 } else { 2.0 * region.area },
        centroid: moment * (1.0 / volume),
    }
}

/// Faces per carrier class: plane, cylinder, cone, sphere, torus.
fn classes(brep: &Brep) -> [usize; 5] {
    let mut out = [0; 5];
    for face in &brep.faces {
        out[match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(_) => 0,
            BrepSurface::Cylinder(_) => 1,
            BrepSurface::Cone(_) => 2,
            BrepSurface::Sphere(_) => 3,
            BrepSurface::Torus(_) => 4,
            BrepSurface::Spline(_) => panic!("no such fixture"),
        }] += 1;
    }
    out
}

fn assert_measures(what: &str, brep: &Brep, expected: &Expected) {
    check_brep(brep, Tolerances::default()).unwrap_or_else(|error| panic!("{what}: {error:?}"));
    let measured = mass_properties(brep).unwrap_or_else(|error| panic!("{what}: {error:?}"));
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-10 * b.abs();
    assert!(
        close(measured.volume, expected.volume),
        "{what}: volume {} vs {}",
        measured.volume,
        expected.volume
    );
    assert!(
        close(measured.area, expected.area),
        "{what}: area {} vs {}",
        measured.area,
        expected.area
    );
    assert!(
        (measured.centroid - expected.centroid).norm() <= 1e-10 * (1.0 + expected.centroid.norm()),
        "{what}: centroid {:?} vs {:?}",
        measured.centroid,
        expected.centroid
    );
}

/// Sweep `shape` along `path` in every frame and compare with the oracle,
/// the face count, and the faces per carrier class.
fn expect(what: &str, shape: &Shape, path: &[PathPiece], faces: usize, by_class: [usize; 5]) {
    for frame in frames() {
        let what = format!("{what} / {}", shape.name);
        let brep = sweep_profile(&frame, &shape.profile, path)
            .unwrap_or_else(|error| panic!("{what}: {error:?}"));
        assert_measures(&what, &brep, &pappus(&frame, &shape.region, path));
        assert_eq!(brep.solids.len(), 1, "{what}");
        assert_eq!(brep.faces.len(), faces, "{what}");
        assert_eq!(classes(&brep), by_class, "{what}");
        lower(&what, &brep);
    }
}

/// Lower `brep` into topology and commit it through the Fast check.
fn lower(what: &str, brep: &Brep) {
    let mut store = ktopo::store::Store::new();
    let mut transaction = store.transaction().unwrap();
    let bodies = crate::materialize::materialize(&mut transaction, brep, Tolerances::default())
        .unwrap_or_else(|error| panic!("{what}: lowering refused: {error:?}"));
    assert_eq!(bodies.len(), 1, "{what}");
    transaction
        .commit_checked(&bodies)
        .unwrap_or_else(|error| panic!("{what}: Fast check refused: {error:?}"));
}

#[test]
fn oracle_regions_match_their_own_closed_forms() {
    // The half-disc and polygon integrals agree with the whole disc and a
    // square split in two, so the oracle itself is consistent.
    let halves = Region::half_disc_area((0.3, -0.2), 0.7, (0.6, 0.8)).plus(Region::half_disc_area(
        (0.3, -0.2),
        0.7,
        (-0.6, -0.8),
    ));
    let whole = Region::disc_area((0.3, -0.2), 0.7);
    for (a, b) in [
        (halves.area, whole.area),
        (halves.s[0], whole.s[0]),
        (halves.s[1], whole.s[1]),
        (halves.t[0], whole.t[0]),
        (halves.t[1], whole.t[1]),
        (halves.t[2], whole.t[2]),
    ] {
        assert!((a - b).abs() < 1e-14, "{a} vs {b}");
    }
    let square = Region::polygon(&[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]);
    assert!((square.t[0] - 16.0 / 3.0).abs() < 1e-14);
    assert!((square.t[1] - 4.0).abs() < 1e-14);
    assert!((square.perimeter - 8.0).abs() < 1e-14);
    let ring = Region::disc((1.0, 2.0), 0.5);
    assert!((ring.b[0] - PI).abs() < 1e-14 && (ring.b[1] - 2.0 * PI).abs() < 1e-14);
}

#[test]
fn a_straight_sweep_is_the_extrusion() {
    for shape in [rectangle(), stadium(0.1, -0.05, 0.25, 0.15), l_shape()] {
        for frame in frames() {
            let swept = sweep_profile(&frame, &shape.profile, &[line_piece(2.0)]).unwrap();
            assert_eq!(swept, extrude_profile(&frame, &shape.profile, 2.0).unwrap());
            // Consecutive lines are one line.
            let split = sweep_profile(
                &frame,
                &shape.profile,
                &[line_piece(0.5), line_piece(1.25), line_piece(0.25)],
            )
            .unwrap();
            assert_eq!(split, swept, "{}", shape.name);
            assert_measures(
                shape.name,
                &swept,
                &pappus(&frame, &shape.region, &[line_piece(2.0)]),
            );
        }
    }
}

#[test]
fn a_single_arc_is_the_partial_revolve() {
    let toward = (0.6, 0.8);
    for shape in [rectangle(), d_shape(-0.3, 0.2, -0.2, 0.3), l_shape()] {
        for frame in frames() {
            let path = [arc_piece(1.5, 1.25, toward)];
            let swept = sweep_profile(&frame, &shape.profile, &path).unwrap();
            let axis = RevolveAxis {
                origin: Point2::new(0.6 * 1.5, 0.8 * 1.5),
                direction: Vec2::new(-0.8, 0.6),
            };
            let revolved =
                revolve_profile(&frame, &shape.profile, axis, RevolveSweep::Angle(1.25)).unwrap();
            assert_eq!(swept, revolved, "{}", shape.name);
            // Consecutive arcs about one axis are one arc; the direction's
            // length does not matter.
            let split = sweep_profile(
                &frame,
                &shape.profile,
                &[
                    arc_piece(1.5, 0.5, toward),
                    arc_piece(1.5, 0.75, (3.0, 4.0)),
                ],
            )
            .unwrap();
            assert_eq!(split, swept, "{}", shape.name);
            assert_measures(shape.name, &swept, &pappus(&frame, &shape.region, &path));
        }
    }
}

#[test]
fn an_s_bend_keeps_its_flat_sides_whole() {
    let path = [
        line_piece(1.0),
        arc_piece(1.2, 0.5 * PI, (1.0, 0.0)),
        arc_piece(1.5, PI / 3.0, (-1.0, 0.0)),
        line_piece(0.8),
    ];
    // The bend is in the profile's x-z plane: the two sides along x stay
    // one plane each; the sides along y are two planes and two cylinders.
    expect("S-bend", &rectangle(), &path, 12, [8, 4, 0, 0, 0]);
    // Stadium: the flat sides stay whole, the round ends sweep cylinders
    // and tori.
    expect(
        "S-bend",
        &stadium(0.1, -0.05, 0.25, 0.15),
        &path,
        12,
        [4, 4, 0, 0, 4],
    );
}

#[test]
fn an_elbow_pipe_sweeps_cylinders_and_tori_around_its_bore() {
    let path = [
        line_piece(1.0),
        arc_piece(1.0, 0.5 * PI, (0.0, 1.0)),
        line_piece(0.6),
    ];
    expect(
        "elbow",
        &tube_shape((0.05, -0.1), 0.4, 0.25),
        &path,
        8,
        [2, 4, 0, 0, 2],
    );
    expect(
        "elbow",
        &d_shape(-0.3, 0.2, -0.2, 0.3),
        &path,
        // Bent about x: the left side (along y) stays one plane; the
        // bottom and top are plane, cylinder, plane; the round end is
        // cylinder, torus, cylinder.
        12,
        [7, 4, 0, 0, 1],
    );
}

#[test]
fn a_bar_bends_in_and_out_of_its_plane() {
    for toward in [(1.0, 0.0), (0.0, 1.0)] {
        let path = [
            line_piece(1.2),
            arc_piece(1.0, 2.0, toward),
            line_piece(0.9),
        ];
        // The two sides perpendicular to the bend axis stay one plane each;
        // the other two are plane, cylinder, plane.
        expect(
            &format!("bar bent toward {toward:?}"),
            &bar(),
            &path,
            10,
            [8, 2, 0, 0, 0],
        );
    }
}

#[test]
fn a_three_dimensional_path_turns_about_different_axes() {
    let path = [
        line_piece(0.5),
        arc_piece(1.2, 0.5 * PI, (1.0, 0.0)),
        line_piece(0.4),
        arc_piece(1.0, 1.0, (0.0, 1.0)),
        arc_piece(1.4, 0.8, (-0.6, 0.8)),
        line_piece(0.7),
    ];
    // Sides along x stay flat through the first bend; sides along y stay
    // flat into the second; the third bend is oblique to every side.
    expect("3D", &l_shape(), &path, 29, [17, 6, 6, 0, 0]);
    expect(
        "3D",
        &stadium(0.1, -0.05, 0.25, 0.15),
        &path,
        // Flat sides: one through the first bend, then cylinder, cone,
        // plane; round ends: cylinder or torus per piece.
        2 + 2 * 4 + 2 * 6,
        [2 + 2 * 2, 2 + 2 * 3, 2, 0, 2 * 3],
    );
}

/// Two bends about axes that meet at the centre of a bite out of the
/// profile: the bite sweeps one sphere across both bends.
#[test]
fn a_sphere_swept_by_two_bends_is_one_face() {
    let center = (1.0, 1.0);
    let (p0, p1) = ((0.4, 0.2), (0.2, 0.4));
    let pentagon = [(-0.5, -0.5), (0.4, -0.5), p0, p1, (-0.5, 0.4)];
    let angle =
        |p: (f64, f64)| kcore::math::atan2(p.1 - center.1, p.0 - center.0).rem_euclid(2.0 * PI);
    let (from, to) = (angle(p1), angle(p0));
    // The bite is the sector beyond the chord p0-p1.
    let segment = Region::sector_area(center, 1.0, from, to).minus(Region {
        perimeter: 0.0,
        b: [0.0, 0.0],
        ..Region::polygon(&[center, p0, p1])
    });
    let region = Region {
        perimeter: 0.0,
        b: [0.0, 0.0],
        ..Region::polygon(&pentagon)
    }
    .minus(Region {
        perimeter: 0.0,
        b: [0.0, 0.0],
        ..segment
    })
    .with_lines(&[p1, (-0.5, 0.4), (-0.5, -0.5), (0.4, -0.5), p0], false)
    .with_arc(center, 1.0, from, to);
    let shape = Shape {
        name: "bitten square",
        profile: Profile {
            outer: vec![
                line(0.4, -0.5),
                line(p0.0, p0.1),
                ProfileSegment::Arc {
                    to: Point2::new(p1.0, p1.1),
                    center: Point2::new(center.0, center.1),
                    ccw: false,
                },
                line(-0.5, 0.4),
                line(-0.5, -0.5),
            ],
            holes: Vec::new(),
        },
        region,
    };
    let path = [
        line_piece(0.5),
        arc_piece(1.0, 0.8, (1.0, 0.0)),
        arc_piece(1.0, 0.7, (0.0, 1.0)),
        line_piece(0.4),
    ];
    expect("two bends", &shape, &path, 17, [10, 6, 0, 1, 0]);
}

fn racetrack() -> Vec<PathPiece> {
    vec![
        line_piece(2.0),
        arc_piece(1.0, PI, (1.0, 0.0)),
        line_piece(2.0),
        arc_piece(1.0, PI, (1.0, 0.0)),
    ]
}

fn rounded_frame() -> Vec<PathPiece> {
    let quarter = arc_piece(0.8, 0.5 * PI, (1.0, 0.0));
    vec![
        line_piece(2.0),
        quarter,
        line_piece(1.0),
        quarter,
        line_piece(2.0),
        quarter,
        line_piece(1.0),
        quarter,
    ]
}

#[test]
fn closed_paths_close_the_sweep_without_caps() {
    let circle = circle_shape((0.1, 0.05), 0.3);
    expect("racetrack", &circle, &racetrack(), 4, [0, 2, 0, 0, 2]);
    expect("frame", &circle, &rounded_frame(), 8, [0, 4, 0, 0, 4]);
    // A pipe's bore is closed too: a cavity.
    let pipe = tube_shape((0.1, 0.05), 0.3, 0.2);
    expect("racetrack", &pipe, &racetrack(), 8, [0, 4, 0, 0, 4]);
    let brep = sweep_profile(&Frame::world(), &pipe.profile, &racetrack()).unwrap();
    assert_eq!(brep.solids[0].outer.faces.len(), 4);
    assert_eq!(brep.solids[0].cavities[0].faces.len(), 4);
    // The L's three sides along x sweep planar rings with two loops each.
    expect("racetrack", &l_shape(), &racetrack(), 15, [9, 6, 0, 0, 0]);
    expect("frame", &l_shape(), &rounded_frame(), 27, [15, 12, 0, 0, 0]);
    let brep = sweep_profile(&Frame::world(), &l_shape().profile, &racetrack()).unwrap();
    let rings = brep
        .faces
        .iter()
        .filter(|face| face.loops.len() == 2)
        .count();
    assert_eq!(rings, 3);
    // Starting halfway along a straight: the last and first lines merge.
    let shifted = [
        line_piece(1.0),
        arc_piece(1.0, PI, (1.0, 0.0)),
        line_piece(2.0),
        arc_piece(1.0, PI, (1.0, 0.0)),
        line_piece(1.0),
    ];
    expect("shifted racetrack", &circle, &shifted, 4, [0, 2, 0, 0, 2]);
    // Starting halfway around a bend: the last and first arcs merge.
    let around = [
        arc_piece(1.0, 0.5 * PI, (1.0, 0.0)),
        line_piece(2.0),
        arc_piece(1.0, PI, (1.0, 0.0)),
        line_piece(2.0),
        arc_piece(1.0, 0.5 * PI, (1.0, 0.0)),
    ];
    expect(
        "racetrack from a bend",
        &l_shape(),
        &around,
        15,
        [9, 6, 0, 0, 0],
    );
}

#[test]
fn sweeps_are_deterministic_and_independent_of_the_starting_segment() {
    let path = [
        line_piece(0.5),
        arc_piece(1.2, 0.5 * PI, (1.0, 0.0)),
        arc_piece(1.0, 1.0, (0.0, 1.0)),
        line_piece(0.7),
    ];
    let points = [
        (-0.25, -0.15),
        (0.35, -0.15),
        (0.35, 0.05),
        (-0.05, 0.05),
        (-0.05, 0.35),
        (-0.25, 0.35),
    ];
    let shape = polygon_shape("L", &points);
    let frame = tilted();
    let first = sweep_profile(&frame, &shape.profile, &path).unwrap();
    assert_eq!(first, sweep_profile(&frame, &shape.profile, &path).unwrap());
    let reference = mass_properties(&first).unwrap();
    for shift in 1..points.len() {
        let mut rotated = points;
        rotated.rotate_left(shift);
        let other = sweep_profile(&frame, &polygon_shape("L", &rotated).profile, &path).unwrap();
        assert_eq!(other.faces.len(), first.faces.len());
        assert_eq!(classes(&other), classes(&first));
        let measured = mass_properties(&other).unwrap();
        assert!((measured.volume - reference.volume).abs() < 1e-12 * reference.volume);
        assert!((measured.area - reference.area).abs() < 1e-12 * reference.area);
        assert!((measured.centroid - reference.centroid).norm() < 1e-12);
    }
    // Reversing the profile's loop direction changes nothing either.
    let mut reversed = points;
    reversed.reverse();
    let other = sweep_profile(&frame, &polygon_shape("L", &reversed).profile, &path).unwrap();
    assert_eq!(other.faces.len(), first.faces.len());
    let measured = mass_properties(&other).unwrap();
    assert!((measured.volume - reference.volume).abs() < 1e-12 * reference.volume);
}

#[test]
fn sweeps_that_cannot_be_built_are_refused() {
    let frame = Frame::world();
    let square = rectangle().profile;
    let sweep =
        |profile: &Profile, path: &[PathPiece]| sweep_profile(&frame, profile, path).map(|_| ());
    assert_eq!(sweep(&square, &[]), Err(BuildError::EmptyPath));
    for (path, error) in [
        (
            vec![line_piece(1.0), line_piece(f64::NAN)],
            BuildError::PathNonFinite { piece: 1 },
        ),
        (
            vec![arc_piece(f64::INFINITY, 1.0, (1.0, 0.0))],
            BuildError::PathNonFinite { piece: 0 },
        ),
        (
            vec![arc_piece(2.0, 1.0, (f64::NAN, 0.0))],
            BuildError::PathNonFinite { piece: 0 },
        ),
        (
            vec![line_piece(1.0), line_piece(0.0)],
            BuildError::DegeneratePathPiece { piece: 1 },
        ),
        (
            vec![line_piece(-1.0)],
            BuildError::DegeneratePathPiece { piece: 0 },
        ),
        (
            vec![arc_piece(2.0, 0.0, (1.0, 0.0))],
            BuildError::DegeneratePathPiece { piece: 0 },
        ),
        (
            vec![arc_piece(2.0, -1.0, (1.0, 0.0))],
            BuildError::DegeneratePathPiece { piece: 0 },
        ),
        (
            vec![arc_piece(0.0, 1.0, (1.0, 0.0))],
            BuildError::DegeneratePathPiece { piece: 0 },
        ),
        (
            vec![arc_piece(2.0, 1.0, (0.0, 0.0))],
            BuildError::DegeneratePathPiece { piece: 0 },
        ),
        (
            vec![arc_piece(2.0, 2.0 * PI, (1.0, 0.0))],
            BuildError::FullTurnArc { piece: 0 },
        ),
        (
            vec![
                line_piece(1.0),
                arc_piece(2.0, 4.0, (1.0, 0.0)),
                arc_piece(2.0, 2.5, (2.0, 0.0)),
            ],
            BuildError::FullTurnArc { piece: 2 },
        ),
        // The rectangle reaches x = 0.5: an arc toward +x needs a larger
        // radius, toward -x one larger than 0.3.
        (
            vec![line_piece(1.0), arc_piece(0.5, 1.0, (1.0, 0.0))],
            BuildError::ProfileReachesAxis { piece: 1 },
        ),
        (
            vec![arc_piece(0.25, 1.0, (-1.0, 0.0))],
            BuildError::ProfileReachesAxis { piece: 0 },
        ),
    ] {
        assert_eq!(sweep(&square, &path), Err(error), "{path:?}");
    }
    assert!(sweep(&square, &[arc_piece(0.3 + 1e-6, 1.0, (-1.0, 0.0))]).is_ok());

    // A bite out of the side facing the axis: the profile clears the axis
    // but the bite's circle crosses it.
    let bitten = Profile {
        outer: vec![
            line(0.7, -0.6),
            ProfileSegment::Arc {
                to: Point2::new(0.7, 0.6),
                center: Point2::new(1.5, 0.0),
                ccw: false,
            },
            line(0.0, 0.6),
            line(0.0, -0.6),
        ],
        holes: Vec::new(),
    };
    assert_eq!(
        sweep(&bitten, &[line_piece(1.0), arc_piece(1.0, 1.0, (1.0, 0.0))]),
        Err(BuildError::SpindleTorus { loop_index: 0 })
    );

    // Three quarters of a turn, then straight back through the first leg.
    let circle = circle_shape((0.0, 0.0), 0.3).profile;
    assert_eq!(
        sweep(
            &circle,
            &[
                line_piece(2.0),
                arc_piece(1.0, 1.5 * PI, (1.0, 0.0)),
                line_piece(3.0),
            ]
        ),
        Err(BuildError::SweepSelfIntersection {
            first: 0,
            second: 2
        })
    );
    // A teardrop: back at the start, heading across it.
    assert_eq!(
        sweep(
            &circle,
            &[
                line_piece(1.0),
                arc_piece(1.0, 1.5 * PI, (1.0, 0.0)),
                line_piece(1.0),
            ]
        ),
        Err(BuildError::ClosureMismatch)
    );
    // Profile validation and the frame still apply.
    assert!(matches!(
        sweep(
            &Profile {
                outer: vec![line(1.0, 0.0), line(2.0, 0.0)],
                holes: Vec::new()
            },
            &[line_piece(1.0)]
        ),
        Err(BuildError::DegenerateLoop { .. })
    ));
    let broken = Frame::world().with_origin(Point3::new(f64::NAN, 0.0, 0.0));
    assert_eq!(
        sweep_profile(&broken, &square, &[line_piece(1.0)]).map(|_| ()),
        Err(BuildError::InvalidFrame)
    );
}

/// Sweeps that intersect or touch themselves where no carried interior
/// point enters the common volume: the finished boundary is refused, and a
/// neighbour that clears it is built.
#[test]
fn sweeps_that_return_into_themselves_are_refused() {
    let round = circle_shape((0.0, 0.0), 0.3).profile;
    let square = polygon_shape(
        "square",
        &[(-0.3, -0.3), (0.3, -0.3), (0.3, 0.3), (-0.3, 0.3)],
    )
    .profile;
    let foil = tube_shape((0.0, 0.0), 0.3, 0.299).profile;
    let toward = (1.0, 0.0);
    // Up, over and down, under and up again at `x = 2 - 2 r`.
    let beside = |r: f64| {
        vec![
            line_piece(4.0),
            arc_piece(1.0, PI, toward),
            line_piece(6.0),
            arc_piece(r, PI, toward),
            line_piece(4.0),
        ]
    };
    // Up, three quarters around, and back toward the first leg.
    let into = |length: f64| {
        vec![
            line_piece(4.0),
            arc_piece(1.0, 1.5 * PI, toward),
            line_piece(length),
        ]
    };
    // A racetrack whose third straight is short, by a millimetre here.
    let past_the_start = |length: f64| {
        let mut path = racetrack();
        path[2] = line_piece(length);
        path
    };
    // The sections are symmetric about the path: volume is area by length.
    let length = |path: &[PathPiece]| -> f64 {
        path.iter()
            .map(|piece| match *piece {
                PathPiece::Line { length } => length,
                PathPiece::Arc { radius, angle, .. } => radius * angle,
            })
            .sum()
    };
    let (disc, bar) = (PI * 0.09, 0.36);
    let film = PI * (0.09 - 0.299 * 0.299);
    let last = [0, 2];
    for frame in frames() {
        for (what, profile, area, bad, good, pieces) in [
            (
                "legs overlapping",
                &round,
                disc,
                beside(1.295),
                beside(1.305),
                [0, 4],
            ),
            (
                "legs in line contact",
                &round,
                disc,
                beside(1.3),
                beside(1.3 + 1e-6),
                [0, 4],
            ),
            (
                "end inside a leg",
                &square,
                bar,
                into(0.71),
                into(0.69),
                last,
            ),
            (
                "end flat on a leg",
                &square,
                bar,
                into(0.7),
                into(0.7 - 1e-6),
                last,
            ),
            (
                "end past the start",
                &round,
                disc,
                past_the_start(1.999),
                past_the_start(2.001),
                [0, 3],
            ),
            (
                "a foil pipe through itself",
                &foil,
                film,
                into(3.0),
                into(0.69),
                last,
            ),
        ] {
            let result = sweep_profile(&frame, profile, &bad);
            let Err(BuildError::NotEmbedded {
                pieces: named, at, ..
            }) = result
            else {
                panic!("{what}: {:?}", result.map(|_| ()));
            };
            assert_eq!(named, Some(pieces), "{what}");
            // Each of them meets the first leg, `|x|, |y| <= 0.3`,
            // `0 <= z <= 4`.
            let p = frame.to_local(Point3::from_array(at));
            let within = |x: f64, lo: f64, hi: f64| x > lo - 1e-8 && x < hi + 1e-8;
            assert!(
                within(p.x, -0.3, 0.3) && within(p.y, -0.3, 0.3) && within(p.z, 0.0, 4.0),
                "{what}: {p:?}"
            );
            let built = sweep_profile(&frame, profile, &good)
                .unwrap_or_else(|e| panic!("clear of {what}: {e:?}"));
            let volume = crate::measure::volume(&built).unwrap();
            let expected = area * length(&good);
            assert!(
                (volume - expected).abs() <= 1e-9 * expected,
                "clear of {what}: {volume}, not {expected}"
            );
        }
    }
}
