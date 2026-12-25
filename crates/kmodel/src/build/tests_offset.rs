//! Trimmed offsets, strokes and walls against closed-form areas.

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2};

use super::tests_profile::{frames, placements};
use super::{
    BuildError, Draft, DraftPlane, ExtrudeExtent, Extrusion, FaceSource, OffsetOrigin,
    OffsetRegion, Profile, ProfileSegment, extrude_profile, extrude_wall_traced, offset_profile,
    stroke_profile, wall_profiles,
};
use crate::measure;

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64, ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw,
    }
}

fn circle(cx: f64, cy: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: Point2::new(cx, cy),
        radius,
    }]
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<ProfileSegment> {
    vec![line(x1, y0), line(x1, y1), line(x0, y1), line(x0, y0)]
}

fn rounded(w: f64, h: f64, r: f64) -> Vec<ProfileSegment> {
    vec![
        line(w - r, 0.0),
        arc(w, r, w - r, r, true),
        line(w, h - r),
        arc(w - r, h, w - r, h - r, true),
        line(r, h),
        arc(0.0, h - r, r, h - r, true),
        line(0.0, r),
        arc(r, 0.0, r, r, true),
    ]
}

fn solid(outer: Vec<ProfileSegment>) -> Profile {
    Profile {
        outer,
        holes: Vec::new(),
    }
}

/// Area between a line at distance `d` and the circle of radius `d` about a
/// point below it, over `u` to one side of that point.
fn sag(d: f64, u: f64) -> f64 {
    d * u - 0.5 * (u * (d * d - u * u).sqrt() + d * d * atan2(u, (d * d - u * u).sqrt()))
}

/// Area of a circular segment of radius `r` cut at distance `h` from the
/// centre.
fn cap(r: f64, h: f64) -> f64 {
    let half = (r * r - h * h).sqrt();
    r * r * atan2(half, h) - h * half
}

fn areas(regions: &[OffsetRegion]) -> Vec<f64> {
    regions
        .iter()
        .map(|region| {
            let brep = extrude_profile(&Frame::world(), &region.profile, 1.0).unwrap();
            measure::volume(&brep).unwrap()
        })
        .collect()
}

/// Name, profile, distance, and per region `(area, loops, segments)`.
type Case = (&'static str, Profile, f64, Vec<(f64, usize, usize)>);

fn cases() -> Vec<Case> {
    let l_shape = solid(vec![
        line(4.0, 0.0),
        line(4.0, 2.0),
        line(2.0, 2.0),
        line(2.0, 5.0),
        line(0.0, 5.0),
        line(0.0, 0.0),
    ]);
    // Two squares of side 4 joined by a neck of width 1 and length 2.
    let dumbbell = solid(vec![
        line(4.0, 0.0),
        line(4.0, 1.5),
        line(6.0, 1.5),
        line(6.0, 0.0),
        line(10.0, 0.0),
        line(10.0, 4.0),
        line(6.0, 4.0),
        line(6.0, 2.5),
        line(4.0, 2.5),
        line(4.0, 4.0),
        line(0.0, 4.0),
        line(0.0, 0.0),
    ]);
    let notched = solid(vec![
        line(5.0, 0.0),
        line(5.0, 3.0),
        line(3.0, 3.0),
        line(3.0, 1.0),
        line(2.0, 1.0),
        line(2.0, 3.0),
        line(0.0, 3.0),
        line(0.0, 0.0),
    ]);
    let plate = |holes: Vec<Vec<ProfileSegment>>| Profile {
        outer: rectangle(0.0, 0.0, 8.0, 5.0),
        holes,
    };
    let two_holes = plate(vec![circle(3.0, 2.5, 0.5), circle(4.6, 2.5, 0.5)]);
    let lobe = 6.25 + 2.0 * sag(0.75, 0.5);
    vec![
        (
            "rectangle, grown",
            solid(rectangle(0.0, 0.0, 4.0, 3.0)),
            0.5,
            vec![(12.0 + 7.0 + 0.25 * PI, 1, 8)],
        ),
        (
            "rectangle, eroded",
            solid(rectangle(0.0, 0.0, 4.0, 3.0)),
            -0.5,
            vec![(6.0, 1, 4)],
        ),
        (
            "rounded, eroded within the radius",
            solid(rounded(6.0, 4.0, 1.0)),
            -0.5,
            vec![(15.0 - (4.0 - PI) * 0.25, 1, 8)],
        ),
        (
            "rounded, eroded by the radius",
            solid(rounded(6.0, 4.0, 1.0)),
            -1.0,
            vec![(8.0, 1, 4)],
        ),
        (
            "rounded, eroded past the radius",
            solid(rounded(6.0, 4.0, 1.0)),
            -1.5,
            vec![(3.0, 1, 4)],
        ),
        (
            "rounded, grown",
            solid(rounded(6.0, 4.0, 1.0)),
            0.5,
            vec![(35.0 - (4.0 - PI) * 2.25, 1, 8)],
        ),
        (
            "L, eroded",
            l_shape.clone(),
            -0.5,
            vec![(14.0 - 9.0 + 1.0 + (1.0 - 0.25 * PI) * 0.25, 1, 7)],
        ),
        (
            "L, grown",
            l_shape,
            0.5,
            vec![(14.0 + 9.0 + (5.0 * 0.25 * PI - 1.0) * 0.25, 1, 11)],
        ),
        (
            "dumbbell splits",
            dumbbell.clone(),
            -0.75,
            vec![(lobe, 1, 7), (lobe, 1, 7)],
        ),
        (
            "notch closes",
            notched,
            0.6,
            vec![(15.0 + 16.0 * 0.6 + PI * 0.36 - 2.0 * sag(0.6, 0.5), 1, 11)],
        ),
        (
            "hole closes",
            plate(vec![circle(4.0, 2.5, 0.4)]),
            0.5,
            vec![(40.0 + 13.0 + 0.25 * PI, 1, 8)],
        ),
        (
            "hole shrinks",
            plate(vec![circle(4.0, 2.5, 1.0)]),
            0.25,
            vec![(40.0 + 6.5 + PI * 0.0625 - PI * 0.5625, 2, 9)],
        ),
        (
            "holes join",
            two_holes,
            -0.5,
            vec![(28.0 - 2.0 * PI + 2.0 * cap(1.0, 0.8), 2, 6)],
        ),
        (
            "hole breaks out",
            plate(vec![circle(4.0, 1.5, 0.5)]),
            -0.75,
            vec![(6.5 * 3.5 - PI * 1.5625 + cap(1.25, 0.75), 1, 6)],
        ),
        (
            "square hole grows rounded",
            plate(vec![rectangle(3.0, 2.0, 5.0, 3.0)]),
            -0.5,
            vec![(28.0 - (2.0 + 3.0 + 0.25 * PI), 2, 12)],
        ),
        (
            "annulus, eroded",
            Profile {
                outer: circle(0.0, 0.0, 3.0),
                holes: vec![circle(0.0, 0.0, 1.0)],
            },
            -0.5,
            vec![(PI * (6.25 - 2.25), 2, 2)],
        ),
    ]
}

#[test]
fn trimmed_offsets_have_the_closed_form_area_and_topology() {
    let mut worst = 0.0_f64;
    for place in placements() {
        let s = place.scale;
        for (name, profile, distance, expected) in cases() {
            let profile = Profile {
                outer: place.all(&profile.outer),
                holes: profile.holes.iter().map(|hole| place.all(hole)).collect(),
            };
            let regions = offset_profile(&profile, distance * s)
                .unwrap_or_else(|error| panic!("{name} at {s}: {error:?}"));
            assert_eq!(regions.len(), expected.len(), "{name}");
            for (region, (_, loops, segments)) in regions.iter().zip(&expected) {
                assert_eq!(1 + region.profile.holes.len(), *loops, "{name}");
                let count = region.profile.outer.len()
                    + region.profile.holes.iter().map(Vec::len).sum::<usize>();
                assert_eq!(count, *segments, "{name}: {:?}", region.profile);
                let lengths: Vec<usize> = region.origins.iter().map(Vec::len).collect();
                let of_profile: Vec<usize> = core::iter::once(&region.profile.outer)
                    .chain(&region.profile.holes)
                    .map(Vec::len)
                    .collect();
                assert_eq!(lengths, of_profile);
            }
            if s < 1.0 {
                continue;
            }
            for (area, (exact, ..)) in areas(&regions).iter().zip(&expected) {
                let error = (area / (s * s) - exact).abs() / exact;
                assert!(
                    error <= 1.0e-10,
                    "{name} at {s}: {area} vs {exact}: {error:e}"
                );
                worst = worst.max(error);
            }
        }
    }
    println!("worst relative area error: {worst:e}");
}

#[test]
fn offsets_name_the_features_they_come_from() {
    let segment = |loop_index, segment| OffsetOrigin::Segment {
        loop_index,
        segment,
    };
    let vertex = |loop_index, vertex| OffsetOrigin::Vertex { loop_index, vertex };
    // Caller order: segment 0 is the bottom, vertex 0 the corner (0, 0).
    let plate = Profile {
        outer: rectangle(0.0, 0.0, 8.0, 5.0),
        holes: vec![rectangle(3.0, 2.0, 5.0, 3.0)],
    };
    let grown = offset_profile(&plate, 0.25).unwrap();
    assert_eq!(
        grown[0].origins[0].concat(),
        [
            vertex(0, 0),
            segment(0, 0),
            vertex(0, 1),
            segment(0, 1),
            vertex(0, 2),
            segment(0, 2),
            vertex(0, 3),
            segment(0, 3)
        ]
    );
    // The hole is given counter-clockwise and traversed clockwise.
    assert_eq!(
        grown[0].origins[1].concat(),
        [segment(1, 3), segment(1, 2), segment(1, 1), segment(1, 0)]
    );
    assert_eq!(grown[0].offsets, [0.25, 0.25]);
}

#[test]
fn degenerate_offsets_are_refused_by_type() {
    let square = solid(rectangle(0.0, 0.0, 4.0, 4.0));
    let neck = solid(vec![
        line(4.0, 0.0),
        line(4.0, 1.5),
        line(6.0, 1.5),
        line(6.0, 0.0),
        line(10.0, 0.0),
        line(10.0, 4.0),
        line(6.0, 4.0),
        line(6.0, 2.5),
        line(4.0, 2.5),
        line(4.0, 4.0),
        line(0.0, 4.0),
        line(0.0, 0.0),
    ]);
    let holes = |gap: f64| Profile {
        outer: rectangle(0.0, 0.0, 8.0, 5.0),
        holes: vec![circle(3.0, 2.5, 0.5), circle(4.0 + gap, 2.5, 0.5)],
    };
    let disc = solid(circle(0.0, 0.0, 1.0));
    use BuildError::{InvalidDimension, OffsetUndecided, OffsetVanishes};
    for place in placements() {
        let s = place.scale;
        for (name, profile, distance, expected) in [
            ("nothing left", &square, -2.5, OffsetVanishes),
            ("a neck of no width", &neck, -0.5, OffsetUndecided),
            ("grown holes touch", &holes(1.0), -0.5, OffsetUndecided),
            ("disc to its centre", &disc, -1.0, OffsetUndecided),
            ("disc past its centre", &disc, -1.5, OffsetVanishes),
            (
                "not finite",
                &disc,
                f64::NAN,
                InvalidDimension("offset distance"),
            ),
        ] {
            let placed = Profile {
                outer: place.all(&profile.outer),
                holes: profile.holes.iter().map(|hole| place.all(hole)).collect(),
            };
            assert_eq!(
                offset_profile(&placed, distance * s),
                Err(expected),
                "{name} at {s}"
            );
        }
        // Only the centre is left: nothing, or not decided to rounding.
        assert!(matches!(
            offset_profile(&solid(place.all(&square.outer)), -2.0 * s),
            Err(OffsetUndecided | OffsetVanishes)
        ));
    }
}

#[test]
fn strokes_have_the_area_of_the_swept_disc() {
    let (sin, cos) = sincos(1.0);
    let ring = 1.5 * PI;
    let (rs, rc) = sincos(ring);
    // Name, start, path, half width, area, segments.
    let cases = [
        (
            "slot",
            Point2::new(0.0, 0.0),
            vec![line(3.0, 0.0)],
            0.5,
            3.0 + 0.25 * PI,
            4,
        ),
        (
            "bent rib",
            Point2::new(0.0, 0.0),
            vec![line(3.0, 0.0), line(3.0, 2.0)],
            0.5,
            5.0 + 0.25 * PI * 1.25 - 0.25,
            7,
        ),
        (
            "right-hand bend",
            Point2::new(0.0, 0.0),
            vec![line(3.0, 0.0), line(3.0, -2.0)],
            0.5,
            5.0 + 0.25 * PI * 1.25 - 0.25,
            7,
        ),
        (
            "curved slot",
            Point2::new(2.0, 0.0),
            vec![arc(2.0 * cos, 2.0 * sin, 0.0, 0.0, true)],
            0.25,
            1.0 + PI * 0.0625,
            4,
        ),
        (
            "tangent hook",
            Point2::new(0.0, 0.0),
            vec![
                line(3.0, 0.0),
                arc(3.0, 2.0, 3.0, 1.0, true),
                line(1.0, 2.0),
            ],
            0.25,
            0.5 * (5.0 + PI) + PI * 0.0625,
            8,
        ),
        (
            "three quarter ring",
            Point2::new(2.0, 0.0),
            vec![arc(2.0 * rc, 2.0 * rs, 0.0, 0.0, true)],
            0.5,
            2.0 * ring + 0.25 * PI,
            4,
        ),
        // The path crosses itself: four arms of 1.5 beyond a square.
        (
            "cross back",
            Point2::new(0.0, 0.0),
            vec![
                line(4.0, 0.0),
                line(4.0, 3.0),
                line(2.0, 3.0),
                line(2.0, -2.0),
            ],
            0.25,
            0.5 * 14.0 + 0.0625 * PI * 1.75 - 3.0 * 0.0625 - 0.25,
            0,
        ),
    ];
    for place in placements().into_iter().filter(|place| place.scale >= 1.0) {
        let s = place.scale;
        for (name, start, path, half, exact, segments) in &cases {
            let regions = stroke_profile(place.at(*start), &place.all(path), half * s)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(regions.len(), 1, "{name}");
            if *segments > 0 {
                assert_eq!(regions[0].profile.outer.len(), *segments, "{name}");
            }
            let area = areas(&regions)[0] / (s * s);
            assert!(
                (area - exact).abs() <= 1.0e-10 * exact,
                "{name}: {area} vs {exact}"
            );
        }
    }
    assert_eq!(
        stroke_profile(Point2::new(0.0, 0.0), &[], 1.0).map(|_| ()),
        Err(BuildError::EmptyLoop { loop_index: 0 })
    );
}

#[test]
fn thin_walls_extrude_to_the_area_between_the_offsets() {
    let plate = Profile {
        outer: rounded(6.0, 4.0, 1.0),
        holes: vec![circle(3.0, 2.0, 0.75)],
    };
    // Areas of the outer offset by `d` and of the hole's disc.
    let outer = |d: f64| (6.0 + 2.0 * d) * (4.0 + 2.0 * d) - (4.0 - PI) * (1.0 + d) * (1.0 + d);
    let disc = |r: f64| PI * r * r;
    let height = 2.0;
    let mut worst = 0.0_f64;
    for (out, inward) in [(0.2, 0.3), (0.0, 0.4), (0.25, 0.0)] {
        let expected = [
            outer(out) - outer(-inward),
            disc(0.75 + inward) - disc(0.75 - out),
        ];
        assert_eq!(wall_profiles(&plate, out, inward).unwrap().len(), 2);
        for frame in frames() {
            let extrusion = Extrusion {
                extent: ExtrudeExtent::Symmetric(height),
                draft: None,
            };
            let walls = extrude_wall_traced(&frame, &plate, out, inward, &extrusion).unwrap();
            assert_eq!(walls.len(), 2);
            for (wall, area) in walls.iter().zip(expected) {
                let volume = measure::volume(&wall.brep).unwrap();
                let error = (volume - area * height).abs() / (area * height);
                assert!(error <= 1.0e-12, "{out} {inward}: {error:e}");
                worst = worst.max(error);
            }
            // The outer wall: eight faces out, eight in, and the caps.
            let side = |inner, segment| FaceSource::Wall {
                inner,
                origin: OffsetOrigin::Segment {
                    loop_index: 0,
                    segment,
                },
                piece: 0,
            };
            let mut found = walls[0].lineage.faces.concat();
            found.sort_unstable();
            let mut all = vec![FaceSource::StartCap, FaceSource::EndCap];
            all.extend((0..8).flat_map(|k| [side(false, k), side(true, k)]));
            all.sort_unstable();
            assert_eq!(found, all);
        }
    }
    println!("worst relative wall volume error: {worst:e}");
    // A drafted wall: both sides lean by the same angle.
    let drafted = Extrusion {
        extent: ExtrudeExtent::Forward(1.0),
        draft: Some(Draft {
            angle: 0.05,
            plane: DraftPlane::Through,
        }),
    };
    assert_eq!(
        extrude_wall_traced(&Frame::world(), &plate, 0.2, 0.3, &drafted)
            .unwrap()
            .len(),
        2
    );
    assert_eq!(
        wall_profiles(&plate, 0.0, 0.0),
        Err(BuildError::InvalidDimension("wall thickness"))
    );
    assert_eq!(
        wall_profiles(&solid(circle(0.0, 0.0, 1.0)), 0.1, 1.5),
        Err(BuildError::OffsetVanishes)
    );
}

/// Every end of an offset lies at the offset distance from the outline, by
/// the elementary distance to a polygon.
#[test]
fn offset_ends_lie_at_the_distance_from_a_random_star() {
    let mut state = 0xD1B5_4A32_D192_ED03_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state as f64 / u64::MAX as f64
    };
    let mut built = 0;
    let mut refused = 0;
    for _ in 0..60 {
        let count = 5 + (next() * 8.0) as usize;
        let points: Vec<Point2> = (0..count)
            .map(|k| {
                let (sin, cos) = sincos(2.0 * PI * (k as f64 + 0.8 * next()) / count as f64);
                let radius = 1.0 + 3.0 * next();
                Point2::new(radius * cos, radius * sin)
            })
            .collect();
        let star = solid(points.iter().map(|q| line(q.x, q.y)).collect());
        let distance_of = |q: Point2| {
            (0..count)
                .map(|k| {
                    let (a, b): (Vec2, Vec2) = (points[k], points[(k + 1) % count]);
                    let t = ((q - a).dot(b - a) / (b - a).norm_sq()).clamp(0.0, 1.0);
                    (q - a - (b - a) * t).norm()
                })
                .fold(f64::INFINITY, f64::min)
        };
        let whole = areas(&[OffsetRegion {
            profile: star.clone(),
            origins: Vec::new(),
            offsets: Vec::new(),
        }])[0];
        for distance in [-0.6, -0.2, 0.15, 0.7] {
            let regions = match offset_profile(&star, distance) {
                Ok(regions) => regions,
                Err(BuildError::OffsetVanishes) => continue,
                Err(_) => {
                    refused += 1;
                    continue;
                }
            };
            built += 1;
            for region in &regions {
                for segment in region
                    .profile
                    .outer
                    .iter()
                    .chain(region.profile.holes.iter().flatten())
                {
                    if let ProfileSegment::Line { to } | ProfileSegment::Arc { to, .. } = *segment {
                        assert!((distance_of(to) - distance.abs()).abs() <= 1.0e-7);
                    }
                }
            }
            let area: f64 = areas(&regions).iter().sum();
            assert_eq!(area > whole, distance > 0.0);
        }
    }
    assert!(
        built > 200 && refused <= 2,
        "{built} built, {refused} refused"
    );
}
