//! Lofts against closed forms.

use core::f64::consts::{PI, TAU};

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

use super::curved_solids::{Mass, frames, p};
use super::{
    CurveProfile, CurveSegment, EdgeSource, FaceSource, LoftEnd, LoftSection, LoftStyle, SkinError,
    loft,
};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan};
use crate::check::{check_brep, check_orientation};
use crate::measure::mass_properties;

pub(crate) const FREE: LoftStyle = LoftStyle::Smooth {
    ends: [LoftEnd::Free; 2],
};

#[track_caller]
pub(crate) fn valid(name: &str, brep: &Brep) {
    let tolerances = Tolerances::default();
    assert_eq!(check_brep(brep, tolerances), Ok(()), "{name}");
    assert_eq!(check_orientation(brep, tolerances), Ok(()), "{name}");
}

#[track_caller]
pub(crate) fn measures(name: &str, brep: &Brep, mass: Mass, tolerance: f64) {
    let m = mass_properties(brep).unwrap();
    let off = [
        (m.volume - mass.volume) / mass.volume,
        (m.area - mass.area) / mass.area,
        (m.centroid - mass.centroid).norm() / mass.volume.cbrt(),
    ];
    assert!(off.iter().all(|x| x.abs() < tolerance), "{name}: {off:?}");
}

pub(crate) fn polygon(points: &[Point2]) -> CurveProfile {
    CurveProfile {
        outer: (points[1..].iter().chain(&points[..1]))
            .map(|&to| CurveSegment::Line { to })
            .collect(),
        holes: Vec::new(),
    }
}

/// A square whose segment 0 starts at the first point.
pub(crate) fn square(half: f64) -> CurveProfile {
    polygon(&[
        p(half, -half),
        p(half, half),
        p(-half, half),
        p(-half, -half),
    ])
}

pub(crate) fn circle(center: Point2, radius: f64) -> CurveProfile {
    CurveProfile {
        outer: vec![CurveSegment::Circle { center, radius }],
        holes: Vec::new(),
    }
}

/// The frame moved along its `z`.
pub(crate) fn lifted(frame: &Frame, z: f64) -> Frame {
    frame.with_origin(frame.point_at(0.0, 0.0, z))
}

/// World, tilted, and tilted at `1e4` from the origin.
pub(crate) fn places() -> [Frame; 3] {
    let [a, b] = frames();
    let far = b.with_origin(b.origin() + Vec3::new(6.0e3, -8.0e3, 2.0e3));
    [a, b, far]
}

/// Height of the centroid of a frustum of a cone of height one.
fn level(r: f64, s: f64) -> f64 {
    (r * r + 2.0 * r * s + 3.0 * s * s) / (4.0 * (r * r + r * s + s * s))
}

#[test]
fn ruled_lofts_between_similar_sections_are_frusta() {
    for frame in &places() {
        let (h, a, b) = (3.0, 2.0, 1.0);
        let two = |s: CurveProfile, t: CurveProfile| {
            [
                LoftSection::new(*frame, s),
                LoftSection::new(lifted(frame, h), t),
            ]
        };
        let made = loft(&two(square(a), square(b)), LoftStyle::Ruled).unwrap();
        valid("pyramid", &made.brep);
        assert!(!made.brep.has_splines());
        let slant = (h * h + (a - b) * (a - b)).sqrt();
        let mass = Mass {
            volume: h / 3.0 * 4.0 * (a * a + a * b + b * b),
            area: 4.0 * (a * a + b * b) + 4.0 * (a + b) * slant,
            centroid: frame.point_at(0.0, 0.0, h * level(a, b)),
        };
        measures("pyramid", &made.brep, mass, 1e-11);
        let o = p(0.0, 0.0);
        let made = loft(&two(circle(o, a), circle(o, b)), LoftStyle::Ruled).unwrap();
        valid("cone", &made.brep);
        assert!(!made.brep.has_splines());
        assert_eq!(made.brep.faces.len(), 3);
        let mass = Mass {
            volume: PI * h / 3.0 * (a * a + a * b + b * b),
            area: PI * (a * a + b * b) + PI * (a + b) * slant,
            centroid: frame.point_at(0.0, 0.0, h * level(a, b)),
        };
        measures("cone", &made.brep, mass, 1e-11);
        // An offset circle: an oblique cone, a spline surface.
        let oblique = two(circle(o, a), circle(p(0.5, 0.0), b));
        let made = loft(&oblique, LoftStyle::Ruled).unwrap();
        valid("oblique cone", &made.brep);
        assert!(made.brep.has_splines());
        let m = mass_properties(&made.brep).unwrap();
        assert!((m.volume / mass.volume - 1.0).abs() < 1e-11);
    }
}

/// A square to a circle: the prismatoid formula with the middle section
/// taken from the correspondence by equal shares of length and parameter.
#[test]
fn a_square_joins_a_circle() {
    // Quarter circle as the rational quadratic, against a side.
    let (n, w, d) = (4000, 0.5_f64.sqrt(), 1.5 * 0.5_f64.sqrt());
    let middle = |u: f64| {
        let b = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u) * w, u * u];
        let sum = b[0] + b[1] + b[2];
        let round = (p(d, -d) * b[0] + p(2.0 * d, 0.0) * b[1] + p(d, d) * b[2]) * (1.0 / sum);
        (round + p(1.0, 2.0 * u - 1.0)) * 0.5
    };
    let cross = |p: Point2, q: Point2| p.x * q.y - p.y * q.x;
    // Area under chords, with Richardson's correction.
    let quarter = |n: u32| -> f64 {
        (0..n)
            .map(|k| f64::from(k) / f64::from(n))
            .map(|a| 0.5 * cross(middle(a), middle(a + 1.0 / f64::from(n))))
            .sum()
    };
    let area = 4.0 * (4.0 * quarter(2 * n) - quarter(n)) / 3.0;
    let volume = 2.0 / 6.0 * (4.0 + 4.0 * area + PI * 2.25);
    for frame in &places() {
        // Corner 0 at 45 degrees below the x axis, like the circle's start.
        let s = LoftSection::new(*frame, square(1.0));
        let mut t = LoftSection::new(lifted(frame, 2.0), circle(p(0.0, 0.0), 1.5));
        t.starts = vec![Some(p(d, -d))];
        let made = loft(&[s, t], LoftStyle::Ruled).unwrap();
        valid("transition", &made.brep);
        assert_eq!(made.brep.faces.len(), 6);
        let m = mass_properties(&made.brep).unwrap();
        assert!((m.volume / volume - 1.0).abs() < 1e-10, "{}", m.volume);
        let rails = (made.lineage.edges.iter().flatten())
            .filter(|s| matches!(s, EdgeSource::Rail { .. }))
            .count();
        // Four corners of the square, and the given start of the circle.
        assert_eq!(rails, 5);
    }
}

#[test]
fn a_smooth_loft_reproduces_a_sphere() {
    let zone = |n: i32, frame: &Frame| {
        let sections: Vec<LoftSection> = (0..=n)
            .map(|k| {
                let z = -0.6 + 1.2 * f64::from(k) / f64::from(n);
                let r = (1.0 - z * z).sqrt();
                LoftSection::new(lifted(frame, z), circle(p(0.0, 0.0), r))
            })
            .collect();
        loft(&sections, FREE).unwrap().brep
    };
    // Zone of a unit sphere between z = ±0.6.
    let mass = |frame: &Frame| Mass {
        volume: PI * (1.2 - 2.0 * 0.216 / 3.0),
        area: TAU * 1.2 + 2.0 * PI * 0.64,
        centroid: frame.origin(),
    };
    for frame in &places() {
        let brep = zone(24, frame);
        assert_eq!(brep.faces.len(), 3);
        valid("zone", &brep);
        measures("zone", &brep, mass(frame), 1e-6);
    }
    // Fourth order in the distance of the sections.
    let frame = Frame::world();
    let error = |n| (mass_properties(&zone(n, &frame)).unwrap().volume - mass(&frame).volume).abs();
    let (coarse, fine) = (error(8), error(16));
    assert!(fine < coarse / 10.0, "{coarse:e} {fine:e}");
}

/// Sections of a torus around a whole turn: the closed loft.
#[test]
fn a_closed_loft_goes_round_a_torus() {
    for (n, tolerance) in [(12, 2e-3), (24, 1e-4)] {
        let frame = frames()[1];
        let sections: Vec<LoftSection> = (0..n)
            .map(|k| {
                let (s, c) = sincos(TAU * f64::from(k) / f64::from(n));
                let out = frame.x() * c + frame.y() * s;
                let ahead = frame.y() * c - frame.x() * s;
                let at = Frame::new(frame.origin() + out * 3.0, ahead, out).unwrap();
                LoftSection::new(at, circle(p(0.0, 0.0), 1.0))
            })
            .collect();
        let made = loft(&sections, LoftStyle::SmoothClosed).unwrap();
        assert_eq!((made.brep.faces.len(), made.brep.edges.len()), (1, 0));
        valid("ring", &made.brep);
        let mass = Mass {
            volume: 2.0 * PI * PI * 3.0,
            area: 4.0 * PI * PI * 3.0,
            centroid: frame.origin(),
        };
        measures("ring", &made.brep, mass, tolerance);
    }
}

/// Rounded rectangles whose straight and round parts scale differently.
pub(crate) fn rounded(x: f64, y: f64, r: f64) -> CurveProfile {
    let mut outer = Vec::new();
    for (cx, cy, from, to) in [
        (x, -y, p(x - r, -y), p(x, r - y)),
        (x, y, p(x, y - r), p(x - r, y)),
        (-x, y, p(r - x, y), p(-x, y - r)),
        (-x, -y, p(-x, r - y), p(r - x, -y)),
    ] {
        outer.push(CurveSegment::Line { to: from });
        outer.push(CurveSegment::Arc {
            to,
            center: p(cx - r * cx.signum(), cy - r * cy.signum()),
            ccw: true,
        });
    }
    CurveProfile {
        outer,
        holes: Vec::new(),
    }
}

/// Outward unit normals of the two faces at a point of an edge.
fn normals(brep: &Brep, edge: EdgeIx, share: f64) -> [Vec3; 2] {
    let record = &brep.edges[edge.0];
    let EdgeSpan::Bounded { range, .. } = record.span else {
        panic!("a bounded edge")
    };
    let q = brep.curve_point(record.curve, range.0 + (range.1 - range.0) * share);
    let mut out = Vec::new();
    for face in &brep.faces {
        if !(face.loops.iter().flat_map(|l| &l.uses)).any(|u| u.edge == edge) {
            continue;
        }
        let n = match &brep.surfaces[face.surface.0] {
            BrepSurface::Plane(plane) => plane.frame().z(),
            BrepSurface::Spline(handle) => {
                let s = brep.splines.surface(*handle).unwrap();
                let feet = crate::freeform::invert::on_surface(s, q, 1e-8).unwrap();
                s.normal(feet[0].uv).unwrap()
            }
            other => panic!("{other:?}"),
        };
        let forward = face.sense == ktopo::entity::Sense::Forward;
        out.push(if forward { n } else { -n });
    }
    out.try_into().unwrap()
}

/// Faces meet with one tangent plane along every lateral edge where the
/// sections are smooth, though no two sections are similar.
#[test]
fn faces_are_tangent_where_the_sections_are() {
    let frame = frames()[1];
    let ellipse = CurveProfile {
        outer: vec![CurveSegment::Ellipse {
            center: p(0.1, 0.0),
            major: p(1.4, 0.0),
            ratio: 0.7,
        }],
        holes: Vec::new(),
    };
    let mut last = LoftSection::new(lifted(&frame, 3.5), ellipse);
    let (s, c) = sincos(-0.75 * PI);
    last.starts = vec![Some(p(0.1 + 1.4 * c, 0.98 * s))];
    let sections = [
        LoftSection::new(frame, rounded(2.0, 1.0, 0.3)),
        LoftSection::new(lifted(&frame, 1.5), rounded(1.2, 1.4, 0.8)),
        last,
    ];
    for (sections, style) in [(&sections[..2], LoftStyle::Ruled), (&sections[..], FREE)] {
        let made = loft(sections, style).unwrap();
        valid("rounded", &made.brep);
        assert!(made.lineage.edges.iter().all(|s| !s.is_empty()));
        assert!(made.lineage.faces.iter().all(|s| !s.is_empty()));
        let mut checked = 0;
        for (e, sources) in made.lineage.edges.iter().enumerate() {
            if !matches!(sources[0], EdgeSource::Rail { .. }) {
                continue;
            }
            for share in [0.0, 0.31, 0.83, 1.0] {
                let [m, n] = normals(&made.brep, EdgeIx(e), share);
                let turn = m.cross(n).norm();
                assert!(turn < 1e-7, "{style:?} {e} {share}: {turn:e}");
            }
            checked += 1;
        }
        assert!(checked >= 8);
    }
}

/// End conditions: the sides leave both caps at a right angle, and the loft
/// of two discs is then the solid of a cubic meridian.
#[test]
fn a_loft_leaves_its_ends_at_a_right_angle() {
    let frame = frames()[1];
    let ends = [LoftEnd::Normal { strength: 1.0 }; 2];
    let sections = [
        LoftSection::new(frame, circle(p(0.0, 0.0), 2.0)),
        LoftSection::new(lifted(&frame, 3.0), circle(p(0.0, 0.0), 1.0)),
    ];
    let made = loft(&sections, LoftStyle::Smooth { ends }).unwrap();
    valid("bell", &made.brep);
    // The speed at the ends is the mean distance of the nine controls: five
    // on the circle, four at the corners of the square around it.
    let m = (5.0 * 10.0_f64.sqrt() + 4.0 * 11.0_f64.sqrt()) / 9.0;
    let n = 20000;
    let volume: f64 = (0..n)
        .map(|k| {
            let v = (f64::from(k) + 0.5) / f64::from(n);
            let r = 2.0 - v * v * (3.0 - 2.0 * v);
            // z = 3 (3v² − 2v³) + m (v − 3v² + 2v³)
            let dz = 18.0 * v * (1.0 - v) + m * (1.0 - 6.0 * v + 6.0 * v * v);
            PI * r * r * dz / f64::from(n)
        })
        .sum();
    let found = mass_properties(&made.brep).unwrap().volume;
    assert!((found / volume - 1.0).abs() < 1e-8, "{found} {volume}");
}

#[test]
fn sections_may_face_either_way_and_have_holes() {
    let back = Frame::new(
        Point3::new(0.0, 0.0, 2.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tube = |outer: f64, inner: f64| CurveProfile {
        outer: circle(p(0.0, 0.0), outer).outer,
        holes: vec![circle(p(0.0, 0.0), inner).outer],
    };
    let sections = [
        LoftSection::new(Frame::world(), tube(2.0, 1.0)),
        LoftSection::new(back, tube(1.5, 0.5)),
    ];
    let frustum = |r: f64, s: f64| PI * 2.0 / 3.0 * (r * r + r * s + s * s);
    let side = |r: f64, s: f64| PI * (r + s) * (4.0 + (r - s) * (r - s)).sqrt();
    let volume = frustum(2.0, 1.5) - frustum(1.0, 0.5);
    let moment = 2.0 * (frustum(2.0, 1.5) * level(2.0, 1.5) - frustum(1.0, 0.5) * level(1.0, 0.5));
    let mass = Mass {
        volume,
        area: side(2.0, 1.5) + side(1.0, 0.5) + PI * (3.0 + 2.0),
        centroid: Point3::new(0.0, 0.0, moment / volume),
    };
    for style in [LoftStyle::Ruled, FREE] {
        let made = loft(&sections, style).unwrap();
        valid("tube", &made.brep);
        measures("tube", &made.brep, mass, 1e-11);
    }
}

#[test]
fn lineage_names_the_sections() {
    let world = Frame::world();
    let sections: Vec<LoftSection> = (0..3)
        .map(|k| {
            let half = 1.0 + f64::from(k % 2);
            LoftSection::new(lifted(&world, f64::from(k)), square(half))
        })
        .collect();
    let made = loft(&sections, LoftStyle::Ruled).unwrap();
    valid("lantern", &made.brep);
    assert_eq!((made.brep.faces.len(), made.brep.edges.len()), (10, 20));
    let skin = |section, segment| FaceSource::Skin {
        section,
        loop_index: 0,
        segment,
    };
    for segment in 0..4 {
        for section in 0..2 {
            let sources = vec![skin(section, segment), skin(section + 1, segment)];
            let same = made.lineage.faces.iter().filter(|s| **s == sources);
            assert_eq!(same.count(), 1);
        }
        let junction = EdgeSource::Junction {
            loop_index: 0,
            segment,
            piece: 1,
        };
        let same = made.lineage.edges.iter().filter(|s| s[..] == [junction]);
        assert_eq!(same.count(), 1);
    }
    let smooth = loft(&sections, FREE).unwrap();
    assert_eq!((smooth.brep.faces.len(), smooth.brep.edges.len()), (6, 12));
    assert!((smooth.brep.curves.iter()).any(|c| matches!(c, BrepCurve::Spline(_))));
    let all = (0..3).map(|s| skin(s, 2)).collect::<Vec<_>>();
    assert!(smooth.lineage.faces.contains(&all));
}

#[test]
fn unsuitable_sections_are_refused() {
    let world = Frame::world();
    let at = |z: f64, profile: CurveProfile| LoftSection::new(lifted(&world, z), profile);
    let o = p(0.0, 0.0);
    let ruled = |s: &[LoftSection]| loft(s, LoftStyle::Ruled).map(|_| ());
    assert_eq!(ruled(&[at(0.0, square(1.0))]), Err(SkinError::SectionCount));
    let meet = Err(SkinError::SectionsMeet {
        first: 0,
        second: 1,
    });
    assert_eq!(ruled(&[at(0.0, square(1.0)), at(0.0, square(2.0))]), meet);
    let turning = [
        at(0.0, square(1.0)),
        at(2.0, square(1.0)),
        at(1.0, square(1.0)),
    ];
    assert_eq!(ruled(&turning), Err(SkinError::TurnsBack { section: 1 }));
    // Planes that cross inside the sections.
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let tilted = LoftSection::new(tilted, square(1.0));
    assert_eq!(ruled(&[at(0.0, square(1.0)), tilted]), meet);
    let mut off = at(1.0, circle(o, 1.0));
    off.starts = vec![Some(p(0.9, 0.0))];
    assert_eq!(
        ruled(&[at(0.0, circle(o, 1.0)), off]),
        Err(SkinError::StartOffProfile {
            section: 1,
            loop_index: 0
        })
    );
    let drilled = CurveProfile {
        holes: vec![circle(o, 0.5).outer],
        ..square(1.0)
    };
    assert_eq!(
        ruled(&[at(0.0, square(1.0)), at(1.0, drilled)]),
        Err(SkinError::HoleCount { section: 1 })
    );
    // Half a turn between corresponding points: all rulings of the circles
    // meet in one point.
    let mut turned = at(1.0, circle(o, 1.0));
    turned.starts = vec![Some(p(-1.0, 0.0))];
    let found = ruled(&[at(0.0, circle(o, 1.0)), turned]);
    assert!(matches!(found, Err(SkinError::Side { .. })), "{found:?}");
    // Two bars with corners matched half a turn off: the rails cross over.
    let first = [p(3.0, -0.2), p(3.0, 0.2), p(-3.0, 0.2), p(-3.0, -0.2)];
    let second = [p(-3.0, 0.3), p(-3.0, -0.3), p(3.0, -0.3), p(3.0, 0.3)];
    let found = ruled(&[at(0.0, polygon(&first)), at(1.0, polygon(&second))]);
    assert!(
        matches!(
            found,
            Err(SkinError::NotEmbedded { .. } | SkinError::Side { .. })
        ),
        "{found:?}"
    );
    let ends = [LoftEnd::Normal { strength: -1.0 }, LoftEnd::Free];
    let two = [at(0.0, square(1.0)), at(1.0, square(1.0))];
    assert_eq!(
        loft(&two, LoftStyle::Smooth { ends }).map(|_| ()),
        Err(SkinError::InvalidDimension("end strength of a loft"))
    );
}
