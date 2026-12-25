//! Solids with spline carriers: the generators' fixtures, forms broken by
//! hand, and random families whose clearance is known in closed form or
//! computed with the test's own evaluator.

use super::random::Lcg;
use super::*;
use crate::brep::{BrepCurve, BrepShell, EdgeSpan};
use crate::build::curved_solids::{COUNT, de_boor, fixture};
use crate::build::{
    CurveProfile, CurveSegment, RevolveAxis, RevolveSweep, extrude_curves, revolve_curves,
};
use crate::freeform::SplineCurve;

fn far_away() -> Frame {
    Frame::new(
        v3(120.0, -340.0, 75.0),
        v3(-0.6, 0.0, 0.8),
        v3(0.8, 0.0, 0.6),
    )
    .unwrap()
}

/// Three placements of a solid laid out in the world frame.
fn spots() -> [Transform; 3] {
    [Frame::world(), tilted(), far_away()].map(|f| Transform::placement(&f).unwrap())
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn ellipse(center: Point2, major: Vec2, ratio: f64) -> Vec<CurveSegment> {
    vec![CurveSegment::Ellipse {
        center,
        major,
        ratio,
    }]
}

fn prism(outer: Vec<CurveSegment>, holes: Vec<Vec<CurveSegment>>, h: f64) -> Brep {
    extrude_curves(&Frame::world(), &CurveProfile { outer, holes }, h)
        .unwrap()
        .brep
}

fn turned(outer: Vec<CurveSegment>, holes: Vec<Vec<CurveSegment>>) -> Brep {
    let axis = RevolveAxis {
        origin: p2(0.0, 0.0),
        direction: p2(0.0, 1.0),
    };
    let profile = CurveProfile { outer, holes };
    revolve_curves(&Frame::world(), &profile, axis, RevolveSweep::Full)
        .unwrap()
        .brep
}

/// The form with some faces and their edges moved by `d`.
fn shifted(brep: &Brep, faces: &[FaceIx], d: Vec3) -> Brep {
    let image = transform(brep, &Transform::translation(d).unwrap()).unwrap();
    let mut out = brep.clone();
    for &f in faces {
        let face = &brep.faces[f.0];
        match brep.surfaces[face.surface.0] {
            BrepSurface::Spline(handle) => {
                out.splines.surfaces[handle.0] = image.splines.surfaces[handle.0].clone();
            }
            _ => out.surfaces[face.surface.0] = image.surfaces[face.surface.0],
        }
        for u in face.loops.iter().flat_map(|l| &l.uses) {
            let edge = &brep.edges[u.edge.0];
            match brep.curves[edge.curve.0] {
                BrepCurve::Spline(handle) => {
                    out.splines.curves[handle.index] = image.splines.curves[handle.index].clone();
                }
                _ => out.curves[edge.curve.0] = image.curves[edge.curve.0],
            }
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                for v in vertices {
                    out.vertices[v.0] = image.vertices[v.0].clone();
                }
            }
        }
    }
    out
}

/// The faces of one solid as a cavity of the other.
fn hollowed(outer: &Brep, inner: &Brep) -> Brep {
    let mut out = joined(&[outer, inner]);
    let hole: BrepShell = out.solids.remove(1).outer;
    for f in &hole.faces {
        let face = &mut out.faces[f.0];
        face.sense = face.sense.flipped();
        for l in &mut face.loops {
            l.uses.reverse();
            for u in &mut l.uses {
                u.sense = u.sense.flipped();
            }
        }
    }
    out.solids[0].cavities.push(hole);
    out
}

/// The faces that do not lie in a plane `z = const` and pass near `p`.
fn walls(brep: &Brep, near: impl Fn(Vec3) -> bool) -> Vec<FaceIx> {
    (0..brep.faces.len())
        .filter(|&f| {
            let edges = brep.faces[f].loops.iter().flat_map(|l| &l.uses);
            let points: Vec<Vec3> = edges
                .map(|u| {
                    let e = &brep.edges[u.edge.0];
                    let t = match e.span {
                        EdgeSpan::Bounded { range, .. } => 0.5 * (range.0 + range.1),
                        EdgeSpan::Ring => 0.0,
                    };
                    brep.curve_point(e.curve, t)
                })
                .collect();
            let level = points.iter().all(|p| (p.z - points[0].z).abs() < 1e-9);
            !level && points.iter().all(|&p| near(p))
        })
        .map(FaceIx)
        .collect()
}

#[test]
fn light_fixtures_are_certified() {
    for (index, place) in [2, 4, 6].into_iter().zip(spots()) {
        let solid = fixture(index, &Frame::world());
        let placed = transform(&solid.brep, &place).unwrap();
        assert_eq!(check(&placed), Ok(()), "{}", solid.name);
    }
}

/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn every_fixture_is_certified() {
    for index in 0..COUNT {
        let solid = fixture(index, &Frame::world());
        for (k, place) in spots().iter().enumerate() {
            let placed = transform(&solid.brep, place).unwrap();
            assert_eq!(check(&placed), Ok(()), "{} {k}", solid.name);
        }
    }
}

/// `cargo test --release -p kmodel --lib embed::tests::splines::times -- --ignored --nocapture`
#[test]
#[ignore = "timing"]
fn times() {
    for index in 0..COUNT {
        let solid = fixture(index, &tilted());
        super::speed::time(solid.name, &solid.brep);
    }
}

// Ellipse `x²/9 + y²/1.44 = 1`, the outline of families 0 to 2.
const A: f64 = 3.0;
const B: f64 = 1.2;

/// How far a profile point is off the outline, to first order.
fn off_outline(x: f64, y: f64) -> f64 {
    let (u, v) = (x / A, y / B);
    let r = (u * u + v * v).sqrt();
    let slope = ((u / A) * (u / A) + (v / B) * (v / B)).sqrt() / r;
    ((r - 1.0) / slope).abs()
}

/// A member of a family: the form in local coordinates with clearance
/// `gap`, negative when it goes through itself, and whether a local point
/// lies on both parts.
type Member = (Brep, Box<dyn Fn(Vec3) -> bool>);

/// An elliptic prism with a round or elliptic hole at the narrow end of its
/// outline: the walls are nearest on the ruling through the end, as each
/// hole curves more than the outline does.
fn holed_prism(gap: f64, r: &mut Lcg) -> Member {
    let reach = r.within(0.15, 0.3);
    let side = if r.next() < 0.5 { 1.0 } else { -1.0 };
    let ratio = r.within(0.6, 1.0);
    let x = side * (A - 0.5 - reach);
    let round = r.next() < 0.5;
    let hole = if round {
        vec![CurveSegment::Circle {
            center: p2(x, 0.0),
            radius: reach,
        }]
    } else {
        ellipse(p2(x, 0.0), p2(reach, 0.0), ratio)
    };
    let sound = prism(
        ellipse(p2(0.0, 0.0), p2(A, 0.0), B / A),
        vec![hole],
        r.within(0.5, 3.0),
    );
    let inner = walls(&sound, |p| (p.x - x).abs() < reach + 0.1);
    assert_eq!(inner.len(), 1);
    let by = v3(side * (0.5 - gap), 0.0, 0.0);
    let high = if round { 1.0 } else { ratio };
    let on_hole = move |p: Vec3| {
        let (u, v) = ((p.x - x - by.x) / reach, p.y / (reach * high));
        ((u * u + v * v).sqrt() - 1.0).abs() < 1e-6
    };
    (
        shifted(&sound, &inner, by),
        Box::new(move |p| on_hole(p) && off_outline(p.x, p.y) < 2e-8),
    )
}

/// The same outline standing upright and turned about an axis, the hole
/// shifted along it: two closed surfaces.
fn holed_ring(gap: f64, r: &mut Lcg) -> Member {
    let reach = r.within(0.15, 0.3);
    let ratio = r.within(0.6, 1.0);
    let centre = r.within(2.0, 6.0);
    let y = A - 0.5 - reach;
    let sound = turned(
        ellipse(p2(centre, 0.0), p2(0.0, A), B / A),
        vec![ellipse(p2(centre, y), p2(0.0, reach), ratio)],
    );
    let inner = sound.solids[0].cavities[0].faces.clone();
    (
        shifted(&sound, &inner, v3(0.0, 0.5 - gap, 0.0)),
        Box::new(move |p| off_outline(p.y, (p.x * p.x + p.z * p.z).sqrt() - centre) < 2e-8),
    )
}

/// A spheroid with half axes 1, 1, 2 as a cavity of a block, at `gap` from
/// one wall by its support function.
fn hollow_block(gap: f64, r: &mut Lcg) -> Member {
    let half = vec![
        CurveSegment::EllipticArc {
            to: p2(0.0, 2.0),
            center: p2(0.0, 0.0),
            major: p2(0.0, 2.0),
            ratio: 0.5,
            ccw: true,
        },
        CurveSegment::Line { to: p2(0.0, -2.0) },
    ];
    let (axis, other) = (r.unit(), r.unit());
    let x = (other - axis * other.dot(axis)).normalized().unwrap();
    // The generator turns about its `y`, which is `z × x` of the frame.
    let frame = Frame::new(Vec3::default(), x.cross(axis), x).unwrap();
    let reach = (1.0 + 3.0 * axis.z * axis.z).sqrt();
    let centre = v3(0.0, 0.0, 4.0 - reach - gap);
    let spin = Transform::placement(&frame.with_origin(centre)).unwrap();
    let ball = transform(&turned(half, vec![]), &spin).unwrap();
    let on_ball = move |p: Vec3| {
        let d = p - centre;
        let a = d.dot(axis);
        ((d.norm_sq() - a * a + a * a / 4.0) - 1.0).abs() < 1e-7
    };
    (
        hollowed(&bx([-4.0; 3], [4.0; 3]), &ball),
        Box::new(move |p| near(p.z, 4.0) && on_ball(p)),
    )
}

/// A profile that narrows between two splines, mirror images of each other.
/// The upper one is lowest in the middle, at half the clearance.
fn waisted_prism(gap: f64, r: &mut Lcg) -> Member {
    let flank = |c: f64| vec![p2(1.0, c), p2(-1.0, c), p2(-3.0, 1.0)];
    let control = |points: Vec<Point2>| CurveSegment::Control {
        degree: 3,
        knots: [[0.0; 4], [1.0; 4]].concat(),
        points,
        weights: None,
    };
    let (sound, narrow) = (0.1, (4.0 * gap - 2.0) / 6.0);
    let mirrored = |q: Point2| p2(-q.x, -q.y);
    let brep = prism(
        vec![
            CurveSegment::Line { to: p2(3.0, 1.0) },
            control(flank(sound)),
            CurveSegment::Line { to: p2(-3.0, -1.0) },
            control(flank(sound).into_iter().map(mirrored).collect()),
        ],
        vec![],
        r.within(0.5, 2.0),
    );
    // Lower the two middle control points of each side.
    let bent = remapped(&brep, |p| {
        if (p.x.abs() - 1.0).abs() < 1e-9 {
            v3(p.x, p.y.signum() * narrow, p.z)
        } else {
            p
        }
    });
    let upper = move |x: f64| {
        // x = 3 − 6t, so that the spline is a graph over x.
        let t = (3.0 - x) / 6.0;
        let s = 1.0 - t;
        s * s * s + 3.0 * s * t * narrow + t * t * t
    };
    (
        bent,
        Box::new(move |p| (p.y.abs() - upper(p.x).abs()).abs() < 2e-8 && p.y.abs() < 1e-7),
    )
}

/// Move the control points of every spline.
fn remapped(brep: &Brep, map: impl Fn(Vec3) -> Vec3) -> Brep {
    use kgeom::nurbs::{NurbsCurve, NurbsSurface};
    use kgeom::surface::Dir;
    let mut out = brep.clone();
    for c in &mut out.splines.curves {
        let n = c.nurbs();
        let points = n.points().iter().map(|&p| map(p)).collect();
        let weights = n.weights().map(<[f64]>::to_vec);
        let moved = NurbsCurve::new(n.degree(), n.knots().as_slice().to_vec(), points, weights);
        *c = std::sync::Arc::new(SplineCurve::new(moved.unwrap()).unwrap());
    }
    for s in &mut out.splines.surfaces {
        let n = s.nurbs();
        let points = n.points().iter().map(|&p| map(p)).collect();
        let weights = n.weights().map(<[f64]>::to_vec);
        let moved = NurbsSurface::new(
            n.degree_u(),
            n.degree_v(),
            n.knots(Dir::U).as_slice().to_vec(),
            n.knots(Dir::V).as_slice().to_vec(),
            points,
            weights,
        );
        *s = std::sync::Arc::new(crate::freeform::SplineSurface::new(moved.unwrap()).unwrap());
    }
    out
}

/// Control points of an Ω that comes down on both sides of `x = 0` with
/// middle points at `±k`.
fn omega(k: f64) -> Vec<Point2> {
    let right = [(2.0, -3.0), (k, -1.0), (k, 0.0), (3.0, 2.0)];
    let mut all: Vec<Point2> = right.iter().map(|&(x, y)| p2(x, y)).collect();
    all.push(p2(0.0, 4.0));
    all.extend(right.iter().rev().map(|&(x, y)| p2(-x, y)));
    all
}

fn omega_knots() -> Vec<f64> {
    let inner = (1..6).map(|i| f64::from(i) / 6.0);
    [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect()
}

/// Least `x` over the right half, by the test's own evaluator.
fn neck(k: f64) -> f64 {
    let path = de_boor(3, omega_knots(), omega(k), None);
    let x = |t: f64| (path.at)(t).0.x;
    let coarse = (0..=400).map(|i| f64::from(i) * 0.45 / 400.0);
    let (mut lo, mut hi) = coarse
        .min_by(|a, b| x(*a).total_cmp(&x(*b)))
        .map(|t| (t - 0.002, t + 0.002))
        .unwrap();
    for _ in 0..90 {
        let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
        if x(a) < x(b) { hi = b } else { lo = a }
    }
    x(0.5 * (lo + hi))
}

/// One wall that comes back beside itself: the neck of an Ω.
fn necked_prism(gap: f64, r: &mut Lcg) -> Member {
    let (mut lo, mut hi) = (-1.0, 1.0);
    for _ in 0..60 {
        let k = 0.5 * (lo + hi);
        if neck(k) < 0.5 * gap { lo = k } else { hi = k }
    }
    let k = 0.5 * (lo + hi);
    let wide = 0.6;
    let sound = prism(
        vec![
            CurveSegment::Control {
                degree: 3,
                knots: omega_knots(),
                points: omega(wide)[1..].to_vec(),
                weights: None,
            },
            CurveSegment::Line { to: p2(2.0, -3.0) },
        ],
        vec![],
        r.within(0.5, 2.0),
    );
    let bent = remapped(&sound, |p| {
        if (p.x.abs() - wide).abs() < 1e-9 {
            v3(p.x.signum() * k, p.y, p.z)
        } else {
            p
        }
    });
    (bent, Box::new(|p| p.x.abs() < 2e-8))
}

type Family = fn(f64, &mut Lcg) -> Member;

const FAMILIES: [(&str, Family); 5] = [
    ("holed prism", holed_prism),
    ("holed ring", holed_ring),
    ("hollow block", hollow_block),
    ("waisted prism", waisted_prism),
    ("necked prism", necked_prism),
];

/// Members of one family with clearances of both signs down to `1e-6`: none
/// undecided, none wrong, every witness on both parts.
fn sweep(family: usize, count: usize, seed: u64) {
    let (name, make) = FAMILIES[family];
    let mut r = Lcg::new(seed);
    let mut moved = 0;
    for i in 0..count {
        let size = r.size();
        let gap = if i % 2 == 0 { size } else { -size };
        let (form, both) = make(gap, &mut r);
        // Hundreds of metres out the freeform layer sometimes does not see
        // that a closed spline closes smoothly, or follow an edge next to a
        // seam: then the form is refused before this check is asked. The
        // form check also refuses an edge that crosses itself.
        let spots = spots();
        let sound = |b: &Brep| crate::check::check_brep(b, Tolerances::default()).is_ok();
        let (place, placed) = [&spots[i % 3], &spots[1]]
            .into_iter()
            .find_map(|place| {
                let placed = transform(&form, place).ok()?;
                let crossed = family == 4 && gap < 0.0;
                (crossed || sound(&placed)).then_some((place, placed))
            })
            .unwrap_or_else(|| panic!("{name} {i} {gap:e}: not a form"));
        moved += usize::from(!core::ptr::eq(place, &spots[i % 3]));
        match check_boundary(&placed) {
            Ok(()) => assert!(gap > 0.0, "{name} {i} {gap:e}: accepted"),
            Err(EmbedError::Violation(v)) => {
                assert!(gap < 0.0, "{name} {i} {gap:e}: {v:?}");
                let at = place.inverse().unwrap().point(v.at);
                assert!(both(at), "{name} {i} {gap:e}: {v:?} at {at:?}");
            }
            Err(e) => panic!("{name} {i} {gap:e}: {e:?}"),
        }
    }
    println!("{name}: {count} decided, {moved} not at the far place");
}

#[test]
fn holes_beside_the_outer_wall_are_decided() {
    sweep(0, 2, 1);
}

/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn hollows_beside_the_outer_ring_are_decided() {
    sweep(1, 6, 2);
}

#[test]
fn spheroids_beside_a_flat_wall_are_decided() {
    sweep(2, 2, 3);
}

#[test]
fn two_walls_at_a_waist_are_decided() {
    sweep(3, 2, 4);
}

/// A closed wall whose outline crosses itself by `2e-4`.
#[test]
fn a_wall_through_itself_is_caught() {
    let (form, both) = necked_prism(-2e-4, &mut Lcg::new(3));
    let found = check_boundary(&form);
    assert!(
        matches!(&found, Err(EmbedError::Violation(v)) if both(v.at)),
        "{found:?}"
    );
}

/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn a_wall_beside_itself_is_decided() {
    sweep(4, 6, 5);
}

/// `cargo test --release -p kmodel --lib embed::tests::splines::long -- --ignored`
#[test]
#[ignore = "long; see the command above"]
fn long_sweeps_of_every_family() {
    for family in 0..FAMILIES.len() {
        sweep(family, 200, 100 + family as u64);
    }
}

/// Inside the guard band a form is never accepted, and one without a common
/// point is not called broken. (Outlines that cross are, at the crossing.)
///
/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn clearances_inside_the_guard_band_are_not_accepted() {
    for (name, make) in FAMILIES {
        for gap in [3e-8, -3e-8] {
            let (form, both) = make(gap, &mut Lcg::new(9));
            match check_boundary(&form) {
                Err(EmbedError::Indeterminate(i)) => assert_eq!(i.kind, GapKind::Undecided),
                Err(EmbedError::Violation(v)) if gap < 0.0 => assert!(both(v.at), "{name}: {v:?}"),
                found => panic!("{name} {gap:e}: {found:?}"),
            }
        }
    }
}

/// The wall of a fixture pushed through what is beside it.
#[test]
fn a_spline_wall_through_another_wall_is_caught() {
    let blob = fixture(0, &Frame::world()).brep;
    // The elliptic hole, moved out through the wall and into the round hole.
    let hole = walls(&blob, |p| (p - v3(-1.4, 0.2, p.z)).norm() < 0.8);
    assert_eq!(hole.len(), 1);
    let places = spots();
    for (what, by, place) in [
        ("outer", v3(-1.2, 0.0, 0.0), &places[1]),
        ("round", v3(1.7, 0.0, 0.0), &places[2]),
    ] {
        {
            let placed = transform(&shifted(&blob, &hole, by), place).unwrap();
            let Err(EmbedError::Violation(v)) = check(&placed) else {
                panic!("{what}: {:?}", check(&placed));
            };
            let edge_or_face = |e: &Entity| matches!(e, Entity::Edge(_) | Entity::Face(_));
            assert!(v.entities.iter().all(edge_or_face), "{what}: {v:?}");
            let at = place.inverse().unwrap().point(v.at) - by - v3(-1.4, 0.2, 0.0);
            // On the moved ellipse with half axes 0.75 and 0.375.
            let (x, y) = (
                (at.x * 0.8 + at.y * 0.6) / 0.75,
                (at.y * 0.8 - at.x * 0.6) / 0.375,
            );
            assert!(((x * x + y * y).sqrt() - 1.0).abs() < 1e-7, "{what}: {v:?}");
        }
    }
}

/// Shells that are disjoint but in the wrong place, and shells whose walls
/// coincide over an area.
///
/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn misplaced_and_coincident_cavities_are_caught() {
    use ViolationKind::*;
    let disc = |k: f64| ellipse(p2(0.0, 0.0), p2(A * k, 0.0), B / A);
    let outer = prism(disc(1.0), vec![], 3.0);
    let inner = |k: f64, h: f64, at: Vec3| {
        transform(
            &prism(disc(k), vec![], h),
            &Transform::translation(at).unwrap(),
        )
        .unwrap()
    };
    let within = |k: f64| inner(k, 3.0 * k, v3(0.0, 0.0, 1.5 - 1.5 * k));
    for place in spots() {
        let check = |b: &Brep| check(&transform(b, &place).unwrap());
        let kind = |b: &Brep| match check(b) {
            Err(EmbedError::Violation(v)) => v.kind,
            other => panic!("{other:?}"),
        };
        let one = hollowed(&outer, &within(0.5));
        assert_eq!(check(&one), Ok(()));
        let beside = inner(0.5, 1.0, v3(9.0, 0.0, 0.0));
        assert_eq!(kind(&hollowed(&outer, &beside)), CavityOutside);
        assert_eq!(kind(&hollowed(&within(0.5), &outer)), CavityOutside);
        assert_eq!(kind(&hollowed(&one, &within(0.3))), CavitiesNested);
        // The same wall over a part of the height.
        let lining = inner(1.0, 1.0, v3(0.0, 0.0, 1.0));
        assert_eq!(kind(&hollowed(&outer, &lining)), FacesOverlap);
    }
}

/// Distinct solids: apart, one inside the other and walls that cross are
/// decided; contact is left open, for the engine that judges it reads no
/// splines.
///
/// `cargo test --release -p kmodel --lib embed::tests::splines -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn solids_with_splines_are_told_apart() {
    let a = fixture(1, &Frame::world()).brep;
    let moved = |by: Vec3| transform(&a, &Transform::translation(by).unwrap()).unwrap();
    assert_eq!(check(&joined(&[&a, &moved(v3(0.0, 2.5, 0.0))])), Ok(()));
    let block = bx([-9.0; 3], [9.0; 3]);
    for other in [block, moved(v3(1.0, 0.0, 0.5))] {
        assert!(matches!(
            check(&joined(&[&other, &a])),
            Err(EmbedError::Violation(v)) if v.kind == ViolationKind::SolidsOverlap
        ));
    }
    // Cap on cap.
    assert!(matches!(
        check(&joined(&[&a, &moved(v3(0.0, 0.0, 2.0))])),
        Err(EmbedError::Indeterminate(i)) if i.kind == GapKind::SplineCarrier
    ));
}

/// Bodies just past the borders of a spline wall, where its surface would
/// run on into them: half an elliptic cylinder over `y ≥ 0` with half axes 2
/// and 1 and height 0.7, a bar beyond an end of its outline and one above.
#[test]
fn a_body_past_the_border_of_a_spline_wall_is_apart() {
    let half = fixture(2, &Frame::world()).brep;
    let below = |gap: f64| bx([1.6, -1.0, 0.1], [2.4, -gap, 0.6]);
    let above = |gap: f64| bx([-0.5, 0.5, 0.7 + gap], [0.5, 1.5, 2.0]);
    for place in &spots()[1..2] {
        for other in [below, above] as [fn(f64) -> Brep; 2] {
            let with = |gap: f64| check(&transform(&joined(&[&half, &other(gap)]), place).unwrap());
            assert_eq!(with(0.0295), Ok(()));
            assert!(matches!(
                with(-1e-3),
                Err(EmbedError::Violation(v)) if v.kind == ViolationKind::SolidsOverlap
            ));
        }
    }
}
