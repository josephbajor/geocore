//! Faces on spline carriers. Volumes, areas and centroids are those of the
//! solids' profiles ([`crate::build::curved_solids`]).

use core::f64::consts::{PI, TAU};

use kgeom::curve::{Circle, Line};

use super::mangle::backwards;
use super::*;
use crate::brep::{BrepCurve, BrepSurface};
use crate::build::curved_solids::{COUNT, Mass, Solid, fixture, frames};
use crate::freeform::arc::Arc as Path;
use crate::freeform::make;
use crate::sew::follow::{Track, follow};

fn matches(name: &str, sewn: &Brep, mass: &Mass) {
    check_brep(sewn, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
    let m = mass_properties(sewn).unwrap();
    let size = mass.area.sqrt();
    let off = [
        (m.volume - mass.volume).abs() / mass.volume,
        (m.area - mass.area).abs() / mass.area,
        m.centroid.dist(mass.centroid) / size,
    ];
    assert!(off.iter().all(|x| *x <= 1e-10), "{name}: {off:?}");
}

fn survives(index: usize) {
    for (k, frame) in frames().iter().enumerate() {
        let Solid { name, brep, mass } = fixture(index, frame);
        for seed in 1..=2 {
            let sewn = round_trip(&brep, seed + 10 * k as u64)
                .unwrap_or_else(|e| panic!("{name} [{k}, {seed}]: {e}"));
            matches(name, &sewn.brep, &mass);
            assert!(sewn.deviation <= TOL, "{name}: {}", sewn.deviation);
        }
    }
}

/// All but the last spline solid, in both placements and damaged in two ways:
/// curves run backwards, cut, started elsewhere, ends shaken.
#[test]
fn spline_solids_survive() {
    std::thread::scope(|scope| {
        let runs: Vec<_> = (0..COUNT - 1)
            .map(|i| scope.spawn(move || survives(i)))
            .collect();
        runs.into_iter().for_each(|r| r.join().unwrap());
    });
}

/// A ring with a hollow, two whole closed faces: which is inside which asks
/// for a point query on splines, and without one is undecided, not guessed.
#[test]
fn a_hollow_of_spline_faces_is_right_or_undecided() {
    let Solid { name, brep, mass } = fixture(COUNT - 1, &frames()[1]);
    let faces = explode(&brep).unwrap();
    match super::super::sew(&faces, &brep.splines, TOL) {
        Ok(sewn) => {
            matches(name, &sewn.brep, &mass);
            assert_eq!(sewn.brep.solids[0].cavities.len(), 1);
        }
        Err(e) => assert!(matches!(e, SewError::Nesting { .. }), "{e}"),
    }
}

fn elliptic_cylinder() -> Solid {
    fixture(1, &frames()[1])
}

fn on_spline(face: &SewFace) -> bool {
    matches!(face.surface, BrepSurface::Spline(_))
}

/// The caps bounded by the exact ellipse, the wall by its rational spline:
/// one edge, whatever the class.
#[test]
fn an_ellipse_and_its_rational_spline_are_one_edge() {
    let Solid { name, brep, mass } = elliptic_cylinder();
    let mut faces = explode(&brep).unwrap();
    let mut splines = brep.splines.clone();
    let mut replaced = 0;
    for face in faces.iter_mut().filter(|f| on_spline(f)) {
        for u in face.loops.iter_mut().flatten() {
            let SewEdge::Ring { curve } = &mut u.edge else {
                panic!("a rim is a ring");
            };
            let BrepCurve::Ellipse(e) = **curve else {
                panic!("a rim is an ellipse");
            };
            // From another start, and the other way round.
            let (s, c) = kcore::math::sincos(0.7);
            let (x, y) = (e.frame().x() * 3.0, e.frame().y() * 1.2);
            let (from, side) = (x * c + y * s, x * s - y * c);
            let rim = make::conic(e.frame().origin(), from, side, (0.0, TAU)).unwrap();
            **curve = splines.add_curve(rim);
            u.sense = u.sense.flipped();
            replaced += 1;
        }
    }
    assert_eq!(replaced, 2);
    let sewn = super::super::sew(&faces, &splines, TOL).unwrap();
    matches(name, &sewn.brep, &mass);
    assert!(sewn.deviation < 1e-10, "{}", sewn.deviation);
}

/// A closed wall given as two halves on two copies of its surface is one
/// face again.
#[test]
fn halves_on_equal_spline_surfaces_become_one_face() {
    let Solid { name, brep, mass } = elliptic_cylinder();
    let mut faces = explode(&brep).unwrap();
    let mut splines = brep.splines.clone();
    let index = faces.iter().position(on_spline).unwrap();
    let wall = faces.remove(index);
    let curves = curve::Curves(&brep.splines);
    let BrepSurface::Spline(handle) = wall.surface else {
        unreachable!()
    };
    let copy = splines.surface(handle).unwrap().as_ref().clone();
    let copy = splines.add_surface(copy);
    let arc = |c: &BrepCurve, range: (f64, f64), sense| SewUse {
        edge: SewEdge::Arc {
            curve: Box::new(*c),
            range,
            ends: [range.0, range.1].map(|t| curves.eval(c, t)),
        },
        sense,
    };
    let rims: Vec<(BrepCurve, Sense)> = wall
        .loops
        .iter()
        .map(|l| match &l[0].edge {
            SewEdge::Ring { curve } => (**curve, l[0].sense),
            _ => unreachable!(),
        })
        .collect();
    let [(a, sa), (b, sb)] = rims[..] else {
        panic!("two rims")
    };
    // Rulings through two parameters of the first rim.
    let period = a.period().unwrap();
    let cuts = [0.2 * period, 0.7 * period];
    let feet = cuts.map(|t| {
        curves.foot(&b, {
            let p = curves.eval(&a, t);
            let z = frames()[1].z();
            let q = curves.eval(&b, 0.0);
            p + z * (q - p).dot(z)
        })
    });
    let feet = feet.map(|f| f.unwrap().0);
    let ruling = |k: usize| {
        let (p, q) = (curves.eval(&a, cuts[k]), curves.eval(&b, feet[k]));
        let line = BrepCurve::Line(Line::new(p, q - p).unwrap());
        (line, (0.0, p.dist(q)))
    };
    let turned = |s: Sense, yes: bool| if yes { s.flipped() } else { s };
    let stretch = |from: f64, to: f64, p: f64| (from, if to < from { to + p } else { to });
    let half = |k: usize, surface: BrepSurface| {
        let (from, to) = (k, 1 - k);
        let along = sa == Sense::Forward;
        let ra = stretch(cuts[from], cuts[to], period);
        let (ends_b, rb) = {
            // The same side of the rulings on the other rim.
            let same = {
                let (da, db) = (curves.tangent(&a, cuts[0]), curves.tangent(&b, feet[0]));
                da.dot(db) > 0.0
            };
            let (x, y) = if same { (from, to) } else { (to, from) };
            (same, stretch(feet[x], feet[y], b.period().unwrap()))
        };
        let _ = ends_b;
        // Along rim `a` as the face runs, up, back along `b`, down.
        let (first, last) = if along { (to, from) } else { (from, to) };
        let (up, down) = (ruling(first), ruling(last));
        SewFace {
            surface,
            sense: wall.sense,
            loops: vec![vec![
                arc(&a, ra, sa),
                arc(&up.0, up.1, Sense::Forward),
                arc(&b, rb, sb),
                arc(&down.0, down.1, turned(Sense::Forward, true)),
            ]],
        }
    };
    faces.push(half(0, wall.surface));
    faces.push(half(1, copy));
    let sewn = super::super::sew(&faces, &splines, TOL).unwrap();
    matches(name, &sewn.brep, &mass);
    assert_eq!(sewn.brep.faces.len(), brep.faces.len());
    assert_eq!(sewn.faces[faces.len() - 1], sewn.faces[faces.len() - 2]);
}

/// A cap missing leaves its rim free; a cap standing off is reported with
/// the gap, and closed when the tolerance allows it.
#[test]
fn gaps_at_spline_edges_are_measured() {
    let refused = |faces: &[SewFace], splines: &SplineTable, tol: f64| match super::super::sew(
        faces, splines, tol,
    ) {
        Err(SewError::Free(report)) => *report,
        other => panic!("{:?}", other.map(|s| s.faces)),
    };
    let Solid { brep, mass, .. } = fixture(0, &frames()[1]);
    let up = frames()[1].z();
    let mut faces = explode(&brep).unwrap();
    let height = |f: &SewFace| match &f.surface {
        BrepSurface::Plane(p) => frames()[1].to_local(p.frame().origin()).z,
        _ => f64::NEG_INFINITY,
    };
    let top = (0..faces.len())
        .max_by(|&i, &j| height(&faces[i]).total_cmp(&height(&faces[j])))
        .unwrap();
    let mut missing = faces.clone();
    missing.remove(top);
    let report = refused(&missing, &brep.splines, TOL);
    // The outer rim and two holes.
    assert_eq!((report.edges.len(), report.boundaries), (3, 3));

    let gap = 1e-6;
    let lift = Transform::translation(up * gap).unwrap();
    let lifted = transform(&brep, &lift).unwrap();
    let mut both = brep.clone();
    let before = both.faces.len();
    both.append(&lifted);
    let all = explode(&both).unwrap();
    faces[top] = all[before + top].clone();
    let report = refused(&faces, &both.splines, TOL);
    assert_eq!(report.edges.len(), 6, "{report}");
    for e in &report.edges {
        let near = e.nearest.unwrap();
        assert!((near.gap - gap).abs() < 1e-11, "{near:?}");
    }
    let sewn = super::super::sew(&faces, &both.splines, 2.0 * gap).unwrap();
    let off = sewn.deviation / gap;
    assert!((0.999..=1.02).contains(&off), "{off}");
    let m = mass_properties(&sewn.brep).unwrap();
    // Between the solid and the one higher by the gap.
    let base = mass.volume / 1.5;
    let grown = (m.volume - mass.volume) / (base * gap);
    assert!((-0.01..=1.01).contains(&grown), "{grown}");
}

#[test]
fn handles_that_are_not_held_are_refused() {
    let Solid { brep, .. } = elliptic_cylinder();
    let faces = explode(&brep).unwrap();
    let found = sew(&faces, TOL);
    assert!(
        matches!(
            found,
            Err(SewError::InvalidFace { .. } | SewError::InvalidUse { .. })
        ),
        "{found:?}"
    );
}

/// The bound against distances known in closed form, both ways, whatever
/// direction and start the curves have.
#[test]
fn a_followed_curve_is_bounded_by_its_distance() {
    let frame = frames()[1];
    let (o, x, y) = (frame.origin(), frame.x(), frame.y());
    let ring = |r: f64| make::conic(o, x * r, y * r, (0.0, TAU)).unwrap();
    fn track(arc: &Path) -> Track<'_> {
        Track { arc, domain: None }
    }
    let within = (1e-5, 1e-9);
    for off in [0.0, 1e-9, 1e-7, 3e-6] {
        let spline = Path::Spline(Arc::new(ring(2.0 + off)));
        let reversed = Path::Spline(Arc::new(ring(2.0 + off).reversed().unwrap()));
        let circle = BrepCurve::Circle(Circle::new(frame, 2.0).unwrap());
        let circle = Path::of(&circle, &SplineTable::default()).unwrap();
        let start = 0.3;
        for (a, range, b) in [
            (&spline, (0.0, TAU), &circle),
            (&circle, (0.0, TAU), &spline),
            (&circle, (start, start + PI), &spline),
            (&reversed, (-TAU, 0.0), &circle),
            (&reversed, (-TAU, 0.0), &spline),
        ] {
            let p = a.eval(range.0);
            let (_, near) = (0..720)
                .map(|k| TAU * f64::from(k) / 720.0)
                .map(|t| (b.eval(t).dist(p), t))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .unwrap();
            let bound = follow(a, range, track(b), near, within).unwrap();
            let known = if core::ptr::eq(b, &spline) && core::ptr::eq(a, &reversed) {
                0.0
            } else {
                off
            };
            let excess = bound - known;
            assert!(
                (-1e-14..=1.1e-9 + 0.02 * known).contains(&excess),
                "{off:e}: {bound:e}"
            );
        }
        // Not within a tenth of the distance.
        if off > 0.0 {
            let limit = (0.1 * off, 0.01 * off);
            assert_eq!(
                follow(&circle, (0.0, TAU), track(&spline), 0.0, limit),
                None
            );
        }
    }
    // The bulge of a shallow parabola over its chord: height 2 h.
    for h in [1e-9, 1e-6] {
        let points = [o, o + x + y * (4.0 * h), o + x * 2.0];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let curve = kgeom::nurbs::NurbsCurve::new(2, knots, points.to_vec(), None).unwrap();
        let curve = crate::freeform::SplineCurve::new(curve).unwrap();
        let arc = Path::Spline(Arc::new(curve));
        let chord = Path::Line { o, d: x };
        let bound = follow(&arc, (0.0, 1.0), track(&chord), 0.0, within).unwrap();
        let near = -1e-14..=1.1e-9 + 0.02 * h;
        assert!(near.contains(&(bound - 2.0 * h)), "{bound:e}");
        let on = Track {
            arc: &arc,
            domain: Some((0.0, 1.0)),
        };
        let back = follow(&chord, (0.0, 2.0), on, 0.0, within).unwrap();
        assert!(near.contains(&(back - 2.0 * h)), "{back:e}");
    }
}

/// A turned spline is a description of the same edge: used by the damage.
#[test]
fn turned_splines_keep_their_points() {
    let Solid { brep, .. } = fixture(4, &frames()[1]);
    let mut splines = brep.splines.clone();
    for face in explode(&brep).unwrap() {
        for u in face.loops.into_iter().flatten() {
            let mut turned = u.clone();
            backwards(&mut turned, &mut splines);
            let (SewEdge::Arc { curve, range, ends }, SewEdge::Arc { ends: before, .. }) =
                (&turned.edge, &u.edge)
            else {
                continue;
            };
            assert_eq!([ends[1], ends[0]], *before);
            let at = curve::Curves(&splines).eval(curve, range.0);
            assert!(at.dist(ends[0]) < 1e-12);
        }
    }
}
