//! Profiles with splines and ellipses against independent quadrature.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::entity::Sense;

use super::curved_solids::{
    COUNT, Mass, Solid, blob, de_boor, extruded, fixture, frames, line, p, vase,
};
use super::{
    BuildError, CurveProfile, CurveSegment, Profile, ProfileSegment, RevolveAxis, RevolveSweep,
    extrude_curves, extrude_profile, revolve_curves, revolve_profile,
};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, EdgeUse, FaceIx, VertexIx};
use crate::check::{BrepCheckError, check_brep};
use crate::freeform::SplineCurve;
use crate::measure::freeform::enclosed;
use crate::measure::mass_properties;
use crate::normalize::normalize;
use crate::transform::{Transform, transform};

const AXIS: RevolveAxis = RevolveAxis {
    origin: Point2::new(0.0, 0.0),
    direction: Point2::new(0.0, 1.0),
};

#[track_caller]
fn valid(name: &str, brep: &Brep) {
    let tolerances = Tolerances::default();
    assert_eq!(check_brep(brep, tolerances), Ok(()), "{name}");
    assert_eq!(
        crate::check::check_orientation(brep, tolerances),
        Ok(()),
        "{name}"
    );
}

#[track_caller]
fn measures(name: &str, brep: &Brep, mass: Mass) {
    let m = mass_properties(brep).unwrap();
    let off = [
        (m.volume - mass.volume) / mass.volume,
        (m.area - mass.area) / mass.area,
        (m.centroid - mass.centroid).norm(),
    ];
    assert!(off.iter().all(|x| x.abs() < 1e-9), "{name}: {off:?}");
}

fn each(index: usize) {
    for frame in &frames() {
        let Solid { name, brep, mass } = fixture(index, frame);
        valid(name, &brep);
        measures(name, &brep, mass);
        let normal = normalize(&brep, Tolerances::default()).unwrap();
        valid(name, &normal);
        measures(name, &normal, mass);
        assert_eq!(normal.faces.len(), brep.faces.len(), "{name}");
    }
}

macro_rules! fixtures {
    ($($name:ident $index:expr;)*) => {$(
        #[test]
        fn $name() {
            each($index);
        }
    )*};
}

fixtures! {
    a_drilled_closed_spline_extrudes 0;
    an_ellipse_extrudes 1;
    an_elliptic_arc_and_its_chord_extrude 2;
    a_vase_turns_whole 3;
    a_vase_turns_backwards_in_part 4;
    a_dome_closes_in_a_pole 5;
    a_slice_of_a_dome_ends_at_the_pole 6;
    a_hollow_spline_ring_turns_whole 7;
}

#[test]
fn certified_measures_enclose_the_quadrature_of_an_extrusion() {
    within_bounds(0);
}

#[test]
fn certified_measures_enclose_the_quadrature_of_a_dome() {
    within_bounds(5);
}

/// The certified bounds hold the independent values, whose own error is
/// below `1e-11` of their size.
fn within_bounds(index: usize) {
    let frame = frames()[1];
    let Solid { name, brep, mass } = fixture(index, &frame);
    let bounds = enclosed(&brep).unwrap();
    let centroid = mass.centroid.to_array();
    let pairs = [(bounds.volume, mass.volume), (bounds.area, mass.area)]
        .into_iter()
        .chain((0..3).map(|k| (bounds.centroid[k], centroid[k])));
    for (bound, exact) in pairs {
        let wide = bound.inflate(1e-11 * exact.abs().max(1.0));
        assert!(
            wide.lo() <= exact && exact <= wide.hi(),
            "{name}: {bound:?} {exact}"
        );
        assert!(bound.width() < 1e-6, "{name}: {bound:?}");
    }
}

/// Half an ellipse about its major axis: a prolate spheroid with one face.
#[test]
fn a_spheroid_has_its_closed_form_measures() {
    let half = CurveProfile {
        outer: vec![
            CurveSegment::EllipticArc {
                to: p(0.0, 2.0),
                center: p(0.0, 0.0),
                major: p(0.0, 2.0),
                ratio: 0.5,
                ccw: true,
            },
            CurveSegment::Line { to: p(0.0, -2.0) },
        ],
        holes: Vec::new(),
    };
    let frame = frames()[1];
    let made = revolve_curves(&frame, &half, AXIS, RevolveSweep::Full).unwrap();
    assert_eq!((made.brep.faces.len(), made.brep.edges.len()), (1, 0));
    let e = 0.75_f64.sqrt();
    let mass = Mass {
        volume: 8.0 * PI / 3.0,
        area: 2.0 * PI * (1.0 + 2.0 / e * kcore::math::atan2(e, 0.5)),
        centroid: frame.origin(),
    };
    valid("spheroid", &made.brep);
    measures("spheroid", &made.brep, mass);
}

/// Lines and arcs give the solids of the older generators.
#[test]
fn lines_and_arcs_agree_with_the_analytic_generators() {
    let profile = Profile {
        outer: vec![
            ProfileSegment::Line { to: p(4.0, 0.0) },
            ProfileSegment::Line { to: p(4.0, 2.0) },
            ProfileSegment::Arc {
                to: p(3.0, 3.0),
                center: p(3.0, 2.0),
                ccw: true,
            },
            ProfileSegment::Line { to: p(2.0, 2.5) },
            ProfileSegment::Line { to: p(1.0, 2.5) },
            ProfileSegment::Line { to: p(1.0, 0.0) },
        ],
        holes: vec![vec![ProfileSegment::Circle {
            center: p(2.5, 1.2),
            radius: 0.5,
        }]],
    };
    let curves = CurveProfile::from(&profile);
    let same = |name: &str, old: &Brep, new: &Brep| {
        valid(name, new);
        let m = mass_properties(old).unwrap();
        let mass = Mass {
            volume: m.volume,
            area: m.area,
            centroid: m.centroid,
        };
        measures(name, new, mass);
        let classes = |b: &Brep| {
            let mut kinds: Vec<_> = b.surfaces.iter().map(core::mem::discriminant).collect();
            let of = |s: &BrepSurface| {
                kinds
                    .iter()
                    .filter(|k| **k == core::mem::discriminant(s))
                    .count()
            };
            let counts: Vec<usize> = old.surfaces.iter().map(of).collect();
            kinds.clear();
            counts
        };
        assert_eq!(classes(old), classes(new), "{name}");
        assert_eq!(old.edges.len(), new.edges.len(), "{name}");
        assert_eq!(old.vertices.len(), new.vertices.len(), "{name}");
        assert!(!new.has_splines(), "{name}");
    };
    for frame in &frames() {
        let old = extrude_profile(frame, &profile, 1.5).unwrap();
        let new = extrude_curves(frame, &curves, 1.5).unwrap();
        same("extruded", &old, &new.brep);
        for direction in [p(0.0, 1.0), p(0.0, -2.0)] {
            for sweep in [
                RevolveSweep::Full,
                RevolveSweep::Angle(1.0),
                RevolveSweep::Angle(-4.0),
            ] {
                for x in [0.0, 1.0, 5.0] {
                    let axis = RevolveAxis {
                        origin: p(x, 0.0),
                        direction,
                    };
                    let old = revolve_profile(frame, &profile, axis, sweep).unwrap();
                    let new = revolve_curves(frame, &curves, axis, sweep).unwrap();
                    same("revolved", &old, &new.brep);
                }
            }
        }
    }
}

/// Interpolating segments pass through their points; the measures are those
/// of the stored control points under an independent evaluator.
#[test]
fn interpolating_splines_pass_through_their_points() {
    let ring = vec![
        p(2.0, 0.0),
        p(1.0, 1.5),
        p(-1.0, 1.0),
        p(-2.0, -0.5),
        p(0.5, -1.4),
    ];
    let top = vec![p(2.0, 3.0), p(1.0, 3.4), p(-0.5, 2.6), p(-2.0, 3.0)];
    let closed = vec![CurveSegment::ClosedThrough {
        points: ring.clone(),
    }];
    let open = vec![
        CurveSegment::Line { to: p(2.0, 3.0) },
        CurveSegment::Through {
            points: top[1..].to_vec(),
            degree: 3,
        },
        CurveSegment::Line { to: p(0.0, 0.0) },
    ];
    for (outer, points) in [(closed, ring), (open, top)] {
        let profile = CurveProfile {
            outer,
            holes: Vec::new(),
        };
        let brep = extrude_curves(&Frame::world(), &profile, 1.0).unwrap().brep;
        valid("interpolated", &brep);
        let spline = &brep.splines.curves[0];
        for q in points {
            let feet = crate::freeform::invert::on_curve(spline, Point3::new(q.x, q.y, 0.0), 1e-9);
            assert_eq!(feet.unwrap().len(), 1, "{q:?}");
        }
        let n = spline.nurbs();
        let flat = n.points().iter().map(|q| p(q.x, q.y)).collect();
        let path = de_boor(n.degree(), n.knots().as_slice().to_vec(), flat, None);
        let mut paths = vec![path];
        if spline.period().is_none() {
            paths.push(line(p(-2.0, 3.0), p(0.0, 0.0)));
            paths.push(line(p(0.0, 0.0), p(2.0, 3.0)));
        } else {
            // Curvature is continuous across every point.
            let (lo, hi) = spline.domain();
            for &t in n.knots().as_slice() {
                let e = 1e-7 * (hi - lo);
                let second = |t: f64| {
                    let turns = ((t - lo) / (hi - lo)).floor();
                    spline.eval_derivs(t - turns * (hi - lo), 2).d[2]
                };
                assert!((second(t + e) - second(t - e)).norm() < 1e-5);
            }
        }
        let mass = extruded("", &Frame::world(), &profile, &[paths], 1.0).mass;
        measures("interpolated", &brep, mass);
    }
}

#[test]
fn similarities_map_spline_solids() {
    let frame = frames()[1];
    let o = Point3::new(0.5, 1.0, -1.0);
    let n = Vec3::new(1.0, 2.0, -0.5);
    let maps = [
        Transform::rotation(o, n, 0.8).unwrap(),
        Transform::reflection(o, n).unwrap(),
        Transform::scaling(o, 2.5).unwrap(),
    ];
    for index in [4, 6] {
        let Solid { name, brep, mass } = fixture(index, &frame);
        for map in &maps {
            let s = map.scale();
            let image = transform(&brep, map).unwrap();
            valid(name, &image);
            let expected = Mass {
                volume: mass.volume * s * s * s,
                area: mass.area * s * s,
                centroid: map.point(mass.centroid),
            };
            measures(name, &image, expected);
            let normal = normalize(&image, Tolerances::default()).unwrap();
            measures(name, &normal, expected);
        }
    }
}

/// The integrals are taken about a point near the form: a form far from the
/// origin keeps the digits of its measures, second moments included.
#[test]
fn a_spline_solid_far_from_the_origin_keeps_its_measures() {
    let Solid { name, brep, mass } = fixture(4, &frames()[1]);
    let near = mass_properties(&brep).unwrap();
    let shift = Vec3::new(6.0e3, -8.0e3, 2.0e3);
    let far = transform(&brep, &Transform::translation(shift).unwrap()).unwrap();
    valid(name, &far);
    let moved = Mass {
        centroid: mass.centroid + shift,
        ..mass
    };
    measures(name, &far, moved);
    let far = mass_properties(&far).unwrap();
    let size = near.principal.moments[2];
    for i in 0..3 {
        for j in 0..3 {
            let gap = (far.inertia_centroid[i][j] - near.inertia_centroid[i][j]).abs();
            assert!(gap < 1e-9 * size, "{i}{j}: {}", gap / size);
        }
    }
}

/// Split a bounded or ring spline edge at the given parameters.
fn split(brep: &mut Brep, edge: usize, cuts: &[f64]) {
    let record = brep.edges[edge].clone();
    let mut points: Vec<_> = cuts
        .iter()
        .map(|&t| {
            let point = brep.curve_point(record.curve, t);
            let source = None;
            brep.vertices
                .push(crate::brep::BrepVertex { point, source });
            (t, VertexIx(brep.vertices.len() - 1))
        })
        .collect();
    match record.span {
        EdgeSpan::Bounded { range, vertices } => {
            points.insert(0, (range.0, vertices[0]));
            points.push((range.1, vertices[1]));
        }
        EdgeSpan::Ring => {
            let period = brep.curves[record.curve.0].period().unwrap();
            points.push((points[0].0 + period, points[0].1));
        }
    }
    let mut parts = Vec::new();
    for pair in points.windows(2) {
        let mut part = record.clone();
        part.span = EdgeSpan::Bounded {
            range: (pair[0].0, pair[1].0),
            vertices: [pair[0].1, pair[1].1],
        };
        if parts.is_empty() {
            brep.edges[edge] = part;
            parts.push(EdgeIx(edge));
        } else {
            brep.edges.push(part);
            parts.push(EdgeIx(brep.edges.len() - 1));
        }
    }
    for l in brep.faces.iter_mut().flat_map(|f| &mut f.loops) {
        let Some(at) = l.uses.iter().position(|u| u.edge.0 == edge) else {
            continue;
        };
        let sense = l.uses[at].sense;
        let mut uses: Vec<_> = parts.iter().map(|&edge| EdgeUse { edge, sense }).collect();
        if sense == Sense::Reversed {
            uses.reverse();
        }
        l.uses.splice(at..=at, uses);
    }
}

#[test]
fn normalize_rejoins_split_spline_edges() {
    for index in [0, 4] {
        let Solid { name, brep, mass } = fixture(index, &frames()[1]);
        let on_spline =
            |b: &Brep, e: usize| matches!(b.curves[b.edges[e].curve.0], BrepCurve::Spline(_));
        let count = brep.edges.len();
        let mut cut = brep.clone();
        for e in (0..count).filter(|&e| on_spline(&brep, e)) {
            split(&mut cut, e, &[0.31, 0.6]);
        }
        assert!(cut.edges.len() > count);
        valid(name, &cut);
        let joined = normalize(&cut, Tolerances::default()).unwrap();
        valid(name, &joined);
        measures(name, &joined, mass);
        assert_eq!(joined.edges.len(), count, "{name}");
        assert_eq!(joined.vertices.len(), brep.vertices.len(), "{name}");
    }
}

#[test]
fn damaged_forms_are_refused_by_the_checks() {
    let tolerances = Tolerances::default();
    let whole = fixture(4, &frames()[1]).brep;
    let spline = whole
        .edges
        .iter()
        .position(|e| matches!(whole.curves[e.curve.0], BrepCurve::Spline(_)))
        .unwrap();
    // A bump of the edge's middle by two micrometres.
    let mut bumped = whole.clone();
    let index = 0;
    let n = bumped.splines.curves[index].nurbs();
    let mut points = n.points().to_vec();
    points[2] += Vec3::new(2e-6, 0.0, 0.0);
    let knots = n.knots().as_slice().to_vec();
    let moved = kgeom::nurbs::NurbsCurve::new(n.degree(), knots, points, None).unwrap();
    bumped.splines.curves[index] = std::sync::Arc::new(SplineCurve::new(moved).unwrap());
    assert!(matches!(
        check_brep(&bumped, tolerances),
        Err(BrepCheckError::EdgeOffSurface { .. })
    ));
    let mut dangling = whole.clone();
    dangling.splines.surfaces.clear();
    assert!(matches!(
        check_brep(&dangling, tolerances),
        Err(BrepCheckError::InvalidSurface(_))
    ));
    let mut dangling = whole.clone();
    dangling.splines.curves.clear();
    assert!(matches!(
        check_brep(&dangling, tolerances),
        Err(BrepCheckError::InvalidCurve(_))
    ));
    let mut long = whole.clone();
    if let EdgeSpan::Bounded { range, .. } = &mut long.edges[spline].span {
        range.1 += 1e-3;
    }
    assert_eq!(
        check_brep(&long, tolerances),
        Err(BrepCheckError::RangeOutsideCarrier(EdgeIx(spline)))
    );
    for face in 0..whole.faces.len() {
        let mut turned = whole.clone();
        turned.faces[face].sense = turned.faces[face].sense.flipped();
        assert!(
            crate::check::check_orientation(&turned, tolerances).is_err(),
            "{face}"
        );
    }
    // The mirror image of the uses alone is inside out.
    let mut inside_out = whole;
    for face in &mut inside_out.faces {
        face.sense = face.sense.flipped();
        for l in &mut face.loops {
            l.uses.reverse();
            for u in &mut l.uses {
                u.sense = u.sense.flipped();
            }
        }
    }
    assert!(crate::check::check_orientation(&inside_out, tolerances).is_err());
}

/// Operations that cannot carry splines yet say so.
#[test]
fn consumers_without_spline_support_refuse() {
    use crate::boolean::{BoolOp, BooleanError, boolean};
    let Solid { brep, .. } = fixture(3, &Frame::world());
    let block = super::block(&Frame::world(), [1.0; 3]).unwrap();
    for (a, b) in [(&brep, &block), (&block, &brep)] {
        assert!(matches!(
            boolean(a, b, BoolOp::Unite),
            Err(BooleanError::InvalidOperand { .. })
        ));
    }
    let options = crate::tess::TessOptions {
        chord_tol: 0.1,
        angle_tol: None,
        max_edge_len: None,
        max_triangles: 1000,
    };
    assert!(crate::tess::tessellate(&brep, &options).is_err());
    assert!(crate::offset::offset_faces(&brep, &[(FaceIx(0), 0.1)]).is_err());
    assert!(crate::resurface::resurface(&brep, &[]).is_err());
    let chamfer = crate::blend::EdgeBlend::Chamfer { distance: 0.1 };
    assert!(crate::blend::blend_edges(&brep, &[EdgeIx(0)], chamfer).is_err());
    for index in 0..COUNT {
        use crate::query::{Inquiry, QueryError, bounds, section};
        let Solid { name, brep, .. } = fixture(index, &Frame::world());
        for refused in [
            bounds(&brep).map(|_| ()),
            section(&brep, &frames()[1]).map(|_| ()),
            Inquiry::new(&brep).map(|_| ()),
        ] {
            assert!(
                matches!(refused, Err(QueryError::SplineCarrier { .. })),
                "{name}: {refused:?}"
            );
        }
    }
    let mut store = ktopo::store::Store::new();
    let mut transaction = store.transaction().unwrap();
    assert!(matches!(
        crate::materialize::materialize(&mut transaction, &brep, Tolerances::default()),
        Err(crate::materialize::MaterializeError::CarrierClass { .. })
    ));
    assert!(matches!(
        crate::embed::check_embedding(&brep, Tolerances::default()),
        Err(crate::embed::EmbedError::Indeterminate(i))
            if i.kind == crate::embed::GapKind::SplineCarrier
    ));
}

#[test]
fn profiles_outside_the_class_are_refused() {
    let world = Frame::world();
    let extrude = |outer: Vec<CurveSegment>, holes: Vec<Vec<CurveSegment>>| {
        extrude_curves(&world, &CurveProfile { outer, holes }, 1.0).map(|_| ())
    };
    let bezier = |points: &[Point2]| CurveSegment::Control {
        degree: points.len(),
        knots: [vec![0.0; points.len() + 1], vec![1.0; points.len() + 1]].concat(),
        points: points.to_vec(),
        weights: None,
    };
    let base = CurveSegment::Line { to: p(0.0, 0.0) };
    // A loop in the spline.
    let knot = bezier(&[p(6.0, 4.0), p(-5.0, 4.0), p(1.0, 0.0)]);
    assert!(matches!(
        extrude(vec![knot, base.clone()], vec![]),
        Err(BuildError::SelfIntersection { .. })
    ));
    // The chord crosses an S.
    let s = bezier(&[p(0.5, 4.0), p(0.5, -4.0), p(1.0, 0.0)]);
    assert!(matches!(
        extrude(vec![s, base.clone()], vec![]),
        Err(BuildError::SelfIntersection { .. })
    ));
    // The spline comes back along the chord: a cusp.
    let cusp = bezier(&[p(1.0, 1.0), p(0.5, 0.0), p(1.0, 0.0)]);
    assert!(extrude(vec![cusp, base.clone()], vec![]).is_err());
    // A closed spline with a corner at its seam.
    let corner = CurveSegment::ClosedControl {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        points: vec![p(0.0, 0.0), p(2.0, 0.0), p(0.0, 2.0), p(0.0, 0.0)],
        weights: None,
    };
    assert!(matches!(
        extrude(vec![corner], vec![]),
        Err(BuildError::OpenSpline { .. })
    ));
    let (outer, _) = blob();
    let ellipse = |x: f64| CurveSegment::Ellipse {
        center: p(x, 0.0),
        major: p(0.0, 0.5),
        ratio: 0.5,
    };
    assert!(matches!(
        extrude(vec![outer.clone()], vec![vec![ellipse(2.9)]]),
        Err(BuildError::LoopsIntersect { .. })
    ));
    assert_eq!(
        extrude(vec![outer.clone()], vec![vec![ellipse(9.0)]]),
        Err(BuildError::HoleOutsideOuter { hole: 0 })
    );
    assert!(matches!(
        extrude(vec![outer.clone(), base.clone()], vec![]),
        Err(BuildError::CircleNotAlone { .. })
    ));
    let bad = CurveSegment::ClosedThrough {
        points: vec![p(0.0, 0.0), p(f64::NAN, 1.0), p(1.0, 1.0)],
    };
    assert!(matches!(
        extrude(vec![bad], vec![]),
        Err(BuildError::Spline { .. })
    ));
    let revolve = |outer: Vec<CurveSegment>| {
        let holes = Vec::new();
        revolve_curves(
            &world,
            &CurveProfile { outer, holes },
            AXIS,
            RevolveSweep::Full,
        )
        .map(|_| ())
    };
    assert_eq!(revolve(vec![outer]), Err(BuildError::CrossesAxis));
    // Obliquely into the axis: no normal at the tip.
    let tip = |last: Point2| {
        vec![
            CurveSegment::Line { to: p(2.0, 0.0) },
            bezier(&[p(2.0, 1.0), last, p(0.0, 3.0)]),
            base.clone(),
        ]
    };
    assert!(matches!(
        revolve(tip(p(1.0, 2.0))),
        Err(BuildError::Spline { segment: 1, .. })
    ));
    assert_eq!(revolve(tip(p(1.0, 3.0))), Ok(()));
    let (profile, _) = vase();
    let far = RevolveAxis {
        origin: p(1.0, 0.0),
        direction: p(0.0, 1.0),
    };
    assert_eq!(
        revolve_curves(&world, &profile, far, RevolveSweep::Full).map(|_| ()),
        Err(BuildError::CrossesAxis)
    );
}

/// OpenCascade's own prisms and revolutions of the same profiles
/// (`scripts/oracle/occt/curved_solids.py`): volume, area, centroid in the world placement.
#[test]
fn opencascade_agrees() {
    const REFERENCE: [(&str, [f64; 5]); COUNT] = [
        (
            "drilled blob",
            [
                24.5442443256,
                67.6522197917,
                0.0986202384,
                0.0776473809,
                0.75,
            ],
        ),
        (
            "elliptic cylinder",
            [22.6194671058, 50.2352022206, 1.0, 2.0, 1.0],
        ),
        (
            "half elliptic cylinder",
            [2.19911485751, 12.4741421844, 0.0, 0.4244131816, 0.35],
        ),
        (
            "vase",
            [82.030189766, 102.636326381, 0.0000013666, 2.2630340208, 0.0],
        ),
        (
            "vase slice",
            [
                26.111020369,
                56.4581573687,
                0.7174748494,
                2.2630340208,
                1.1174008727,
            ],
        ),
        (
            "dome",
            [25.127931599, 46.1119366767, 0.0000011310, 0.9586624383, 0.0],
        ),
        (
            "dome slice",
            [
                4.79908142857,
                17.4007311892,
                1.0011473199,
                0.9586624383,
                -0.6849217321,
            ],
        ),
        (
            "hollow ring",
            [
                555.737895401,
                632.819154759,
                0.0000064089,
                0.0977684564,
                0.0,
            ],
        ),
    ];
    for (index, (name, [volume, area, x, y, z])) in REFERENCE.into_iter().enumerate() {
        let solid = fixture(index, &Frame::world());
        assert_eq!(solid.name, name);
        let m = mass_properties(&solid.brep).unwrap();
        assert!(
            (m.volume / volume - 1.0).abs() < 1e-9,
            "{name} {}",
            m.volume
        );
        assert!((m.area / area - 1.0).abs() < 1e-9, "{name} {}", m.area);
        let off = (m.centroid - Point3::new(x, y, z)).norm();
        assert!(off < 1e-5, "{name} {off:e}");
    }
}
