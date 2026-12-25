//! Solids with intersection-curve edges through the passive consumers:
//! checked, measured, moved and normalized, against the oracles of
//! [`super::solids`] and OpenCascade.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use super::solids::{Mass, all, placements};
use super::tests::support::{Lcg, Rigid, cyl, fr, plane, sphere, torus};
use super::{Component, Domain, SsiCurve, components};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepVertex, CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, VertexIx,
};
use crate::check::{BrepCheckError, check_brep, check_orientation};
use crate::measure::mass_properties;
use crate::normalize::{NormalizeError, normalize};
use crate::transform::{Transform, transform};

fn check(brep: &Brep) -> Result<(), BrepCheckError> {
    check_brep(brep, Tolerances::default())?;
    check_orientation(brep, Tolerances::default())
}

/// Relative errors of the kernel's measures: volume, area, centroid (over
/// the cube root of the volume), central inertia.
fn errors(brep: &Brep, mass: &Mass) -> [f64; 4] {
    let got = mass_properties(brep).unwrap();
    let size = mass.volume.cbrt();
    let trace: f64 = (0..3).map(|i| mass.central[i][i]).sum();
    let mut inertia = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let diagonal = if i == j { trace } else { 0.0 };
            let expected = diagonal - mass.central[i][j];
            inertia = inertia.max((got.inertia_centroid[i][j] - expected).abs());
        }
    }
    [
        (got.volume / mass.volume - 1.0).abs(),
        (got.area / mass.area - 1.0).abs(),
        (got.centroid - mass.centroid).norm() / size,
        inertia / trace,
    ]
}

/// Every fixture passes both gates and measures as its oracle says.
#[test]
fn fixtures_are_valid_and_measure_as_their_oracles() {
    let mut worst = [0.0_f64; 4];
    for (index, place) in placements().iter().enumerate() {
        for solid in all(place) {
            let name = solid.name;
            check(&solid.brep).unwrap_or_else(|e| panic!("{name}, frame {index}: {e:?}"));
            let found = errors(&solid.brep, &solid.mass);
            println!("{name}, frame {index}: {found:?}");
            for (w, e) in worst.iter_mut().zip(found) {
                *w = w.max(e);
            }
        }
    }
    println!("worst volume, area, centroid, inertia: {worst:?}");
    assert!(worst.iter().all(|&e| e < 1e-11), "{worst:?}");
}

/// Volume, area and centroid of the world-placed fixtures by OpenCascade
/// (`scripts/oracle/occt/section_solids.py`: `BRepAlgoAPI_Cut`, then
/// `BRepGProp` at tolerance `1e-10`). Its section edges are B-spline
/// approximations, which limits the agreement.
const OCCT: [(&str, f64, f64, [f64; 3]); 13] = [
    ("cross hole, centred", 11.046330631, 35.660579881, [0.0; 3]),
    (
        "cross hole, off axis",
        11.650182835,
        34.749642477,
        [0.0, -0.026158795, 0.0],
    ),
    (
        "cross hole, oblique and off axis",
        11.745602972,
        35.071255569,
        [0.0, 0.020215535, 0.0],
    ),
    (
        "side groove",
        11.747191623,
        32.240331864,
        [0.0, -0.044273965, 0.0],
    ),
    (
        "cone cut parallel to its axis",
        10.827385102,
        30.124282946,
        [-0.366341039, 0.0, 0.816820956],
    ),
    (
        "cone cut parallel to its axis below the top",
        13.866951226,
        34.715467884,
        [-0.086135897, 0.0, 0.808340120],
    ),
    (
        "cone cut at a slant (hyperbola)",
        11.586330648,
        31.625850300,
        [-0.295475911, 0.0, 0.790751335],
    ),
    (
        "cone cut leaning outward (hyperbola)",
        11.013031006,
        30.258609396,
        [-0.348073563, 0.0, 0.840223104],
    ),
    (
        "cone cut parallel to a ruling (parabola)",
        11.217531303,
        31.778456444,
        [-0.312002191, 0.0, 0.741165965],
    ),
    (
        "drilled ball",
        12.838987911,
        33.405334654,
        [-0.069060237, 0.0, 0.0],
    ),
    (
        "notched ball",
        12.537409148,
        29.259509577,
        [-0.128692617, 0.0, 0.0],
    ),
    (
        "sliced torus",
        8.408744180,
        39.392327485,
        [0.701741443, 0.0, -0.141451592],
    ),
    (
        "parted torus",
        8.047979866,
        29.223449719,
        [-1.124410315, 0.0, -0.006612495],
    ),
];

#[test]
fn fixtures_agree_with_opencascade() {
    let mut worst = [0.0_f64; 3];
    for (solid, (name, volume, area, centroid)) in all(&Frame::world()).iter().zip(OCCT) {
        assert_eq!(solid.name, name);
        let got = mass_properties(&solid.brep).unwrap();
        let c = Vec3::new(centroid[0], centroid[1], centroid[2]);
        let found = [
            (got.volume / volume - 1.0).abs(),
            (got.area / area - 1.0).abs(),
            (got.centroid - c).norm(),
        ];
        println!("{name}: {found:?}");
        for (w, e) in worst.iter_mut().zip(found) {
            *w = w.max(e);
        }
    }
    println!("worst volume, area, centroid: {worst:?}");
    assert!(worst.iter().all(|&e| e < 1e-6), "{worst:?}");
}

/// The curve of an intersection edge.
fn section(brep: &Brep, edge: usize) -> Option<SsiCurve> {
    match brep.curves[brep.edges[edge].curve.0] {
        BrepCurve::Intersection(c) => Some(c),
        _ => None,
    }
}

fn section_edges(brep: &Brep) -> Vec<usize> {
    (0..brep.edges.len())
        .filter(|&e| section(brep, e).is_some())
        .collect()
}

/// `brep` with an edge cut at ascending parameters: a ring into as many arcs
/// (the last across the period), a bounded edge into one more.
fn split(brep: &Brep, edge: usize, at: &[f64]) -> Brep {
    let mut out = brep.clone();
    let curve = brep.curves[brep.edges[edge].curve.0];
    let new_vertex = |out: &mut Brep, t: f64| {
        out.vertices.push(BrepVertex {
            point: curve.eval(t),
            source: None,
        });
        VertexIx(out.vertices.len() - 1)
    };
    let mut stops: Vec<(f64, VertexIx)> = Vec::new();
    match brep.edges[edge].span {
        EdgeSpan::Ring => {
            for &t in at {
                stops.push((t, new_vertex(&mut out, t)));
            }
            stops.push((at[0] + curve.period().unwrap(), stops[0].1));
        }
        EdgeSpan::Bounded { range, vertices } => {
            stops.push((range.0, vertices[0]));
            for &t in at {
                stops.push((t, new_vertex(&mut out, t)));
            }
            stops.push((range.1, vertices[1]));
        }
    }
    let mut pieces = Vec::new();
    for pair in stops.windows(2) {
        let mut piece = brep.edges[edge].clone();
        piece.span = EdgeSpan::Bounded {
            range: (pair[0].0, pair[1].0),
            vertices: [pair[0].1, pair[1].1],
        };
        if pieces.is_empty() {
            out.edges[edge] = piece;
            pieces.push(EdgeIx(edge));
        } else {
            out.edges.push(piece);
            pieces.push(EdgeIx(out.edges.len() - 1));
        }
    }
    for lp in out.faces.iter_mut().flat_map(|f| f.loops.iter_mut()) {
        lp.uses = lp
            .uses
            .iter()
            .flat_map(|u| {
                let mut parts: Vec<EdgeUse> = if u.edge == EdgeIx(edge) {
                    pieces
                        .iter()
                        .map(|&edge| EdgeUse {
                            edge,
                            sense: u.sense,
                        })
                        .collect()
                } else {
                    vec![*u]
                };
                if u.sense == Sense::Reversed {
                    parts.reverse();
                }
                parts
            })
            .collect();
    }
    out
}

/// Interior cut parameters of an edge at the given fractions of its span.
fn fractions(brep: &Brep, edge: usize, at: &[f64]) -> Vec<f64> {
    let (lo, hi) = match brep.edges[edge].span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (0.0, section(brep, edge).unwrap().period().unwrap()),
    };
    at.iter().map(|f| lo + f * (hi - lo)).collect()
}

/// Every intersection edge of a form cut in three.
fn shattered(brep: &Brep) -> Brep {
    let mut out = brep.clone();
    for edge in section_edges(brep) {
        let at = fractions(brep, edge, &[0.15, 0.4, 0.85]);
        out = split(&out, edge, &at);
    }
    out
}

/// The moves of the transform tests, with the scale and orientation of each.
fn moves() -> [(&'static str, Transform, f64); 5] {
    let p = Point3::new(0.3, -0.8, 1.1);
    let turn = Transform::rotation(p, Vec3::new(0.2, 0.5, -0.7), 1.234).unwrap();
    let shift = Transform::translation(Vec3::new(1.5, -2.25, 0.75)).unwrap();
    let mirror = Transform::reflection(p, Vec3::new(0.48, 0.6, 0.64)).unwrap();
    let grow = Transform::scaling(p, 2.5).unwrap();
    let shrink = Transform::scaling(p, 0.3).unwrap();
    [
        ("rigid", turn.then(&shift).unwrap(), 1.0),
        ("mirror", mirror, 1.0),
        ("grow", grow, 2.5),
        ("shrink and mirror", shrink.then(&mirror).unwrap(), 0.3),
        ("mirror and turn", mirror.then(&turn).unwrap(), 1.0),
    ]
}

/// The oracle carried through a similarity of the given scale.
fn moved(mass: &Mass, map: &Transform, scale: f64) -> Mass {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .map(|axis| (map.point(axis) - map.point(Vec3::new(0.0, 0.0, 0.0))).to_array());
    let mut central = [[0.0; 3]; 3];
    for (i, row) in central.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            for a in 0..3 {
                for b in 0..3 {
                    *value += axes[a][i] * mass.central[a][b] * axes[b][j] * scale.powi(3);
                }
            }
        }
    }
    Mass {
        volume: mass.volume * scale.powi(3),
        area: mass.area * scale.powi(2),
        centroid: map.point(mass.centroid),
        central,
    }
}

/// Moved copies, with whole and with cut edges, stay valid and measure as
/// the moved oracle; every image curve is the image pointwise.
#[test]
fn moved_solids_measure_as_their_moved_oracles() {
    let place = placements()[1];
    let mut worst = [0.0_f64; 4];
    for (row, solid) in all(&place).iter().enumerate() {
        let cut = shattered(&solid.brep);
        for (column, (what, map, scale)) in moves().iter().enumerate() {
            let name = format!("{} {what}", solid.name);
            let brep = if (row + column) % 2 == 0 {
                &solid.brep
            } else {
                &cut
            };
            let image = transform(brep, map).unwrap();
            check(&image).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let sign = if what.contains("mirror") { -1.0 } else { 1.0 };
            for edge in section_edges(brep) {
                let (a, b) = (section(brep, edge).unwrap(), section(&image, edge).unwrap());
                let (lo, hi) = match a.domain() {
                    Domain::Periodic { period } => (0.0, period),
                    Domain::Open { lo, hi } => (lo, hi),
                };
                for k in 1..12 {
                    let t = lo + (hi - lo) * f64::from(k) / 12.0;
                    let p = a.eval(t);
                    let gap = (map.point(p) - b.eval(sign * t)).norm();
                    assert!(
                        gap < 1e-12 * (1.0 + p.norm()) * scale.max(1.0),
                        "{name} {gap}"
                    );
                }
            }
            for (w, e) in worst
                .iter_mut()
                .zip(errors(&image, &moved(&solid.mass, map, *scale)))
            {
                *w = w.max(e);
            }
        }
    }
    println!("worst volume, area, centroid, inertia: {worst:?}");
    assert!(worst.iter().all(|&e| e < 1e-11), "{worst:?}");
}

fn fixture(name: &str, place: &Frame) -> Brep {
    all(place)
        .into_iter()
        .find(|solid| solid.name == name)
        .unwrap()
        .brep
}

/// A curve with a node: a ball of radius 1.5 touched from inside by a
/// cylinder of radius 0.6 (a figure of eight), and every other branch kind
/// with nodes.
fn curves_with_nodes(m: &Rigid) -> Vec<SsiCurve> {
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let pairs = [
        (
            sphere(m, [0.0; 3], 1.5),
            cyl(m, fr([0.9, 0.0, 0.0], z, x), 0.6),
        ),
        (
            cyl(m, fr([0.0; 3], z, x), 1.0),
            cyl(m, fr([0.0, 0.5, 0.0], x, z), 0.5),
        ),
        (
            torus(m, fr([0.0; 3], z, x), 2.0, 0.6),
            plane(m, fr([1.4, 0.0, 0.0], x, z)),
        ),
    ];
    pairs
        .iter()
        .flat_map(|(a, b)| components(a, b).unwrap().components)
        .filter_map(|c| match c {
            Component::Curve(c) => Some(c),
            _ => None,
        })
        .collect()
}

/// Curves through tangency nodes: images are pointwise images, and a range
/// holding both passes of a node is reported as self-crossing.
#[test]
fn curves_with_nodes_move_exactly_and_report_their_crossings() {
    let m = Lcg(7).rigid();
    let curves = curves_with_nodes(&m);
    assert!(curves.len() >= 3);
    for (index, a) in curves.iter().enumerate() {
        let period = a.period().unwrap();
        // The two passes through one point, by dense sampling.
        let n = 720;
        let step = period / f64::from(n);
        let points: Vec<Vec3> = (0..n).map(|k| a.eval(step * f64::from(k))).collect();
        let mut passes = None;
        let mut least = f64::INFINITY;
        for i in 0..points.len() {
            for j in i + 60..points.len().min(i + points.len() - 60) {
                let d = (points[i] - points[j]).norm();
                if d < least {
                    least = d;
                    passes = Some((step * i as f64, step * j as f64));
                }
            }
        }
        let (s, t) = passes.unwrap();
        let crossing = least < 0.05;
        println!("curve {index}: {:?} passes {s} {t} gap {least}", a.period());
        assert!(crossing, "curve {index}");
        assert!(a.crosses_itself((0.0, period)));
        let pad = 4.0 * step;
        assert!(a.crosses_itself((s - pad, t + pad)));
        assert!(!a.crosses_itself((s + pad, t - pad)), "{index}");
        assert!(!a.crosses_itself((t + pad, s + period - pad)), "{index}");
        assert!(a.crosses_itself((t - pad, s + period + pad)), "{index}");
        for (what, map, scale) in moves() {
            let sign = if what.contains("mirror") { -1.0 } else { 1.0 };
            let ring = Brep {
                curves: vec![BrepCurve::Intersection(*a)],
                edges: vec![BrepEdge {
                    curve: CurveIx(0),
                    span: EdgeSpan::Ring,
                    sources: Vec::new(),
                }],
                ..Brep::default()
            };
            let b = section(&transform(&ring, &map).unwrap(), 0).unwrap();
            for k in 0..24 {
                let t = 0.05 + period * f64::from(k) / 24.0;
                let gap = (map.point(a.eval(t)) - b.eval(sign * t)).norm();
                assert!(
                    gap < 1e-11 * scale.max(1.0),
                    "curve {index} {what} {t}: {gap}"
                );
            }
        }
    }
}

/// The certified bounds against dense sampling: above every sample, and
/// close to the largest.
#[test]
fn metric_bounds_enclose_dense_samples() {
    use super::metric;
    let place = placements()[2];
    for solid in all(&place) {
        for edge in section_edges(&solid.brep) {
            let c = section(&solid.brep, edge).unwrap();
            let prep = c.prepare();
            let range = match solid.brep.edges[edge].span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, c.period().unwrap()),
            };
            let samples: Vec<Vec3> = (0..=400)
                .map(|k| prep.eval(range.0 + (range.1 - range.0) * f64::from(k) / 400.0))
                .collect();
            let name = solid.name;
            // Against its own surfaces, through the general route.
            for own in [c.host(), c.cutter()] {
                let bound = metric::surface_distance(&prep, range, &own).unwrap();
                assert!(bound < 1e-11, "{name}: {bound}");
            }
            // Against displaced spheres and planes.
            for (o, r) in [([0.3, 0.2, 0.1], 0.9), ([2.0, -1.0, 0.5], 3.0)] {
                let ball = sphere(&Rigid::id(), o, r);
                let bound = metric::surface_distance(&prep, range, &ball).unwrap();
                let most = samples
                    .iter()
                    .map(|p| ((*p - Vec3::from_array(o)).norm() - r).abs())
                    .fold(0.0, f64::max);
                assert!(
                    bound >= most && bound < most * 1.6 + 1e-9,
                    "{name}: {bound} {most}"
                );
                let near = samples
                    .iter()
                    .map(|p| (*p - Vec3::from_array(o)).norm())
                    .fold(f64::INFINITY, f64::min);
                let least = metric::least_distance(&prep, range, Vec3::from_array(o)).unwrap();
                assert!(
                    least <= near && least > 0.8 * near,
                    "{name}: {least} {near}"
                );
            }
            let reach = samples.iter().map(|p| p.norm()).fold(0.0, f64::max);
            let extent = metric::extent(&prep, range).unwrap();
            assert!(extent >= reach && extent < 3.0 * reach.max(1.0));
            let chord = samples
                .windows(2)
                .map(|w| (w[1] - w[0]).norm() * 400.0 / (range.1 - range.0))
                .fold(0.0, f64::max);
            let speed = metric::speed(&prep, range).unwrap();
            assert!(
                speed >= chord && speed < 3.0 * chord,
                "{name}: {speed} {chord}"
            );
        }
    }
}

/// A curve lies on both its surfaces to rounding, certified through the
/// general bound, up to and across its tangency nodes.
#[test]
fn curves_through_nodes_lie_on_their_surfaces() {
    for (index, c) in curves_with_nodes(&Lcg(11).rigid()).iter().enumerate() {
        let prep = c.prepare();
        for own in [c.host(), c.cutter()] {
            let whole = (0.0, c.period().unwrap());
            let bound = super::metric::surface_distance(&prep, whole, &own);
            println!("curve {index}: {bound:?}");
            assert!(bound.is_some_and(|b| b < 1e-11), "curve {index}: {bound:?}");
        }
    }
}

/// Edges off their surface by less than, and by more than, tolerance: the
/// bound decides when the face's surface is not one of the curve's own.
#[test]
fn incidence_is_decided_by_distance_when_the_surface_is_not_the_curves_own() {
    let place = placements()[1];
    for (name, shift, accepted) in [
        ("cross hole, off axis", 4e-9, true),
        ("cross hole, off axis", 3e-8, false),
        ("drilled ball", 4e-9, true),
        ("drilled ball", 3e-8, false),
        ("sliced torus", 4e-9, true),
        ("sliced torus", 3e-8, false),
        ("cone cut at a slant (hyperbola)", 4e-9, true),
        ("cone cut at a slant (hyperbola)", 3e-8, false),
    ] {
        let brep = fixture(name, &place);
        let moved = transform(&brep, &Transform::translation(place.x() * shift).unwrap()).unwrap();
        // The unmoved form with every surface nudged.
        let mut nudged = brep.clone();
        nudged.surfaces = moved.surfaces;
        let result = check_brep(&nudged, Tolerances::default());
        if accepted {
            assert_eq!(result, Ok(()), "{name} {shift}");
        } else {
            let refused = matches!(result, Err(BrepCheckError::EdgeOffSurface { .. }));
            assert!(refused, "{name} {shift}: {result:?}");
        }
    }
}

fn set_curve(brep: &mut Brep, edge: usize, curve: SsiCurve) {
    let ix = brep.edges[edge].curve.0;
    brep.curves[ix] = BrepCurve::Intersection(curve);
}

fn set_range(brep: &mut Brep, edge: usize, change: impl Fn((f64, f64)) -> (f64, f64)) {
    let EdgeSpan::Bounded { range, .. } = &mut brep.edges[edge].span else {
        panic!("a ring");
    };
    *range = change(*range);
}

fn flip(brep: &mut Brep, edge: usize, uses: usize) {
    brep.faces
        .iter_mut()
        .flat_map(|f| f.loops.iter_mut())
        .flat_map(|l| l.uses.iter_mut())
        .filter(|u| u.edge == EdgeIx(edge))
        .take(uses)
        .for_each(|u| {
            u.sense = match u.sense {
                Sense::Forward => Sense::Reversed,
                Sense::Reversed => Sense::Forward,
            }
        });
}

/// Every corruption and the error variant that refuses it.
const REFUSALS: [&str; 38] = [
    "hole: ring on the wrong branch: FaceAreaNotPositive",
    "hole: 1 ring uses flipped: EdgeUsesNotOpposed",
    "hole: 2 ring uses flipped: LoopOrientation",
    "hole: arc on the wrong branch: VertexOffCarrier",
    "ball: ring on the wrong branch: FaceAreaNotPositive",
    "ball: 1 ring uses flipped: EdgeUsesNotOpposed",
    "ball: 2 ring uses flipped: FaceNotMeasurable",
    "ball: arc on the wrong branch: VertexOffCarrier",
    "torus: ring on the wrong branch: LoopOrientation",
    "torus: 1 ring uses flipped: EdgeUsesNotOpposed",
    "torus: 2 ring uses flipped: LoopOrientation",
    "torus: arc on the wrong branch: VertexOffCarrier",
    "hole: span shifted: VertexOffCarrier",
    "hole: span short: VertexOffCarrier",
    "hole: span reversed: EdgeRange",
    "hole: span not finite: EdgeRange",
    "hole: 1 arc uses flipped: LoopNotClosed",
    "hole: 2 arc uses flipped: LoopNotClosed",
    "hole: vertex off the curve: VertexOffCarrier",
    "cone: span shifted: VertexOffCarrier",
    "cone: span short: VertexOffCarrier",
    "cone: span reversed: EdgeRange",
    "cone: span not finite: EdgeRange",
    "cone: 1 arc uses flipped: LoopNotClosed",
    "cone: 2 arc uses flipped: LoopNotClosed",
    "cone: vertex off the curve: VertexOffCarrier",
    "torus: span shifted: VertexOffCarrier",
    "torus: span short: VertexOffCarrier",
    "torus: span reversed: EdgeRange",
    "torus: span not finite: EdgeRange",
    "torus: 1 arc uses flipped: LoopNotClosed",
    "torus: 2 arc uses flipped: LoopNotClosed",
    "torus: vertex off the curve: VertexOffCarrier",
    "hole: span over a period: ArcRangeNotBelowFullTurn",
    "hole: complementary arc: LoopOrientation",
    "cone: span outside the open domain: RangeOutsideCarrier",
    "cone: ring on an open curve: RingRequiresClosedCarrier",
    "ball: ring crossing itself: SelfCrossingEdge",
];

#[test]
fn corrupted_solids_are_refused() {
    let place = placements()[1];
    let hole = fixture("cross hole, off axis", &place);
    let cone = fixture("cone cut parallel to its axis", &place);
    let ball = fixture("drilled ball", &place);
    let torus = fixture("sliced torus", &place);
    let cut = |b: &Brep| {
        split(
            b,
            section_edges(b)[0],
            &fractions(b, section_edges(b)[0], &[0.2, 0.7]),
        )
    };
    let edge = |b: &Brep| section_edges(b)[0];
    let mut refusals = Vec::new();
    let mut refused = |what: &str, brep: &Brep| {
        let error = check(brep).expect_err(what);
        let shown = format!("{error:?}");
        let variant = shown.split([' ', '(']).next().unwrap().to_string();
        refusals.push(format!("{what}: {variant}"));
    };
    for (name, base) in [("hole", &hole), ("ball", &ball), ("torus", &torus)] {
        let rings = section_edges(base);
        // One ring on the other's branch.
        let mut bad = base.clone();
        set_curve(&mut bad, rings[0], section(base, rings[1]).unwrap());
        refused(&format!("{name}: ring on the wrong branch"), &bad);
        for uses in [1, 2] {
            let mut bad = base.clone();
            flip(&mut bad, rings[0], uses);
            refused(&format!("{name}: {uses} ring uses flipped"), &bad);
        }
        let mut bad = cut(base);
        set_curve(&mut bad, rings[0], section(base, rings[1]).unwrap());
        refused(&format!("{name}: arc on the wrong branch"), &bad);
    }
    for (name, base) in [
        ("hole", cut(&hole)),
        ("cone", cone.clone()),
        ("torus", cut(&torus)),
    ] {
        let e = edge(&base);
        for (what, change) in [
            ("shifted", (0.01, 0.01)),
            ("short", (0.0, -0.01)),
            ("reversed", (10.0, -10.0)),
            ("not finite", (0.0, f64::NAN)),
        ] {
            let mut bad = base.clone();
            set_range(&mut bad, e, |(a, b)| (a + change.0, b + change.1));
            refused(&format!("{name}: span {what}"), &bad);
        }
        for uses in [1, 2] {
            let mut bad = base.clone();
            flip(&mut bad, e, uses);
            refused(&format!("{name}: {uses} arc uses flipped"), &bad);
        }
        let mut bad = base.clone();
        let EdgeSpan::Bounded { vertices, .. } = bad.edges[e].span else {
            panic!();
        };
        bad.vertices[vertices[1].0].point += place.x() * 1e-6;
        refused(&format!("{name}: vertex off the curve"), &bad);
    }
    // More than a period; the other way around; outside an open domain; a
    // ring on an open curve; a ring through its own crossing.
    let mut bad = cut(&hole);
    let e = edge(&bad);
    let period = section(&bad, e).unwrap().period().unwrap();
    set_range(&mut bad, e, |(a, b)| (a, b + period));
    refused("hole: span over a period", &bad);
    let mut bad = cut(&hole);
    let EdgeSpan::Bounded { range, vertices } = bad.edges[e].span else {
        panic!();
    };
    bad.edges[e].span = EdgeSpan::Bounded {
        range: (range.1, range.0 + period),
        vertices: [vertices[1], vertices[0]],
    };
    flip(&mut bad, e, 2);
    refused("hole: complementary arc", &bad);
    let e = edge(&cone);
    let Domain::Open { hi, .. } = section(&cone, e).unwrap().domain() else {
        panic!();
    };
    let mut bad = cone.clone();
    set_range(&mut bad, e, |(a, _)| (a, hi + 0.1));
    refused("cone: span outside the open domain", &bad);
    let mut bad = cone.clone();
    bad.edges[e].span = EdgeSpan::Ring;
    refused("cone: ring on an open curve", &bad);
    let mut bad = fixture("notched ball", &place);
    let e = edge(&bad);
    set_curve(&mut bad, e, curves_with_nodes(&Rigid::id())[0]);
    refused("ball: ring crossing itself", &bad);
    assert_eq!(refusals, REFUSALS);
}

/// Cut edges merge back: the normalized form has the original edges and
/// measures as the oracle, also when the pieces lie on differently
/// constructed carriers of the same curve.
#[test]
fn normalize_rejoins_cut_edges() {
    let tolerances = Tolerances::default();
    let place = placements()[1];
    let mut worst = [0.0_f64; 4];
    for solid in all(&place) {
        let name = solid.name;
        assert_eq!(
            section_edges(&normalize(&solid.brep, tolerances).unwrap()).len(),
            section_edges(&solid.brep).len()
        );
        let whole = shattered(&solid.brep);
        check(&whole).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        // Every other piece on the curve built with its surfaces swapped.
        let mut mixed = whole.clone();
        for edge in section_edges(&whole).into_iter().skip(1).step_by(2) {
            let c = section(&whole, edge).unwrap();
            let EdgeSpan::Bounded { range, vertices } = whole.edges[edge].span else {
                panic!("{name}: a ring");
            };
            let middle = c.eval(0.5 * (range.0 + range.1));
            let other = components(&c.cutter(), &c.host())
                .unwrap()
                .components
                .into_iter()
                .find_map(|k| match k {
                    Component::Curve(k) if super::query::param_of(&k, middle).is_ok() => Some(k),
                    _ => None,
                })
                .unwrap();
            let at = |p: Vec3| super::query::param_of(&other, p).unwrap();
            let (mut a, m, mut b) = (at(c.eval(range.0)), at(middle), at(c.eval(range.1)));
            let mut ends = vertices;
            if other.tangent(m).dot(c.tangent(0.5 * (range.0 + range.1))) < 0.0 {
                core::mem::swap(&mut a, &mut b);
                ends.swap(0, 1);
                flip(&mut mixed, edge, 2);
            }
            if let Some(period) = other.period()
                && b < a
            {
                b += period;
            }
            mixed.curves.push(BrepCurve::Intersection(other));
            mixed.edges[edge].curve = CurveIx(mixed.curves.len() - 1);
            mixed.edges[edge].span = EdgeSpan::Bounded {
                range: (a, b),
                vertices: ends,
            };
        }
        check(&mixed).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        for (what, form) in [("whole", &whole), ("mixed", &mixed)] {
            let joined = normalize(form, tolerances).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            check(&joined).unwrap_or_else(|e| panic!("{name} {what}: {e:?}"));
            assert_eq!(joined.edges.len(), solid.brep.edges.len(), "{name} {what}");
            assert_eq!(
                joined.vertices.len(),
                solid.brep.vertices.len(),
                "{name} {what}"
            );
            for (w, e) in worst.iter_mut().zip(errors(&joined, &solid.mass)) {
                *w = w.max(e);
            }
        }
    }
    println!("worst volume, area, centroid, inertia: {worst:?}");
    assert!(worst.iter().all(|&e| e < 1e-9), "{worst:?}");
}

#[test]
fn normalize_refuses_inconsistent_arcs() {
    let place = placements()[2];
    let hole = fixture("cross hole, off axis", &place);
    let e = section_edges(&hole)[0];
    let base = split(&hole, e, &fractions(&hole, e, &[0.2, 0.7]));
    let run = |b: &Brep| normalize(b, Tolerances::default());
    assert!(run(&base).is_ok());
    let mut bad = base.clone();
    set_range(&mut bad, e, |(a, b)| (a, b - 0.01));
    assert_eq!(
        run(&bad),
        Err(NormalizeError::InconsistentRange { edge: EdgeIx(e) })
    );
    let mut bad = base.clone();
    let last = bad.vertices.len() - 1;
    bad.vertices[last].point += place.z() * 1e-6;
    assert!(run(&bad).is_err());
}

/// The operations that do not take intersection edges say so; none of them
/// panics or drops an edge.
#[test]
fn other_operations_refuse_with_their_own_errors() {
    use crate::boolean::{BoolOp, BooleanError, boolean};
    use crate::materialize::{MaterializeError, materialize};
    use crate::query::QueryError;
    use crate::resurface::{ResurfaceError, resurface};
    use crate::tess::{TessError, TessOptions, tessellate};
    let world = Frame::world();
    let hole = fixture("cross hole, off axis", &world);
    let cone = fixture("cone cut parallel to its axis", &world);
    for brep in [&hole, &cone] {
        let result = boolean(brep, brep, BoolOp::Unite);
        assert!(
            matches!(result, Err(BooleanError::InvalidOperand { .. })),
            "{result:?}"
        );
        let result = tessellate(brep, &TessOptions::new(0.01));
        assert!(
            matches!(result, Err(TessError::EdgeUnresolved { .. })),
            "{result:?}"
        );
        let result = crate::query::bounds(brep);
        assert!(
            matches!(result, Err(QueryError::InvalidForm { .. })),
            "{result:?}"
        );
        let mut store = ktopo::store::Store::new();
        let mut transaction = store.transaction().unwrap();
        let result = materialize(&mut transaction, brep, Tolerances::default());
        assert!(
            matches!(result, Err(MaterializeError::Geometry { .. })),
            "{result:?}"
        );
        let face = FaceIx(0);
        let result = resurface(brep, &[(face, brep.surfaces[brep.faces[0].surface.0])]);
        assert!(
            matches!(result, Err(ResurfaceError::NonRepresentableMeeting { .. })),
            "{result:?}"
        );
    }
}
