//! Edges on general intersection curves: a cross hole, a pipe tee, cut cones
//! and tori, a ball drilled off its centre.
//!
//! The solids are OpenCascade's (`fixtures/section`, builders in
//! `scripts/oracle/occt/step_section_cases.py`), whose files hold B-splines,
//! hyperbolas and parabolas; the import tests compare them with
//! OpenCascade's measures. Here their volumes are compared with quadrature
//! of the solids' definitions, their written files with what was written,
//! and other descriptions of the same curves with each other. [`SHAPES`]
//! sends them, and half of Viviani's solid, through the export differential.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kcore::math::{atan2, cos, sin};
use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane, Sphere};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use kmodel::check::check_brep;
use kmodel::measure::{mass_properties, volume};
use kmodel::ssi::canon::{Relation, compare};
use kmodel::ssi::recover::RecoverError;
use kmodel::ssi::{Component, SsiCurve, components, query};
use kmodel::transform::{Transform, transform};
use ktopo::entity::Sense;

use super::compare::tables_match;
use super::corpus::Built;
use super::import::file;
use super::support::{fixture, rel};
use crate::{ReadOptions, StepReadError, WriteOptions, read_step, write_step};

/// The fixtures by name.
const NAMES: [&str; 12] = [
    "cross_centred",
    "cross_offset",
    "cross_oblique",
    "cross_blind",
    "pipe_tee",
    "cone_parallel",
    "cone_below_top",
    "cone_oblique",
    "cone_parabola",
    "ball_offset",
    "torus_sliced",
    "countersunk",
];

fn read(text: &str) -> Result<Brep, StepReadError> {
    let mut import = read_step(text, &ReadOptions::default())?;
    assert_eq!(import.solids.len(), 1);
    Ok(import.solids.remove(0).brep)
}

fn written(b: &Brep) -> String {
    write_step(b, &WriteOptions::default()).expect("write")
}

fn sections(b: &Brep) -> Vec<SsiCurve> {
    b.curves
        .iter()
        .filter_map(|c| match c {
            BrepCurve::Intersection(c) => Some(*c),
            _ => None,
        })
        .collect()
}

// ------------------------------------------------------------ the corpus

/// A fixture placed in `f` at 25 `s` per metre: its 20 to 40 mm become about
/// one unit of `s`.
fn placed(name: &str, f: &Frame, s: f64) -> Built {
    let err = |e| format!("{e:?}");
    let b = read(file(name)).map_err(|e| e.to_string())?;
    let grow = Transform::scaling(Point3::new(0.0, 0.0, 0.0), 25.0 * s).map_err(err)?;
    let place = Transform::placement(f).map_err(err)?;
    transform(&b, &grow.then(&place).map_err(err)?).map_err(err)
}

macro_rules! fixtures {
    ($($name:ident),* $(,)?) => {$(
        fn $name(f: &Frame, s: f64) -> Built {
            placed(stringify!($name), f, s)
        }
    )*};
}

fixtures!(
    cross_centred,
    cross_offset,
    cross_oblique,
    cross_blind,
    pipe_tee,
    cone_parallel,
    cone_below_top,
    cone_oblique,
    cone_parabola,
    ball_offset,
    torus_sliced,
    countersunk,
);

/// `(class, name, builder, places)` for [`super::corpus::shapes`]: the shapes
/// share out the placements.
#[allow(clippy::type_complexity)]
pub const SHAPES: [(&str, &str, fn(&Frame, f64) -> Built, &[usize]); 13] = [
    ("section_bores", "cross_centred", cross_centred, &[1]),
    ("section_bores", "cross_offset", cross_offset, &[2]),
    ("section_bores", "cross_oblique", cross_oblique, &[3]),
    ("section_bores", "cross_blind", cross_blind, &[4]),
    ("section_bores", "pipe_tee", pipe_tee, &[1]),
    ("section_bores", "countersunk", countersunk, &[1]),
    ("section_cuts", "cone_parallel", cone_parallel, &[1]),
    ("section_cuts", "cone_below_top", cone_below_top, &[2]),
    ("section_cuts", "cone_oblique", cone_oblique, &[3]),
    ("section_cuts", "cone_parabola", cone_parabola, &[5]),
    ("section_cuts", "ball_offset", ball_offset, &[4]),
    ("section_cuts", "torus_sliced", torus_sliced, &[1]),
    ("section_cuts", "viviani_half", viviani_half, &[0, 1]),
];

/// Half (`y ≥ 0`) of the ball of radius `s` inside the cylinder of diameter
/// `s` through its centre: a solid with two edges on Viviani's curve, one
/// closed curve of period 4π that crosses itself at the vertex where both
/// edges start.
fn viviani_half(f: &Frame, s: f64) -> Built {
    let err = |e| format!("{e:?}");
    let at = |x: f64, y: f64, z: f64| f.point_at(x * s, y * s, z * s);
    let ball = BrepSurface::Sphere(Sphere::new(*f, s).map_err(err)?);
    let tube = f.with_origin(at(0.5, 0.0, 0.0));
    let tube = BrepSurface::Cylinder(Cylinder::new(tube, 0.5 * s).map_err(err)?);
    let plane = Frame::new(f.origin(), -f.y(), f.x()).map_err(err)?;
    let plane = BrepSurface::Plane(Plane::new(plane));
    let section = components(&ball, &tube).map_err(|e| e.to_string())?;
    let [Component::Curve(curve)] = section.components[..] else {
        return Err(format!("{} components", section.components.len()));
    };
    // The parameter origin inside the first edge, so its span crosses it.
    let quarter = 0.25 * curve.period().ok_or("open")?;
    let north = query::param_of(&curve, at(0.0, 0.0, 1.0)).map_err(|e| e.to_string())?;
    let curve = curve.shifted(north + 0.1 * quarter);
    let points = [at(1.0, 0.0, 0.0), at(0.0, 0.0, 1.0), at(0.0, 0.0, -1.0)];
    let mut b = Brep {
        surfaces: vec![ball, tube, plane],
        curves: vec![BrepCurve::Intersection(curve)],
        vertices: points
            .iter()
            .map(|&point| BrepVertex {
                point,
                source: None,
            })
            .collect(),
        ..Brep::default()
    };
    // Edges from the crossing to a pole along the curve: `true` when the
    // curve runs that way.
    let mut ways = Vec::new();
    for pole in [1, 2] {
        let t = query::param_of(&curve, points[pole]).map_err(|e| e.to_string())?;
        let side = |t: f64| (curve.eval(t) - f.origin()).dot(f.y());
        let ahead = side(t + 0.5 * quarter) > 0.0;
        let from = if ahead { t } else { t - quarter };
        let from = from.rem_euclid(4.0 * quarter);
        let ends = [VertexIx(0), VertexIx(pole)];
        ways.push(!ahead);
        b.edges.push(BrepEdge {
            curve: CurveIx(0),
            span: EdgeSpan::Bounded {
                range: (from, from + quarter),
                vertices: if ahead { [ends[1], ends[0]] } else { ends },
            },
            sources: Vec::new(),
        });
    }
    for (pole, z) in [(1, -f.y()), (2, f.y())] {
        let circle = Circle::new(Frame::new(f.origin(), z, f.x()).map_err(err)?, s);
        b.curves.push(BrepCurve::Circle(circle.map_err(err)?));
        b.edges.push(BrepEdge {
            curve: CurveIx(b.curves.len() - 1),
            span: EdgeSpan::Bounded {
                range: (0.0, FRAC_PI_2),
                vertices: [VertexIx(0), VertexIx(pole)],
            },
            sources: Vec::new(),
        });
    }
    let line = Line::new(points[2], f.z()).map_err(err)?;
    b.curves.push(BrepCurve::Line(line));
    b.edges.push(BrepEdge {
        curve: CurveIx(b.curves.len() - 1),
        span: EdgeSpan::Bounded {
            range: (0.0, 2.0 * s),
            vertices: [VertexIx(2), VertexIx(1)],
        },
        sources: Vec::new(),
    });
    let (up, down) = (ways[0], ways[1]);
    for (surface, uses) in [
        (0, vec![(2, false), (0, up)]),
        (0, vec![(3, true), (1, !down)]),
        (1, vec![(0, !up), (1, down), (4, true)]),
        (2, vec![(2, true), (4, false), (3, false)]),
    ] {
        let uses = uses.into_iter().map(|(edge, forward)| EdgeUse {
            edge: EdgeIx(edge),
            sense: if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        });
        b.faces.push(BrepFace {
            surface: SurfaceIx(surface),
            sense: Sense::Forward,
            loops: vec![BrepLoop {
                uses: uses.collect(),
            }],
            sources: Vec::new(),
        });
    }
    b.solids.push(BrepSolid {
        outer: BrepShell {
            faces: (0..4).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    });
    Ok(b)
}

// ----------------------------------------------------------- quadrature

/// `∫_a^b f` by four-point Gauss-Legendre panels in `φ`, `x = mid + half sin φ`:
/// square-root behaviour at either end is smooth in `φ`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const NODES: [(f64, f64); 2] = [
        (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    const PANELS: u32 = 64;
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let h = PI / f64::from(PANELS);
    let mut sum = 0.0;
    for k in 0..PANELS {
        let centre = h * (f64::from(k) + 0.5) - FRAC_PI_2;
        for (x, weight) in NODES {
            for phi in [centre - 0.5 * h * x, centre + 0.5 * h * x] {
                sum += f(mid + half * sin(phi)) * cos(phi) * weight;
            }
        }
    }
    sum * 0.5 * h * half
}

/// `∫_0^2π f` of a smooth periodic function.
fn around(f: impl Fn(f64) -> f64) -> f64 {
    let n = 96;
    let h = TAU / f64::from(n);
    (0..n).map(|k| f(h * f64::from(k))).sum::<f64>() * h
}

/// `√(max(0, x))`.
fn root(x: f64) -> f64 {
    x.max(0.0).sqrt()
}

/// Area of the part of a disc of radius `r` beyond a chord at distance `h`.
fn segment(r: f64, h: f64) -> f64 {
    if h >= r {
        0.0
    } else {
        r * r * atan2(root(r * r - h * h), h) - h * root(r * r - h * h)
    }
}

/// Volume in mm³ of each fixture from its construction in
/// `step_section_cases.py`.
fn defined_volume(name: &str) -> f64 {
    let shaft = PI * 400.0 * 80.0;
    // Chords of the shaft along the bore, over the bore's cross-section.
    let bore = |r: f64, y0: f64, slant: f64| {
        let strip = |y: f64| root(r * r - (y - y0) * (y - y0));
        integral(y0 - r, y0 + r, |y| {
            2.0 * strip(y) * 2.0 * root(400.0 - y * y)
        }) / cos(slant)
    };
    // Bore of radius `r` along `x`, from the plane or tube `from(y)` out.
    let half = |r: f64, y0: f64, length: &dyn Fn(f64) -> f64| {
        integral(y0 - r, y0 + r, |y| {
            2.0 * root(r * r - (y - y0) * (y - y0)) * length(y)
        })
    };
    // The frustum's discs, cut by `x cos λ + z sin λ ≥ d`.
    let cone = |lean: f64, d: f64| {
        let chord = |z: f64| (d - z * sin(lean)) / cos(lean);
        let kept = |z: f64| {
            let r = 40.0 - 0.5 * z;
            PI * r * r - segment(r, chord(z))
        };
        // Where the plane leaves the cone: `chord = r`.
        let slope = 0.5 - sin(lean) / cos(lean);
        let leaves = (40.0 - d / cos(lean)) / slope;
        let split = if leaves > 0.0 && leaves < 40.0 {
            leaves
        } else {
            20.0
        };
        integral(0.0, split, kept) + integral(split, 40.0, kept)
    };
    match name {
        "cross_centred" => shaft - bore(10.0, 0.0, 0.0),
        "cross_offset" => shaft - bore(8.0, 7.0, 0.0),
        "cross_oblique" => shaft - bore(7.0, -6.0, 0.5),
        "cross_blind" => shaft - half(6.0, 3.0, &|y| root(400.0 - y * y) - 2.0),
        "pipe_tee" => {
            let outer = |y: f64| root(400.0 - y * y);
            let inner = |y: f64| root(256.0 - y * y);
            let run = PI * (400.0 - 256.0) * 100.0;
            let branch = half(12.0, 0.0, &|y| 50.0 - outer(y));
            run + branch - half(9.0, 0.0, &|y| 50.0 - inner(y))
        }
        "cone_parallel" => cone(0.0, 12.0),
        "cone_below_top" => cone(0.0, 26.0),
        "cone_oblique" => cone(0.2, 18.0),
        "cone_parabola" => cone(atan2(1.0, 2.0), 20.0),
        "ball_offset" => {
            let hole = around(|a| {
                integral(0.0, 8.0, |r| {
                    2.0 * r * root(900.0 - (196.0 + 28.0 * r * cos(a) + r * r))
                })
            });
            4.0 / 3.0 * PI * 27_000.0 - hole
        }
        "torus_sliced" => {
            // In each half-plane about the axis the cut is a chord of the
            // tube's circle; what lies beyond it by its area and moment.
            let (s, c) = (sin(0.2), cos(0.2));
            let beyond = around(|a| {
                let n = -s * cos(a);
                let norm = (n * n + c * c).sqrt();
                let h = (2.0 - 40.0 * n) / norm;
                let moment = 2.0 / 3.0 * (144.0 - h * h).powi(3).sqrt();
                40.0 * segment(12.0, h) + moment * n / norm
            });
            2.0 * PI * PI * 40.0 * 144.0 - beyond
        }
        "countersunk" => {
            let sink = around(|a| {
                let s2 = sin(a) * sin(a);
                let rim = (-7.0 + (49.0 + 351.0 * (1.0 + s2)).sqrt()) / (1.0 + s2);
                integral(6.0, rim, |r| r * (root(400.0 - r * r * s2) - 7.0 - r))
            });
            shaft - bore(6.0, 0.0, 0.0) - sink
        }
        _ => panic!("{name}"),
    }
}

// ---------------------------------------------------------------- tests

#[test]
fn recovered_solids_have_the_volumes_of_their_definitions() {
    for name in NAMES {
        let b = read(file(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(!sections(&b).is_empty(), "{name}");
        let (got, want) = (volume(&b).expect("volume") * 1e9, defined_volume(name));
        // Files hold 13 significant digits.
        assert!(rel(got, want) <= 3e-12, "{name}: {got} vs {want}");
    }
}

#[test]
fn written_section_edges_come_back_exactly() {
    for name in NAMES {
        let b = read(file(name)).expect("read");
        let first = written(&b);
        let again = read(&first).unwrap_or_else(|e| panic!("{name}: {e}"));
        check_brep(&again, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (was, is) = (sections(&b), sections(&again));
        assert_eq!(was.len(), is.len(), "{name}");
        for c in &was {
            let same = |d: &&SsiCurve| matches!(compare(c, d), Relation::Same { .. });
            assert_eq!(is.iter().filter(same).count(), 1, "{name}");
        }
        let (m, n) = (
            mass_properties(&b).expect("m"),
            mass_properties(&again).expect("m"),
        );
        assert!(rel(n.volume, m.volume) <= 1e-14, "{name}: volume");
        assert!(rel(n.area, m.area) <= 1e-14, "{name}: area");
        // A fixed point from the second file on, whatever the first came from.
        let second = written(&again);
        if second != first {
            let third = written(&read(&second).expect("reread"));
            assert!(second == third, "{name}: the file drifts");
        }
    }
}

#[test]
fn edges_on_a_self_crossing_curve_survive_a_file() {
    let b = viviani_half(&Frame::world(), 1.0).expect("build");
    let [c] = sections(&b)[..] else {
        panic!("sections");
    };
    assert!(rel(c.period().expect("closed"), 2.0 * TAU) < 1e-15);
    check_brep(&b, Tolerances::default()).expect("valid");
    let again = read(&written(&b)).expect("read");
    for b in [&b, &again] {
        let m = mass_properties(b).expect("measure");
        assert!(rel(m.volume, PI / 3.0 - 4.0 / 9.0) < 1e-12, "{}", m.volume);
        assert!(rel(m.area, 1.5 * PI) < 1e-12, "{}", m.area);
    }
    for d in sections(&again) {
        assert!(matches!(compare(&c, &d), Relation::Same { .. }));
    }
}

/// `text` with the simple instance `#id` given another body, and more
/// instances at the end.
fn with_instance(text: &str, id: u64, body: &str, more: &str) -> String {
    let start = text.find(&format!("\n#{id} = ")).expect("instance") + 1;
    let end = start + text[start..].find(";\n").expect("end");
    format!("{}#{id} = {body}{}", &text[..start], &text[end..]).replacen(
        "ENDSEC;\nEND-ISO",
        &format!("{more}ENDSEC;\nEND-ISO"),
        1,
    )
}

/// `CARTESIAN_POINT` instances from `#90000` on, and their references.
fn points(at: &[[f64; 3]]) -> (String, String) {
    let ids = 90_000..90_000 + at.len();
    let refs: Vec<String> = ids.clone().map(|i| format!("#{i}")).collect();
    let lines = ids.zip(at).map(|(i, p)| {
        format!(
            "#{i} = CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
            p[0], p[1], p[2]
        )
    });
    (lines.collect(), refs.join(","))
}

/// One parabola of `cone_parabola` in every other form the reader takes:
/// each file is the same solid.
#[test]
fn every_curve_form_leads_to_the_same_edge() {
    let text = file("cone_parabola");
    let reference = read(text).expect("read");
    let same = |body: &str, more: &str| {
        let edit = with_instance(text, 35, body, more);
        let b = read(&edit).unwrap_or_else(|e| panic!("{}: {e}", &body[..20]));
        tables_match(&reference, &b, 1e-12).unwrap_or_else(|e| panic!("{}: {e}", &body[..20]));
    };
    // The arc's ends in the file's millimetres and on its parabola.
    let BrepSurface::Cone(_) = reference.surfaces[0] else {
        panic!("cone first");
    };
    let (frame, focal) = parabola(text);
    let on = |q: f64, r: f64| {
        let p = frame.point_at(focal * q * r, focal * (q + r), 0.0);
        [p.x, p.y, p.z]
    };
    let ends: Vec<f64> = arc_ends(text, 35)
        .iter()
        .map(|p| frame.to_local(*p).y / (2.0 * focal))
        .collect();
    let (a, b) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
    let h = b - a;
    // The control points are the parabola's blossom at the knots.
    let bezier = [on(a, a), on(a, b), on(b, b)];
    let (more, refs) = points(&bezier);
    let form = ".UNSPECIFIED.,.F.,.F.";
    same(&format!("BEZIER_CURVE('',2,({refs}),{form})"), &more);
    same(&format!("QUASI_UNIFORM_CURVE('',2,({refs}),{form})"), &more);
    // Behind wrappers.
    let wrapped = format!(
        "{more}#95000 = BEZIER_CURVE('',2,({refs}),{form});\n#95001 = INTERSECTION_CURVE('',#95000,(),.CURVE_3D.);\n"
    );
    same("SURFACE_CURVE('',#95001,(),.CURVE_3D.)", &wrapped);
    let rational = |weights: &str| {
        format!(
            "( BOUNDED_CURVE() B_SPLINE_CURVE(2,({refs}),{form}) B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weights})) REPRESENTATION_ITEM('') )"
        )
    };
    same(&rational("1.,1.,1."), &more);
    // Another parametrization of the same arc.
    same(&rational("1.,2.,4."), &more);
    for weights in ["1.,0.,1.", "1.,-1.,1.", "1.,1.", "1.,1.E999,1."] {
        let e = read(&with_instance(text, 35, &rational(weights), &more));
        assert!(
            matches!(
                e,
                Err(StepReadError::InvalidGeometry { .. } | StepReadError::NumberOutOfRange { .. })
            ),
            "{weights}: {e:?}"
        );
    }
    let e = read(&with_instance(text, 35, &rational("1.,1.1,1."), &more));
    assert!(
        matches!(
            e,
            Err(StepReadError::EdgeCurve {
                error: RecoverError::OffIntersection { .. },
                ..
            })
        ),
        "{e:?}"
    );
    let (more, refs) = points(&[on(a - h, a), on(a, b), on(b, b + h)]);
    same(&format!("UNIFORM_CURVE('',2,({refs}),{form})"), &more);
    let chords: Vec<[f64; 3]> = (0..=1500)
        .map(|k| a + h * (f64::from(k) / 1500.0))
        .map(|q| on(q, q))
        .collect();
    let (more, refs) = points(&chords);
    same(&format!("POLYLINE('',({refs}))"), &more);
}

/// Placement (in the file's units) and focal length of `cone_parabola`'s
/// `#35`.
fn parabola(text: &str) -> (Frame, f64) {
    let numbers = |id: u64| numbers(text, id);
    let v = |id: u64| {
        let n = numbers(id);
        Vec3::new(n[0], n[1], n[2])
    };
    let refs = |id: u64| refs(text, id);
    let place = refs(35)[0];
    let [o, z, x] = refs(place)[..] else {
        panic!("placement");
    };
    let focal = numbers(35).pop().expect("focal length");
    (Frame::new(v(o), v(z), v(x)).expect("frame"), focal)
}

/// End points of the `EDGE_CURVE` on `#curve`, in the file's units.
fn arc_ends(text: &str, curve: u64) -> Vec<Point3> {
    let edge = text
        .lines()
        .find(|l| l.contains("EDGE_CURVE") && l.contains(&format!("#{curve},")))
        .expect("edge");
    let id = edge[1..].split(' ').next().expect("id");
    refs(text, id.parse().expect("id"))[..2]
        .iter()
        .map(|&v| {
            let n = numbers(text, refs(text, v)[0]);
            Point3::new(n[0], n[1], n[2])
        })
        .collect()
}

fn body(text: &str, id: u64) -> &str {
    let start = text.find(&format!("\n#{id} = ")).expect("instance");
    let start = start + text[start..].find('(').expect("open");
    &text[start..start + text[start..].find(";\n").expect("end")]
}

fn refs(text: &str, id: u64) -> Vec<u64> {
    body(text, id)
        .split(['(', ')', ',', ' ', '\n'])
        .filter_map(|w| w.strip_prefix('#')?.parse().ok())
        .collect()
}

fn numbers(text: &str, id: u64) -> Vec<f64> {
    body(text, id)
        .split(['(', ')', ',', ' ', '\n'])
        .filter_map(|w| w.parse().ok())
        .collect()
}

/// A spline between surfaces that meet in a conic is that conic.
#[test]
fn a_spline_along_a_circle_is_the_circle() {
    let text = fixture("cylinder");
    let reference = read(text).expect("read");
    let [place] = refs(text, 25)[..] else {
        panic!("circle");
    };
    let r = 5e-2;
    let [o, z, x] = refs(text, place)[..] else {
        panic!("placement");
    };
    let v = |id: u64| {
        let n = numbers(text, id);
        Vec3::new(n[0], n[1], n[2])
    };
    let f = Frame::new(v(o), v(z), v(x)).expect("frame");
    // The nine-point rational quadratic circle.
    let around = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ]
    .map(|(x, y)| {
        let p = f.point_at(r * x, r * y, 0.0);
        [p.x, p.y, p.z]
    });
    let (more, refs) = points(&around);
    let w = "0.7071067811865476";
    let spline = |w: &str| {
        format!(
            "( BOUNDED_CURVE() B_SPLINE_CURVE(2,({refs}),.CIRCULAR_ARC.,.T.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,{w},1.,{w},1.,{w},1.,{w},1.)) REPRESENTATION_ITEM('') )"
        )
    };
    let b = read(&with_instance(text, 25, &spline(w), &more)).expect("read");
    // The recovered circle comes last in the curve table.
    let circles = |b: &Brep| {
        let of = |c: &&BrepCurve| matches!(c, BrepCurve::Circle(k) if rel(k.radius(), r) < 1e-14);
        b.curves.iter().filter(of).count()
    };
    assert_eq!((circles(&b), b.curves.len()), (2, 2));
    assert_eq!(circles(&reference), 2);
    let (m, n) = (
        mass_properties(&reference).expect("m"),
        mass_properties(&b).expect("m"),
    );
    assert!(rel(n.volume, m.volume) < 1e-14 && rel(n.area, m.area) < 1e-14);
    let e = read(&with_instance(text, 25, &spline("0.7072"), &more));
    assert!(
        matches!(
            e,
            Err(StepReadError::EdgeCurve {
                error: RecoverError::OffIntersection { .. },
                ..
            })
        ),
        "{e:?}"
    );
}
