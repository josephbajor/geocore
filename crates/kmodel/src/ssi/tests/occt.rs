//! Comparison with the OpenCascade reference sections
//! (`tests/fixtures/ssi`, generated offline by
//! `scripts/oracle/occt/ssi_reference.py`; OCCT is not needed here).
//!
//! For every case: component count, closed flags, and lengths (relative
//! 1e-6 as required; the measured worst is printed and asserted ≤ 1e-9,
//! the reference's own accuracy being ~1e-11). Open components are clipped
//! exactly like the reference: plane `|u|, |v| ≤ H`, cylinder `|v| ≤ H`,
//! cone `1e-3 H ≤ |v − v_apex| ≤ H`.

use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use super::support::{agm_ellipse_perimeter, bisect, length_of};
use crate::brep::BrepSurface;
use crate::ssi::{Component, Domain, components};

const CASES: &str = include_str!("../../../tests/fixtures/ssi/cases.txt");
const REFERENCE: &str = include_str!("../../../tests/fixtures/ssi/reference.tsv");

struct Case {
    name: String,
    bound: f64,
    surfaces: Vec<BrepSurface>,
}

fn parse_surface(line: &str) -> BrepSurface {
    let mut it = line.split_whitespace();
    let kind = it.next().unwrap();
    let x: Vec<f64> = it.map(|w| w.parse().unwrap()).collect();
    let frame = Frame::new(
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(x[3], x[4], x[5]),
        Vec3::new(x[6], x[7], x[8]),
    )
    .unwrap();
    match kind {
        "plane" => BrepSurface::Plane(Plane::new(frame)),
        "cylinder" => BrepSurface::Cylinder(Cylinder::new(frame, x[9]).unwrap()),
        "cone" => BrepSurface::Cone(Cone::new(frame, x[9], x[10]).unwrap()),
        "sphere" => BrepSurface::Sphere(Sphere::new(frame, x[9]).unwrap()),
        "torus" => BrepSurface::Torus(Torus::new(frame, x[9], x[10]).unwrap()),
        k => panic!("unknown surface {k}"),
    }
}

fn cases() -> Vec<Case> {
    let mut out: Vec<Case> = Vec::new();
    for line in CASES.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some(name) = line.strip_prefix("case ") {
            out.push(Case {
                name: name.to_string(),
                bound: 20.0,
                surfaces: Vec::new(),
            });
        } else if let Some(h) = line.strip_prefix("bound ") {
            out.last_mut().unwrap().bound = h.parse().unwrap();
        } else {
            out.last_mut().unwrap().surfaces.push(parse_surface(line));
        }
    }
    out
}

/// Signed violation of the reference clipping at `p` (≤ 0 inside).
fn violation(s: &[BrepSurface], h: f64, p: Point3) -> f64 {
    let mut g = f64::NEG_INFINITY;
    for s in s {
        match s {
            BrepSurface::Plane(pl) => {
                let l = pl.frame().to_local(p);
                g = g.max(l.x.abs() - h).max(l.y.abs() - h);
            }
            BrepSurface::Cylinder(c) => g = g.max(c.frame().to_local(p).z.abs() - h),
            BrepSurface::Cone(c) => {
                let ca = kcore::math::cos(c.half_angle());
                let dv = (c.frame().to_local(p).z / ca - c.apex_v()).abs();
                g = g.max(dv - h).max(1e-3 * h - dv);
            }
            _ => {}
        }
    }
    g
}

/// Lengths of the clipped pieces of one component, with closed flags.
fn clipped(c: &Component, s: &[BrepSurface], h: f64) -> Vec<(bool, f64)> {
    let inside = |p: Point3| violation(s, h, p) <= 0.0;
    match c {
        Component::Circle(k) => vec![(true, core::f64::consts::TAU * k.radius())],
        Component::Ellipse(e) => vec![(
            true,
            agm_ellipse_perimeter(e.major_radius(), e.minor_radius()),
        )],
        Component::Line(l) => {
            let at = |t: f64| l.origin() + l.dir() * t;
            pieces(&|t| violation(s, h, at(t)), -1e3 * h, 1e3 * h, 400_000)
                .into_iter()
                .map(|(a, b)| (false, b - a))
                .collect()
        }
        Component::Curve(c) => match c.domain() {
            Domain::Periodic { period } => {
                let p0 = c.eval(0.0);
                assert!(inside(p0), "closed component crosses the bounds");
                vec![(true, length_of(c, 0.0, period))]
            }
            Domain::Open { lo, hi } => {
                let w = hi - lo;
                let prep = c.prepare();
                pieces(
                    &|t| violation(s, h, prep.eval(t)),
                    lo + 1e-9 * w,
                    hi - 1e-9 * w,
                    4_000,
                )
                .into_iter()
                .map(|(a, b)| (false, length_of(c, a, b)))
                .collect()
            }
        },
    }
}

/// Maximal sub-intervals of `[lo, hi]` where `g ≤ 0`, located on a grid and
/// refined by bisection.
fn pieces(g: &dyn Fn(f64) -> f64, lo: f64, hi: f64, n: u32) -> Vec<(f64, f64)> {
    let t = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(n);
    let mut out = Vec::new();
    let mut start: Option<f64> = None;
    for k in 0..=n {
        let inside = g(t(k)) <= 0.0;
        match (inside, start) {
            (true, None) => {
                start = Some(if k == 0 {
                    lo
                } else {
                    bisect(g, t(k - 1), t(k))
                });
            }
            (false, Some(a)) => {
                out.push((a, bisect(g, t(k - 1), t(k))));
                start = None;
            }
            _ => {}
        }
    }
    assert!(
        start.is_none(),
        "piece reaches the end of the search window"
    );
    out
}

#[test]
fn matches_opencascade_reference() {
    let cases = cases();
    let mut refs = REFERENCE.lines();
    assert_eq!(refs.next().unwrap(), "name\tcount\tclosed\tlengths\tstatus");
    let mut worst = (0.0f64, String::new());
    let mut n = 0;
    let refs: Vec<&str> = refs.collect();
    assert_eq!(refs.len(), cases.len());
    for (case, row) in cases.iter().zip(refs) {
        let f: Vec<&str> = row.split('\t').collect();
        assert_eq!(f[0], case.name);
        assert_eq!(f[4], "ok");
        let count: usize = f[1].parse().unwrap();
        let list = |s: &str| -> Vec<f64> {
            if s == "-" {
                Vec::new()
            } else {
                s.split(',').map(|x| x.parse().unwrap()).collect()
            }
        };
        let closed = list(f[2]);
        let lengths = list(f[3]);
        let (a, b) = (&case.surfaces[0], &case.surfaces[1]);
        let sec = components(a, b).unwrap_or_else(|e| panic!("{}: {e}", case.name));
        let mut got: Vec<(bool, f64)> = sec
            .components
            .iter()
            .flat_map(|c| clipped(c, &case.surfaces, case.bound))
            .collect();
        got.sort_by(|x, y| y.1.total_cmp(&x.1));
        assert_eq!(got.len(), count, "{}: {got:?} vs {}", case.name, f[3]);
        for (k, (cl, len)) in got.iter().enumerate() {
            assert_eq!(*cl, closed[k] == 1.0, "{}: closed flags", case.name);
            let rel = (len - lengths[k]).abs() / lengths[k];
            assert!(rel < 1e-6, "{}: length {len} vs {}", case.name, lengths[k]);
            if rel > worst.0 {
                worst = (rel, case.name.clone());
            }
        }
        n += 1;
    }
    assert_eq!(n, cases.len());
    println!(
        "OCCT reference: {n} cases, worst relative length error {:.2e} ({})",
        worst.0, worst.1
    );
    assert!(worst.0 < 1e-9, "worst {worst:?}");
}
