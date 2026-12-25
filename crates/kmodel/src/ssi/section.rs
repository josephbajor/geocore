//! The complete intersection of a fibered host with a cutter.
//!
//! One mechanism serves every supported pair: the cutter's equation along
//! each host fiber has trigonometric-polynomial coefficients in the fiber
//! angle `u` ([`super::fiber`]), and the topology of the intersection is the
//! sign structure of those polynomials on the circle, decided by certified
//! root isolation ([`super::trig::isolate`]):
//!
//! * identically vanishing coefficients (certified within tolerance) mean a
//!   known fiber root — at infinity (`a ≡ 0`: plane cutters, rulings
//!   parallel to an asymptotic direction) or at the cone apex (`c ≡ 0`) —
//!   leaving an explicit graph `s = num/den`, or whole fibers on the cutter
//!   (lines, circles) at the zeros of the remaining coefficient;
//! * otherwise the discriminant `D(u)` decides: positive arcs between simple
//!   roots are loops, a positive circle gives two winding curves, and
//!   unresolved clusters are tested for a certified tangency of the two
//!   surfaces (a node or an isolated point) — anything else is refused;
//! * on line fibers the zeros of `a(u)` are escapes to infinity that cut a
//!   closed fiber-torus curve into open components.

use core::f64::consts::TAU;

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use super::curve::{Branch, Domain, Known, Nodes, SsiCurve, asin, wrap};
use super::fiber::{Coeffs, Fibers, Quad, grad_scale};
use super::num::{Iv, Jet, Num};
use super::trig::{Cell, Trig, isolate, refine_extremum, refine_root};
use super::{Component, Section, Singular, SsiError, conic};
use crate::brep::BrepSurface;
use crate::numeric::{ANGLE_DISTINCT, ANGLE_TIE, EPS_OFF, EPS_ON, Mag, mag};

/// Isolation cell budget per polynomial.
const BUDGET: usize = 400_000;

/// A fiber-torus component before orientation: branch and `ζ` domain.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Proto {
    pub branch: Branch,
    /// `Periodic(period)` with `ζ ∈ [0, period)`, or `Open(lo, hi)` in `ζ`.
    pub domain: Domain,
}

/// Everything a fiber section needs.
pub(crate) struct Setup {
    pub host_s: BrepSurface,
    pub cut_s: BrepSurface,
    pub cut: Quad,
    pub fibers: Fibers,
    /// Length scale for angular-to-linear conversions.
    pub ell: f64,
    /// Whether the host is the caller's first operand.
    pub host_first: bool,
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn canonical_axis(w: [f64; 3]) -> Vec3 {
    let v = v3(w);
    let (ax, ay, az) = (v.x.abs(), v.y.abs(), v.z.abs());
    let s = if ax >= ay && ax >= az {
        v.x
    } else if ay >= az {
        v.y
    } else {
        v.z
    };
    if s < 0.0 { -v } else { v }
}

/// The canonical host fibration: origin on the axis (foot of the cutter's
/// reference point for a cylinder, the apex for a cone, the center for a
/// torus), axis with its largest component positive, and `x` toward the
/// cutter (common perpendicular, then the projected cutter axis).
pub(crate) fn host_fibers(host: &Quad, cut: &Quad, ell: f64) -> Result<Fibers, SsiError> {
    let (o, w) = match *host {
        Quad::Cyl { o, w, .. } | Quad::Torus { o, w, .. } => (v3(o), w),
        Quad::Cone { k, w, .. } => (v3(k), w),
        _ => {
            return Err(SsiError::InvalidInput(
                "host must be a cylinder, cone or torus",
            ));
        }
    };
    let z = canonical_axis(w);
    let refp = v3(cut.point());
    let foot = |p: Vec3| o + z * (p - o).dot(z);
    let origin = match host {
        Quad::Cyl { .. } => foot(refp),
        _ => o,
    };
    // Direction toward the cutter.
    let perp = |v: Vec3| v - z * v.dot(z);
    let mut hint = match *cut {
        Quad::Plane { n, .. } => perp(v3(n)),
        Quad::Sphere { .. } => perp(refp - o),
        Quad::Cyl { o: o2, w: w2, .. } | Quad::Cone { k: o2, w: w2, .. } => {
            // Closest point of the cutter axis to the host axis.
            let (p2, d2) = (v3(o2), v3(w2));
            let n = z.cross(d2);
            let nn = n.norm_sq();
            let q = if nn > 1e-24 {
                let r = p2 - o;
                // Solve o + a z ≈ p2 + b d2 in the least-squares sense.
                let b = r.cross(z).dot(n) / nn;
                p2 + d2 * b
            } else {
                p2
            };
            perp(q - o)
        }
        Quad::Torus { .. } => Vec3::default(),
    };
    if hint.norm() <= 1e-9 * ell.max(1.0) {
        hint = match cut.axis() {
            Some(a) => perp(v3(a)),
            None => Vec3::default(),
        };
    }
    let frame = if hint.norm() > 1e-12 {
        Frame::new(origin, z, hint)
    } else {
        Frame::from_z(origin, z)
    }
    .map_err(|_| SsiError::InvalidInput("degenerate host frame"))?;
    Ok(match *host {
        Quad::Cyl { r, .. } => Fibers::Lines {
            frame,
            r,
            sc: (0.0, 1.0),
            l: (r + cut.size() + perp(refp - o).norm()).max(1e-3),
        },
        Quad::Cone { sb, cb, .. } => Fibers::Lines {
            frame,
            r: 0.0,
            sc: (sb, cb),
            l: (cut.size() + (refp - o).norm()).max(1e-3),
        },
        Quad::Torus { big, small, .. } => Fibers::Circles { frame, big, small },
        _ => unreachable!("host class checked above"),
    })
}

/// Three-valued verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tri {
    Yes,
    No,
    Maybe,
}

/// Whether a trigonometric polynomial vanishes identically within `on`
/// (certified: `Σ|c| ≤ on`) or certainly exceeds `off` somewhere.
fn identically_zero(p: &Trig<Iv>, on: f64, off: f64) -> Tri {
    let sum: f64 = p.c.iter().map(|c| c.mag()).sum();
    if sum <= on {
        return Tri::Yes;
    }
    for m in 0..18 {
        let (s, c) = <Iv as Num>::turn(m, 18);
        let u = kcore::math::atan2(s.mid(), c.mid());
        if p.at1(Iv::pt(u)).mig() > off {
            return Tri::No;
        }
    }
    if p.c.iter().any(|c| c.mig() > 2.0 * off) {
        return Tri::No;
    }
    Tri::Maybe
}

/// A zero of a coefficient polynomial on the circle.
#[derive(Debug, Clone, Copy)]
struct Zero {
    u: f64,
    simple: bool,
}

fn floor_of(ell: f64) -> f64 {
    (0.1 * EPS_OFF / ell.max(1e-3)).clamp(1e-12, 1e-7)
}

/// Zeros of `p` (whose values are compared with the constant bands `on` and
/// `off`): simple zeros, and double zeros where `|p| ≤ on` is certified
/// inside an unresolved cluster. A cluster in the guard band is refused.
fn zeros(p: &Trig<Iv>, pf: &Trig<f64>, on: f64, off: f64, ell: f64) -> Result<Vec<Zero>, SsiError> {
    let cells = isolate(p, &|_| off, 0.123_456_789, floor_of(ell), BUDGET)
        .map_err(|_| SsiError::Limit("root isolation budget"))?;
    let mut out = Vec::new();
    for c in cells {
        match c {
            Cell::Root(a, b, _) => out.push(Zero {
                u: refine_root(pf, a, b),
                simple: true,
            }),
            Cell::Crit(a, b) => {
                let u = refine_extremum(pf, a, b);
                if p.at1(Iv::pt(u)).mag() <= on {
                    out.push(Zero { u, simple: false });
                } else {
                    return Err(SsiError::Ambiguous {
                        what: "near-double zero of a fiber coefficient",
                        near: None,
                    });
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// The outcome of a fiber section before orientation.
#[derive(Default)]
pub(crate) struct Raw {
    pub protos: Vec<Proto>,
    pub explicit: Vec<Component>,
    pub singular: Vec<Singular>,
    /// Indices into `explicit` along which the surfaces touch.
    pub touching: Vec<usize>,
    /// Node parameters (host angle) to resolve into branch tangents.
    pub nodes: Vec<(f64, Point3)>,
}

/// Section of a fibered host with a cutter.
pub(crate) fn section(st: &Setup) -> Result<Section, SsiError> {
    let cf_iv: Coeffs<Iv> = st.fibers.coeffs::<Iv>(&st.cut);
    let cf: Coeffs<f64> = st.fibers.coeffs::<f64>(&st.cut);
    let raw = match st.fibers {
        Fibers::Lines { r, .. } => line_section(st, &cf_iv, &cf, r == 0.0)?,
        Fibers::Circles { .. } => quadratic(st, &cf_iv, &cf)?,
    };
    finish(st, raw)
}

fn line_section(
    st: &Setup,
    cf_iv: &Coeffs<Iv>,
    cf: &Coeffs<f64>,
    cone_host: bool,
) -> Result<Raw, SsiError> {
    let [a, b, c] = cf_iv
        .abc
        .ok_or(SsiError::InvalidInput("line fibers without abc"))?;
    let [af, bf, cfc] = cf
        .abc
        .ok_or(SsiError::InvalidInput("line fibers without abc"))?;
    let is_plane = matches!(st.cut, Quad::Plane { .. });
    // For a cylinder cutter `a = sin²` of the angle between ruling and
    // axis. For a cone cutter `a` crosses zero linearly in the angle and is a
    // difference of order-one terms: the band sits above its rounding
    // (~1e-14) and far below `ANGLE_TIE`, so `a ≡ 0` moves a point at
    // distance s by at most ~1e-12 s² / size.
    let a_zero = match st.cut {
        Quad::Plane { .. } => Tri::Yes,
        Quad::Cone { .. } => identically_zero(&a, 1e-12, 1e-11),
        _ => identically_zero(&a, ANGLE_TIE * ANGLE_TIE, ANGLE_DISTINCT * ANGLE_DISTINCT),
    };
    if a_zero == Tri::Maybe {
        return Err(SsiError::Ambiguous {
            what: "fiber nearly parallel to an asymptotic direction of the cutter",
            near: None,
        });
    }
    let apex = v3(arr3(st.fibers.frame().origin()));
    let apex_on = if cone_host {
        mag(st.cut.dist_iv(apex.to_array()).abs().to_interval())
    } else {
        Mag::Off
    };
    if apex_on == Mag::Ambiguous {
        return Err(SsiError::Ambiguous {
            what: "cone apex within the guard band of the other surface",
            near: Some(apex),
        });
    }
    // Scale converting `b` (a length times an angle for quadric cutters)
    // into an angle.
    let bscale = if is_plane { 1.0 } else { 2.0 * st.ell };
    let mut raw = Raw::default();
    match (a_zero == Tri::Yes, apex_on == Mag::On) {
        (true, true) => {
            // Plane through the apex: lines through the apex where b = 0.
            apex_lines(st, &b, &bf, ANGLE_TIE, ANGLE_DISTINCT, apex, &mut raw)?;
        }
        (true, false) => {
            let b_zero = identically_zero(&b, ANGLE_TIE * bscale, ANGLE_DISTINCT * bscale);
            match b_zero {
                Tri::Maybe => {
                    return Err(SsiError::Ambiguous {
                        what: "rulings nearly parallel to the cutter",
                        near: None,
                    });
                }
                Tri::Yes => {
                    if cone_host {
                        // c is a nonzero constant: no solution on any ruling.
                    } else {
                        rulings(st, &c, &cfc, &mut raw)?;
                    }
                }
                Tri::No => {
                    let protos =
                        graph(&b, &bf, &c, ANGLE_TIE * bscale, ANGLE_DISTINCT * bscale, st)?;
                    raw.protos.extend(protos.into_iter().map(|d| Proto {
                        branch: Branch::Graph {
                            known: Known::Infinity,
                        },
                        domain: d,
                    }));
                }
            }
        }
        (false, true) => {
            // Apex on a quadric cutter: s(a s + b) = 0.
            let b_zero = identically_zero(&b, ANGLE_TIE * bscale, ANGLE_DISTINCT * bscale);
            match b_zero {
                Tri::Maybe => {
                    return Err(SsiError::Ambiguous {
                        what: "cone apex near the cutter's singular point",
                        near: Some(apex),
                    });
                }
                Tri::Yes => {
                    // Cones sharing their apex: lines where a = 0.
                    apex_lines(
                        st,
                        &a,
                        &af,
                        ANGLE_TIE * ANGLE_TIE,
                        ANGLE_DISTINCT * ANGLE_DISTINCT,
                        apex,
                        &mut raw,
                    )?;
                }
                Tri::No => {
                    let protos = graph(
                        &a,
                        &af,
                        &b,
                        ANGLE_TIE * ANGLE_TIE,
                        ANGLE_DISTINCT * ANGLE_DISTINCT,
                        st,
                    )?;
                    // The curve passes the apex where b = 0.
                    let zs = zeros(&b, &bf, ANGLE_TIE * bscale, ANGLE_DISTINCT * bscale, st.ell)?;
                    if zs.iter().any(|z| !z.simple) {
                        return Err(SsiError::Ambiguous {
                            what: "curve tangent to a ruling at the apex",
                            near: Some(apex),
                        });
                    }
                    if zs.is_empty() {
                        raw.singular.push(Singular::Isolated { point: apex });
                    } else {
                        for z in &zs {
                            raw.nodes.push((z.u, apex));
                        }
                    }
                    raw.protos.extend(protos.into_iter().map(|d| Proto {
                        branch: Branch::Graph { known: Known::Apex },
                        domain: d,
                    }));
                }
            }
        }
        (false, false) => {
            raw = quadratic(st, cf_iv, cf)?;
        }
    }
    Ok(raw)
}

fn arr3(p: Point3) -> [f64; 3] {
    p.to_array()
}

/// Lines through the cone apex at the zeros of `f`.
fn apex_lines(
    st: &Setup,
    f: &Trig<Iv>,
    ff: &Trig<f64>,
    on: f64,
    off: f64,
    apex: Vec3,
    raw: &mut Raw,
) -> Result<(), SsiError> {
    let zs = zeros(f, ff, on, off, st.ell)?;
    let mut dirs = Vec::new();
    for z in &zs {
        let d = ruling_dir(&st.fibers, z.u);
        let line = Line::new(apex, d).map_err(|_| SsiError::InvalidInput("ruling direction"))?;
        if !z.simple {
            raw.touching.push(raw.explicit.len());
        }
        raw.explicit.push(Component::Line(line));
        dirs.push(d);
    }
    if dirs.is_empty() {
        raw.singular.push(Singular::Isolated { point: apex });
    } else if dirs.len() >= 2 {
        raw.singular.push(Singular::Node {
            point: apex,
            tangents: dirs,
        });
    }
    Ok(())
}

fn ruling_dir(f: &Fibers, u: f64) -> Vec3 {
    let Fibers::Lines {
        frame,
        r,
        sc: (sa, ca),
        ..
    } = *f
    else {
        return Vec3::default();
    };
    if r > 0.0 {
        frame.z()
    } else {
        let (s, c) = kcore::math::sincos(u);
        (frame.x() * c + frame.y() * s) * sa + frame.z() * ca
    }
}

fn ruling_base(f: &Fibers, u: f64) -> Vec3 {
    let Fibers::Lines { frame, r, .. } = *f else {
        return Vec3::default();
    };
    let (s, c) = kcore::math::sincos(u);
    frame.origin() + (frame.x() * c + frame.y() * s) * r
}

/// Whole rulings on the cutter at the zeros of `c` (cylinder host whose
/// rulings are parallel to the cutter: parallel cylinders, a plane parallel
/// to the axis).
fn rulings(st: &Setup, c: &Trig<Iv>, cf: &Trig<f64>, raw: &mut Raw) -> Result<(), SsiError> {
    let g = match st.cut {
        Quad::Plane { .. } => 1.0,
        Quad::Cyl { r, .. } => 2.0 * r,
        _ => {
            return Err(SsiError::NotSupported {
                pair: (Quad::of(&st.host_s).class(), st.cut.class()),
                reason: "rulings on a cone or sphere cutter",
            });
        }
    };
    let zs = zeros(c, cf, EPS_ON * g, EPS_OFF * g, st.ell)?;
    for z in zs {
        let line = Line::new(ruling_base(&st.fibers, z.u), ruling_dir(&st.fibers, z.u))
            .map_err(|_| SsiError::InvalidInput("ruling"))?;
        if !z.simple {
            raw.touching.push(raw.explicit.len());
        }
        raw.explicit.push(Component::Line(line));
    }
    Ok(())
}

/// Components of an explicit graph `s = num/den`: open intervals between
/// the zeros of `den` (escapes), or one closed curve.
fn graph(
    den: &Trig<Iv>,
    denf: &Trig<f64>,
    num: &Trig<Iv>,
    on: f64,
    off: f64,
    st: &Setup,
) -> Result<Vec<Domain>, SsiError> {
    let zs = zeros(den, denf, on, off, st.ell)?;
    // Both coefficients vanishing together would put a whole ruling on
    // the cutter.
    for z in &zs {
        let nv = num.at1(Iv::pt(z.u));
        let g = grad_scale(&st.cut, [Iv::pt(0.0); 3]).hi();
        let g = if g.is_finite() { g.max(1.0) } else { 1.0 };
        if nv.mig() <= EPS_OFF * g {
            return Err(SsiError::Ambiguous {
                what: "ruling on both surfaces at an escape",
                near: None,
            });
        }
    }
    Ok(split_by_escapes(zs.iter().map(|z| z.u).collect(), TAU))
}

/// Cut a closed fiber-torus curve of `ζ`-period `period` at escape
/// parameters (any order): open domains, or one periodic domain.
fn split_by_escapes(mut es: Vec<f64>, period: f64) -> Vec<Domain> {
    if es.is_empty() {
        return vec![Domain::Periodic { period }];
    }
    for e in &mut es {
        *e = wrap(*e, 0.0, period);
    }
    es.sort_by(f64::total_cmp);
    let n = es.len();
    (0..n)
        .map(|i| {
            let lo = es[i];
            let hi = if i + 1 < n { es[i + 1] } else { es[0] + period };
            Domain::Open { lo, hi }
        })
        .collect()
}

/// Classification of an unresolved discriminant cluster.
enum ClusterKind {
    /// Surfaces tangent at a point where D ≥ 0 on both sides.
    Node(f64, Point3),
    /// Surfaces touching at an isolated point (D ≤ 0 on both sides).
    Isolated(Point3),
    /// A whole fiber lies on the cutter; `true` when the surfaces are
    /// tangent along it.
    Fiber(f64, bool),
}

/// Distinct tangencies very close together would be one higher-order contact
/// whose cluster was split by certified-sign cells inside the band.
fn refuse_split_contacts(contacts: &[f64]) -> Result<(), SsiError> {
    for (i, x) in contacts.iter().enumerate() {
        for y in &contacts[..i] {
            let d = wrap(x - y, 0.0, TAU);
            if d.min(TAU - d) < 1e-3 {
                return Err(SsiError::Ambiguous {
                    what: "tangency points too close to separate",
                    near: None,
                });
            }
        }
    }
    Ok(())
}

fn quadratic(st: &Setup, cf_iv: &Coeffs<Iv>, cf: &Coeffs<f64>) -> Result<Raw, SsiError> {
    let lines = st.fibers.is_lines();
    // Gap scale: |D| / scale ≈ surface gap near a double root.
    let cut = st.cut;
    let fib = st.fibers;
    let band = |u: Iv| -> f64 {
        let p = cf_iv.p.at1(u);
        let q = cf_iv.q.at1(u);
        let w = cf_iv.w.at1(u);
        let scale = if lines {
            let Fibers::Lines { l, .. } = fib else {
                return f64::INFINITY;
            };
            // Point at σ = 0: s* = L q / (w + p).
            let s = q.div(w + p).scale(l);
            let g = if matches!(cut, Quad::Cone { .. }) {
                let x = fib.line_point::<Iv, 1>(Jet::cst(u), Jet::cst(s));
                grad_scale(&cut, [x[0].v(), x[1].v(), x[2].v()])
            } else {
                grad_scale(&cut, [Iv::pt(0.0); 3])
            };
            let sw = if w.mid() >= 0.0 { p } else { -p };
            (w.abs() + sw).scale(2.0) * g
        } else {
            let g = grad_scale(&cut, [Iv::pt(0.0); 3]);
            w.abs().scale(2.0) * g
        };
        let hi = scale.hi();
        if hi.is_finite() {
            EPS_OFF * hi
        } else {
            f64::INFINITY
        }
    };
    let cells = isolate(&cf_iv.d, &band, 0.123_456_789, floor_of(st.ell), BUDGET)
        .map_err(|_| SsiError::Limit("discriminant isolation budget"))?;
    let n = cells.len();
    let side_sign = |i: usize| -> Option<bool> {
        match cells[i % n] {
            Cell::Pos(..) => Some(true),
            Cell::Neg(..) => Some(false),
            _ => None,
        }
    };
    let mut raw = Raw::default();
    let mut nodes: Vec<f64> = Vec::new();
    let mut contacts: Vec<f64> = Vec::new();
    let mut roots: Vec<(f64, bool)> = Vec::new();
    let mut any_pos = false;
    for (i, cell) in cells.iter().enumerate() {
        match *cell {
            Cell::Pos(..) => any_pos = true,
            Cell::Neg(..) => {}
            Cell::Root(a, b, rising) => roots.push((refine_root(&cf.d, a, b), rising)),
            Cell::Crit(a, b) => {
                contacts.push(0.5 * (a + b));
                let left = side_sign(i + n - 1);
                let right = side_sign(i + 1);
                match cluster(st, cf, a, b, left, right)? {
                    ClusterKind::Node(u, p) => {
                        nodes.push(u);
                        raw.nodes.push((u, p));
                        any_pos = true;
                    }
                    ClusterKind::Isolated(p) => raw.singular.push(Singular::Isolated { point: p }),
                    ClusterKind::Fiber(u, tangent) => {
                        if tangent {
                            raw.touching.push(raw.explicit.len());
                        }
                        raw.explicit.push(fiber_component(&st.fibers, u)?);
                    }
                }
            }
        }
    }
    refuse_split_contacts(&contacts)?;
    let mut protos: Vec<Proto> = Vec::new();
    if roots.is_empty() {
        if any_pos {
            if nodes.len().is_multiple_of(2) {
                for sign in [1.0, -1.0] {
                    protos.push(Proto {
                        branch: Branch::Root {
                            sign,
                            nodes: Nodes::of(&nodes),
                        },
                        domain: Domain::Periodic { period: TAU },
                    });
                }
            } else {
                protos.push(Proto {
                    branch: Branch::Root {
                        sign: 1.0,
                        nodes: Nodes::of(&nodes),
                    },
                    domain: Domain::Periodic { period: 2.0 * TAU },
                });
            }
        }
    } else {
        // Cyclic alternation of rising and falling roots.
        let k = roots.len();
        if !k.is_multiple_of(2) {
            return Err(SsiError::Ambiguous {
                what: "odd number of discriminant sign changes",
                near: None,
            });
        }
        for i in 0..k {
            let (u0, rising) = roots[i];
            if !rising {
                continue;
            }
            let (u1, r1) = roots[(i + 1) % k];
            if r1 {
                return Err(SsiError::Ambiguous {
                    what: "discriminant sign changes do not alternate",
                    near: None,
                });
            }
            let u1 = if u1 <= u0 { u1 + TAU } else { u1 };
            let inside: Vec<f64> = nodes
                .iter()
                .map(|&x| wrap(x, u0, TAU))
                .filter(|&x| x > u0 && x < u1)
                .collect();
            protos.push(Proto {
                branch: Branch::Loop {
                    u0,
                    u1,
                    nodes: Nodes::of(&inside),
                },
                domain: Domain::Periodic { period: TAU },
            });
        }
    }
    if lines {
        protos = escapes(st, cf_iv, cf, protos)?;
    }
    raw.protos = protos;
    Ok(raw)
}

/// Decide an unresolved discriminant cluster `[a, b]` with neighbouring
/// signs `left`, `right`.
fn cluster(
    st: &Setup,
    cf: &Coeffs<f64>,
    a: f64,
    b: f64,
    left: Option<bool>,
    right: Option<bool>,
) -> Result<ClusterKind, SsiError> {
    let u = refine_extremum(&cf.d, a, b);
    let (p, q, w) = (cf.p.val(u), cf.q.val(u), cf.w.val(u));
    let host = Quad::of(&st.host_s);
    // A whole fiber on the cutter: p = q = w = 0 within tolerance.
    let fscale = match (&st.fibers, st.cut) {
        (Fibers::Circles { .. }, Quad::Plane { .. }) => 1.0,
        (Fibers::Circles { .. }, Quad::Sphere { r, .. }) => 2.0 * r,
        _ => f64::NAN,
    };
    if fscale.is_finite() {
        let pi = Iv::pt(p).abs() + Iv::pt(q).abs() + Iv::pt(w).abs();
        if pi.hi() <= EPS_ON * fscale {
            if left == Some(true) || right == Some(true) {
                return Err(SsiError::NotSupported {
                    pair: (host.class(), st.cut.class()),
                    reason: "a fiber circle on the cutter crossed by other branches",
                });
            }
            // Transversal (a meridian plane) or tangent (a sphere of the tube's
            // radius centred on its spine) along the whole circle: a circle
            // on both surfaces has one contact angle, so one point decides.
            let u = fiber_angle(cf, u);
            let x = st.fibers.circle_point(u, 1.0);
            let sin = match (host.normal(x.to_array()), st.cut.normal(x.to_array())) {
                (Some(n1), Some(n2)) => n1.cross(n2).norm(),
                _ => f64::NAN,
            };
            if sin + 1e-12 <= ANGLE_TIE {
                return Ok(ClusterKind::Fiber(u, true));
            }
            if sin > ANGLE_DISTINCT {
                return Ok(ClusterKind::Fiber(u, false));
            }
            return Err(SsiError::Ambiguous {
                what: "surfaces nearly tangent along a circle",
                near: Some(x),
            });
        }
    }
    // Tangency point at σ = 0.
    let prep_cf = *cf;
    let x = st
        .fibers
        .point::<f64, 1>(&prep_cf, Jet::cst(u), Jet::cst(0.0));
    let pt = Vec3::new(x[0].v(), x[1].v(), x[2].v());
    let near = Some(pt);
    let gap = st.cut.dist_iv(pt.to_array()).abs() + host.dist_iv(pt.to_array()).abs();
    let normals = match (host.normal(pt.to_array()), st.cut.normal(pt.to_array())) {
        (Some(n1), Some(n2)) => Some(n1.cross(n2).norm()),
        _ => None,
    };
    let Some(sin) = normals else {
        return Err(SsiError::Ambiguous {
            what: "tangency candidate at a singular point of a surface",
            near,
        });
    };
    // The normal deviation is computed in floating point; 1e-12 covers its
    // rounding error with a wide margin.
    let on = gap.hi() <= EPS_ON && sin + 1e-12 <= ANGLE_TIE;
    if !on {
        return Err(SsiError::Ambiguous {
            what: "surfaces nearly tangent (guard band)",
            near,
        });
    }
    match (left, right) {
        (Some(true), Some(true)) => Ok(ClusterKind::Node(u, pt)),
        (Some(false), Some(false)) => Ok(ClusterKind::Isolated(pt)),
        _ => Err(SsiError::Ambiguous {
            what: "higher-order tangency",
            near,
        }),
    }
}

/// Refine the angle of a fiber lying on the cutter, where `p`, `q`, `w`
/// vanish together: `D` has a zero of order up to four there and locates
/// the fiber poorly, while Newton on a coefficient with a simple zero
/// (transversal fiber), or on the derivative of one with a double zero
/// (tangent fiber), is accurate to rounding.
fn fiber_angle(cf: &Coeffs<f64>, u: f64) -> f64 {
    let fs = [cf.p, cf.q, cf.w];
    let d1 = fs.map(|f| f.deriv());
    let d2 = d1.map(|f| f.deriv());
    let steepest = |ds: &[Trig<f64>; 3]| {
        let v = ds.map(|d| d.val(u).abs());
        let i = (0..3).fold(0, |b, i| if v[i] > v[b] { i } else { b });
        (i, v[i])
    };
    let ((i, s1), (j, s2)) = (steepest(&d1), steepest(&d2));
    let (f, df) = if s1 > 1e-2 * s2 {
        (fs[i], d1[i])
    } else {
        (d1[j], d2[j])
    };
    let mut x = u;
    for _ in 0..8 {
        let step = f.val(x) / df.val(x);
        if !step.is_finite() || step.abs() > 1e-2 {
            return u;
        }
        x -= step;
    }
    x
}

/// The fiber at `u` as an explicit component.
fn fiber_component(f: &Fibers, u: f64) -> Result<Component, SsiError> {
    match *f {
        Fibers::Circles { frame, big, small } => {
            let (s, c) = kcore::math::sincos(u);
            let e = frame.x() * c + frame.y() * s;
            let center = frame.origin() + e * big;
            // Circle in the plane spanned by e and the axis.
            let normal = e.cross(frame.z());
            let fr = Frame::new(center, normal, e)
                .map_err(|_| SsiError::InvalidInput("fiber circle frame"))?;
            Ok(Component::Circle(
                Circle::new(fr, small).map_err(|_| SsiError::InvalidInput("fiber circle"))?,
            ))
        }
        Fibers::Lines { .. } => Ok(Component::Line(
            Line::new(ruling_base(f, u), ruling_dir(f, u))
                .map_err(|_| SsiError::InvalidInput("ruling"))?,
        )),
    }
}

/// Split line-fiber components at their escapes to infinity (zeros of `a`).
fn escapes(
    st: &Setup,
    cf_iv: &Coeffs<Iv>,
    cf: &Coeffs<f64>,
    protos: Vec<Proto>,
) -> Result<Vec<Proto>, SsiError> {
    let [a, b, _] = cf_iv.abc.ok_or(SsiError::InvalidInput("abc"))?;
    let [af, _, _] = cf.abc.ok_or(SsiError::InvalidInput("abc"))?;
    let zs = zeros(
        &a,
        &af,
        ANGLE_TIE * ANGLE_TIE,
        ANGLE_DISTINCT * ANGLE_DISTINCT,
        st.ell,
    )?;
    if zs.is_empty() {
        return Ok(protos);
    }
    for z in &zs {
        if b.at1(Iv::pt(z.u)).mig() <= ANGLE_DISTINCT * 2.0 * st.ell {
            return Err(SsiError::Ambiguous {
                what: "ruling asymptotic to the cutter",
                near: None,
            });
        }
    }
    let mut out = Vec::new();
    for pr in protos {
        let curve = SsiCurve {
            host: st.host_s,
            cutter: st.cut_s,
            fibers: st.fibers,
            branch: pr.branch,
            dir: 1.0,
            off: 0.0,
            domain: pr.domain,
            host_first: true,
        };
        let prep = curve.prepare();
        let period = curve.zeta_period();
        let mut es = Vec::new();
        for z in &zs {
            for zeta in preimages(&curve, z.u) {
                let x = prep.point_zeta::<f64, 1>(Jet::cst(zeta));
                let far = (x[0].v().powi(2) + x[1].v().powi(2) + x[2].v().powi(2)).sqrt();
                let far = if far.is_finite() { far } else { f64::INFINITY };
                if far > 1e6 * st.ell {
                    es.push(zeta);
                } else if far > 1e4 * st.ell {
                    return Err(SsiError::Ambiguous {
                        what: "escape branch undecided",
                        near: None,
                    });
                }
            }
        }
        for d in split_by_escapes(es, period) {
            out.push(Proto {
                branch: pr.branch,
                domain: d,
            });
        }
    }
    Ok(out)
}

/// Parameters `ζ` of a component at which the host angle is `u`.
pub(crate) fn preimages(c: &SsiCurve, u: f64) -> Vec<f64> {
    match c.branch {
        Branch::Root { nodes, .. } => {
            let base = wrap(u, 0.0, TAU);
            if nodes.n % 2 == 1 {
                vec![base, base + TAU]
            } else {
                vec![base]
            }
        }
        Branch::Graph { .. } => vec![wrap(u, 0.0, TAU)],
        Branch::Loop { u0, u1, .. } => {
            let uu = wrap(u, u0, TAU);
            if uu <= u0 || uu >= u1 {
                return Vec::new();
            }
            let (m, h) = (0.5 * (u0 + u1), 0.5 * (u1 - u0));
            let t = asin((uu - m) / h);
            vec![wrap(t, 0.0, TAU), wrap(core::f64::consts::PI - t, 0.0, TAU)]
        }
    }
}

/// Orient, reduce planar components to conics, and resolve node tangents.
fn finish(st: &Setup, raw: Raw) -> Result<Section, SsiError> {
    let (first, second) = if st.host_first {
        (Quad::of(&st.host_s), st.cut)
    } else {
        (st.cut, Quad::of(&st.host_s))
    };
    let mut comps: Vec<Component> = Vec::new();
    let mut singular = raw.singular;
    for (i, c) in raw.explicit.into_iter().enumerate() {
        let c = super::orient_conic(c, &first, &second);
        if raw.touching.contains(&i) {
            singular.push(Singular::Touch {
                component: comps.len(),
            });
        }
        comps.push(c);
    }
    let mut curves: Vec<SsiCurve> = Vec::new();
    for pr in &raw.protos {
        let mut curve = SsiCurve {
            host: st.host_s,
            cutter: st.cut_s,
            fibers: st.fibers,
            branch: pr.branch,
            dir: 1.0,
            off: 0.0,
            domain: pr.domain,
            host_first: true,
        };
        if let Domain::Open { lo, hi } = pr.domain {
            curve.domain = Domain::Open { lo, hi };
        }
        let curve = orient(curve, &first, &second, st.host_first);
        curves.push(curve);
    }
    // Node tangents from the branches through each node.
    for (u, p) in &raw.nodes {
        let mut tangents = Vec::new();
        for c in &curves {
            let prep = c.prepare();
            for zeta in preimages(c, *u) {
                let t = c.t_of(zeta);
                let t = match c.domain {
                    Domain::Periodic { period } => wrap(t, 0.0, period),
                    Domain::Open { .. } => t,
                };
                let x = prep.eval(t);
                if (x - *p).norm() <= 1e-6 * st.ell.max(1.0)
                    && let Some(d) = prep.derivs(t, 1).d[1].normalized()
                {
                    tangents.push(d);
                }
            }
        }
        // Several fiber angles can map to one point (a cone apex): merge.
        let same = singular.iter_mut().find_map(|x| match x {
            Singular::Node { point, tangents } if (*point - *p).norm() <= EPS_ON => Some(tangents),
            _ => None,
        });
        match same {
            Some(existing) => {
                for d in tangents {
                    if existing.iter().all(|e| (*e - d).norm() > 1e-9) {
                        existing.push(d);
                    }
                }
            }
            None => singular.push(Singular::Node {
                point: *p,
                tangents,
            }),
        }
    }
    for c in curves {
        comps.push(conic::reduce(c, st)?);
    }
    Ok(Section {
        components: comps,
        singular,
    })
}

/// Choose `dir` so that `dP/dt` follows `n_first × n_second`.
pub(crate) fn orient(mut c: SsiCurve, first: &Quad, second: &Quad, host_first: bool) -> SsiCurve {
    let prep = c.prepare();
    let t = match c.domain {
        Domain::Periodic { period } => 0.37 * period,
        Domain::Open { lo, hi } => lo + 0.5 * (hi - lo),
    };
    let d = prep.derivs(t, 1);
    let x = d.d[0].to_array();
    let s = match (first.normal(x), second.normal(x)) {
        (Some(a), Some(b)) => a.cross(b).dot(d.d[1]),
        _ => 1.0,
    };
    c.host_first = host_first;
    if s < 0.0 {
        c.dir = -1.0;
        if let Domain::Open { lo, hi } = c.domain {
            c.domain = Domain::Open { lo: -hi, hi: -lo };
        }
    }
    c
}
