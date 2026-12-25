//! Certified relations and intersections between internal carriers.
//!
//! Every function dispatches only on geometry class pairs and answers with a
//! three-way verdict: certified relation, certified non-relation, or an
//! explicit ambiguity that the caller turns into a refusal. Angular
//! deviations are converted into linear ones over the relevant extent
//! ([`Extent::len`] for unbounded carriers, the radius for circles).
//!
//! Surfaces of revolution (cylinders, cones, spheres, tori) meet through
//! their meridian profiles ([`crate::geom_rev`]); curve/surface crossings
//! without a closed form go through certified root isolation
//! ([`crate::geom_roots`]).

use crate::geom::{Curve, Fr, Surface, TAU};
use crate::geom_roots::{Cell, MAX_PIECES, Root, curve_surface_roots_at};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, iabs, ipt, isqrt};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// The region of interest: the bounding box of both operands.
#[derive(Debug, Clone, Copy)]
pub struct Extent {
    /// Box center.
    pub center: Vec3,
    /// Box diagonal length (at least a millimetre).
    pub len: f64,
}

/// Three-way verdict of a relation test.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rel {
    /// Certified related (coincident / contained).
    Yes,
    /// Certified unrelated.
    No,
    /// Not certifiable; carries the predicate name.
    Ambiguous(&'static str),
}

/// Verdict from a deviation enclosure `dev` (offset at a reference point)
/// and a tilt enclosure (`|sin angle| · lever`).
pub fn rel_from(dev: Interval, tilt: Interval, what: &'static str) -> Rel {
    let dev = iabs(dev);
    if dev.hi() + tilt.hi() <= EPS_ON {
        Rel::Yes
    } else if tilt.lo() > EPS_OFF || dev.lo() - tilt.hi() > EPS_OFF {
        Rel::No
    } else {
        Rel::Ambiguous(what)
    }
}

/// Verdict from the sum of independent non-negative deviations.
fn rel_sum(parts: &[Interval], what: &'static str) -> Rel {
    let mut hi = 0.0;
    for p in parts {
        if p.lo() > EPS_OFF {
            return Rel::No;
        }
        hi += p.hi();
    }
    if hi <= EPS_ON {
        Rel::Yes
    } else {
        Rel::Ambiguous(what)
    }
}

pub(crate) fn iv(v: Vec3) -> IVec3 {
    IVec3::of(v)
}

/// Point of the line through `o` with unit direction `d` nearest `c`.
pub fn foot(o: Vec3, d: Vec3, c: Vec3) -> Vec3 {
    o + d * (c - o).dot(d)
}

/// Enclosure of the distance from `p` to the axis line `(o, a)`.
pub fn axis_dist(p: Vec3, o: Vec3, a: Vec3) -> Interval {
    let w = IVec3::diff(p, o);
    let t = w.dot(iv(a));
    w.sub(iv(a).scale(t)).norm()
}

pub(crate) fn mid(i: Interval) -> f64 {
    i.lo().midpoint(i.hi())
}

/// Sample points of a curve over the region of interest.
fn samples(c: &Curve, ext: &Extent) -> Vec<Vec3> {
    if c.is_closed() {
        (0..32).map(|k| c.eval(TAU * f64::from(k) / 32.0)).collect()
    } else {
        let tc = c.param(ext.center);
        (0..=16)
            .map(|k| c.eval(tc + ext.len * (f64::from(k) / 8.0 - 1.0)))
            .collect()
    }
}

/// Verdict from sampled distances. The deviation of a carrier of one class
/// from a carrier or surface of another is a trigonometric polynomial of
/// degree at most four in the curve parameter (a quadratic along a line), so
/// thirty-two samples within half the coincidence threshold bound it
/// everywhere well inside the threshold, and one certified far sample
/// separates.
fn sampled(pts: &[Vec3], dist: impl Fn(Vec3) -> Interval, what: &'static str) -> Rel {
    let mut all_on = true;
    for &p in pts {
        let d = iabs(dist(p));
        if d.lo() > EPS_OFF {
            return Rel::No;
        }
        if d.hi() > 0.5 * EPS_ON {
            all_on = false;
        }
    }
    if all_on {
        Rel::Yes
    } else {
        Rel::Ambiguous(what)
    }
}

/// Whether two surfaces are the same support.
pub fn same_surface(s: &Surface, t: &Surface, ext: &Extent) -> Rel {
    match (s, t) {
        (Surface::Plane(f), Surface::Plane(g)) => {
            let q = ext.center - g.z * (ext.center - g.o).dot(g.z);
            let dev = IVec3::diff(q, f.o).dot(iv(f.z));
            let tilt = iv(f.z).cross(iv(g.z)).norm() * ipt(ext.len);
            rel_from(dev, tilt, "plane coincidence")
        }
        (Surface::Cyl(f, r), Surface::Cyl(g, rr)) => {
            let tilt = iv(f.z).cross(iv(g.z)).norm() * ipt(ext.len);
            let q = foot(g.o, g.z, ext.center);
            let off = axis_dist(q, f.o, f.z);
            let dr = iabs(ipt(*r) - ipt(*rr));
            let dev = off + dr;
            if dev.hi() + tilt.hi() <= EPS_ON {
                Rel::Yes
            } else if tilt.lo() > EPS_OFF || dr.lo() > EPS_OFF || off.lo() - tilt.hi() > EPS_OFF {
                Rel::No
            } else {
                Rel::Ambiguous("cylinder coincidence")
            }
        }
        (Surface::Sphere(f, r), Surface::Sphere(g, rr)) => rel_sum(
            &[IVec3::diff(f.o, g.o).norm(), iabs(ipt(*r) - ipt(*rr))],
            "sphere coincidence",
        ),
        (Surface::Cone(c), Surface::Cone(d)) => rel_sum(
            &[
                IVec3::diff(c.apex(), d.apex()).norm(),
                iv(c.f.z).cross(iv(d.f.z)).norm() * ipt(ext.len),
                iabs(ipt(c.sa) - ipt(d.sa)) * ipt(ext.len),
            ],
            "cone coincidence",
        ),
        (Surface::Torus(f, a, b), Surface::Torus(g, aa, bb)) => rel_sum(
            &[
                IVec3::diff(f.o, g.o).norm(),
                iv(f.z).cross(iv(g.z)).norm() * ipt(*a + *b),
                iabs(ipt(*a) - ipt(*aa)),
                iabs(ipt(*b) - ipt(*bb)),
            ],
            "torus coincidence",
        ),
        _ => Rel::No,
    }
}

/// Whether two curves are the same carrier.
pub fn same_curve(c: &Curve, d: &Curve, ext: &Extent) -> Rel {
    match (c, d) {
        (Curve::Line { o, d: u }, Curve::Line { o: o2, d: u2 }) => {
            let tilt = iv(*u).cross(iv(*u2)).norm() * ipt(ext.len);
            let q = foot(*o2, *u2, ext.center);
            rel_from(axis_dist(q, *o, *u), tilt, "line coincidence")
        }
        (Curve::Circle(f, r), Curve::Circle(g, rr)) => {
            let dc = IVec3::diff(f.o, g.o).norm();
            let dr = iabs(ipt(*r) - ipt(*rr));
            let tilt = iv(f.z).cross(iv(g.z)).norm() * ipt(*r);
            let sum = dc + dr + tilt;
            if sum.hi() <= EPS_ON {
                Rel::Yes
            } else if dc.lo() > EPS_OFF || dr.lo() > EPS_OFF || tilt.lo() > EPS_OFF {
                Rel::No
            } else {
                Rel::Ambiguous("circle coincidence")
            }
        }
        (Curve::Line { .. }, _) | (_, Curve::Line { .. }) => Rel::No,
        _ => {
            // Closed curves with at least one ellipse: compare points.
            let rel = sampled(&samples(c, ext), |p| d.dist_full(p), "ellipse coincidence");
            let same_class = matches!((c, d), (Curve::Ellipse(..), Curve::Ellipse(..)));
            match rel {
                Rel::Yes if !same_class => Rel::Ambiguous("ellipse coincides with a circle"),
                other => other,
            }
        }
    }
}

/// Whether a curve lies in a surface.
pub fn curve_in_surface(c: &Curve, s: &Surface, ext: &Extent) -> Rel {
    match (c, s) {
        (Curve::Line { o, d }, Surface::Plane(f)) => {
            let q = foot(*o, *d, ext.center);
            let dev = IVec3::diff(q, f.o).dot(iv(f.z));
            let tilt = iabs(iv(*d).dot(iv(f.z))) * ipt(ext.len);
            rel_from(dev, tilt, "line in plane")
        }
        (Curve::Line { o, d }, Surface::Cyl(f, r)) => {
            let q = foot(*o, *d, ext.center);
            let dev = axis_dist(q, f.o, f.z) - ipt(*r);
            let tilt = iv(*d).cross(iv(f.z)).norm() * ipt(ext.len);
            rel_from(dev, tilt, "line on cylinder")
        }
        (Curve::Circle(g, rr), Surface::Plane(f)) => {
            let dev = IVec3::diff(g.o, f.o).dot(iv(f.z));
            let tilt = iv(g.z).cross(iv(f.z)).norm() * ipt(*rr);
            rel_from(dev, tilt, "circle in plane")
        }
        (Curve::Circle(g, rr), Surface::Cyl(f, r)) => {
            let off = axis_dist(g.o, f.o, f.z);
            let dr = iabs(ipt(*rr) - ipt(*r));
            let tilt = iv(g.z).cross(iv(f.z)).norm() * ipt(*rr);
            let sum = off + dr + tilt;
            if sum.hi() <= EPS_ON {
                Rel::Yes
            } else if off.lo() > EPS_OFF || dr.lo() > EPS_OFF || tilt.lo() > EPS_OFF {
                Rel::No
            } else {
                Rel::Ambiguous("circle on cylinder")
            }
        }
        (Curve::Ellipse(g, a, _), Surface::Plane(f)) => {
            let dev = IVec3::diff(g.o, f.o).dot(iv(f.z));
            let tilt = iv(g.z).cross(iv(f.z)).norm() * ipt(*a);
            rel_from(dev, tilt, "ellipse in plane")
        }
        _ => sampled(&samples(c, ext), |p| s.signed_dist(p), "curve on surface"),
    }
}

/// A tangential contact between two supports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Tangency {
    /// Tangent along a curve.
    Curve(Curve),
    /// Tangent at an isolated point.
    Point(Vec3),
}

/// Outcome of intersecting two distinct supports.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfMeet {
    /// Transversal intersection curves and tangential contacts (both
    /// possibly empty).
    Meet {
        /// Transversal intersection curves.
        curves: Vec<Curve>,
        /// Tangential contacts.
        tangents: Vec<Tangency>,
        /// Points where two of the curves cross each other (the supports
        /// touch there); each is a vertex of both curves.
        crossings: Vec<Vec3>,
    },
    /// The intersection is a curve class outside lines, circles and
    /// ellipses.
    NonRepresentable(&'static str),
    /// Not certifiable.
    Ambiguous(&'static str),
}

impl SurfMeet {
    /// No intersection.
    pub fn none() -> SurfMeet {
        SurfMeet::Meet {
            curves: Vec::new(),
            tangents: Vec::new(),
            crossings: Vec::new(),
        }
    }

    /// Transversal curves only.
    pub fn curves(curves: Vec<Curve>) -> SurfMeet {
        SurfMeet::Meet {
            curves,
            tangents: Vec::new(),
            crossings: Vec::new(),
        }
    }

    /// One tangential contact.
    pub fn tangent(t: Tangency) -> SurfMeet {
        SurfMeet::Meet {
            curves: Vec::new(),
            tangents: vec![t],
            crossings: Vec::new(),
        }
    }
}

/// Intersect two distinct supports.
pub fn surface_meet(s: &Surface, t: &Surface, ext: &Extent) -> SurfMeet {
    match (s, t) {
        (Surface::Plane(f), Surface::Plane(g)) => plane_plane(f, g, ext),
        (Surface::Plane(f), Surface::Cyl(g, r)) | (Surface::Cyl(g, r), Surface::Plane(f)) => {
            plane_cyl(f, g, *r, ext)
        }
        (Surface::Cyl(f, r), Surface::Cyl(g, rr)) => cyl_cyl(f, *r, g, *rr, ext),
        _ => crate::geom_rev::rev_meet(s, t, ext),
    }
}

fn plane_plane(f: &Fr, g: &Fr, ext: &Extent) -> SurfMeet {
    let cr = f.z.cross(g.z);
    let sin = cr.norm();
    if sin * ext.len <= EPS_OFF {
        let q = ext.center - g.z * (ext.center - g.o).dot(g.z);
        let dev = iabs(IVec3::diff(q, f.o).dot(iv(f.z)));
        let tilt = ipt(sin) * ipt(ext.len);
        if dev.lo() - tilt.hi() > EPS_OFF {
            return SurfMeet::none();
        }
        return SurfMeet::Ambiguous("near-parallel planes");
    }
    let d = cr / sin;
    let h1 = f.o.dot(f.z);
    let h2 = g.o.dot(g.z);
    let p = (g.z.cross(cr) * h1 + cr.cross(f.z) * h2) / (sin * sin);
    let o = foot(p, d, ext.center);
    SurfMeet::curves(vec![Curve::Line { o, d }])
}

pub(crate) fn plane_cyl(f: &Fr, g: &Fr, r: f64, ext: &Extent) -> SurfMeet {
    let n = f.z;
    let a = g.z;
    let perp_tilt = n.cross(a).norm() * r;
    let par_tilt = n.dot(a).abs() * ext.len;
    if perp_tilt <= EPS_ON * 0.5 {
        // Plane perpendicular to the axis: one circle, parameterized like
        // the cylinder's angle.
        let den = a.dot(n);
        let t = (f.o - g.o).dot(n) / den;
        let c = g.o + a * t;
        return SurfMeet::curves(vec![Curve::Circle(Fr { o: c, ..*g }, r)]);
    }
    if par_tilt <= EPS_ON * 0.5 {
        let delta = IVec3::diff(g.o, f.o).dot(iv(n));
        let dm = mid(delta);
        let foot_pt = g.o - n * dm;
        let Some(e) = a.cross(n).normalized() else {
            return SurfMeet::Ambiguous("plane parallel to axis");
        };
        let diff = iabs(delta) - ipt(r);
        let mk = |p: Vec3| Curve::Line {
            o: foot(p, a, ext.center),
            d: a,
        };
        if diff.hi() < -EPS_OFF {
            let w = (r * r - dm * dm).max(0.0).sqrt();
            return SurfMeet::curves(vec![mk(foot_pt + e * w), mk(foot_pt - e * w)]);
        }
        if diff.lo() > EPS_OFF {
            return SurfMeet::none();
        }
        if iabs(diff).hi() <= EPS_ON {
            return SurfMeet::tangent(Tangency::Curve(mk(foot_pt)));
        }
        return SurfMeet::Ambiguous("plane near tangent to cylinder");
    }
    if par_tilt <= EPS_OFF {
        return SurfMeet::Ambiguous("plane nearly parallel to a cylinder axis");
    }
    // Oblique plane: an ellipse centred where the axis pierces the plane,
    // minor radius `r` across the axis, major radius `r / |cos|` along the
    // axis's projection into the plane.
    let den = a.dot(n);
    let center = g.o + a * ((f.o - g.o).dot(n) / den);
    let Some(major_dir) = (a - n * den).normalized() else {
        return SurfMeet::Ambiguous("oblique plane/cylinder frame");
    };
    let minor_dir = n.cross(major_dir);
    let major = (r / den.abs()).max(r);
    SurfMeet::curves(vec![Curve::Ellipse(
        Fr {
            o: center,
            x: major_dir,
            y: minor_dir,
            z: n,
        },
        major,
        r,
    )])
}

fn cyl_cyl(f: &Fr, r1: f64, g: &Fr, r2: f64, ext: &Extent) -> SurfMeet {
    let cr = f.z.cross(g.z);
    let sin = cr.norm();
    if sin * ext.len <= EPS_ON * 0.5 {
        let q = g.o - f.z * (g.o - f.o).dot(f.z);
        let dd = axis_dist(q, f.o, f.z);
        if dd.hi() <= EPS_ON {
            return SurfMeet::none();
        }
        let sum = ipt(r1) + ipt(r2);
        let dif = iabs(ipt(r1) - ipt(r2));
        if dd.lo() > sum.hi() + EPS_OFF || dd.hi() < dif.lo() - EPS_OFF {
            return SurfMeet::none();
        }
        let dm = mid(dd);
        let Some(u) = (q - f.o).normalized() else {
            return SurfMeet::Ambiguous("parallel cylinder axes");
        };
        let along = (dm * dm + r1 * r1 - r2 * r2) / (2.0 * dm);
        let mk = |p: Vec3| Curve::Line {
            o: foot(p, f.z, ext.center),
            d: f.z,
        };
        if dd.lo() > dif.hi() + EPS_OFF && dd.hi() < sum.lo() - EPS_OFF {
            let hh = (r1 * r1 - along * along).max(0.0).sqrt();
            let v = f.z.cross(u);
            let base = f.o + u * along;
            return SurfMeet::curves(vec![mk(base + v * hh), mk(base - v * hh)]);
        }
        if iabs(dd - sum).hi() <= EPS_ON || iabs(dd - dif).hi() <= EPS_ON {
            return SurfMeet::tangent(Tangency::Curve(mk(f.o + u * along)));
        }
        return SurfMeet::Ambiguous("parallel cylinders near tangency");
    }
    // Non-parallel axes: disjoint when the axes are farther apart than the
    // radii allow anywhere.
    let w = IVec3::diff(g.o, f.o);
    if let Some(dist) = iabs(w.dot(iv(cr))).checked_div(iv(cr).norm())
        && dist.lo() > r1 + r2 + EPS_OFF
    {
        return SurfMeet::none();
    }
    let (s, t) = (Surface::Cyl(*f, r1), Surface::Cyl(*g, r2));
    crate::geom_rev::inscribed_sphere(&s, &t, ext).unwrap_or(SurfMeet::NonRepresentable(
        "crossing cylinders (non-parallel axes)",
    ))
}

/// Kind of a curve/surface intersection point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointKind {
    /// Transversal crossing.
    Transversal,
    /// Tangential touch.
    Tangent,
}

/// Outcome of intersecting a carrier with a support that does not contain
/// it.
#[derive(Debug, Clone, PartialEq)]
pub enum CurveMeet {
    /// Intersection points.
    Points(Vec<(Vec3, PointKind)>),
    /// Not certifiable.
    Ambiguous(&'static str),
}

/// Intersect a curve with a surface known not to contain it.
pub fn curve_meet(c: &Curve, s: &Surface, ext: &Extent) -> CurveMeet {
    curve_meet_in(c, s, ext, &[], MAX_PIECES)
}

/// [`curve_meet`] where only crossings inside the region `relevant` matter
/// (a union of [`Cell`]s; all when empty): root isolation skips the rest of the curve, so double
/// roots there do not refuse, and stops after `budget` pieces per range.
/// Closed forms report every crossing.
pub fn curve_meet_in(
    c: &Curve,
    s: &Surface,
    ext: &Extent,
    relevant: &[Cell],
    budget: usize,
) -> CurveMeet {
    if let Some(meet) = curve_meet_closed(c, s, ext) {
        return meet;
    }
    match roots_meet(c, s, ext, &[], relevant, budget) {
        CurveMeet::Ambiguous(_) => CurveMeet::Ambiguous("curve near tangent to surface"),
        pts => pts,
    }
}

/// [`curve_meet`] for the class pairs with a closed form, whose answer does
/// not depend on a region of interest; `None` for the pairs that need root
/// isolation.
pub fn curve_meet_closed(c: &Curve, s: &Surface, ext: &Extent) -> Option<CurveMeet> {
    Some(match (c, s) {
        (Curve::Line { o, d }, Surface::Plane(f)) => line_plane(*o, *d, f, ext),
        (Curve::Line { o, d }, Surface::Cyl(f, r)) => line_cyl(*o, *d, f, *r),
        (Curve::Line { o, d }, Surface::Sphere(f, r)) => line_sphere(*o, *d, f, *r),
        (Curve::Line { o, d }, Surface::Cone(k)) if d.cross(k.f.z).norm() <= 1e-12 => {
            line_along_cone_axis(*o, k)
        }
        (Curve::Circle(g, rr), Surface::Plane(f)) => {
            planar_closed_plane(g, *rr * g.x.dot(f.z), *rr * g.y.dot(f.z), *rr, *rr, f)
        }
        (Curve::Ellipse(g, a, b), Surface::Plane(f)) => {
            planar_closed_plane(g, *a * g.x.dot(f.z), *b * g.y.dot(f.z), *a, *b, f)
        }
        (Curve::Circle(g, rr), Surface::Cyl(f, r))
            if g.z.cross(f.z).norm() * rr <= EPS_ON * 0.5 =>
        {
            circle_cyl(g, *rr, f, *r)
        }
        _ => return None,
    })
}

/// Crossings of a curve with a surface that does not contain it, when some
/// contacts are at `known` points (certified on both, typically where the
/// curve touches the surface at a vertex of the arrangement): certified
/// isolation away from certified contact cores around the known points
/// ([`crate::geom_roots::curve_surface_roots_at`]). Known contacts are
/// reported at the known points, as tangential.
pub fn curve_meet_at(
    c: &Curve,
    s: &Surface,
    ext: &Extent,
    known: &[Vec3],
    relevant: &[Cell],
) -> CurveMeet {
    roots_meet(c, s, ext, known, relevant, MAX_PIECES)
}

fn roots_meet(
    c: &Curve,
    s: &Surface,
    ext: &Extent,
    known: &[Vec3],
    relevant: &[Cell],
    budget: usize,
) -> CurveMeet {
    let (t0, t1) = if c.is_closed() {
        (0.0, TAU)
    } else {
        let tc = c.param(ext.center);
        (tc - 2.0 * ext.len, tc + 2.0 * ext.len)
    };
    let ts: Vec<f64> = known.iter().map(|&p| c.param(p)).collect();
    match curve_surface_roots_at(c, s, (t0, t1), &ts, 1e-3 * ext.len, relevant, budget) {
        Some(rs) => CurveMeet::Points(
            rs.into_iter()
                .map(|r| match r {
                    Root::Isolated(t) => (c.eval(t), PointKind::Transversal),
                    Root::Known(i) => (known[i], PointKind::Tangent),
                })
                .collect(),
        ),
        None => CurveMeet::Ambiguous("curve near tangent to surface"),
    }
}

fn line_plane(o: Vec3, d: Vec3, f: &Fr, ext: &Extent) -> CurveMeet {
    let den = d.dot(f.z);
    let s0 = (o - f.o).dot(f.z);
    if den.abs() * ext.len <= EPS_OFF {
        if den.abs() < 1e-300 {
            return CurveMeet::Points(vec![]);
        }
        let t = -s0 / den;
        if t.abs() > 4.0 * ext.len + (ext.center - o).norm() {
            return CurveMeet::Points(vec![]);
        }
        return CurveMeet::Ambiguous("near-parallel line/plane");
    }
    let t = -s0 / den;
    CurveMeet::Points(vec![(o + d * t, PointKind::Transversal)])
}

/// Roots of `qa t² + qb t + qc` for a line whose certified distance gap to
/// a round surface (signed: negative when the line passes inside) is `gap`.
fn gap_quadratic(o: Vec3, d: Vec3, gap: Interval, q: [f64; 3], what: &'static str) -> CurveMeet {
    let [qa, qb, qc] = q;
    if gap.lo() > EPS_OFF {
        return CurveMeet::Points(vec![]);
    }
    if iabs(gap).hi() <= EPS_ON {
        let t = -qb / (2.0 * qa);
        return CurveMeet::Points(vec![(o + d * t, PointKind::Tangent)]);
    }
    if gap.hi() < -EPS_OFF {
        let disc = (qb * qb - 4.0 * qa * qc).max(0.0).sqrt();
        let sg = if qb >= 0.0 { 1.0 } else { -1.0 };
        let qq = -0.5 * (qb + sg * disc);
        let (t1, t2) = if qq != 0.0 {
            (qq / qa, qc / qq)
        } else {
            (disc / (2.0 * qa), -disc / (2.0 * qa))
        };
        return CurveMeet::Points(vec![
            (o + d * t1, PointKind::Transversal),
            (o + d * t2, PointKind::Transversal),
        ]);
    }
    CurveMeet::Ambiguous(what)
}

fn line_cyl(o: Vec3, d: Vec3, f: &Fr, r: f64) -> CurveMeet {
    let a = f.z;
    let cr = d.cross(a);
    if cr.norm() <= 1e-12 {
        return CurveMeet::Points(vec![]);
    }
    let Some(delta) = iabs(IVec3::diff(o, f.o).dot(iv(cr))).checked_div(iv(cr).norm()) else {
        return CurveMeet::Ambiguous("line/cylinder distance");
    };
    let w = o - f.o;
    let wp = w - a * w.dot(a);
    let dp = d - a * d.dot(a);
    let q = [dp.dot(dp), 2.0 * wp.dot(dp), wp.dot(wp) - r * r];
    gap_quadratic(o, d, delta - ipt(r), q, "line near tangent to cylinder")
}

/// A line parallel to a cone's axis at distance `δ` meets the double cone
/// where `|r + h·tan α| = δ`: two transversal points, or, on the axis, only
/// the apex, which no cone face contains (regular-face convention), so no
/// event.
fn line_along_cone_axis(o: Vec3, k: &crate::geom::ConeG) -> CurveMeet {
    let l = k.f.local(o);
    let delta = isqrt(ipt(l.x).square() + ipt(l.y).square());
    if delta.hi() <= EPS_ON {
        return CurveMeet::Points(vec![]);
    }
    if delta.lo() <= EPS_OFF {
        return CurveMeet::Ambiguous("line near a cone apex");
    }
    let d = mid(delta);
    let t = k.tan();
    let pts = [d, -d]
        .into_iter()
        .map(|s| {
            let h = (s - k.r) / t;
            (k.f.at(l.x, l.y, h), PointKind::Transversal)
        })
        .collect();
    CurveMeet::Points(pts)
}

fn line_sphere(o: Vec3, d: Vec3, f: &Fr, r: f64) -> CurveMeet {
    let gap = axis_dist(f.o, o, d) - ipt(r);
    let w = o - f.o;
    let q = [d.dot(d), 2.0 * w.dot(d), w.dot(w) - r * r];
    gap_quadratic(o, d, gap, q, "line near tangent to sphere")
}

/// Crossings of a planar closed curve `t ↦ g.o + (a cos t, b sin t)` with a
/// plane, where `(ka, kb)` are the plane-normal components of the two
/// semi-axis vectors and `(a, b)` the semi-axes.
fn planar_closed_plane(g: &Fr, ka: f64, kb: f64, a: f64, b: f64, f: &Fr) -> CurveMeet {
    let s0 = (g.o - f.o).dot(f.z);
    let k = (ka * ka + kb * kb).sqrt();
    if k <= 1e-15 {
        return CurveMeet::Points(vec![]);
    }
    let gap = iabs(ipt(s0)) - isqrt(ipt(ka).square() + ipt(kb).square());
    let phi = kcore::math::atan2(kb, ka);
    let at = |t: f64| {
        let (s, c) = kcore::math::sincos(t);
        g.o + g.x * (a * c) + g.y * (b * s)
    };
    if gap.lo() > EPS_OFF {
        return CurveMeet::Points(vec![]);
    }
    if iabs(gap).hi() <= EPS_ON {
        let t = if s0 < 0.0 {
            phi
        } else {
            phi + core::f64::consts::PI
        };
        return CurveMeet::Points(vec![(at(t), PointKind::Tangent)]);
    }
    if gap.hi() < -EPS_OFF {
        let beta = kcore::math::atan2((k * k - s0 * s0).max(0.0).sqrt(), -s0);
        return CurveMeet::Points(vec![
            (at(phi + beta), PointKind::Transversal),
            (at(phi - beta), PointKind::Transversal),
        ]);
    }
    CurveMeet::Ambiguous("closed curve near tangent to plane")
}

fn circle_cyl(g: &Fr, rr: f64, f: &Fr, r: f64) -> CurveMeet {
    let dc = axis_dist(g.o, f.o, f.z);
    if dc.hi() <= EPS_ON {
        return CurveMeet::Points(vec![]);
    }
    let sum = ipt(rr) + ipt(r);
    let dif = iabs(ipt(rr) - ipt(r));
    if dc.lo() > sum.hi() + EPS_OFF || dc.hi() < dif.lo() - EPS_OFF {
        return CurveMeet::Points(vec![]);
    }
    let q = foot(f.o, f.z, g.o);
    let Some(u) = (q - g.o).normalized() else {
        return CurveMeet::Ambiguous("circle/cylinder centers");
    };
    let dm = mid(dc);
    let along = (dm * dm + rr * rr - r * r) / (2.0 * dm);
    let v = g.z.cross(u);
    if dc.lo() > dif.hi() + EPS_OFF && dc.hi() < sum.lo() - EPS_OFF {
        let hh = (rr * rr - along * along).max(0.0).sqrt();
        let base = g.o + u * along;
        return CurveMeet::Points(vec![
            (base + v * hh, PointKind::Transversal),
            (base - v * hh, PointKind::Transversal),
        ]);
    }
    if iabs(dc - sum).hi() <= EPS_ON || iabs(dc - dif).hi() <= EPS_ON {
        return CurveMeet::Points(vec![(g.o + u * along, PointKind::Tangent)]);
    }
    CurveMeet::Ambiguous("circle near tangent to cylinder")
}
