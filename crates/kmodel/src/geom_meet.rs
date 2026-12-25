//! Certified relations and intersections between internal carriers.
//!
//! Every function dispatches only on geometry class pairs and answers with a
//! three-way verdict: certified relation, certified non-relation, or an
//! explicit ambiguity that the caller turns into a refusal. Angular
//! deviations are converted into linear ones over the relevant extent
//! ([`Extent::len`] for unbounded carriers, the radius for circles).

use crate::geom::{Curv, Fr, Surf};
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
fn rel_from(dev: Interval, tilt: Interval, what: &'static str) -> Rel {
    let dev = iabs(dev);
    if dev.hi() + tilt.hi() <= EPS_ON {
        Rel::Yes
    } else if tilt.lo() > EPS_OFF || dev.lo() - tilt.hi() > EPS_OFF {
        Rel::No
    } else {
        Rel::Ambiguous(what)
    }
}

fn iv(v: Vec3) -> IVec3 {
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

fn mid(i: Interval) -> f64 {
    i.lo().midpoint(i.hi())
}

/// Whether two surfaces are the same support.
pub fn same_surface(s: &Surf, t: &Surf, ext: &Extent) -> Rel {
    match (s, t) {
        (Surf::Plane(f), Surf::Plane(g)) => {
            let q = ext.center - g.z * (ext.center - g.o).dot(g.z);
            let dev = IVec3::diff(q, f.o).dot(iv(f.z));
            let tilt = iv(f.z).cross(iv(g.z)).norm() * ipt(ext.len);
            rel_from(dev, tilt, "plane coincidence")
        }
        (Surf::Cyl(f, r), Surf::Cyl(g, rr)) => {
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
        _ => Rel::No,
    }
}

/// Whether two curves are the same carrier.
pub fn same_curve(c: &Curv, d: &Curv, ext: &Extent) -> Rel {
    match (c, d) {
        (Curv::Line { o, d: u }, Curv::Line { o: o2, d: u2 }) => {
            let tilt = iv(*u).cross(iv(*u2)).norm() * ipt(ext.len);
            let q = foot(*o2, *u2, ext.center);
            rel_from(axis_dist(q, *o, *u), tilt, "line coincidence")
        }
        (Curv::Circle(f, r), Curv::Circle(g, rr)) => {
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
        _ => Rel::No,
    }
}

/// Whether a curve lies in a surface.
pub fn curve_in_surface(c: &Curv, s: &Surf, ext: &Extent) -> Rel {
    match (c, s) {
        (Curv::Line { o, d }, Surf::Plane(f)) => {
            let q = foot(*o, *d, ext.center);
            let dev = IVec3::diff(q, f.o).dot(iv(f.z));
            let tilt = iabs(iv(*d).dot(iv(f.z))) * ipt(ext.len);
            rel_from(dev, tilt, "line in plane")
        }
        (Curv::Line { o, d }, Surf::Cyl(f, r)) => {
            let q = foot(*o, *d, ext.center);
            let dev = axis_dist(q, f.o, f.z) - ipt(*r);
            let tilt = iv(*d).cross(iv(f.z)).norm() * ipt(ext.len);
            rel_from(dev, tilt, "line on cylinder")
        }
        (Curv::Circle(g, rr), Surf::Plane(f)) => {
            let dev = IVec3::diff(g.o, f.o).dot(iv(f.z));
            let tilt = iv(g.z).cross(iv(f.z)).norm() * ipt(*rr);
            rel_from(dev, tilt, "circle in plane")
        }
        (Curv::Circle(g, rr), Surf::Cyl(f, r)) => {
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
    }
}

/// Outcome of intersecting two distinct supports.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfMeet {
    /// No intersection near the extent.
    None,
    /// Transversal intersection curves.
    Curves(Vec<Curv>),
    /// A tangential contact along this line.
    Tangent(Curv),
    /// The intersection is a curve class outside lines and circles.
    NonRepresentable(&'static str),
    /// Not certifiable.
    Ambiguous(&'static str),
}

/// Intersect two distinct supports.
pub fn surface_meet(s: &Surf, t: &Surf, ext: &Extent) -> SurfMeet {
    match (s, t) {
        (Surf::Plane(f), Surf::Plane(g)) => plane_plane(f, g, ext),
        (Surf::Plane(f), Surf::Cyl(g, r)) | (Surf::Cyl(g, r), Surf::Plane(f)) => {
            plane_cyl(f, g, *r, ext)
        }
        (Surf::Cyl(f, r), Surf::Cyl(g, rr)) => cyl_cyl(f, *r, g, *rr, ext),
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
            return SurfMeet::None;
        }
        return SurfMeet::Ambiguous("near-parallel planes");
    }
    let d = cr / sin;
    let h1 = f.o.dot(f.z);
    let h2 = g.o.dot(g.z);
    let p = (g.z.cross(cr) * h1 + cr.cross(f.z) * h2) / (sin * sin);
    let o = foot(p, d, ext.center);
    SurfMeet::Curves(vec![Curv::Line { o, d }])
}

fn plane_cyl(f: &Fr, g: &Fr, r: f64, ext: &Extent) -> SurfMeet {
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
        return SurfMeet::Curves(vec![Curv::Circle(Fr { o: c, ..*g }, r)]);
    }
    if par_tilt <= EPS_ON * 0.5 {
        let delta = IVec3::diff(g.o, f.o).dot(iv(n));
        let dm = mid(delta);
        let foot_pt = g.o - n * dm;
        let Some(e) = a.cross(n).normalized() else {
            return SurfMeet::Ambiguous("plane parallel to axis");
        };
        let diff = iabs(delta) - ipt(r);
        let mk = |p: Vec3| Curv::Line {
            o: foot(p, a, ext.center),
            d: a,
        };
        if diff.hi() < -EPS_OFF {
            let w = (r * r - dm * dm).max(0.0).sqrt();
            return SurfMeet::Curves(vec![mk(foot_pt + e * w), mk(foot_pt - e * w)]);
        }
        if diff.lo() > EPS_OFF {
            return SurfMeet::None;
        }
        if iabs(diff).hi() <= EPS_ON {
            return SurfMeet::Tangent(mk(foot_pt));
        }
        return SurfMeet::Ambiguous("plane near tangent to cylinder");
    }
    SurfMeet::NonRepresentable("oblique plane/cylinder intersection (ellipse)")
}

fn cyl_cyl(f: &Fr, r1: f64, g: &Fr, r2: f64, ext: &Extent) -> SurfMeet {
    let cr = f.z.cross(g.z);
    let sin = cr.norm();
    if sin * ext.len <= EPS_ON * 0.5 {
        let q = g.o - f.z * (g.o - f.o).dot(f.z);
        let dd = axis_dist(q, f.o, f.z);
        if dd.hi() <= EPS_ON {
            return SurfMeet::None;
        }
        let sum = ipt(r1) + ipt(r2);
        let dif = iabs(ipt(r1) - ipt(r2));
        if dd.lo() > sum.hi() + EPS_OFF || dd.hi() < dif.lo() - EPS_OFF {
            return SurfMeet::None;
        }
        let dm = mid(dd);
        let Some(u) = (q - f.o).normalized() else {
            return SurfMeet::Ambiguous("parallel cylinder axes");
        };
        let along = (dm * dm + r1 * r1 - r2 * r2) / (2.0 * dm);
        let mk = |p: Vec3| Curv::Line {
            o: foot(p, f.z, ext.center),
            d: f.z,
        };
        if dd.lo() > dif.hi() + EPS_OFF && dd.hi() < sum.lo() - EPS_OFF {
            let hh = (r1 * r1 - along * along).max(0.0).sqrt();
            let v = f.z.cross(u);
            let base = f.o + u * along;
            return SurfMeet::Curves(vec![mk(base + v * hh), mk(base - v * hh)]);
        }
        if iabs(dd - sum).hi() <= EPS_ON || iabs(dd - dif).hi() <= EPS_ON {
            return SurfMeet::Tangent(mk(f.o + u * along));
        }
        return SurfMeet::Ambiguous("parallel cylinders near tangency");
    }
    // Non-parallel axes: disjoint when the axes are farther apart than the
    // radii allow anywhere.
    let w = IVec3::diff(g.o, f.o);
    if let Some(dist) = iabs(w.dot(iv(cr))).checked_div(iv(cr).norm())
        && dist.lo() > r1 + r2 + EPS_OFF
    {
        return SurfMeet::None;
    }
    SurfMeet::NonRepresentable("crossing cylinders (non-parallel axes)")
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
    /// Needs a quartic: outside the supported classes.
    NonRepresentable(&'static str),
    /// Not certifiable.
    Ambiguous(&'static str),
}

/// Intersect a curve with a surface known not to contain it.
pub fn curve_meet(c: &Curv, s: &Surf, ext: &Extent) -> CurveMeet {
    match (c, s) {
        (Curv::Line { o, d }, Surf::Plane(f)) => line_plane(*o, *d, f, ext),
        (Curv::Line { o, d }, Surf::Cyl(f, r)) => line_cyl(*o, *d, f, *r),
        (Curv::Circle(g, rr), Surf::Plane(f)) => circle_plane(g, *rr, f),
        (Curv::Circle(g, rr), Surf::Cyl(f, r)) => circle_cyl(g, *rr, f, *r),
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

fn line_cyl(o: Vec3, d: Vec3, f: &Fr, r: f64) -> CurveMeet {
    let a = f.z;
    let cr = d.cross(a);
    if cr.norm() <= 1e-12 {
        return CurveMeet::Points(vec![]);
    }
    let Some(delta) = iabs(IVec3::diff(o, f.o).dot(iv(cr))).checked_div(iv(cr).norm()) else {
        return CurveMeet::Ambiguous("line/cylinder distance");
    };
    let gap = delta - ipt(r);
    let w = o - f.o;
    let wp = w - a * w.dot(a);
    let dp = d - a * d.dot(a);
    let qa = dp.dot(dp);
    let qb = 2.0 * wp.dot(dp);
    let qc = wp.dot(wp) - r * r;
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
        let q = -0.5 * (qb + sg * disc);
        let (t1, t2) = if q != 0.0 {
            (q / qa, qc / q)
        } else {
            (disc / (2.0 * qa), -disc / (2.0 * qa))
        };
        return CurveMeet::Points(vec![
            (o + d * t1, PointKind::Transversal),
            (o + d * t2, PointKind::Transversal),
        ]);
    }
    CurveMeet::Ambiguous("line near tangent to cylinder")
}

fn circle_plane(g: &Fr, rr: f64, f: &Fr) -> CurveMeet {
    let m = f.z;
    let a = rr * g.x.dot(m);
    let b = rr * g.y.dot(m);
    let s0 = (g.o - f.o).dot(m);
    let k = (a * a + b * b).sqrt();
    if k <= 1e-15 {
        return CurveMeet::Points(vec![]);
    }
    let gap = iabs(ipt(s0)) - isqrt(ipt(a).square() + ipt(b).square());
    let phi = kcore::math::atan2(b, a);
    let at = |t: f64| g.o + g.radial(t) * rr;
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
    CurveMeet::Ambiguous("circle near tangent to plane")
}

fn circle_cyl(g: &Fr, rr: f64, f: &Fr, r: f64) -> CurveMeet {
    let tilt = g.z.cross(f.z).norm() * rr;
    let dc = axis_dist(g.o, f.o, f.z);
    if tilt > EPS_ON * 0.5 {
        if dc.lo() - rr > r + EPS_OFF || dc.hi() + rr < r - EPS_OFF {
            return CurveMeet::Points(vec![]);
        }
        return CurveMeet::NonRepresentable("circle crossing a non-coaxial cylinder");
    }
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
