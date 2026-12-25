//! Planar charts of supports and chart-level topology predicates.
//!
//! Every arrangement question on a support (rotation systems, signed areas,
//! ray-crossing parity) is answered in an orientation-preserving planar
//! chart of the support:
//!
//! * a plane is charted isometrically by its frame;
//! * a cylinder or cone is charted by the polar map
//!   `(θ, h) ↦ (r0 − h)(cos θ, sin θ)` (`h` the height, or the slant
//!   parameter on a cone): rulings become radial segments and circles
//!   become arcs concentric with the origin, so bands around the axis are
//!   ordinary annuli;
//! * a sphere is charted by stereographic projection from a pole chosen away
//!   from the charted curves; the unbounded chart region is the cell
//!   containing the pole;
//! * a torus is charted by a polar map about one of its two angles, cut
//!   along a parallel or meridian that no charted curve crosses; the chart's
//!   unbounded region and its innermost region are glued across the cut.
//!
//! On closed surfaces (sphere, torus) the chart is chosen per set of charted
//! segments ([`pick_chart`]) because no single cut suits every region.
//! Chart coordinates of a vertex are a pure function of the chart and the
//! canonical vertex, so every curve sharing a vertex sees bit-identical
//! endpoint coordinates, which makes the half-open crossing rule
//! topologically consistent. Curves whose image is not a segment or a
//! concentric/planar arc are charted generically ([`super::chart_gen`]).

use super::model::{Model, NOV};
use super::{BooleanError, internal};
use crate::geom::{ConeG, Curve, Fr, Surface, TAU, norm_angle, torus_eval, torus_uv};
use crate::geom_track::{Path, Track};
use crate::numeric::{IVec3, ipt, isincos, isqrt};
use kcore::interval::Interval;
use kcore::math::{atan2, sincos};
use kcore::predicates::{Orientation, orient2d};
use kgeom::vec::Vec3;

/// A chart point.
pub type P2 = [f64; 2];

/// The chart map of a support.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    /// Isometric plane chart.
    Plane(Fr),
    /// Polar chart of a cylinder (`cone: None`) or cone.
    Polar {
        /// Support frame.
        f: Fr,
        /// Radius offset: `ρ = r0 − h`.
        r0: f64,
        /// Cylinder radius (unused for cones).
        rad: f64,
        /// Cone data, for cones.
        cone: Option<ConeG>,
    },
    /// Stereographic chart of a sphere from pole `o + rad·p`.
    Stereo {
        /// Center.
        o: Vec3,
        /// Radius.
        rad: f64,
        /// Unit pole direction.
        p: Vec3,
        /// First chart axis (orthogonal to `p`).
        e1: Vec3,
        /// Second chart axis.
        e2: Vec3,
    },
    /// Torus chart about the axis: `ρ = rho0 − k·((v − cut) mod 2π)` at
    /// angle `u`.
    TorusU {
        /// Torus frame.
        f: Fr,
        /// Major radius.
        big: f64,
        /// Minor radius.
        small: f64,
        /// Cut parallel `v`.
        cut: f64,
    },
    /// Torus chart about the tube: `ρ = rho0 + k·((u − cut) mod 2π)` at
    /// angle `v`.
    TorusV {
        /// Torus frame.
        f: Fr,
        /// Major radius.
        big: f64,
        /// Minor radius.
        small: f64,
        /// Cut meridian `u`.
        cut: f64,
    },
}

/// A chart of support `s`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Chart {
    /// Support index.
    pub s: usize,
    /// Chart map.
    pub kind: Kind,
}

fn dir(a: f64) -> P2 {
    let (s, c) = sincos(a);
    [c, s]
}

fn polar(rho: f64, th: f64) -> P2 {
    let d = dir(th);
    [rho * d[0], rho * d[1]]
}

/// Radial offset and scale of torus charts.
fn torus_scale(big: f64, small: f64, about_axis: bool) -> (f64, f64) {
    if about_axis {
        // ρ ∈ (2r, (2π + 2) r).
        (small * (TAU + 2.0), small)
    } else {
        // ρ ∈ (R, R + 2π(R − r) / 2).
        (big, 0.5 * (big - small))
    }
}

/// Angle about the axis of a cone ruling with direction `d`.
fn ruling_u(c: &ConeG, d: Vec3) -> f64 {
    let dz = d.dot(c.f.z);
    let sg = if dz >= 0.0 { 1.0 } else { -1.0 };
    norm_angle(atan2(sg * d.dot(c.f.y), sg * d.dot(c.f.x)))
}

/// Whether a circle on a torus is a parallel (axis-parallel normal).
fn is_parallel(f: &Fr, cf: &Fr) -> bool {
    cf.z.cross(f.z).norm() < 0.5
}

/// Canonical `v` of a parallel circle of a torus.
fn parallel_v(f: &Fr, big: f64, cf: &Fr, r: f64) -> f64 {
    norm_angle(atan2(f.local(cf.o).z, r - big))
}

impl Kind {
    /// Whether the support is a closed surface.
    pub fn closed(&self) -> bool {
        matches!(
            self,
            Kind::Stereo { .. } | Kind::TorusU { .. } | Kind::TorusV { .. }
        )
    }

    /// Whether the unbounded chart region is glued to the region holding the
    /// chart origin (torus cuts).
    pub fn glued(&self) -> bool {
        matches!(self, Kind::TorusU { .. } | Kind::TorusV { .. })
    }

    /// A typical chart length, for sampling steps.
    pub fn scale(&self) -> f64 {
        match self {
            Kind::Plane(_) => 1.0,
            Kind::Polar { r0, .. } => *r0,
            Kind::Stereo { rad, .. } => *rad,
            Kind::TorusU { big, small, .. } | Kind::TorusV { big, small, .. } => {
                torus_scale(*big, *small, matches!(self, Kind::TorusU { .. })).1
            }
        }
    }

    /// Chart point from the two chart parameters (angle, height-like).
    fn at_params(&self, th: f64, h: f64) -> P2 {
        match *self {
            Kind::Polar { r0, .. } => polar(r0 - h, th),
            Kind::TorusU {
                big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, true);
                polar(rho0 - k * norm_angle(h - cut), th)
            }
            Kind::TorusV {
                big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, false);
                polar(rho0 + k * norm_angle(h - cut), th)
            }
            _ => [th, h],
        }
    }

    /// Chart parameters of a point on a parametric support: polar charts
    /// `(θ, h)`, torus charts `(angle, other angle)`.
    fn params(&self, p: Vec3) -> (f64, f64) {
        match self {
            Kind::Polar { f, cone: None, .. } => (f.angle_of(p), f.local(p).z),
            Kind::Polar { cone: Some(c), .. } => c.uv(p),
            Kind::TorusU { f, big, .. } => torus_uv(f, *big, p),
            Kind::TorusV { f, big, .. } => {
                let (u, v) = torus_uv(f, *big, p);
                (v, u)
            }
            _ => (0.0, 0.0),
        }
    }

    /// Chart point of a model point on the support.
    pub fn map(&self, p: Vec3) -> P2 {
        match self {
            Kind::Plane(f) => {
                let l = f.local(p);
                [l.x, l.y]
            }
            Kind::Stereo {
                o,
                rad,
                p: pole,
                e1,
                e2,
            } => {
                let w = (p - *o) / *rad;
                let mut den = 1.0 - w.dot(*pole);
                if den < 1e-9 {
                    // The difference has cancelled. At the pole itself,
                    // which no charted curve approaches, the image is any
                    // point of the unbounded part.
                    let d = (w - *pole).norm();
                    if d < 1e-8 {
                        return [2e8 * rad, 0.0];
                    }
                    den = 0.5 * d * d;
                }
                [rad * w.dot(*e1) / den, -rad * w.dot(*e2) / den]
            }
            _ => {
                let (th, h) = self.params(p);
                self.at_params(th, h)
            }
        }
    }

    /// Map a chart point back to the model.
    pub fn unmap(&self, q: P2) -> Vec3 {
        let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
        let th = atan2(q[1], q[0]);
        match *self {
            Kind::Plane(f) => f.at(q[0], q[1], 0.0),
            Kind::Polar {
                f,
                r0,
                rad,
                cone: None,
            } => f.o + f.radial(th) * rad + f.z * (r0 - rho),
            Kind::Polar {
                r0, cone: Some(c), ..
            } => c.eval(th, r0 - rho),
            Kind::Stereo { o, rad, p, e1, e2 } => {
                let (x, y) = (q[0] / rad, -q[1] / rad);
                let s = x * x + y * y;
                let w = (e1 * (2.0 * x) + e2 * (2.0 * y) + p * (s - 1.0)) / (s + 1.0);
                o + w * rad
            }
            Kind::TorusU {
                f, big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, true);
                torus_eval(&f, big, small, th, cut + (rho0 - rho) / k)
            }
            Kind::TorusV {
                f, big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, false);
                torus_eval(&f, big, small, cut + (rho - rho0) / k, th)
            }
        }
    }

    /// Enclosure of the chart image of a box on or near the support, for
    /// the charts that host generic curves; `None` when not enclosable
    /// (which includes bounds that are infinite or, from products of
    /// infinities, not numbers: those vanish in minima and maxima).
    pub fn ibox(&self, b: IVec3) -> Option<[Interval; 2]> {
        self.image(b)
            .filter(|x| x.iter().all(|i| i.lo().is_finite() && i.hi().is_finite()))
    }

    fn image(&self, b: IVec3) -> Option<[Interval; 2]> {
        let unit = |l: &IVec3| {
            let n = isqrt(l.x.square() + l.y.square());
            Some((l.x.checked_div(n)?, l.y.checked_div(n)?))
        };
        match self {
            Kind::Plane(f) => {
                let l = f.ilocal(b);
                Some([l.x, l.y])
            }
            Kind::Polar {
                f, r0, cone: None, ..
            } => {
                let l = f.ilocal(b);
                let (ux, uy) = unit(&l)?;
                let rho = ipt(*r0) - l.z;
                Some([rho * ux, rho * uy])
            }
            Kind::Polar {
                r0, cone: Some(c), ..
            } => {
                let l = c.f.ilocal(b);
                let (ux, uy) = unit(&l)?;
                let v = l.z.checked_div(ipt(c.ca))?;
                let s = ipt(c.r) + v * ipt(c.sa);
                let sg = if s.lo() > 0.0 {
                    1.0
                } else if s.hi() < 0.0 {
                    -1.0
                } else {
                    return None;
                };
                let rho = (ipt(*r0) - v) * ipt(sg);
                Some([rho * ux, rho * uy])
            }
            Kind::Stereo { o, rad, p, e1, e2 } => {
                let w = b.sub(IVec3::of(*o)).scale(ipt(1.0 / rad));
                let den = ipt(1.0) - w.dot(IVec3::of(*p));
                if den.lo() <= 0.0 {
                    return None;
                }
                let r = ipt(*rad);
                Some([
                    (r * w.dot(IVec3::of(*e1))).checked_div(den)?,
                    (-(r * w.dot(IVec3::of(*e2)))).checked_div(den)?,
                ])
            }
            Kind::TorusU { f, big, .. } | Kind::TorusV { f, big, .. } => {
                super::chart_gen::torus_polar(self, f, *big, b, None).map(|x| x.0)
            }
        }
    }

    /// The torus chart's radius `rho0 + k·w` at the angle `w ∈ [0, 2π)` past
    /// the cut, as `(rho0, k, cut)`; `None` for the other charts.
    pub fn torus_radius(&self) -> Option<(f64, f64, f64)> {
        match *self {
            Kind::TorusU {
                big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, true);
                Some((rho0, -k, cut))
            }
            Kind::TorusV {
                big, small, cut, ..
            } => {
                let (rho0, k) = torus_scale(big, small, false);
                Some((rho0, k, cut))
            }
            _ => None,
        }
    }

    /// Points of the support spread over it, [`Kind::any_point`] first
    /// (sample candidates for cells covering a whole closed surface).
    pub fn sample_candidates(&self) -> Vec<Vec3> {
        match *self {
            Kind::Stereo { o, rad, p, e1, e2 } => vec![
                o - p * rad,
                o + e1 * rad,
                o - e1 * rad,
                o + e2 * rad,
                o - e2 * rad,
            ],
            _ => {
                let pi = core::f64::consts::PI;
                [
                    (0.5, pi),
                    (0.5 + pi, pi),
                    (0.5, 0.5 * pi),
                    (0.5 + pi, 1.5 * pi),
                ]
                .iter()
                .map(|&(a, b)| self.unmap(self.at_params(a, b)))
                .collect()
            }
        }
    }

    /// A point of the support (for cells covering a whole closed surface).
    pub fn any_point(&self) -> Vec3 {
        match self {
            Kind::Stereo { o, rad, p, .. } => *o - *p * *rad,
            _ => self.unmap(self.at_params(0.5, core::f64::consts::PI)),
        }
    }
}

impl Chart {
    /// Whether the support is a closed surface.
    pub fn closed(&self) -> bool {
        self.kind.closed()
    }

    /// Chart point of a model point; `hint` names the carrier the point lies
    /// on, if any, so parametric charts use canonical coordinates.
    pub fn pt(&self, m: &Model, p: Vec3, hint: Option<usize>) -> P2 {
        let Some(c) = hint else {
            return self.kind.map(p);
        };
        let Some(curv) = m.carriers[c].curv.plain() else {
            return self.kind.map(p);
        };
        match self.kind {
            Kind::Polar { f, cone, .. } => {
                let (mut th, mut h) = self.kind.params(p);
                match (curv, cone) {
                    (Curve::Line { o, .. }, None) => th = f.angle_of(o),
                    (Curve::Line { d, .. }, Some(cn)) => th = ruling_u(&cn, d),
                    (Curve::Circle(cf, _), None) => h = f.local(cf.o).z,
                    (Curve::Circle(cf, _), Some(cn)) => h = cn.f.local(cf.o).z / cn.ca,
                    _ => {}
                }
                self.kind.at_params(th, h)
            }
            Kind::TorusU { f, big, .. } | Kind::TorusV { f, big, .. } => {
                let (mut u, mut v) = torus_uv(&f, big, p);
                if let Curve::Circle(cf, r) = curv {
                    if is_parallel(&f, &cf) {
                        v = parallel_v(&f, big, &cf, r);
                    } else {
                        u = f.angle_of(cf.o);
                    }
                }
                if matches!(self.kind, Kind::TorusU { .. }) {
                    self.kind.at_params(u, v)
                } else {
                    self.kind.at_params(v, u)
                }
            }
            _ => self.kind.map(p),
        }
    }

    /// Canonical parameters `(angle, height-like)` of a vertex on a
    /// parametric support.
    fn vparams(&self, m: &Model, v: usize) -> (f64, f64) {
        let sp = &m.supports[self.s];
        let p = m.verts[v].p;
        match self.kind {
            Kind::TorusU { f, big, .. } | Kind::TorusV { f, big, .. } => {
                let (u0, v0) = torus_uv(&f, big, p);
                let u = sp.vtheta.get(&v).copied().unwrap_or(u0);
                let w = sp.vh.get(&v).copied().unwrap_or(v0);
                if matches!(self.kind, Kind::TorusU { .. }) {
                    (u, w)
                } else {
                    (w, u)
                }
            }
            _ => {
                let (th0, h0) = self.kind.params(p);
                let th = sp.vtheta.get(&v).copied().unwrap_or(th0);
                let h = sp.vh.get(&v).copied().unwrap_or(h0);
                (th, h)
            }
        }
    }

    /// Chart point of a canonical vertex.
    pub fn vpt(&self, m: &Model, v: usize) -> P2 {
        match self.kind {
            Kind::Plane(_) | Kind::Stereo { .. } => self.kind.map(m.verts[v].p),
            _ => {
                let (th, h) = self.vparams(m, v);
                self.kind.at_params(th, h)
            }
        }
    }

    /// Map a chart point back to the model.
    pub fn unpt(&self, q: P2) -> Vec3 {
        self.kind.unmap(q)
    }
}

/// A segment's image in a support chart.
#[derive(Debug, Clone)]
// Chart curves are short-lived values built per query; boxing the generic
// variant would only add allocations.
#[allow(clippy::large_enum_variant)]
pub enum CCurve {
    /// Straight chart segment from `a` to `b`.
    Seg {
        /// Start.
        a: P2,
        /// End.
        b: P2,
    },
    /// Circular chart arc.
    Arc {
        /// Center.
        c: P2,
        /// Radius.
        r: f64,
        /// Start angle.
        a0: f64,
        /// Signed sweep.
        sw: f64,
        /// Start point (canonical vertex chart point).
        p0: P2,
        /// End point.
        p1: P2,
    },
    /// Generic image `t ↦ map(c(t))`, `t ∈ [t0, t1]`, with canonical end
    /// points.
    Gen {
        /// Carrier.
        c: Track,
        /// Chart map.
        kind: Kind,
        /// Start parameter.
        t0: f64,
        /// End parameter.
        t1: f64,
        /// Start point (canonical vertex chart point).
        p0: P2,
        /// End point.
        p1: P2,
    },
}

/// Image of segment `g` in chart `ch`.
pub fn ccurve(m: &Model, ch: &Chart, g: usize) -> Result<CCurve, BooleanError> {
    let sg = &m.segs[g];
    let car = &m.carriers[sg.carrier];
    let ends = || -> Result<(P2, P2), BooleanError> {
        if sg.ring || sg.v[0] == NOV {
            return Err(internal("segment without vertices"));
        }
        Ok((ch.vpt(m, sg.v[0]), ch.vpt(m, sg.v[1])))
    };
    let generic = || -> Result<CCurve, BooleanError> {
        let (p0, p1) = if sg.ring {
            let p = ch.kind.map(car.curv.eval(sg.t0));
            (p, p)
        } else {
            ends()?
        };
        Ok(CCurve::Gen {
            c: car.curv.clone(),
            kind: ch.kind,
            t0: sg.t0,
            t1: sg.t1,
            p0,
            p1,
        })
    };
    // A concentric arc of chart radius `rho`, angle sense `sgn` relative to
    // the carrier parameter, start angle `ring_a0` for rings.
    let concentric = |rho: f64, sgn: f64, ring_a0: f64| -> Result<CCurve, BooleanError> {
        let sw = sgn * (sg.t1 - sg.t0);
        if sg.ring {
            let p = polar(rho, ring_a0);
            return Ok(CCurve::Arc {
                c: [0.0, 0.0],
                r: rho,
                a0: ring_a0,
                sw,
                p0: p,
                p1: p,
            });
        }
        let (a0, _) = ch.vparams(m, sg.v[0]);
        let (p0, p1) = ends()?;
        Ok(CCurve::Arc {
            c: [0.0, 0.0],
            r: rho,
            a0,
            sw,
            p0,
            p1,
        })
    };
    let sense = |a: Vec3, b: Vec3| if a.dot(b) > 0.0 { 1.0 } else { -1.0 };
    let Some(curv) = car.curv.plain() else {
        return generic();
    };
    match (curv, ch.kind) {
        (Curve::Line { .. }, Kind::Plane(_) | Kind::Polar { .. }) => {
            let (a, b) = ends()?;
            Ok(CCurve::Seg { a, b })
        }
        (Curve::Circle(cf, r), Kind::Plane(f)) => {
            let sgn = sense(cf.z, f.z);
            let ax = atan2(cf.x.dot(f.y), cf.x.dot(f.x));
            let l = f.local(cf.o);
            let c = [l.x, l.y];
            let a0 = ax + sgn * sg.t0;
            let sw = sgn * (sg.t1 - sg.t0);
            let (p0, p1) = if sg.ring {
                let d = dir(a0);
                let p = [c[0] + r * d[0], c[1] + r * d[1]];
                (p, p)
            } else {
                ends()?
            };
            Ok(CCurve::Arc {
                c,
                r,
                a0,
                sw,
                p0,
                p1,
            })
        }
        (Curve::Circle(cf, r), Kind::Polar { f, r0, cone, .. }) => {
            let (th, h) = match cone {
                None => (f.angle_of(cf.o + cf.x), f.local(cf.o).z),
                Some(c) => (c.uv(cf.o + cf.x * r).0, c.f.local(cf.o).z / c.ca),
            };
            concentric(r0 - h, sense(cf.z, f.z), th)
        }
        (Curve::Circle(cf, r), Kind::TorusU { f, big, .. }) => {
            if is_parallel(&f, &cf) {
                let v = parallel_v(&f, big, &cf, r);
                let rho = ch.kind.at_params(0.0, v)[0];
                concentric(rho, sense(cf.z, f.z), f.angle_of(cf.o + cf.x))
            } else {
                let (a, b) = ends()?;
                Ok(CCurve::Seg { a, b })
            }
        }
        (Curve::Circle(cf, r), Kind::TorusV { f, big, .. }) => {
            if is_parallel(&f, &cf) {
                let (a, b) = ends()?;
                Ok(CCurve::Seg { a, b })
            } else {
                let u = f.angle_of(cf.o);
                let rho = ch.kind.at_params(0.0, u)[0];
                let tangential = f.radial(u + core::f64::consts::FRAC_PI_2);
                let v0 = torus_uv(&f, big, cf.o + cf.x * r).1;
                concentric(rho, sense(cf.z, -tangential), v0)
            }
        }
        (Curve::Circle(..), Kind::Stereo { .. })
        | (Curve::Ellipse(..), Kind::Plane(_) | Kind::Polar { .. }) => generic(),
        _ => Err(internal("carrier class not chartable on its support")),
    }
}

/// Departure direction angle and signed curvature of a chart curve at its
/// start (`at_start`) or, traversed backwards, at its end, with an error
/// radius of the angle: certified for generic curves (interval chart
/// derivatives), the rounding bound of the closed form otherwise.
pub fn dart(cc: &CCurve, at_start: bool) -> (f64, f64, f64) {
    let ulp = 8.0 * f64::EPSILON;
    match *cc {
        CCurve::Seg { a, b } => {
            let d = if at_start {
                [b[0] - a[0], b[1] - a[1]]
            } else {
                [a[0] - b[0], a[1] - b[1]]
            };
            let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
            let size = a[0].abs() + a[1].abs() + b[0].abs() + b[1].abs();
            let radius = if n > 0.0 {
                ulp * size / n
            } else {
                f64::INFINITY
            };
            (atan2(d[1], d[0]), 0.0, radius)
        }
        CCurve::Arc { c, r, a0, sw, .. } => {
            let sg = if sw >= 0.0 { 1.0 } else { -1.0 };
            let (ang, k) = if at_start { (a0, sg) } else { (a0 + sw, -sg) };
            let (s, co) = sincos(ang);
            let t = [-s * k, co * k];
            let radius = ulp * (c[0].abs() + c[1].abs() + r + ang.abs()) / r;
            (atan2(t[1], t[0]), k / r, radius)
        }
        CCurve::Gen { .. } => super::chart_gen::dart(cc, at_start),
    }
}

/// Certified enclosure of the Green term of a directed chart curve, closed
/// up to its canonical end points by straight connectors (`n` pieces for
/// generic curves); `None` when not enclosable.
pub fn area_enclosure(cc: &CCurve, fwd: bool, n: usize) -> Option<Interval> {
    let pin = |p: P2| [ipt(p[0]), ipt(p[1])];
    let cross = |a: [Interval; 2], b: [Interval; 2]| a[0] * b[1] - a[1] * b[0];
    let half = ipt(0.5);
    let v = match *cc {
        CCurve::Seg { a, b } => {
            let v = half * cross(pin(a), pin(b));
            if fwd { v } else { -v }
        }
        CCurve::Arc {
            c,
            r,
            a0,
            sw,
            p0,
            p1,
        } => {
            let (s, e, ps, pe) = if fwd {
                (a0, a0 + sw, p0, p1)
            } else {
                (a0 + sw, a0, p1, p0)
            };
            let (ss, cs) = isincos(ipt(s));
            let (se, ce) = isincos(ipt(e));
            let (cc0, cc1, rr) = (ipt(c[0]), ipt(c[1]), ipt(r));
            let at_s = [cc0 + rr * cs, cc1 + rr * ss];
            let at_e = [cc0 + rr * ce, cc1 + rr * se];
            let arc =
                half * (cc0 * rr * (se - ss) - cc1 * rr * (ce - cs) + rr * rr * (ipt(e) - ipt(s)));
            half * cross(pin(ps), at_s) + arc + half * cross(at_e, pin(pe))
        }
        CCurve::Gen { .. } => return super::chart_gen::area_enclosure(cc, fwd, n),
    };
    (v.lo().is_finite() && v.hi().is_finite()).then_some(v)
}

/// Signed-area contribution of a directed chart curve (Green's theorem).
pub fn area_term(cc: &CCurve, fwd: bool) -> f64 {
    match *cc {
        CCurve::Seg { a, b } => {
            let v = 0.5 * (a[0] * b[1] - a[1] * b[0]);
            if fwd { v } else { -v }
        }
        CCurve::Arc { c, r, a0, sw, .. } => {
            let (s, e) = if fwd { (a0, a0 + sw) } else { (a0 + sw, a0) };
            let (ss, cs) = sincos(s);
            let (se, ce) = sincos(e);
            0.5 * (c[0] * r * (se - ss) - c[1] * r * (ce - cs) + r * r * (e - s))
        }
        CCurve::Gen { .. } => super::chart_gen::area_term(cc, fwd),
    }
}

/// Chart length of a curve.
pub fn chart_len(cc: &CCurve) -> f64 {
    match *cc {
        CCurve::Seg { a, b } => {
            let (du, dv) = (b[0] - a[0], b[1] - a[1]);
            (du * du + dv * dv).sqrt()
        }
        CCurve::Arc { r, sw, .. } => r * sw.abs(),
        CCurve::Gen { .. } => super::chart_gen::chart_len(cc),
    }
}

/// Unit chart tangent of a directed curve at share `at` of a general one's
/// parameters; at the midpoint of the others.
pub fn tangent(cc: &CCurve, at: f64, fwd: bool) -> P2 {
    let t = match *cc {
        CCurve::Seg { a, b } => {
            let d = [b[0] - a[0], b[1] - a[1]];
            let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
            if n > 0.0 {
                [d[0] / n, d[1] / n]
            } else {
                [1.0, 0.0]
            }
        }
        CCurve::Arc { a0, sw, .. } => {
            let am = a0 + 0.5 * sw;
            let sg = if sw >= 0.0 { 1.0 } else { -1.0 };
            let (s, c) = sincos(am);
            [-s * sg, c * sg]
        }
        CCurve::Gen { .. } => super::chart_gen::tangent(cc, at),
    };
    if fwd { t } else { [-t[0], -t[1]] }
}

/// Arc normalized to a positive sweep: `(start angle, sweep, start, end)`.
fn positive_arc(a0: f64, sw: f64, p0: P2, p1: P2) -> (f64, f64, P2, P2) {
    if sw >= 0.0 {
        (a0, sw, p0, p1)
    } else {
        (a0 + sw, -sw, p1, p0)
    }
}

/// Number of crossings of the ray `q + t·(1, 0)`, `t > 0`, with a chart
/// curve, under the half-open rule on endpoint ordinates (only the parity is
/// meaningful). `Err` when a crossing side is not certified (the point is on
/// or too near the curve).
pub fn crossings(cc: &CCurve, q: P2) -> Result<usize, ()> {
    match *cc {
        CCurve::Seg { a, b } => {
            if (a[1] > q[1]) == (b[1] > q[1]) {
                return Ok(0);
            }
            let o = orient2d(a, b, q);
            let up = b[1] > a[1];
            match (o, up) {
                (Orientation::Zero, _) => Err(()),
                (Orientation::Positive, true) | (Orientation::Negative, false) => Ok(1),
                _ => Ok(0),
            }
        }
        CCurve::Arc {
            c,
            r,
            a0,
            sw,
            p0,
            p1,
        } => {
            let (a_s, sw, ps, pe) = positive_arc(a0, sw, p0, p1);
            let half = core::f64::consts::FRAC_PI_2;
            let pi = core::f64::consts::PI;
            let mut k = ((a_s - half) / pi).ceil();
            let mut angles = vec![a_s];
            let mut pts = vec![ps];
            loop {
                let beta = half + k * pi;
                if beta >= a_s + sw {
                    break;
                }
                if beta > a_s {
                    angles.push(beta);
                    let up = (k as i64).rem_euclid(2) == 0;
                    pts.push([c[0], if up { c[1] + r } else { c[1] - r }]);
                }
                k += 1.0;
                if angles.len() > 8 {
                    break;
                }
            }
            angles.push(a_s + sw);
            pts.push(pe);
            let du = ipt(q[0]) - ipt(c[0]);
            let dv = ipt(q[1]) - ipt(c[1]);
            let d2 = du.square() + dv.square() - ipt(r).square();
            let mut n = 0;
            for i in 0..angles.len() - 1 {
                let (va, vb) = (pts[i][1], pts[i + 1][1]);
                if (va > q[1]) == (vb > q[1]) {
                    continue;
                }
                let (_, cm) = sincos(0.5 * (angles[i] + angles[i + 1]));
                let right_half = cm > 0.0;
                let hit = if right_half {
                    if du.hi() < 0.0 || d2.hi() < 0.0 {
                        true
                    } else if d2.lo() > 0.0 {
                        false
                    } else {
                        return Err(());
                    }
                } else if du.lo() > 0.0 {
                    false
                } else if d2.lo() > 0.0 {
                    true
                } else if d2.hi() < 0.0 {
                    false
                } else {
                    return Err(());
                };
                if hit {
                    n += 1;
                }
            }
            Ok(n)
        }
        CCurve::Gen { .. } => super::chart_gen::crossings(cc, q),
    }
}

/// Smallest ray parameter `t > tmin` where `m0 + t·n` meets the curve; for
/// the curve the ray starts from (`own`: at which share of its parameters),
/// hits next to the start are ignored.
pub fn ray_hit(cc: &CCurve, m0: P2, n: P2, tmin: f64, own: Option<f64>) -> Option<f64> {
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    match *cc {
        CCurve::Seg { a, b } => {
            let d = [b[0] - a[0], b[1] - a[1]];
            let den = cross(n, d);
            if den.abs() < 1e-300 {
                return None;
            }
            let am = [a[0] - m0[0], a[1] - m0[1]];
            let t = cross(am, d) / den;
            let u = cross(am, n) / den;
            (t > tmin && (-1e-12..=1.0 + 1e-12).contains(&u)).then_some(t)
        }
        CCurve::Arc {
            c,
            r,
            a0,
            sw,
            p0,
            p1,
        } => {
            let (a_s, sw, _, _) = positive_arc(a0, sw, p0, p1);
            let w = [m0[0] - c[0], m0[1] - c[1]];
            let bq = w[0] * n[0] + w[1] * n[1];
            let cq = w[0] * w[0] + w[1] * w[1] - r * r;
            let disc = bq * bq - cq;
            if disc < 0.0 {
                return None;
            }
            let sq = disc.sqrt();
            let mut best: Option<f64> = None;
            for t in [-bq - sq, -bq + sq] {
                if t <= tmin {
                    continue;
                }
                let p = [w[0] + t * n[0], w[1] + t * n[1]];
                let rel = norm_angle(atan2(p[1], p[0]) - a_s);
                let tol = 1e-12;
                if rel <= sw + tol || rel >= TAU - tol {
                    best = Some(best.map_or(t, |x: f64| x.min(t)));
                }
            }
            best
        }
        CCurve::Gen { .. } => super::chart_gen::ray_hit(cc, m0, n, tmin, own),
    }
}

/// Chart of support `s` suited to the given segments: fixed for planes,
/// cylinders and cones; for spheres the pole farthest from the segments'
/// carriers; for tori the cut crossing none of the segments.
pub fn pick_chart(m: &Model, s: usize, segs: &[usize]) -> Result<Chart, BooleanError> {
    let sp = &m.supports[s];
    let kind = match sp.surf {
        Surface::Plane(f) => Kind::Plane(f),
        Surface::Cyl(f, rad) => Kind::Polar {
            f,
            r0: sp.r0,
            rad,
            cone: None,
        },
        Surface::Cone(c) => Kind::Polar {
            f: c.f,
            r0: sp.r0,
            rad: c.r,
            cone: Some(c),
        },
        Surface::Sphere(f, rad) => super::chart_pick::sphere_pole(m, &f, rad, segs),
        Surface::Torus(f, big, small) => super::chart_pick::torus_cut(m, s, &f, big, small, segs)?,
    };
    Ok(Chart { s, kind })
}
