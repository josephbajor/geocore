//! Mass-property terms of faces on surfaces of revolution bounded by
//! arbitrary conics and general intersection curves.
//!
//! In the chart `(u, v)` of a surface of revolution about the chart z axis,
//!
//! ```text
//! S(u, v) = o + ρ(v)(cos u·X + sin u·Y) + h(v)·Z,
//! n dA   = ρ (h' e_r − ρ' Z) du dv          (natural, outward normal)
//! ```
//!
//! every term is an integral `∬ F(u, v) du dv` over the face region, and by
//! Green's theorem a boundary integral of a potential of `F`:
//!
//! * `P(u, v) = ∫_{v₀}^{v} F dv'`, then `∬F = ∮ −P du`. `P` depends on `u`
//!   only through `cos u` and `sin u`, so loops may wind around the axis;
//! * `Q(u, v) = ∫_{u₀}^{u} F du'`, then `∬F = ∮ Q dv`, for torus faces whose
//!   loops wind around the tube instead.
//!
//! The potentials are evaluated by Gauss–Legendre quadrature (exact for the
//! cylinder and the cone, whose densities are cubic in `v`), the boundary
//! integrals adaptively.
//!
//! On a closed surface a potential is defined only up to the surface's
//! total: a sphere's `P` is anchored at the chart's north pole and misses
//! the whole-surface total when the face contains the south pole, and a
//! torus loop may be lifted to another sheet. The boundary integral is
//! therefore exact up to an integer multiple of the totals, and that integer
//! is fixed by the face area lying in `(0, total area]`.

use super::quad::{adaptive, composite};
use super::{FaceTerms, LoopShape, MeasureError, Path, Use};
use crate::geom::Fr;
use crate::ssi::metric::{self, Angle};
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

/// Samples per edge use for chart selection and angle lifting.
const TABLE: usize = 64;
/// Panel width of the potential quadrature in an angular variable.
const POTENTIAL_PANEL: f64 = PI / 8.0;
/// Difference between a panel and its halves accepted by the boundary
/// integral, relative to the term's natural scale.
const RESOLUTION: f64 = 1e-10;
/// Halvings allowed when cutting an intersection arc (see [`pieces`]).
const MAX_CUTS: u32 = 16;
/// A face area this close to zero or to the closed surface's total, as a
/// fraction of the total, cannot be told apart from the other.
const AREA_AMBIGUITY: f64 = 1e-11;
/// A sampled boundary point farther than this from the surface, relative to
/// `1 + reach`, is not a boundary of a face on that surface. Far looser
/// than any modelling tolerance: it only keeps an edge that is plainly
/// somewhere else (a line across a sphere, the other nappe of a cone) from
/// being integrated as though it lay in the chart.
const OFF_SURFACE: f64 = 1e-6;

/// Meridian of a surface of revolution about its chart z axis.
#[derive(Debug, Clone, Copy)]
pub(super) enum Meridian {
    /// `ρ = radius`, `h = v`.
    Cylinder {
        /// Radius.
        radius: f64,
    },
    /// `ρ = radius + v sin α`, `h = v cos α`.
    Cone {
        /// Radius at `v = 0`.
        radius: f64,
        /// `sin α` of the half angle.
        sin: f64,
        /// `cos α` of the half angle.
        cos: f64,
    },
    /// `ρ = radius cos v`, `h = radius sin v`, latitude `v`.
    Sphere {
        /// Radius.
        radius: f64,
    },
    /// `ρ = major + minor cos v`, `h = minor sin v`.
    Torus {
        /// Spine radius.
        major: f64,
        /// Tube radius.
        minor: f64,
    },
}

impl Meridian {
    /// `[ρ, h, ρ', h']` at meridian parameter `v`.
    fn profile(&self, v: f64) -> [f64; 4] {
        match *self {
            Meridian::Cylinder { radius } => [radius, v, 0.0, 1.0],
            Meridian::Cone { radius, sin, cos } => [radius + v * sin, v * cos, sin, cos],
            Meridian::Sphere { radius } => {
                let (s, c) = sincos(v);
                [radius * c, radius * s, -radius * s, radius * c]
            }
            Meridian::Torus { major, minor } => {
                let (s, c) = sincos(v);
                [major + minor * c, minor * s, -minor * s, minor * c]
            }
        }
    }

    /// Principal meridian parameter of the surface point at axial distance
    /// `rho` and height `lz`.
    fn parameter(&self, rho: f64, lz: f64) -> f64 {
        match *self {
            Meridian::Cylinder { .. } => lz,
            Meridian::Cone { cos, .. } => lz / cos,
            Meridian::Sphere { .. } => atan2(lz, rho),
            Meridian::Torus { major, .. } => atan2(lz, rho - major),
        }
    }

    /// Rate of the meridian parameter along a curve through that point.
    fn parameter_rate(&self, rho: f64, lz: f64, drho: f64, dlz: f64) -> f64 {
        match *self {
            Meridian::Cylinder { .. } => dlz,
            Meridian::Cone { cos, .. } => dlz / cos,
            Meridian::Sphere { .. } => (rho * dlz - lz * drho) / (rho * rho + lz * lz),
            Meridian::Torus { major, .. } => {
                let w = rho - major;
                (w * dlz - lz * drho) / (w * w + lz * lz)
            }
        }
    }

    /// Distance-like residual of a point at axial distance `rho` and height
    /// `lz` from the surface (zero on it).
    fn residual(&self, rho: f64, lz: f64) -> f64 {
        match *self {
            Meridian::Cylinder { radius } => (rho - radius).abs(),
            Meridian::Cone { radius, sin, cos } => (rho - (radius + lz / cos * sin)).abs(),
            Meridian::Sphere { radius } => ((rho * rho + lz * lz).sqrt() - radius).abs(),
            Meridian::Torus { major, minor } => {
                let w = rho - major;
                ((w * w + lz * lz).sqrt() - minor).abs()
            }
        }
    }

    /// Meridian parameter of the point where the surface meets its axis and
    /// every potential anchored there vanishes: a cone's apex.
    fn apex(&self) -> Option<f64> {
        match *self {
            Meridian::Cone { radius, sin, .. } if sin != 0.0 => {
                let v = -radius / sin;
                v.is_finite().then_some(v)
            }
            _ => None,
        }
    }

    /// Whether the potential in `v` needs angular panels (it is polynomial
    /// otherwise, and one panel is exact).
    fn angular(&self) -> bool {
        matches!(self, Meridian::Sphere { .. } | Meridian::Torus { .. })
    }

    /// `[area, volume, moment…]` of the whole closed surface with its
    /// natural orientation, about chart origin `o`.
    fn closed_totals(&self, o: Vec3) -> Option<[f64; 5]> {
        let (area, volume) = match *self {
            Meridian::Sphere { radius } => (
                4.0 * PI * radius * radius,
                4.0 / 3.0 * PI * radius * radius * radius,
            ),
            Meridian::Torus { major, minor } => (
                4.0 * PI * PI * major * minor,
                2.0 * PI * PI * major * minor * minor,
            ),
            _ => return None,
        };
        Some([area, volume, o.x * volume, o.y * volume, o.z * volume])
    }

    /// `[area, ∫x_i x_j dV…]` (order `xx, yy, zz, xy, yz, zx`) of the whole
    /// closed solid about the world origin, for chart frame `fr`.
    fn closed_second_totals(&self, fr: &Fr) -> Option<[f64; 7]> {
        let [area, volume, ..] = self.closed_totals(fr.o)?;
        // Central tensor `a·I + (b − a)·z zᵀ` in world axes.
        let (a, b) = match *self {
            Meridian::Sphere { radius } => {
                let c = volume * radius * radius / 5.0;
                (c, c)
            }
            Meridian::Torus { major, minor } => (
                volume * (0.5 * major * major + 0.375 * minor * minor),
                volume * 0.25 * minor * minor,
            ),
            _ => return None,
        };
        let (o, z) = (fr.o.to_array(), fr.z.to_array());
        let entry = |i: usize, j: usize| {
            let delta = if i == j { a } else { 0.0 };
            volume * o[i] * o[j] + delta + (b - a) * z[i] * z[j]
        };
        Some([
            area,
            entry(0, 0),
            entry(1, 1),
            entry(2, 2),
            entry(0, 1),
            entry(1, 2),
            entry(2, 0),
        ])
    }
}

/// A vector of densities `F(cos u, sin u, v)` per unit `du dv`.
type Density<const K: usize> = fn(&Meridian, &Fr, f64, f64, f64) -> [f64; K];

/// Surface point and natural normal `N` (with `|N| du dv = dA`).
fn point_normal(m: &Meridian, fr: &Fr, cu: f64, su: f64, v: f64) -> (Vec3, Vec3, f64) {
    let [rho, h, drho, dh] = m.profile(v);
    let radial = fr.x * cu + fr.y * su;
    let normal = (radial * dh - fr.z * drho) * rho;
    let point = fr.o + radial * rho + fr.z * h;
    (point, normal, rho.abs() * (dh * dh + drho * drho).sqrt())
}

/// The seven densities `[|N|, x_i³ N_i / 3, x_i² x_j N_i / 2]` (pairs
/// `xy, yz, zx`) whose integrals are the second moments of volume.
fn second_density(m: &Meridian, fr: &Fr, cu: f64, su: f64, v: f64) -> [f64; 7] {
    let (point, normal, area) = point_normal(m, fr, cu, su, v);
    let (p, n) = (point.to_array(), normal.to_array());
    [
        area,
        p[0] * p[0] * p[0] * n[0] / 3.0,
        p[1] * p[1] * p[1] * n[1] / 3.0,
        p[2] * p[2] * p[2] * n[2] / 3.0,
        0.5 * p[0] * p[0] * p[1] * n[0],
        0.5 * p[1] * p[1] * p[2] * n[1],
        0.5 * p[2] * p[2] * p[0] * n[2],
    ]
}

/// The five densities `[|N|, x·N/3, x_i² N_i / 2]` at `(cos u, sin u, v)`.
fn density(m: &Meridian, fr: &Fr, cu: f64, su: f64, v: f64) -> [f64; 5] {
    let [rho, h, drho, dh] = m.profile(v);
    let radial = fr.x * cu + fr.y * su;
    let normal = (radial * dh - fr.z * drho) * rho;
    let point = fr.o + radial * rho + fr.z * h;
    let (p, n) = (point.to_array(), normal.to_array());
    [
        rho.abs() * (dh * dh + drho * drho).sqrt(),
        point.dot(normal) / 3.0,
        0.5 * p[0] * p[0] * n[0],
        0.5 * p[1] * p[1] * n[1],
        0.5 * p[2] * p[2] * n[2],
    ]
}

/// `P(u, v) = ∫_{v₀}^{v} F(u, v') dv'`.
#[allow(clippy::too_many_arguments)]
fn potential_v<const K: usize>(
    f: Density<K>,
    m: &Meridian,
    fr: &Fr,
    cu: f64,
    su: f64,
    v0: f64,
    v: f64,
) -> Option<[f64; K]> {
    let panels = if m.angular() {
        ((v - v0).abs() / POTENTIAL_PANEL) as usize + 1
    } else {
        1
    };
    composite(&mut |w| Some(f(m, fr, cu, su, w)), v0, v, panels)
}

/// `Q(u, v) = ∫_{u₀}^{u} F(u', v) du'`.
fn potential_u<const K: usize>(
    f: Density<K>,
    m: &Meridian,
    fr: &Fr,
    u0: f64,
    u: f64,
    v: f64,
) -> Option<[f64; K]> {
    let panels = ((u - u0).abs() / POTENTIAL_PANEL) as usize + 1;
    composite(
        &mut |w| {
            let (s, c) = sincos(w);
            Some(f(m, fr, c, s, v))
        },
        u0,
        u,
        panels,
    )
}

/// Chart data of one boundary point and the rates along its curve.
struct ChartPoint {
    cu: f64,
    su: f64,
    /// Principal longitude.
    u: f64,
    /// Principal meridian parameter.
    v: f64,
    du: f64,
    dv: f64,
    /// Distance from the chart origin.
    reach: f64,
    /// Distance-like residual from the surface.
    residual: f64,
}

/// `None` when the point lies on the chart axis, where the chart is
/// singular.
fn chart_point(m: &Meridian, fr: &Fr, path: &Path, t: f64) -> Option<ChartPoint> {
    let (point, d) = path.at(t);
    let local = fr.local(point);
    let reach = local.norm();
    let rho = (local.x * local.x + local.y * local.y).sqrt();
    if !(rho > 1e-12 * reach && rho.is_finite()) {
        return None;
    }
    let (cu, su) = (local.x / rho, local.y / rho);
    let (dx, dy, dz) = (d.dot(fr.x), d.dot(fr.y), d.dot(fr.z));
    let drho = cu * dx + su * dy;
    Some(ChartPoint {
        cu,
        su,
        u: atan2(local.y, local.x),
        v: m.parameter(rho, local.z),
        du: (cu * dy - su * dx) / rho,
        dv: m.parameter_rate(rho, local.z, drho, dz),
        reach,
        residual: m.residual(rho, local.z),
    })
}

/// One traversed edge with continuous lifts of its chart angles.
struct Lifted {
    path: Path,
    ts: f64,
    te: f64,
    /// Longitude and meridian parameter at `TABLE + 1` even steps, each
    /// continued from the sample before it.
    u: [f64; TABLE + 1],
    v: [f64; TABLE + 1],
}

impl Lifted {
    /// The representative of principal angle `value` nearest to the lifted
    /// table at `t`.
    fn lift(&self, table: &[f64; TABLE + 1], value: f64, t: f64) -> f64 {
        let s = ((t - self.ts) / (self.te - self.ts) * TABLE as f64).clamp(0.0, TABLE as f64);
        let index = (s as usize).min(TABLE - 1);
        let near = table[index] + (table[index + 1] - table[index]) * (s - index as f64);
        value + TAU * ((near - value) / TAU).round()
    }
}

/// Angle `value` moved by whole turns to within half a turn of `previous`.
fn continue_from(previous: f64, value: f64) -> f64 {
    value + TAU * ((previous - value) / TAU).round()
}

/// A face's loops with lifted angles, and each loop's winding numbers
/// `(around the axis, around the meridian)`.
struct Boundary {
    uses: Vec<Lifted>,
    windings: Vec<(i64, i64)>,
    /// Largest distance of a boundary point from the chart origin.
    reach: f64,
}

/// The uses of a loop, with every intersection arc cut until its chart
/// angles turn, certifiably, by less than a radian between table samples:
/// continuing the samples then cannot lose a revolution. (A conic's angles
/// are resolved by the table itself.) `None` when no cut achieves it, as
/// for an arc through the chart axis.
fn pieces(m: &Meridian, fr: &Fr, uses: &[Use]) -> Option<Vec<Use>> {
    let longitude = Angle::Longitude {
        o: fr.o,
        x: fr.x,
        y: fr.y,
    };
    let tube = match *m {
        Meridian::Torus { major, .. } => Some(Angle::Tube {
            o: fr.o,
            z: fr.z,
            major,
        }),
        _ => None,
    };
    let mut out = Vec::with_capacity(uses.len());
    for (path, ts, te) in uses {
        let Path::Section(curve) = path else {
            out.push((path.clone(), *ts, *te));
            continue;
        };
        let mut stack = vec![(*ts, *te, 0)];
        while let Some((a, b, depth)) = stack.pop() {
            let steady = |angle: Angle| {
                let step = (b - a) / TABLE as f64;
                (0..TABLE).try_fold(true, |steady, index| {
                    let (s, t) = (a + step * index as f64, a + step * (index as f64 + 1.0));
                    let (_, variation) = metric::turning(curve, (s.min(t), s.max(t)), angle)?;
                    Some(steady && variation < 1.0)
                })
            };
            if steady(longitude)? && tube.map_or(Some(true), steady)? {
                out.push((path.clone(), a, b));
            } else if depth == MAX_CUTS {
                return None;
            } else {
                let middle = 0.5 * (a + b);
                stack.push((middle, b, depth + 1));
                stack.push((a, middle, depth + 1));
            }
        }
    }
    Some(out)
}

/// `None` when a sampled point is on the chart axis or off the surface.
fn boundary(m: &Meridian, fr: &Fr, loops: &[Vec<Use>]) -> Option<Boundary> {
    let lift_v = matches!(m, Meridian::Torus { .. });
    let mut out = Boundary {
        uses: Vec::new(),
        windings: Vec::new(),
        reach: 0.0,
    };
    let mut residual: f64 = 0.0;
    for uses in loops {
        let mut previous: Option<(f64, f64)> = None;
        let mut first = (0.0, 0.0);
        for (path, ts, te) in pieces(m, fr, uses)? {
            let mut lifted = Lifted {
                path: path.clone(),
                ts,
                te,
                u: [0.0; TABLE + 1],
                v: [0.0; TABLE + 1],
            };
            for index in 0..=TABLE {
                let t = ts + (te - ts) * (index as f64 / TABLE as f64);
                let point = chart_point(m, fr, &path, t)?;
                out.reach = out.reach.max(point.reach);
                residual = residual.max(point.residual);
                let (u, v) = match previous {
                    None => {
                        first = (point.u, point.v);
                        first
                    }
                    Some((pu, pv)) => (
                        continue_from(pu, point.u),
                        if lift_v {
                            continue_from(pv, point.v)
                        } else {
                            point.v
                        },
                    ),
                };
                lifted.u[index] = u;
                lifted.v[index] = v;
                previous = Some((u, v));
            }
            out.uses.push(lifted);
        }
        let (last_u, last_v) = previous?;
        out.windings.push((
            ((last_u - first.0) / TAU).round() as i64,
            ((last_v - first.1) / TAU).round() as i64,
        ));
    }
    (residual <= OFF_SURFACE * (1.0 + out.reach)).then_some(out)
}

/// A chart frame for a sphere whose poles stay clear of the face boundary.
///
/// A sphere is the same surface about any axis through its centre; its
/// stored frame carries no topology. Among seven fixed axes of the stored
/// frame, take the one whose poles are farthest from the sampled boundary.
fn sphere_chart(fr: &Fr, loops: &[Vec<Use>]) -> Option<Fr> {
    let mut directions = Vec::new();
    for uses in loops {
        for (path, ts, te) in uses {
            for index in 0..=TABLE {
                let t = ts + (te - ts) * (index as f64 / TABLE as f64);
                let radial = path.eval(t) - fr.o;
                let length = radial.norm();
                if !(length > 0.0 && length.is_finite()) {
                    return None;
                }
                directions.push(radial / length);
            }
        }
    }
    let s = 1.0 / 3.0_f64.sqrt();
    let candidates = [
        fr.z,
        fr.x,
        fr.y,
        (fr.x + fr.y + fr.z) * s,
        (fr.x + fr.y - fr.z) * s,
        (fr.x - fr.y + fr.z) * s,
        (fr.y + fr.z - fr.x) * s,
    ];
    let mut best: Option<(f64, Vec3)> = None;
    for axis in candidates {
        // Smallest sine of the polar angle to either pole.
        let clearance = directions
            .iter()
            .map(|d| axis.cross(*d).norm())
            .fold(f64::INFINITY, f64::min);
        if best.is_none_or(|(value, _)| clearance > value) {
            best = Some((clearance, axis));
        }
    }
    let (clearance, z) = best?;
    if clearance < 1e-3 {
        return None;
    }
    // Complete the axis with the stored axis least aligned with it.
    let hint = if z.dot(fr.x).abs() < 0.6 { fr.x } else { fr.y };
    let x = (hint - z * hint.dot(z)).normalized()?;
    Some(Fr {
        o: fr.o,
        x,
        y: z.cross(x),
        z,
    })
}

/// Terms of one face on a surface of revolution.
///
/// `loops` are the face's loops as traversed edge uses, `sign` is `+1` for a
/// face oriented with the surface's natural normal and `-1` otherwise.
pub(super) fn terms(
    m: Meridian,
    fr: &Fr,
    sign: f64,
    loops: &[Vec<Use>],
    face: usize,
) -> Result<FaceTerms, MeasureError> {
    let totals = m.closed_totals(fr.o);
    let t = integrate(m, fr, sign, loops, face, density, totals, [0, 1, 2, 2, 2])?;
    Ok(FaceTerms {
        area: t[0],
        volume: t[1],
        moment: [t[2], t[3], t[4]],
    })
}

/// Contributions `[∫x², ∫y², ∫z², ∫xy, ∫yz, ∫zx]` of one face on a surface
/// of revolution to the second moments of the enclosed volume.
pub(super) fn second_terms(
    m: Meridian,
    fr: &Fr,
    sign: f64,
    loops: &[Vec<Use>],
    face: usize,
) -> Result<[f64; 6], MeasureError> {
    let totals = m.closed_second_totals(fr);
    let t = integrate(
        m,
        fr,
        sign,
        loops,
        face,
        second_density,
        totals,
        [0, 3, 3, 3, 3, 3, 3],
    )?;
    Ok([t[1], t[2], t[3], t[4], t[5], t[6]])
}

/// The boundary integral of densities `f` over one face; component `0` must
/// be the area density, `scale[k]` is the power of length beyond area of
/// component `k`, and `totals` the integrals over the whole closed surface.
#[allow(clippy::too_many_arguments)]
fn integrate<const K: usize>(
    m: Meridian,
    fr: &Fr,
    sign: f64,
    loops: &[Vec<Use>],
    face: usize,
    f: Density<K>,
    totals: Option<[f64; K]>,
    scale: [u32; K],
) -> Result<[f64; K], MeasureError> {
    let refuse = MeasureError::UnsupportedEdge { face };
    if loops.is_empty() {
        // Only a whole closed surface has no boundary.
        let t = totals.ok_or(refuse)?;
        let mut out = t.map(|value| sign * value);
        out[0] = t[0];
        return Ok(out);
    }
    let chart = match m {
        Meridian::Sphere { .. } => sphere_chart(fr, loops).ok_or(refuse)?,
        _ => *fr,
    };
    let fr = &chart;
    let edge = boundary(&m, fr, loops).ok_or(refuse)?;

    // Natural scales of the terms, for the adaptive resolution.
    let extent = edge.reach;
    let distance = extent + fr.o.norm();
    let area_scale = extent * extent;
    let tolerance = scale.map(|power| {
        let mut t = RESOLUTION * area_scale;
        for _ in 0..power {
            t *= distance;
        }
        t
    });

    let around_tube = edge.windings.iter().any(|&(_, v)| v != 0);
    let around_axis = edge.windings.iter().any(|&(u, _)| u != 0);
    if around_tube && around_axis {
        // Loops of both kinds cannot bound one region with these potentials.
        return Err(refuse);
    }

    let mut raw = [0.0; K];
    if around_tube {
        // Potential in `u`, anchored at the first boundary sample.
        let u0 = edge.uses[0].u[0];
        for lifted in &edge.uses {
            let panels = panels_of(&lifted.path, lifted.ts, lifted.te);
            let part = adaptive(
                &mut |t| {
                    let point = chart_point(&m, fr, &lifted.path, t)?;
                    let u = lifted.lift(&lifted.u, point.u, t);
                    let q = potential_u(f, &m, fr, u0, u, point.v)?;
                    Some(q.map(|value| value * point.dv))
                },
                lifted.ts,
                lifted.te,
                panels,
                tolerance,
            )
            .ok_or(refuse)?;
            for k in 0..K {
                raw[k] += part[k];
            }
        }
    } else {
        // Potential in `v`. A point where the surface meets the chart axis
        // is a whole edge `u ∈ [0, 2π)` of the chart region that no loop
        // traverses; anchoring the potential there makes that edge
        // contribute nothing. A sphere's north pole always serves (a face
        // containing the south pole is resolved by the area below). A cone
        // face reaches its apex exactly when its loops wind a net number of
        // times around the axis; only then is the potential anchored at the
        // apex, which may otherwise be arbitrarily far from the face.
        let net_winding: i64 = edge.windings.iter().map(|&(u, _)| u).sum();
        let v0 = match (m, m.apex()) {
            (Meridian::Sphere { .. }, _) => 0.5 * PI,
            (_, Some(apex)) if net_winding != 0 => apex,
            _ => edge.uses[0].v[0],
        };
        raw = meridian_integral(f, &m, fr, &edge.uses, v0, tolerance).ok_or(refuse)?;
    }

    // `raw = sign · (∬F − k · totals)` for an integer `k` on a closed
    // surface; the area fixes `k`.
    let mut shift = 0.0;
    if let Some(t) = totals {
        let ratio = sign * raw[0] / t[0];
        let whole = ratio.floor();
        let fraction = ratio - whole;
        if !(AREA_AMBIGUITY..=1.0 - AREA_AMBIGUITY).contains(&fraction) {
            return Err(refuse);
        }
        shift = -whole;
    }
    let total = totals.unwrap_or([0.0; K]);
    let area = sign * raw[0] + shift * total[0];
    if !(area > 0.0 && area.is_finite()) {
        return Err(refuse);
    }
    let mut out = [0.0; K];
    out[0] = area;
    for k in 1..K {
        out[k] = raw[k] + sign * shift * total[k];
    }
    Ok(out)
}

/// `∮ −P du` over lifted uses, with the potential `P` anchored at `v0`.
fn meridian_integral<const K: usize>(
    f: Density<K>,
    m: &Meridian,
    fr: &Fr,
    uses: &[Lifted],
    v0: f64,
    tolerance: [f64; K],
) -> Option<[f64; K]> {
    let lift_v = matches!(m, Meridian::Torus { .. });
    let mut raw = [0.0; K];
    for lifted in uses {
        let part = adaptive(
            &mut |t| {
                let point = chart_point(m, fr, &lifted.path, t)?;
                let v = if lift_v {
                    lifted.lift(&lifted.v, point.v, t)
                } else {
                    point.v
                };
                let p = potential_v(f, m, fr, point.cu, point.su, v0, v)?;
                Some(p.map(|value| -value * point.du))
            },
            lifted.ts,
            lifted.te,
            panels_of(&lifted.path, lifted.ts, lifted.te),
            tolerance,
        )?;
        for k in 0..K {
            raw[k] += part[k];
        }
    }
    Some(raw)
}

/// How one loop lies in the chart of a cylinder, cone or torus, before the
/// face sense is applied.
pub(super) fn loop_shape(m: Meridian, fr: &Fr, uses: &Vec<Use>) -> Option<LoopShape> {
    let edge = boundary(&m, fr, core::slice::from_ref(uses))?;
    let &[(axis, tube)] = &edge.windings[..] else {
        return None;
    };
    if (axis, tube) != (0, 0) {
        return Some(LoopShape::Winding { axis, tube });
    }
    let area: Density<1> = |m, fr, cu, su, v| [point_normal(m, fr, cu, su, v).2];
    let v0 = edge.uses.first()?.v[0];
    let tolerance = [RESOLUTION * edge.reach * edge.reach];
    let [area] = meridian_integral(area, &m, fr, &edge.uses, v0, tolerance)?;
    Some(LoopShape::Closed { area })
}

/// Starting panels of the boundary integral over one edge use: an eighth
/// of a turn for conics, one for lines.
pub(super) fn panels_of(path: &Path, ts: f64, te: f64) -> usize {
    match path {
        Path::Line { .. } => 1,
        _ => ((te - ts).abs() / (0.25 * PI)) as usize + 1,
    }
}
