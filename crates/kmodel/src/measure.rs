//! Closed-form mass properties of [`Brep`] solids.
//!
//! Volume, surface area, and centroid by the divergence theorem, reduced to
//! boundary-loop integrals by Green's theorem in each face's chart:
//!
//! * planar faces bounded by lines and arcs: exact polygon terms (Simpson's
//!   rule is exact for the cubic integrands of straight edges) plus exact
//!   circular-sector terms for arcs;
//! * cylindrical faces bounded by rulings and coaxial circles: in the
//!   `(θ, h)` chart only circles contribute (`dθ = 0` on rulings), with a
//!   single-valued potential so bands bounded by two rings integrate
//!   correctly.
//!
//! Volume uses `V = ⅓∮ x·n dA`; the centroid uses `∫x_i dV = ½∮ x_i² n_i dA`.

use crate::brep::{Brep, BrepFace, EdgeSpan, FaceIx};
use crate::geom::{Curv, Fr, Surf, TAU};
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

/// Why a measurement could not be taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureError {
    /// An index in the form is out of range.
    InvalidIndex,
    /// A face's edge is not a line or a circle compatible with the face
    /// surface (for example an oblique circle on a cylinder).
    UnsupportedEdge {
        /// Offending face.
        face: usize,
    },
    /// The solid has zero volume, so the centroid is undefined.
    ZeroVolume,
}

/// Per-face contributions to the mass properties.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FaceTerms {
    /// Face area.
    pub area: f64,
    /// Contribution `⅓∫ x·n dA` to the enclosed volume.
    pub volume: f64,
    /// Contribution `½∫ x_i² n_i dA` to the first moments of volume.
    pub moment: [f64; 3],
}

/// Mass properties of a solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassProperties {
    /// Enclosed volume (cavities subtracted).
    pub volume: f64,
    /// Total boundary area.
    pub area: f64,
    /// Centroid of the enclosed volume.
    pub centroid: Vec3,
}

/// Contributions of one face.
pub fn face_terms(b: &Brep, face: usize) -> Result<FaceTerms, MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let s = b
        .surfaces
        .get(f.surface.0)
        .and_then(Surf::of)
        .ok_or(MeasureError::InvalidIndex)?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    match s {
        Surf::Plane(fr) => plane_terms(b, f, &fr, sign, face),
        Surf::Cyl(fr, r) => cyl_terms(b, f, &fr, r, sign, face),
    }
}

/// One traversed edge use: carrier and parameter path `t_s → t_e`.
fn use_paths(b: &Brep, f: &BrepFace) -> Result<Vec<(Curv, f64, f64)>, MeasureError> {
    let mut out = Vec::new();
    for lp in &f.loops {
        for u in &lp.uses {
            let e = b.edges.get(u.edge.0).ok_or(MeasureError::InvalidIndex)?;
            let c = b
                .curves
                .get(e.curve.0)
                .and_then(Curv::of)
                .ok_or(MeasureError::InvalidIndex)?;
            let (t0, t1) = match e.span {
                EdgeSpan::Ring => (0.0, TAU),
                EdgeSpan::Bounded { range, .. } => range,
            };
            if u.sense == Sense::Forward {
                out.push((c, t0, t1));
            } else {
                out.push((c, t1, t0));
            }
        }
    }
    Ok(out)
}

/// Green integrals `[∮u dv, ∫∫u, ∫∫v, ∫∫u², ∫∫v², ∫∫uv]` of a straight path.
fn line_green(a: [f64; 2], b: [f64; 2]) -> [f64; 6] {
    let du = b[0] - a[0];
    let dv = b[1] - a[1];
    let f = |s: f64| {
        let u = a[0] + s * du;
        let v = a[1] + s * dv;
        [
            u * dv,
            0.5 * u * u * dv,
            -0.5 * v * v * du,
            u * u * u / 3.0 * dv,
            -(v * v * v) / 3.0 * du,
            0.5 * u * u * v * dv,
        ]
    };
    let (f0, fm, f1) = (f(0.0), f(0.5), f(1.0));
    let mut out = [0.0; 6];
    for k in 0..6 {
        out[k] = (f0[k] + 4.0 * fm[k] + f1[k]) / 6.0;
    }
    out
}

/// Green integrals of a circular arc about chart center `c`, radius `r`,
/// chart angle `a0 → a1`, as the signed sector minus its two radii.
fn arc_green(c: [f64; 2], r: f64, a0: f64, a1: f64) -> [f64; 6] {
    let (s0, c0) = sincos(a0);
    let (s1, c1) = sincos(a1);
    let d = a1 - a0;
    let r2 = r * r;
    let r3 = r2 * r;
    let r4 = r2 * r2;
    let area = 0.5 * r2 * d;
    let mu = r3 / 3.0 * (s1 - s0);
    let mv = -r3 / 3.0 * (c1 - c0);
    let sin2 = 2.0 * s1 * c1 - 2.0 * s0 * c0;
    let muu = r4 / 4.0 * (0.5 * d + 0.25 * sin2);
    let mvv = r4 / 4.0 * (0.5 * d - 0.25 * sin2);
    let muv = r4 / 8.0 * (s1 * s1 - s0 * s0);
    let (cu, cv) = (c[0], c[1]);
    let sector = [
        area,
        cu * area + mu,
        cv * area + mv,
        cu * cu * area + 2.0 * cu * mu + muu,
        cv * cv * area + 2.0 * cv * mv + mvv,
        cu * cv * area + cu * mv + cv * mu + muv,
    ];
    let p0 = [cu + r * c0, cv + r * s0];
    let p1 = [cu + r * c1, cv + r * s1];
    let l0 = line_green(c, p0);
    let l1 = line_green(p1, c);
    let mut out = [0.0; 6];
    for k in 0..6 {
        out[k] = sector[k] - l0[k] - l1[k];
    }
    out
}

fn plane_terms(
    b: &Brep,
    f: &BrepFace,
    fr: &Fr,
    sign: f64,
    face: usize,
) -> Result<FaceTerms, MeasureError> {
    let chart = |p: Vec3| {
        let l = fr.local(p);
        [l.x, l.y]
    };
    let mut g = [0.0; 6];
    for (c, ts, te) in use_paths(b, f)? {
        let add = match c {
            Curv::Line { .. } => line_green(chart(c.eval(ts)), chart(c.eval(te))),
            Curv::Circle(cf, r) => {
                if cf.z.cross(fr.z).norm() > 1e-6 {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
                let sg = if cf.z.dot(fr.z) > 0.0 { 1.0 } else { -1.0 };
                let ax = atan2(cf.x.dot(fr.y), cf.x.dot(fr.x));
                arc_green(chart(cf.o), r, ax + sg * ts, ax + sg * te)
            }
        };
        for k in 0..6 {
            g[k] += add[k];
        }
    }
    let o = fr.o.to_array();
    let x = fr.x.to_array();
    let y = fr.y.to_array();
    let z = fr.z.to_array();
    let mut moment = [0.0; 3];
    for i in 0..3 {
        moment[i] = 0.5
            * z[i]
            * (o[i] * o[i] * g[0]
                + 2.0 * o[i] * (x[i] * g[1] + y[i] * g[2])
                + x[i] * x[i] * g[3]
                + 2.0 * x[i] * y[i] * g[5]
                + y[i] * y[i] * g[4]);
    }
    Ok(FaceTerms {
        area: sign * g[0],
        volume: fr.o.dot(fr.z) * g[0] / 3.0,
        moment,
    })
}

/// `[∫w, ∫w², ∫w³]` over `θ_s → θ_e` for `w = p cos θ + q sin θ`.
fn trig_powers(p: f64, q: f64, ts: f64, te: f64) -> [f64; 3] {
    let anti = |t: f64| {
        let (s, c) = sincos(t);
        let w1 = p * s - q * c;
        let w2 = p * p * 0.5 * (t + s * c) + 2.0 * p * q * 0.5 * s * s + q * q * 0.5 * (t - s * c);
        let w3 = p * p * p * (s - s * s * s / 3.0)
            + 3.0 * p * p * q * (-(c * c * c) / 3.0)
            + 3.0 * p * q * q * (s * s * s / 3.0)
            + q * q * q * (-c + c * c * c / 3.0);
        [w1, w2, w3]
    };
    let (a, bb) = (anti(te), anti(ts));
    [a[0] - bb[0], a[1] - bb[1], a[2] - bb[2]]
}

fn cyl_terms(
    b: &Brep,
    f: &BrepFace,
    fr: &Fr,
    r: f64,
    sign: f64,
    face: usize,
) -> Result<FaceTerms, MeasureError> {
    let o = fr.o.to_array();
    let x = fr.x.to_array();
    let y = fr.y.to_array();
    let a = fr.z.to_array();
    let (po, qo) = (fr.o.dot(fr.x), fr.o.dot(fr.y));
    let mut area_g = 0.0;
    let mut vol_g = 0.0;
    let mut mom_g = [0.0; 3];
    for (c, ts, te) in use_paths(b, f)? {
        match c {
            Curv::Line { d, .. } => {
                if d.cross(fr.z).norm() > 1e-6 {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
            }
            Curv::Circle(cf, rr) => {
                let l = fr.local(cf.o);
                if cf.z.cross(fr.z).norm() > 1e-6
                    || (l.x * l.x + l.y * l.y).sqrt() > 1e-6
                    || (rr - r).abs() > 1e-6
                {
                    return Err(MeasureError::UnsupportedEdge { face });
                }
                let h = l.z;
                let sg = if cf.z.dot(fr.z) > 0.0 { 1.0 } else { -1.0 };
                let tx = atan2(cf.x.dot(fr.y), cf.x.dot(fr.x));
                let (th_s, th_e) = (tx + sg * ts, tx + sg * te);
                let dth = th_e - th_s;
                let (ss, cs) = sincos(th_s);
                let (se, ce) = sincos(th_e);
                area_g -= r * h * dth;
                vol_g -= h * r * (r * dth + po * (se - ss) - qo * (ce - cs));
                for i in 0..3 {
                    let w = trig_powers(x[i], y[i], th_s, th_e);
                    let g = r
                        * h
                        * ((o[i] * o[i] + a[i] * o[i] * h + a[i] * a[i] * h * h / 3.0) * w[0]
                            + (2.0 * o[i] * r + a[i] * r * h) * w[1]
                            + r * r * w[2]);
                    mom_g[i] -= g;
                }
            }
        }
    }
    Ok(FaceTerms {
        area: sign * area_g,
        volume: vol_g / 3.0,
        moment: [0.5 * mom_g[0], 0.5 * mom_g[1], 0.5 * mom_g[2]],
    })
}

/// Signed volume enclosed by a set of faces (positive for outward-oriented
/// closed shells, negative for cavity shells).
pub fn shell_volume(b: &Brep, faces: &[FaceIx]) -> Result<f64, MeasureError> {
    let mut v = 0.0;
    for f in faces {
        v += face_terms(b, f.0)?.volume;
    }
    Ok(v)
}

/// Total enclosed volume of every solid in `b`.
pub fn volume(b: &Brep) -> Result<f64, MeasureError> {
    let mut v = 0.0;
    for f in 0..b.faces.len() {
        v += face_terms(b, f)?.volume;
    }
    Ok(v)
}

/// Total boundary area of `b`.
pub fn area(b: &Brep) -> Result<f64, MeasureError> {
    let mut a = 0.0;
    for f in 0..b.faces.len() {
        a += face_terms(b, f)?.area;
    }
    Ok(a)
}

/// Volume, area, and centroid of `b`.
#[allow(clippy::needless_range_loop)]
pub fn mass_properties(b: &Brep) -> Result<MassProperties, MeasureError> {
    let mut v = 0.0;
    let mut a = 0.0;
    let mut m = [0.0; 3];
    for f in 0..b.faces.len() {
        let t = face_terms(b, f)?;
        v += t.volume;
        a += t.area;
        for i in 0..3 {
            m[i] += t.moment[i];
        }
    }
    if v.abs() <= f64::MIN_POSITIVE || !v.is_finite() {
        return Err(MeasureError::ZeroVolume);
    }
    Ok(MassProperties {
        volume: v,
        area: a,
        centroid: Vec3::new(m[0] / v, m[1] / v, m[2] / v),
    })
}
