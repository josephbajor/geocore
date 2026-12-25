//! Second moments of volume and the inertia tensor.
//!
//! The second moments `S_ij = ∫ x_i x_j dV` follow from the divergence
//! theorem with cubic boundary integrands, `S_ii = ⅓∮ x_i³ n_i dA` and
//! `S_ij = ½∮ x_i² x_j n_i dA` for the pairs `xy, yz, zx`:
//!
//! * on a planar face the integrands are cubic polynomials of the chart
//!   coordinates, integrated exactly from the region's moments
//!   ([`super::planar`]) for line, circle and ellipse edges alike, and by
//!   adaptive quadrature along general intersection arcs;
//! * on every curved face the same boundary integrals as the first moments
//!   ([`super::revolved`]) with three more densities.
//!
//! The unit-density inertia tensor about a point `c` is
//! `I = tr(S_c)·𝟙 − S_c` with `S_c = S − V c cᵀ`. Its principal moments are
//! the eigenvalues of `I`, found by cyclic Jacobi rotations (arithmetic and
//! `sqrt` only, a fixed sweep order, hence deterministic). An axis is named
//! only when its moment is separated from both others by more than
//! [`AXIS_SEPARATION`] of the largest moment: by the Davis–Kahan bound the
//! named axis is then accurate to about the tensor's relative error divided
//! by that separation.

#![allow(clippy::needless_range_loop)]

use super::planar::{DEGREE, Moments, Piece2, affine_product, moments};
use super::revolved::{self, Meridian};
use super::{MeasureError, Path, Use, near_nappe, plane_reach, quad, use_loops};
use crate::brep::{Brep, BrepSurface};
use crate::geom::Fr;
use kcore::math::sincos;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

/// Relative separation of principal moments below which their axes are not
/// named.
pub const AXIS_SEPARATION: f64 = 1e-8;

/// Principal moments of an inertia tensor and the axes that are certified.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrincipalInertia {
    /// Principal moments in ascending order.
    pub moments: [f64; 3],
    /// Unit axis of each moment, `None` when the moment coincides with
    /// another within [`AXIS_SEPARATION`] (its axis is then not unique).
    /// Each named axis has its largest-magnitude component positive.
    pub axes: [Option<Vec3>; 3],
}

/// Contributions `[S_xx, S_yy, S_zz, S_xy, S_yz, S_zx]` of one face to the
/// second moments `S_ij = ∫ x_i x_j dV` of the enclosed volume about the
/// world origin.
pub fn face_second_moments(b: &Brep, face: usize) -> Result<[f64; 6], MeasureError> {
    let f = b.faces.get(face).ok_or(MeasureError::InvalidIndex)?;
    let s = b
        .surfaces
        .get(f.surface.0)
        .ok_or(MeasureError::InvalidIndex)?;
    let sign = if f.sense == Sense::Forward { 1.0 } else { -1.0 };
    let loops = use_loops(b, f, face)?;
    let (meridian, frame) = match s {
        BrepSurface::Plane(plane) => return plane_second(&loops, &Fr::of(plane.frame()), face),
        BrepSurface::Cylinder(c) => (Meridian::Cylinder { radius: c.radius() }, c.frame()),
        BrepSurface::Cone(c) => {
            let c = near_nappe(c, &loops);
            let (sin, cos) = sincos(c.half_angle());
            let meridian = Meridian::Cone {
                radius: c.radius(),
                sin,
                cos,
            };
            return revolved::second_terms(meridian, &Fr::of(c.frame()), sign, &loops, face);
        }
        BrepSurface::Sphere(sp) => (
            Meridian::Sphere {
                radius: sp.radius(),
            },
            sp.frame(),
        ),
        BrepSurface::Torus(t) => (
            Meridian::Torus {
                major: t.major_radius(),
                minor: t.minor_radius(),
            },
            t.frame(),
        ),
    };
    revolved::second_terms(meridian, &Fr::of(frame), sign, &loops, face)
}

/// The face's boundary as pieces in the plane chart, or `None` when a conic
/// edge does not lie in a plane parallel to the chart.
fn chart_pieces(loops: &[Vec<Use>], fr: &Fr) -> Option<Vec<Piece2>> {
    let chart = |p: Vec3| {
        let l = fr.local(p);
        [l.x, l.y]
    };
    let mut pieces = Vec::new();
    for (c, ts, te) in loops.iter().flatten() {
        let (ts, te) = (*ts, *te);
        pieces.push(match *c {
            Path::Line { .. } => Piece2::Line {
                a: chart(c.eval(ts)),
                b: chart(c.eval(te)),
            },
            Path::Circle { fr: cf, r } => conic_piece(fr, &cf, r, r, ts, te)?,
            Path::Ellipse { fr: ef, a, b } => conic_piece(fr, &ef, a, b, ts, te)?,
            Path::Section(_) => Piece2::Integrated(section_moments(c, fr, ts, te)?),
        });
    }
    Some(pieces)
}

/// Region moments contributed by an intersection arc, by adaptive
/// quadrature of the forms the other pieces integrate exactly.
fn section_moments(path: &Path, fr: &Fr, ts: f64, te: f64) -> Option<Moments> {
    let reach = plane_reach(path, fr, ts, te)?;
    // Exponents `(a, b)` of the ten moments of degree at most three.
    let mut powers = [(0, 0); 10];
    let all = (0..=DEGREE).flat_map(|a| (0..=DEGREE - a).map(move |b| (a, b)));
    for (slot, power) in powers.iter_mut().zip(all) {
        *slot = power;
    }
    let power = |x: f64, n: usize| (0..n).fold(1.0, |acc, _| acc * x);
    let found = quad::adaptive(
        &mut |t| {
            let (p, d) = path.at(t);
            let p = fr.local(p);
            let dv = d.dot(fr.y);
            Some(powers.map(|(a, b)| power(p.x, a + 1) * power(p.y, b) / (a as f64 + 1.0) * dv))
        },
        ts,
        te,
        revolved::panels_of(path, ts, te),
        powers.map(|(a, b)| 1e-10 * power(reach, a + b + 2)),
    )?;
    let mut out = [[0.0; DEGREE + 1]; DEGREE + 1];
    for ((a, b), value) in powers.into_iter().zip(found) {
        out[a][b] = value;
    }
    Some(out)
}

fn conic_piece(fr: &Fr, cf: &Fr, a: f64, b: f64, t0: f64, t1: f64) -> Option<Piece2> {
    if cf.z.cross(fr.z).norm() > 1e-6 {
        return None;
    }
    let centre = fr.local(cf.o);
    let (x, y) = (fr.local_dir(cf.x), fr.local_dir(cf.y));
    Some(Piece2::Conic {
        c0: [centre.x, centre.y],
        c1: [a * x.x, a * x.y],
        c2: [b * y.x, b * y.y],
        t0,
        t1,
    })
}

fn plane_second(loops: &[Vec<Use>], fr: &Fr, face: usize) -> Result<[f64; 6], MeasureError> {
    let pieces = chart_pieces(loops, fr).ok_or(MeasureError::UnsupportedEdge { face })?;
    let m = moments(&pieces);
    let (o, x, y, z) = (
        fr.o.to_array(),
        fr.x.to_array(),
        fr.y.to_array(),
        fr.z.to_array(),
    );
    // The coordinate `x_i` as an affine form of the chart coordinates; the
    // signed chart moments already carry the face orientation.
    let form = |i: usize| [o[i], x[i], y[i]];
    let cube = |i: usize| affine_product(&m, &[form(i), form(i), form(i)]) * z[i] / 3.0;
    let mixed = |i: usize, j: usize| 0.5 * affine_product(&m, &[form(i), form(i), form(j)]) * z[i];
    Ok([
        cube(0),
        cube(1),
        cube(2),
        mixed(0, 1),
        mixed(1, 2),
        mixed(2, 0),
    ])
}

/// The symmetric matrix of second moments `[xx, yy, zz, xy, yz, zx]`.
pub(super) fn symmetric(s: [f64; 6]) -> [[f64; 3]; 3] {
    [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]]
}

/// The inertia tensor `tr(S)·𝟙 − S` of second moments `S`.
pub(super) fn inertia_of(s: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let trace = s[0][0] + s[1][1] + s[2][2];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = if i == j { trace - s[i][j] } else { -s[i][j] };
        }
    }
    out
}

/// Jacobi rotations of a symmetric matrix: eigenvalues and the matrix whose
/// columns are the matching unit eigenvectors.
fn jacobi(mut a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _sweep in 0..64 {
        let off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        let diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
        if off <= 1e-34 * diag || off == 0.0 {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq == 0.0 {
                continue;
            }
            let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = if tau.abs() > 1e150 {
                0.5 / tau
            } else {
                let sign = if tau >= 0.0 { 1.0 } else { -1.0 };
                sign / (tau.abs() + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;
            // a ← Jᵀ a J, v ← v J with the rotation in the (p, q) plane.
            for k in 0..3 {
                let (akp, akq) = (a[k][p], a[k][q]);
                a[k][p] = c * akp - s * akq;
                a[k][q] = s * akp + c * akq;
            }
            for k in 0..3 {
                let (apk, aqk) = (a[p][k], a[q][k]);
                a[p][k] = c * apk - s * aqk;
                a[q][k] = s * apk + c * aqk;
            }
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            for row in &mut v {
                let (vp, vq) = (row[p], row[q]);
                row[p] = c * vp - s * vq;
                row[q] = s * vp + c * vq;
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
}

/// Principal moments and certified axes of a symmetric tensor.
pub fn principal_inertia(tensor: &[[f64; 3]; 3]) -> PrincipalInertia {
    let (values, vectors) = jacobi(*tensor);
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| values[i].total_cmp(&values[j]));
    let moments = order.map(|k| values[k]);
    let scale = moments.iter().fold(0.0_f64, |acc, m| acc.max(m.abs()));
    let separation = AXIS_SEPARATION * scale;
    let mut axes = [None; 3];
    for (slot, &k) in order.iter().enumerate() {
        let gap = (0..3)
            .filter(|&j| j != k)
            .map(|j| (values[j] - values[k]).abs())
            .fold(f64::INFINITY, f64::min);
        let axis = Vec3::new(vectors[0][k], vectors[1][k], vectors[2][k]);
        // The rotations keep the residual at rounding level; check it.
        let image = Vec3::new(
            tensor[0][0] * axis.x + tensor[0][1] * axis.y + tensor[0][2] * axis.z,
            tensor[1][0] * axis.x + tensor[1][1] * axis.y + tensor[1][2] * axis.z,
            tensor[2][0] * axis.x + tensor[2][1] * axis.y + tensor[2][2] * axis.z,
        );
        let residual = (image - axis * values[k]).norm();
        if !(gap > separation && residual <= 1e-12 * scale && scale.is_finite()) {
            continue;
        }
        let a = axis.to_array();
        let mut lead = 0;
        for i in 1..3 {
            if a[i].abs() > a[lead].abs() {
                lead = i;
            }
        }
        axes[slot] = Some(if a[lead] < 0.0 { -axis } else { axis });
    }
    PrincipalInertia { moments, axes }
}
