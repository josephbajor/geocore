//! Embedding and orientation of shells of revolution.
//!
//! **Theorem.** Let every face of a closed shell lie on a surface of
//! revolution about one axis `A` — a plane normal to `A`, a cylinder, cone
//! or torus coaxial with `A`, or a sphere centred on `A` — and be bounded
//! only by whole circles coaxial with `A` (rings). Each face is then the
//! revolution of one *meridian piece* in the half plane `ρ ≥ 0` (`ρ` the
//! distance from `A`, `h` the height along it): a straight segment (plane,
//! cylinder, cone) or a circular arc (sphere, torus) between the meridian
//! points `(ρ, h)` of its rings, or from one ring to the axis (a disc, a
//! spherical cap). Two coaxial surfaces of revolution meet exactly in the
//! revolution of their meridians' common points, so the shell is embedded
//! iff the pieces, chained through the rings and closed along the axis when
//! the chain ends on it, form a simple closed curve `Γ` that meets the axis
//! only at the chain's two ends.
//!
//! **Orientation.** With the outward normal `n` of each face written in the
//! meridian plane, the boundary of the meridian region is traversed with
//! the region on its left exactly when every piece runs along `t = rot₉₀(n)`
//! (`n` on its right). A ring loop that runs counterclockwise about `A`
//! has its face on the `+t` side (it starts the piece), clockwise on the
//! `−t` side (it ends it), because the face lies to the left of its loops
//! seen against `n`. Chaining therefore checks the local senses, and the
//! sign of the area enclosed by `Γ` is the shell's winding: positive for an
//! outward shell, negative for an inward (cavity) one.
//!
//! **Certification.** Coaxiality uses the shared certified parallel and
//! on-axis predicates (angular and linear resolution). Simplicity of `Γ` is
//! proved by recursive subdivision of conservative piece enclosures (chord
//! boxes inflated by the arc sagitta and a margin `E` of four linear
//! resolutions plus a rounding floor): non-adjacent pieces must have
//! separated enclosures; adjacent pieces may meet only at their joint,
//! which is proved by a cone lemma — within arc length `δ` of the joint
//! each piece lies in a cone of half-angle `δ / 2r` about its tangent ray,
//! and the two cones are disjoint when the angle between the rays exceeds
//! the sum of the half-angles. Pieces must clear the axis by `E` except at
//! the chain ends, where the same lemma applies. Any failure, overflowed
//! work cap, or unsupported face returns no certificate.

use crate::entity::{FaceId, Sense, ShellId};
use crate::geom::{CurveGeom, SurfaceGeom};
use crate::loop_proof::is_one_vertex_full_period_circle_edge;
use crate::store::Store;
use kcore::error::Result;
use kcore::math::{atan2, sincos};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::shell_lemmas::{
    all_shell_faces_consumed, certified_parallel, coordinate_interval, oriented_dot_sign,
};
use super::{ShellCertification, ShellEmbedding, ShellOrientation, certified_point_on_axis};

/// Most faces a shell may have for this proof.
const MAX_FACES: usize = 512;
/// Most enclosure-pair tests per shell.
const MAX_WORK: usize = 1 << 20;
/// Deepest subdivision of one piece (a parameter width of `2⁻²⁴`).
const MAX_DEPTH: u32 = 24;

type P2 = [f64; 2];

#[path = "revolution_region_proof.rs"]
mod region;
pub(crate) use region::certify_revolution_region;

/// One end of a meridian piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    /// A ring edge, by index into the ring table.
    Ring(usize),
    /// The axis.
    Axis,
}

/// A meridian piece: a segment or a circular arc, parameterized on `[0, 1]`.
#[derive(Debug, Clone, Copy)]
enum Geom {
    Segment { a: P2, b: P2 },
    Arc { c: P2, r: f64, t0: f64, t1: f64 },
}

impl Geom {
    fn at(&self, u: f64) -> P2 {
        match *self {
            Geom::Segment { a, b } => [a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u],
            Geom::Arc { c, r, t0, t1 } => {
                let (s, k) = sincos(t0 + (t1 - t0) * u);
                [c[0] + r * k, c[1] + r * s]
            }
        }
    }

    /// Unit tangent in the traversal direction.
    fn tangent(&self, u: f64) -> Option<P2> {
        let raw = match *self {
            Geom::Segment { a, b } => [b[0] - a[0], b[1] - a[1]],
            Geom::Arc { t0, t1, .. } => {
                let (s, k) = sincos(t0 + (t1 - t0) * u);
                let sign = if t1 > t0 { 1.0 } else { -1.0 };
                [-s * sign, k * sign]
            }
        };
        let norm = (raw[0] * raw[0] + raw[1] * raw[1]).sqrt();
        (norm > 0.0 && norm.is_finite()).then(|| [raw[0] / norm, raw[1] / norm])
    }

    fn length(&self) -> f64 {
        match *self {
            Geom::Segment { a, b } => ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt(),
            Geom::Arc { r, t0, t1, .. } => r * (t1 - t0).abs(),
        }
    }

    /// Radius of curvature (`∞` for a segment).
    fn radius(&self) -> f64 {
        match *self {
            Geom::Segment { .. } => f64::INFINITY,
            Geom::Arc { r, .. } => r,
        }
    }

    /// Conservative enclosure `[ρlo, ρhi] × [hlo, hhi]` of the sub-piece
    /// `[u0, u1]`, or `None` when the sub-arc is too wide to bound by its
    /// sagitta.
    fn enclosure(&self, u0: f64, u1: f64) -> Option<[f64; 4]> {
        let (p, q) = (self.at(u0), self.at(u1));
        let sagitta = match *self {
            Geom::Segment { .. } => 0.0,
            Geom::Arc { r, t0, t1, .. } => {
                let width = (t1 - t0).abs() * (u1 - u0);
                if width > core::f64::consts::FRAC_PI_2 {
                    return None;
                }
                // r (1 - cos(w/2)) ≤ r w² / 8.
                r * width * width / 8.0
            }
        };
        Some([
            p[0].min(q[0]) - sagitta,
            p[0].max(q[0]) + sagitta,
            p[1].min(q[1]) - sagitta,
            p[1].max(q[1]) + sagitta,
        ])
    }
}

#[derive(Debug, Clone, Copy)]
struct Piece {
    start: End,
    end: End,
    geom: Geom,
}

/// One ring of the shell: its edge and meridian point.
struct Ring {
    edge: crate::entity::EdgeId,
    point: P2,
}

/// The meridian frame: axis origin and unit direction.
struct Axis {
    frame: Frame,
}

impl Axis {
    fn height(&self, point: kgeom::vec::Point3) -> Option<f64> {
        let h = coordinate_interval(&self.frame, self.frame.z(), point);
        (h.lo().is_finite() && h.hi().is_finite()).then(|| 0.5 * h.lo() + 0.5 * h.hi())
    }

    fn coaxial(&self, frame: &Frame) -> bool {
        certified_parallel(frame.z(), self.frame.z())
            && certified_point_on_axis(&self.frame, frame.origin())
    }

    /// `+1` when `direction` points along the axis, `-1` against it.
    fn alignment(&self, direction: Vec3) -> Option<f64> {
        if !certified_parallel(direction, self.frame.z()) {
            return None;
        }
        oriented_dot_sign(direction, self.frame.z()).map(f64::from)
    }
}

/// Attempt the revolution-shell theorem on one shell.
pub(super) fn certify_revolution_shell(
    store: &Store,
    shell_id: ShellId,
) -> Result<Option<ShellCertification>> {
    let shell = store.get(shell_id)?;
    let Some(axis) = first_axis(store, &shell.faces)? else {
        return Ok(None);
    };
    let mut work = 0_usize;
    Ok(
        meridian(store, shell_id, &axis, &mut work)?.map(|meridian| ShellCertification {
            embedding: ShellEmbedding::Certified,
            orientation: meridian.orientation,
        }),
    )
}

/// A certified meridian curve of one shell.
struct Meridian {
    curve: Vec<Piece>,
    orientation: ShellOrientation,
    margin: f64,
}

/// The shell's meridian curve about `axis`, proved simple, with the
/// orientation its enclosed area gives; `None` when any step fails.
fn meridian(
    store: &Store,
    shell_id: ShellId,
    axis: &Axis,
    work: &mut usize,
) -> Result<Option<Meridian>> {
    let shell = store.get(shell_id)?;
    if shell.faces.is_empty()
        || shell.faces.len() > MAX_FACES
        || !all_shell_faces_consumed(store, shell_id, &shell.faces)?
    {
        return Ok(None);
    }
    let mut rings: Vec<Ring> = Vec::new();
    let mut pieces = Vec::with_capacity(shell.faces.len());
    for &face_id in &shell.faces {
        let Some(piece) = face_piece(store, shell_id, face_id, axis, &mut rings)? else {
            return Ok(None);
        };
        pieces.push(piece);
    }
    let Some(curve) = chain(&pieces, &rings) else {
        return Ok(None);
    };
    let scale = curve_scale(&curve);
    if !scale.is_finite() {
        return Ok(None);
    }
    let margin = 4.0 * LINEAR_RESOLUTION + 1.0e-12 * scale;
    if !simple(&curve, margin, work) {
        return Ok(None);
    }
    let area = signed_area(&curve);
    let floor = 1.0e-9 * scale * scale;
    let orientation = if area > floor {
        ShellOrientation::Positive
    } else if area < -floor {
        ShellOrientation::Negative
    } else {
        return Ok(None);
    };
    Ok(Some(Meridian {
        curve,
        orientation,
        margin,
    }))
}

fn curve_scale(curve: &[Piece]) -> f64 {
    curve
        .iter()
        .map(|piece| match piece.geom {
            Geom::Segment { a, b } => a[0].abs().max(a[1].abs()).max(b[0].abs()).max(b[1].abs()),
            Geom::Arc { c, r, .. } => c[0].abs().max(c[1].abs()) + r,
        })
        .fold(1.0_f64, f64::max)
}

/// The axis of the first ring circle of the shell.
fn first_axis(store: &Store, faces: &[FaceId]) -> Result<Option<Axis>> {
    for &face_id in faces {
        for &loop_id in &store.get(face_id)?.loops {
            for &fin_id in &store.get(loop_id)?.fins {
                let edge = store.get(store.get(fin_id)?.edge)?;
                if let Some(curve) = edge.curve
                    && let CurveGeom::Circle(circle) = store.get(curve)?
                {
                    return Ok(Some(Axis {
                        frame: *circle.frame(),
                    }));
                }
            }
        }
    }
    Ok(None)
}

/// The ring a single-fin loop runs along, and `+1` when it runs
/// counterclockwise about the axis.
fn ring_of(
    store: &Store,
    loop_id: crate::entity::LoopId,
    axis: &Axis,
    rings: &mut Vec<Ring>,
) -> Result<Option<(usize, f64)>> {
    let loop_ = store.get(loop_id)?;
    let [fin_id] = loop_.fins.as_slice() else {
        return Ok(None);
    };
    let fin = store.get(*fin_id)?;
    let edge = store.get(fin.edge)?;
    let whole = edge.bounds.is_none() && edge.vertices == [None, None];
    if edge.tolerance.is_some()
        || edge.fins.len() != 2
        || !(whole || is_one_vertex_full_period_circle_edge(store, edge)?)
    {
        return Ok(None);
    }
    let Some(curve) = edge.curve else {
        return Ok(None);
    };
    let CurveGeom::Circle(circle) = store.get(curve)? else {
        return Ok(None);
    };
    let Some(alignment) = axis.alignment(circle.frame().z()) else {
        return Ok(None);
    };
    if !certified_point_on_axis(&axis.frame, circle.frame().origin()) {
        return Ok(None);
    }
    let Some(height) = axis.height(circle.frame().origin()) else {
        return Ok(None);
    };
    let index = match rings.iter().position(|ring| ring.edge == fin.edge) {
        Some(index) => index,
        None => {
            rings.push(Ring {
                edge: fin.edge,
                point: [circle.radius(), height],
            });
            rings.len() - 1
        }
    };
    let sense = if fin.sense == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    Ok(Some((index, alignment * sense)))
}

/// The meridian piece of one face.
fn face_piece(
    store: &Store,
    shell_id: ShellId,
    face_id: FaceId,
    axis: &Axis,
    rings: &mut Vec<Ring>,
) -> Result<Option<Piece>> {
    let face = store.get(face_id)?;
    if face.shell != shell_id || face.loops.is_empty() || face.loops.len() > 2 {
        return Ok(None);
    }
    let mut start = None;
    let mut end = None;
    for &loop_id in &face.loops {
        let Some((ring, direction)) = ring_of(store, loop_id, axis, rings)? else {
            return Ok(None);
        };
        let slot = if direction > 0.0 {
            &mut start
        } else {
            &mut end
        };
        if slot.replace(ring).is_some() {
            return Ok(None);
        }
    }
    let point = |ring: usize| rings[ring].point;
    let sense = if face.sense == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    let piece = match store.get(face.surface)? {
        SurfaceGeom::Plane(plane) => {
            let Some(alignment) = axis.alignment(plane.frame().z()) else {
                return Ok(None);
            };
            let Some(level) = axis.height(plane.frame().origin()) else {
                return Ok(None);
            };
            if !rings_on(&[start, end], rings, |p| p[1] - level) {
                return Ok(None);
            }
            // n = (0, ±1); t = rot90(n) = (-n_h, 0).
            let toward_axis = sense * alignment > 0.0;
            match (start, end) {
                (Some(a), Some(b)) => {
                    let (pa, pb) = (point(a), point(b));
                    if (pb[0] < pa[0]) != toward_axis || pa[0] == pb[0] {
                        return Ok(None);
                    }
                    Some(segment(End::Ring(a), End::Ring(b), pa, pb))
                }
                (Some(a), None) if toward_axis => {
                    let pa = point(a);
                    Some(segment(End::Ring(a), End::Axis, pa, [0.0, pa[1]]))
                }
                (None, Some(b)) if !toward_axis => {
                    let pb = point(b);
                    Some(segment(End::Axis, End::Ring(b), [0.0, pb[1]], pb))
                }
                _ => None,
            }
        }
        SurfaceGeom::Cylinder(cylinder) => {
            if !axis.coaxial(cylinder.frame()) {
                return Ok(None);
            }
            // n = (sense, 0); t = (0, sense).
            let (Some(a), Some(b)) = (start, end) else {
                return Ok(None);
            };
            if !rings_on(&[start, end], rings, |p| p[0] - cylinder.radius()) {
                return Ok(None);
            }
            let (pa, pb) = (point(a), point(b));
            if (pb[1] - pa[1]) * sense <= 0.0 {
                return Ok(None);
            }
            Some(segment(End::Ring(a), End::Ring(b), pa, pb))
        }
        SurfaceGeom::Cone(cone) => {
            if !axis.coaxial(cone.frame()) {
                return Ok(None);
            }
            let Some(alignment) = axis.alignment(cone.frame().z()) else {
                return Ok(None);
            };
            let (Some(a), Some(b)) = (start, end) else {
                return Ok(None);
            };
            let (pa, pb) = (point(a), point(b));
            let Some(origin) = axis.height(cone.frame().origin()) else {
                return Ok(None);
            };
            let (sin, cos) = sincos(cone.half_angle());
            // Signed cone radius at a ring: r + tan(α)·v_local; both rings
            // must be on one nappe.
            let signed = |p: P2| cone.radius() + (sin / cos) * alignment * (p[1] - origin);
            if !rings_on(&[start, end], rings, |p| p[0] - signed(p).abs()) {
                return Ok(None);
            }
            let (sa, sb) = (signed(pa), signed(pb));
            let nappe = if sa > 0.0 && sb > 0.0 {
                1.0
            } else if sa < 0.0 && sb < 0.0 {
                -1.0
            } else {
                return Ok(None);
            };
            // Natural normal (cos α, -alignment·sin α) on the ρ > 0 nappe.
            let n = [nappe * sense * cos, -nappe * sense * alignment * sin];
            let t = [-n[1], n[0]];
            let along = (pb[0] - pa[0]) * t[0] + (pb[1] - pa[1]) * t[1];
            if along <= 0.0 {
                return Ok(None);
            }
            Some(segment(End::Ring(a), End::Ring(b), pa, pb))
        }
        SurfaceGeom::Sphere(sphere) => {
            if !certified_point_on_axis(&axis.frame, sphere.frame().origin()) {
                return Ok(None);
            }
            let Some(center) = axis.height(sphere.frame().origin()) else {
                return Ok(None);
            };
            let radius = sphere.radius();
            if !rings_on(&[start, end], rings, |p| {
                (p[0] * p[0] + (p[1] - center) * (p[1] - center)).sqrt() - radius
            }) {
                return Ok(None);
            }
            sphere_arc(
                [0.0, center],
                sphere.radius(),
                sense,
                start.map(|ring| (ring, point(ring))),
                end.map(|ring| (ring, point(ring))),
            )
        }
        SurfaceGeom::Torus(torus) => {
            if !axis.coaxial(torus.frame()) || torus.major_radius() <= torus.minor_radius() {
                return Ok(None);
            }
            let Some(center) = axis.height(torus.frame().origin()) else {
                return Ok(None);
            };
            let (Some(a), Some(b)) = (start, end) else {
                return Ok(None);
            };
            let c = [torus.major_radius(), center];
            let minor = torus.minor_radius();
            if !rings_on(&[start, end], rings, |p| {
                ((p[0] - c[0]) * (p[0] - c[0]) + (p[1] - c[1]) * (p[1] - c[1])).sqrt() - minor
            }) {
                return Ok(None);
            }
            arc(
                c,
                torus.minor_radius(),
                sense,
                (End::Ring(a), point(a)),
                (End::Ring(b), point(b)),
            )
        }
        _ => None,
    };
    Ok(piece)
}

/// Whether every given ring's meridian point has a residual within the
/// incidence margin on the face's meridian curve.
fn rings_on(ends: &[Option<usize>], rings: &[Ring], residual: impl Fn(P2) -> f64) -> bool {
    ends.iter().flatten().all(|&ring| {
        let point = rings[ring].point;
        let scale = point[0].abs().max(point[1].abs()).max(1.0);
        residual(point).abs() <= 4.0 * LINEAR_RESOLUTION + 1.0e-12 * scale
    })
}

fn segment(start: End, end: End, a: P2, b: P2) -> Piece {
    Piece {
        start,
        end,
        geom: Geom::Segment { a, b },
    }
}

fn angle_about(c: P2, p: P2) -> f64 {
    atan2(p[1] - c[1], p[0] - c[0])
}

/// The arc about `c` from `a` to `b`, counterclockwise when `direction > 0`
/// (an outward natural normal) and clockwise otherwise.
fn arc(c: P2, r: f64, direction: f64, a: (End, P2), b: (End, P2)) -> Option<Piece> {
    let tau = core::f64::consts::TAU;
    let (ta, tb) = (angle_about(c, a.1), angle_about(c, b.1));
    let mut sweep = (tb - ta) * direction;
    sweep -= tau * (sweep / tau).floor();
    if !(sweep > 1.0e-9 && sweep < tau - 1.0e-9) {
        return None;
    }
    Some(Piece {
        start: a.0,
        end: b.0,
        geom: Geom::Arc {
            c,
            r,
            t0: ta,
            t1: ta + direction * sweep,
        },
    })
}

/// A sphere piece: a zone between two rings (which must not pass a pole)
/// or a cap from a ring to the pole its traversal reaches first.
fn sphere_arc(
    c: P2,
    r: f64,
    direction: f64,
    start: Option<(usize, P2)>,
    end: Option<(usize, P2)>,
) -> Option<Piece> {
    let half = core::f64::consts::FRAC_PI_2;
    let pole = |up: bool| (End::Axis, [0.0, if up { c[1] + r } else { c[1] - r }]);
    let piece = match (start, end) {
        (Some((a, pa)), Some((b, pb))) => {
            arc(c, r, direction, (End::Ring(a), pa), (End::Ring(b), pb))?
        }
        (Some((a, pa)), None) => arc(c, r, direction, (End::Ring(a), pa), pole(direction > 0.0))?,
        (None, Some((b, pb))) => arc(c, r, direction, pole(direction < 0.0), (End::Ring(b), pb))?,
        (None, None) => return None,
    };
    // The meridian half circle is ρ ≥ 0: the arc must stay within it.
    let Geom::Arc { t0, t1, .. } = piece.geom else {
        return None;
    };
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    (lo >= -half - 1.0e-12 && hi <= half + 1.0e-12).then_some(piece)
}

/// Order the pieces into one closed curve, appending the axis segment when
/// the chain ends on the axis.
fn chain(pieces: &[Piece], rings: &[Ring]) -> Option<Vec<Piece>> {
    let mut starts = vec![None; rings.len()];
    let mut ends = vec![0_usize; rings.len()];
    let mut axis_start = None;
    let mut axis_ends = 0;
    for (index, piece) in pieces.iter().enumerate() {
        match piece.start {
            End::Ring(ring) => {
                if starts[ring].replace(index).is_some() {
                    return None;
                }
            }
            End::Axis => {
                if axis_start.replace(index).is_some() {
                    return None;
                }
            }
        }
        match piece.end {
            End::Ring(ring) => ends[ring] += 1,
            End::Axis => axis_ends += 1,
        }
    }
    if starts.iter().any(Option::is_none) || ends.iter().any(|&count| count != 1) {
        return None;
    }
    let first = match (axis_start, axis_ends) {
        (Some(first), 1) => first,
        (None, 0) => 0,
        _ => return None,
    };
    let mut order = Vec::with_capacity(pieces.len() + 1);
    let mut current = first;
    loop {
        order.push(pieces[current]);
        if order.len() > pieces.len() {
            return None;
        }
        match pieces[current].end {
            End::Ring(ring) => {
                current = starts[ring]?;
                if current == first {
                    break;
                }
            }
            End::Axis => break,
        }
    }
    if order.len() != pieces.len() {
        return None;
    }
    if axis_start.is_some() {
        let top = order.last()?.geom.at(1.0);
        let bottom = order.first()?.geom.at(0.0);
        // The axis closes the curve downwards, region on its +ρ side.
        if top[1] <= bottom[1] {
            return None;
        }
        order.push(segment(End::Axis, End::Axis, top, bottom));
    }
    Some(order)
}

/// Twice the enclosed signed area, `∮ ρ dh − h dρ`, halved.
fn signed_area(curve: &[Piece]) -> f64 {
    let mut twice = 0.0;
    for piece in curve {
        twice += match piece.geom {
            Geom::Segment { a, b } => a[0] * b[1] - b[0] * a[1],
            Geom::Arc { c, r, t0, t1 } => {
                let (s0, k0) = sincos(t0);
                let (s1, k1) = sincos(t1);
                r * r * (t1 - t0) + r * c[0] * (s1 - s0) - r * c[1] * (k1 - k0)
            }
        };
    }
    0.5 * twice
}

/// A joint between the end of piece `i` and the start of piece `j`, with
/// the near-zone widths (in each piece's parameter) where the cone lemma
/// separates them.
#[derive(Debug, Clone, Copy)]
struct Joint {
    first: usize,
    second: usize,
    first_from: f64,
    second_to: f64,
}

/// Cone lemma at the joint `end of p` = `start of q`: returns the near-zone
/// parameter widths for `p` and `q`.
fn cone_lemma(p: &Geom, q: &Geom) -> Option<(f64, f64)> {
    let dp = p.tangent(1.0)?;
    let dq = q.tangent(0.0)?;
    // Angle between the backward ray of p and the forward ray of q.
    let cosine = (-dp[0] * dq[0] - dp[1] * dq[1]).clamp(-1.0, 1.0);
    let sine = (dp[0] * dq[1] - dp[1] * dq[0]).abs();
    let angle = atan2(sine, cosine);
    let (lp, lq) = (p.length(), q.length());
    if !(lp > 0.0 && lq > 0.0 && angle.is_finite()) {
        return None;
    }
    let mut delta = 0.25 * lp.min(lq);
    for _ in 0..40 {
        let spread = 0.5 * delta / p.radius() + 0.5 * delta / q.radius();
        if angle > spread + 1.0e-9 && delta < 0.5 * p.radius().min(q.radius()) {
            return Some((delta / lp, delta / lq));
        }
        delta *= 0.5;
    }
    None
}

/// The axis-clearance near-zone of a piece ending (or starting) on the
/// axis: its tangent ray must point into `ρ > 0` by more than the cone's
/// half-angle.
fn axis_lemma(piece: &Geom, at_start: bool) -> Option<f64> {
    let d = piece.tangent(if at_start { 0.0 } else { 1.0 })?;
    // The ray away from the axis point along the piece.
    let away = if at_start { d } else { [-d[0], -d[1]] };
    if away[0] <= 0.0 {
        return None;
    }
    let angle = atan2(away[0], away[1].abs());
    let length = piece.length();
    let mut delta = 0.25 * length;
    for _ in 0..40 {
        if angle > 0.5 * delta / piece.radius() + 1.0e-9 && delta < 0.5 * piece.radius() {
            return Some(delta / length);
        }
        delta *= 0.5;
    }
    None
}

fn separated(a: [f64; 4], b: [f64; 4], margin: f64) -> bool {
    a[1] + margin < b[0] || b[1] + margin < a[0] || a[3] + margin < b[2] || b[3] + margin < a[2]
}

/// Whether the closed curve is simple and clears the axis except at the
/// axis segment.
fn simple(curve: &[Piece], margin: f64, work: &mut usize) -> bool {
    let count = curve.len();
    let axis_closed =
        matches!(curve.last(), Some(piece) if piece.start == End::Axis && piece.end == End::Axis);
    // Joints between consecutive pieces (cyclic).
    let mut joints = Vec::with_capacity(count);
    for i in 0..count {
        let j = (i + 1) % count;
        let Some((first_from, second_to)) = cone_lemma(&curve[i].geom, &curve[j].geom) else {
            return false;
        };
        joints.push(Joint {
            first: i,
            second: j,
            first_from: 1.0 - first_from,
            second_to,
        });
    }
    for i in 0..count {
        for j in i + 1..count {
            let shared: Vec<Joint> = joints
                .iter()
                .copied()
                .filter(|joint| {
                    (joint.first == i && joint.second == j)
                        || (joint.first == j && joint.second == i)
                })
                .collect();
            if !disjoint(curve, i, j, &shared, margin, work) {
                return false;
            }
        }
    }
    // Axis clearance of every piece but the axis segment.
    let pieces = if axis_closed { count - 1 } else { count };
    for (index, piece) in curve.iter().enumerate().take(pieces) {
        let start_zone = if axis_closed && index == 0 {
            match axis_lemma(&piece.geom, true) {
                Some(width) => width,
                None => return false,
            }
        } else {
            0.0
        };
        let end_zone = if axis_closed && index + 1 == pieces {
            match axis_lemma(&piece.geom, false) {
                Some(width) => 1.0 - width,
                None => return false,
            }
        } else {
            1.0
        };
        if !clears_axis(&piece.geom, 0.0, 1.0, start_zone, end_zone, margin, 0, work) {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn clears_axis(
    geom: &Geom,
    u0: f64,
    u1: f64,
    start_zone: f64,
    end_zone: f64,
    margin: f64,
    depth: u32,
    work: &mut usize,
) -> bool {
    *work += 1;
    if *work > MAX_WORK {
        return false;
    }
    if u1 <= start_zone || u0 >= end_zone {
        return true;
    }
    if let Some(enclosure) = geom.enclosure(u0, u1)
        && enclosure[0] > margin
    {
        return true;
    }
    if depth >= MAX_DEPTH {
        return false;
    }
    let mid = 0.5 * u0 + 0.5 * u1;
    clears_axis(geom, u0, mid, start_zone, end_zone, margin, depth + 1, work)
        && clears_axis(geom, mid, u1, start_zone, end_zone, margin, depth + 1, work)
}

/// Whether pieces `i` and `j` meet only at their shared joints.
fn disjoint(
    curve: &[Piece],
    i: usize,
    j: usize,
    shared: &[Joint],
    margin: f64,
    work: &mut usize,
) -> bool {
    let mut stack = vec![(0.0_f64, 1.0_f64, 0.0_f64, 1.0_f64, 0_u32, 0_u32)];
    while let Some((u0, u1, v0, v1, du, dv)) = stack.pop() {
        *work += 1;
        if *work > MAX_WORK {
            return false;
        }
        // Both sub-pieces inside one joint's near-zones: the cone lemma.
        let near = shared.iter().any(|joint| {
            let (zone_i, zone_j) = if joint.first == i {
                ((joint.first_from, 1.0), (0.0, joint.second_to))
            } else {
                ((0.0, joint.second_to), (joint.first_from, 1.0))
            };
            u0 >= zone_i.0 && u1 <= zone_i.1 && v0 >= zone_j.0 && v1 <= zone_j.1
        });
        if near {
            continue;
        }
        let (a, b) = (
            curve[i].geom.enclosure(u0, u1),
            curve[j].geom.enclosure(v0, v1),
        );
        if let (Some(a), Some(b)) = (a, b)
            && separated(a, b, margin)
        {
            continue;
        }
        let split_i = match (a, b) {
            (None, _) => true,
            (_, None) => false,
            _ => (u1 - u0) * curve[i].geom.length() >= (v1 - v0) * curve[j].geom.length(),
        };
        if split_i {
            if du >= MAX_DEPTH {
                return false;
            }
            let mid = 0.5 * u0 + 0.5 * u1;
            stack.push((u0, mid, v0, v1, du + 1, dv));
            stack.push((mid, u1, v0, v1, du + 1, dv));
        } else {
            if dv >= MAX_DEPTH {
                return false;
            }
            let mid = 0.5 * v0 + 0.5 * v1;
            stack.push((u0, u1, v0, mid, du, dv + 1));
            stack.push((u0, u1, mid, v1, du, dv + 1));
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn polygon(points: &[P2]) -> Vec<Piece> {
        (0..points.len())
            .map(|index| {
                segment(
                    End::Ring(index),
                    End::Ring((index + 1) % points.len()),
                    points[index],
                    points[(index + 1) % points.len()],
                )
            })
            .collect()
    }

    fn certify(curve: &[Piece]) -> bool {
        let mut work = 0;
        simple(curve, 4.0 * LINEAR_RESOLUTION, &mut work)
    }

    #[test]
    fn simple_meridians_certify_with_their_winding() {
        let tube = polygon(&[[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]]);
        assert!(certify(&tube));
        assert_eq!(signed_area(&tube), 1.0);
        let torus = vec![
            segment(End::Ring(0), End::Ring(1), [1.5, 0.0], [2.5, 0.0]),
            Piece {
                start: End::Ring(1),
                end: End::Ring(0),
                geom: Geom::Arc {
                    c: [2.0, 0.0],
                    r: 0.5,
                    t0: 0.0,
                    t1: core::f64::consts::PI,
                },
            },
        ];
        assert!(certify(&torus));
        let half_disc = core::f64::consts::PI * 0.125;
        assert!((signed_area(&torus) - half_disc).abs() < 1.0e-15);
        let reversed: Vec<Piece> = polygon(&[[1.0, 0.0], [1.0, 1.0], [2.0, 1.0], [2.0, 0.0]]);
        assert!(certify(&reversed));
        assert_eq!(signed_area(&reversed), -1.0);
    }

    #[test]
    fn crossing_or_touching_meridians_do_not_certify() {
        let bow_tie = polygon(&[[1.0, 0.0], [3.0, 0.0], [1.0, 2.0], [3.0, 2.0]]);
        assert!(!certify(&bow_tie));
        let pinched = polygon(&[[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [2.0, 0.0], [1.0, 2.0]]);
        assert!(!certify(&pinched));
        let cusp = polygon(&[[1.0, 0.0], [3.0, 0.0], [1.0, 0.0 + 1.0e-12]]);
        assert!(!certify(&cusp));
        // A ring meridian circle reaching the axis: the torus arc touches
        // ρ = 0 away from the chain ends.
        let touching = vec![
            segment(End::Ring(0), End::Ring(1), [0.0, 0.0], [1.0, 0.0]),
            Piece {
                start: End::Ring(1),
                end: End::Ring(0),
                geom: Geom::Arc {
                    c: [0.5, 0.0],
                    r: 0.5,
                    t0: 0.0,
                    t1: core::f64::consts::PI,
                },
            },
        ];
        assert!(!certify(&touching));
    }
}
