//! Local inquiry by entity: what a dimensioning or mating tool reads off
//! one edge, face or vertex.

use super::contact::offset;
use super::cover::{Cover, cover_cells};
use super::index::{EdgeData, Inquiry, Place, Sheet};
use super::nearest::admit;
use super::skin::Skin;
use super::track::{Strand, Track};
use super::{QueryError, onface};
use crate::brep::{BrepSurface, EdgeIx, FaceIx, VertexIx};
use crate::geom::{Curve, Surface, TAU, norm_angle, torus_eval, torus_uv};
use crate::measure::{MeasureError, face_terms, quad};
use crate::numeric::{EPS_ON, IVec3, Mag, iabs, mag};
use crate::ssi::num::{Iv, JV, Jet, jdot, jvec};
use kcore::math::{atan2, sincos};
use kgeom::vec::{Point3, Vec3};

const PI: f64 = core::f64::consts::PI;
/// Samples per edge when following an angle along it.
const STEPS: usize = 64;
/// Angles closer than this are the same.
const ANGLE: f64 = 1e-9;

/// Class and defining values of an edge's carrier.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CurveKind {
    /// Straight line, parameter in length.
    Line {
        /// Point at parameter zero.
        origin: Point3,
        /// Unit direction.
        direction: Vec3,
    },
    /// Circle, parameter in radians counter-clockwise about the axis.
    Circle {
        /// Center.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Radius.
        radius: f64,
    },
    /// Ellipse, parameter in radians: `center + a cos t·m + b sin t·m⊥`.
    Ellipse {
        /// Center.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Unit direction `m` of the major radius.
        major_axis: Vec3,
        /// Major radius.
        major_radius: f64,
        /// Minor radius.
        minor_radius: f64,
    },
    /// Intersection of two surfaces that is none of the above; the
    /// parameter is that of [`crate::ssi::SsiCurve`].
    Intersection {
        /// The surfaces, the first one's natural normal crossed with the
        /// second one's along the tangent. A plane's normal here is its
        /// natural one and says nothing about a solid.
        surfaces: [SurfaceKind; 2],
    },
    /// Spline, parameter that of its knots.
    Spline {
        /// Polynomial degree.
        degree: usize,
        /// The whole spline is a closed curve.
        closed: bool,
    },
}

/// Values of one edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeInfo {
    /// Carrier class and values.
    pub curve: CurveKind,
    /// Carrier parameters of the start and the end.
    pub range: (f64, f64),
    /// End vertices in the direction of increasing parameter; absent for a
    /// complete closed curve.
    pub vertices: Option<[VertexIx; 2]>,
    /// Points at the ends of the range (equal on a closed edge).
    pub ends: [Point3; 2],
    /// Arc length: exact on lines and circles, by quadrature to rounding on
    /// ellipses, intersection curves and splines.
    pub length: f64,
}

/// A point of an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgePoint {
    /// Carrier parameter.
    pub parameter: f64,
    /// Position.
    pub point: Point3,
    /// Unit tangent in the direction of increasing parameter.
    pub tangent: Vec3,
    /// Curvature.
    pub curvature: f64,
}

/// Class and defining values of a face's carrier.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SurfaceKind {
    /// Plane.
    Plane {
        /// Chart origin.
        origin: Point3,
        /// Unit normal, outward from the solid.
        normal: Vec3,
    },
    /// Cylinder.
    Cylinder {
        /// Point of the axis at height zero.
        origin: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Radius.
        radius: f64,
    },
    /// Cone.
    Cone {
        /// Apex.
        apex: Point3,
        /// Unit axis, pointing from the apex into the face's nappe.
        axis: Vec3,
        /// Angle between the axis and a ruling.
        half_angle: f64,
    },
    /// Sphere.
    Sphere {
        /// Center.
        center: Point3,
        /// Radius.
        radius: f64,
    },
    /// Torus.
    Torus {
        /// Center.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Radius of the spine circle.
        major_radius: f64,
        /// Radius of the tube.
        minor_radius: f64,
    },
    /// Spline, whose chart is its parameter domain.
    Spline {
        /// Polynomial degrees in the two parameters.
        degree: [usize; 2],
        /// The parameters that run around the surface.
        closed: [bool; 2],
    },
}

impl SurfaceKind {
    /// Class and values of a carrier on its own: a plane with its natural
    /// normal, a cone with its axis towards the nappe of positive radii.
    /// `None` when they are not finite, and for a spline, which the form's
    /// table holds.
    pub fn of(surface: &BrepSurface) -> Option<SurfaceKind> {
        Surface::of(surface).map(|s| surface_kind(&s, 1.0, 1.0))
    }
}

/// Values of one face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceInfo {
    /// Carrier class and values.
    pub surface: SurfaceKind,
    /// The outward normal is the carrier's natural normal: away from the
    /// axis, center or spine. False for a hole or fillet of that shape.
    pub convex: bool,
    /// Area.
    pub area: f64,
    /// Length of all boundary loops.
    pub perimeter: f64,
    /// Extent of the face in the first parameter of its carrier's chart:
    /// `x` on a plane, else the angle about the axis, starting in
    /// `[0, 2π)` and at most a full turn long.
    pub u: (f64, f64),
    /// Extent in the second parameter: `y` on a plane, height on a
    /// cylinder, signed distance along the ruling on a cone, latitude on a
    /// sphere, tube angle on a torus. On a spline `u` and `v` are the
    /// extents in its two parameters.
    pub v: (f64, f64),
}

/// The geometry of a face at one of its points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FacePoint {
    /// The point, projected onto the carrier.
    pub point: Point3,
    /// Chart parameters (see [`FaceInfo::u`]).
    pub uv: [f64; 2],
    /// Outward unit normal.
    pub normal: Vec3,
    /// Principal curvatures, positive where the face bulges outward (`1/r`
    /// on a ball, `-1/r` in a hole), largest magnitude first.
    pub curvatures: [f64; 2],
    /// Unit principal directions of `curvatures`.
    pub directions: [Vec3; 2],
}

fn invalid(what: &'static str) -> QueryError {
    QueryError::InvalidInput { what }
}

/// Arc length of a carrier over `[a, b]`.
fn length(c: &Track, a: f64, b: f64) -> Result<f64, QueryError> {
    let failed = QueryError::Measure(MeasureError::InvalidIndex);
    match c {
        Track::Plain(Curve::Line { .. }) => Ok(b - a),
        Track::Plain(Curve::Circle(_, r)) => Ok(r * (b - a)),
        Track::Plain(Curve::Ellipse(_, p, q)) => {
            let panels = ((b - a).abs() / 0.4) as usize + 1;
            let speed = |t: f64| {
                let (s, c) = sincos(t);
                (p * p * s * s + q * q * c * c).sqrt()
            };
            quad::adaptive(&mut |t| Some([speed(t)]), a, b, panels, [1e-12 * p])
                .map(|v| v[0])
                .ok_or(failed)
        }
        Track::Section(m) => {
            let mut total = 0.0;
            for (t0, t1) in m.pieces((a, b)) {
                let size = [1e-13 * m.speed() * (t1 - t0)];
                total += quad::adaptive(&mut |t| Some([m.deriv(t).norm()]), t0, t1, 1, size)
                    .ok_or(failed.clone())?[0];
            }
            Ok(total)
        }
    }
}

fn skin_kind(skin: &Skin) -> SurfaceKind {
    let s = skin.surface();
    SurfaceKind::Spline {
        degree: [s.nurbs().degree_u(), s.nurbs().degree_v()],
        closed: [0, 1].map(|k| s.period(k).is_some()),
    }
}

/// Principal curvatures towards the natural normal's back (positive where
/// the surface bulges along it) and their directions, from the fundamental
/// forms. `None` at a pole, where the parameters give no tangents.
fn principal(skin: &Skin, uv: [f64; 2]) -> Option<([f64; 2], [Vec3; 2])> {
    let d = skin.surface().eval_derivs(uv, 2);
    let n = skin.normal(uv);
    let x = d.du.normalized()?;
    let y = n.cross(x);
    // Shape operator in the orthonormal tangent basis `x, y`.
    let (a, b, c) = (d.du.dot(x), d.dv.dot(x), d.dv.dot(y));
    let level = c.is_nan() || c.abs() <= 1e-9 * d.dv.norm();
    if level || a <= 1e-9 * skin.surface().reach() {
        return None;
    }
    let (l, m, k) = (-d.duu.dot(n), -d.duv.dot(n), -d.dvv.dot(n));
    let xx = l / (a * a);
    let xy = (m / a - xx * b) / c;
    let yy = (k - 2.0 * b * c * xy - b * b * xx) / (c * c);
    let (mean, half) = (0.5 * (xx + yy), 0.5 * (xx - yy));
    let r = (half * half + xy * xy).sqrt();
    let (s, cos) = sincos(0.5 * atan2(xy, half));
    let first = x * cos + y * s;
    Some(([mean + r, mean - r], [first, n.cross(first)]))
}

/// Class and values of a carrier; a plane with this normal.
fn surface_kind(s: &Surface, sign: f64, nappe: f64) -> SurfaceKind {
    match *s {
        Surface::Plane(fr) => SurfaceKind::Plane {
            origin: fr.o,
            normal: fr.z * sign,
        },
        Surface::Cyl(fr, radius) => SurfaceKind::Cylinder {
            origin: fr.o,
            axis: fr.z,
            radius,
        },
        Surface::Cone(c) => SurfaceKind::Cone {
            apex: c.apex(),
            axis: c.f.z * nappe,
            half_angle: atan2(c.sa, c.ca),
        },
        Surface::Sphere(fr, radius) => SurfaceKind::Sphere {
            center: fr.o,
            radius,
        },
        Surface::Torus(fr, major_radius, minor_radius) => SurfaceKind::Torus {
            center: fr.o,
            axis: fr.z,
            major_radius,
            minor_radius,
        },
    }
}

/// A face point with the larger curvature first.
fn ordered(
    point: Point3,
    uv: [f64; 2],
    normal: Vec3,
    mut curvatures: [f64; 2],
    mut directions: [Vec3; 2],
) -> FacePoint {
    if curvatures[1].abs() > curvatures[0].abs() {
        curvatures.swap(0, 1);
        directions.swap(0, 1);
    }
    FacePoint {
        point,
        uv,
        normal,
        curvatures,
        directions,
    }
}

impl Inquiry {
    fn edge_data(&self, edge: EdgeIx) -> Result<&EdgeData, QueryError> {
        self.edges
            .get(edge.0)
            .ok_or(invalid("edge index out of range"))
    }

    /// Position of a vertex.
    pub fn vertex_point(&self, vertex: VertexIx) -> Result<Point3, QueryError> {
        self.vertices
            .get(vertex.0)
            .copied()
            .ok_or(invalid("vertex index out of range"))
    }

    /// Class, values, ends and length of an edge.
    pub fn edge_info(&self, edge: EdgeIx) -> Result<EdgeInfo, QueryError> {
        let e = self.edge_data(edge)?;
        let (t0, t1) = e.range;
        Ok(EdgeInfo {
            curve: match e.curve {
                Track::Section(Strand::Thread(ref t)) => CurveKind::Spline {
                    degree: t.curve().nurbs().degree(),
                    closed: t.period().is_some(),
                },
                Track::Section(Strand::Model(ref m)) => {
                    let (a, b) = m.curve().surfaces();
                    let kind = |s: &BrepSurface| {
                        SurfaceKind::of(s).ok_or(invalid("edge on a surface that is not finite"))
                    };
                    CurveKind::Intersection {
                        surfaces: [kind(&a)?, kind(&b)?],
                    }
                }
                Track::Plain(Curve::Line { o, d }) => CurveKind::Line {
                    origin: o,
                    direction: d,
                },
                Track::Plain(Curve::Circle(f, radius)) => CurveKind::Circle {
                    center: f.o,
                    axis: f.z,
                    radius,
                },
                Track::Plain(Curve::Ellipse(f, a, b)) => CurveKind::Ellipse {
                    center: f.o,
                    axis: f.z,
                    major_axis: f.x,
                    major_radius: a,
                    minor_radius: b,
                },
            },
            range: e.range,
            vertices: e.ends.map(|v| v.map(VertexIx)),
            ends: match e.ends {
                Some([a, b]) => [self.vertices[a], self.vertices[b]],
                None => [e.curve.eval(t0); 2],
            },
            length: length(&e.curve, t0, t1)?,
        })
    }

    /// Point, tangent and curvature of an edge at a carrier parameter in
    /// its range.
    pub fn edge_at(&self, edge: EdgeIx, parameter: f64) -> Result<EdgePoint, QueryError> {
        let e = self.edge_data(edge)?;
        if !(parameter >= e.range.0 && parameter <= e.range.1) {
            return Err(invalid("edge parameter outside the edge"));
        }
        let speed = e.piece.piece.deriv(parameter);
        let curvature = match e.curve {
            Track::Plain(Curve::Line { .. }) => 0.0,
            Track::Plain(Curve::Circle(_, r)) => 1.0 / r,
            Track::Plain(Curve::Ellipse(_, a, b)) => {
                let v = speed.norm();
                a * b / (v * v * v)
            }
            Track::Section(ref m) => {
                let v = speed.norm();
                speed.cross(m.second(parameter)).norm() / (v * v * v)
            }
        };
        Ok(EdgePoint {
            parameter,
            point: e.curve.eval(parameter),
            tangent: speed.normalized().ok_or(invalid("edge has no tangent"))?,
            curvature,
        })
    }

    /// Point, tangent and curvature of an edge at a fraction of its arc
    /// length, from zero at its start to one at its end.
    pub fn edge_at_fraction(&self, edge: EdgeIx, fraction: f64) -> Result<EdgePoint, QueryError> {
        let e = self.edge_data(edge)?;
        if !(0.0..=1.0).contains(&fraction) {
            return Err(invalid("edge fraction outside [0, 1]"));
        }
        let (t0, t1) = e.range;
        let mut t = t0 + (t1 - t0) * fraction;
        if let Track::Plain(Curve::Ellipse(..)) | Track::Section(_) = e.curve
            && fraction > 0.0
            && fraction < 1.0
        {
            let target = fraction * length(&e.curve, t0, t1)?;
            let (mut lo, mut hi) = (t0, t1);
            for _ in 0..60 {
                let miss = length(&e.curve, t0, t)? - target;
                if miss > 0.0 {
                    hi = t;
                } else {
                    lo = t;
                }
                let next = t - miss / e.piece.piece.deriv(t).norm();
                let next = if next > lo && next < hi {
                    next
                } else {
                    0.5 * (lo + hi)
                };
                if (next - t).abs() <= 1e-15 * (1.0 + t.abs()) {
                    break;
                }
                t = next;
            }
        }
        self.edge_at(edge, t.clamp(t0, t1))
    }

    /// Class, values, area, perimeter and chart extent of a face.
    pub fn face_info(&self, face: FaceIx) -> Result<FaceInfo, QueryError> {
        let f = self
            .faces
            .get(face.0)
            .ok_or(invalid("face index out of range"))?;
        let surface = match &f.surf {
            Sheet::Plain(surf) => surface_kind(surf, f.sign, f.nappe),
            Sheet::Spline(skin) => skin_kind(skin),
        };
        let mut perimeter = 0.0;
        for &e in &f.edges {
            let e = &self.edges[e];
            perimeter += length(&e.curve, e.range.0, e.range.1)?;
        }
        let area = face_terms(&self.brep, face.0)
            .map_err(QueryError::Measure)?
            .area;
        let (u, v) = self.chart_extent(face.0)?;
        Ok(FaceInfo {
            surface,
            convex: f.sign > 0.0,
            area,
            perimeter,
            u,
            v,
        })
    }

    /// Normal, chart parameters and principal curvatures of a face at a
    /// point on it.
    pub fn face_at(&self, face: FaceIx, p: Point3) -> Result<FacePoint, QueryError> {
        admit(p)?;
        let f = self
            .faces
            .get(face.0)
            .ok_or(invalid("face index out of range"))?;
        let point = f.surf.project(p);
        let gap = match &f.surf {
            Sheet::Plain(surf) => iabs(offset(surf, f.nappe, IVec3::of(p))),
            Sheet::Spline(skin) => skin.gap(p),
        };
        let place = match mag(gap) {
            Mag::On => self.place(face.0, point),
            Mag::Off => Place::Outside,
            Mag::Ambiguous => Place::Unsure,
        };
        match place {
            Place::Outside => return Err(invalid("point is not on the face")),
            Place::Unsure => {
                return Err(QueryError::Ambiguous {
                    what: "point in the guard band of the face",
                    at: p.to_array(),
                });
            }
            _ => {}
        }
        let normal = self.normal(face.0, point);
        let about = |fr: &crate::geom::Fr| {
            let l = fr.local(point);
            let m = (fr.x * l.x + fr.y * l.y).normalized().unwrap_or(fr.x);
            (l, m, (l.x * l.x + l.y * l.y).sqrt())
        };
        let surf = match &f.surf {
            Sheet::Plain(surf) => *surf,
            Sheet::Spline(skin) => {
                let uv = skin.foot(point).0;
                let (k, d) = principal(skin, uv).ok_or(QueryError::Ambiguous {
                    what: "principal directions at a pole of a spline surface",
                    at: p.to_array(),
                })?;
                return Ok(ordered(point, uv, normal, k.map(|k| k * f.sign), d));
            }
        };
        let (uv, curvatures, directions) = match surf {
            Surface::Plane(fr) => {
                let l = fr.local(point);
                ([l.x, l.y], [0.0, 0.0], [fr.x, fr.y])
            }
            Surface::Cyl(fr, r) => {
                let (l, m, _) = about(&fr);
                (
                    [norm_angle(atan2(l.y, l.x)), l.z],
                    [1.0 / r, 0.0],
                    [fr.z.cross(m), fr.z],
                )
            }
            Surface::Cone(c) => {
                let (u, v) = c.uv(point);
                let (_, m, rho) = about(&c.f);
                let ruling = m * c.sa + c.f.z * (c.ca * f.nappe);
                (
                    [u, v],
                    [c.ca / rho.max(f64::MIN_POSITIVE), 0.0],
                    [c.f.z.cross(m), ruling],
                )
            }
            Surface::Sphere(fr, r) => {
                let (l, m, rho) = about(&fr);
                let east = fr.z.cross(m);
                let out = (point - fr.o) * (1.0 / r);
                (
                    [norm_angle(atan2(l.y, l.x)), atan2(l.z, rho)],
                    [1.0 / r; 2],
                    [east, out.cross(east)],
                )
            }
            Surface::Torus(fr, big, small) => {
                let (u, v) = torus_uv(&fr, big, point);
                let (_, m, rho) = about(&fr);
                let (sv, cv) = sincos(v);
                (
                    [u, v],
                    [1.0 / small, cv / rho],
                    [fr.z * cv - m * sv, fr.z.cross(m)],
                )
            }
        };
        let curvatures = curvatures.map(|k| if k == 0.0 { 0.0 } else { k * f.sign });
        Ok(ordered(point, uv, normal, curvatures, directions))
    }

    /// Extent of a face in the chart of its carrier.
    #[allow(clippy::type_complexity)]
    fn chart_extent(&self, face: usize) -> Result<((f64, f64), (f64, f64)), QueryError> {
        let f = &self.faces[face];
        let surf = match &f.surf {
            Sheet::Plain(surf) => surf,
            Sheet::Spline(skin) => {
                let undecided = QueryError::Ambiguous {
                    what: "parameter extent of a face on a spline",
                    at: self.boundary_point(face).to_array(),
                };
                let [u, v] = [0, 1].map(|axis| skin.extent(axis).ok_or(undecided.clone()));
                return Ok((u?, v?));
            }
        };
        let fr = *surf.frame();
        // Exact extent of the edges along an axis of the frame.
        let along = |d: Vec3| {
            f.edges
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |x, &e| {
                    let (lo, hi) = super::bounds::edge_extremes(&self.edges[e].piece, d);
                    (x.0.min(lo - fr.o.dot(d)), x.1.max(hi - fr.o.dot(d)))
                })
        };
        let on_face =
            |p: Vec3| onface::locate(surf, f.sign, &f.loops, p, EPS_ON) == onface::Membership::In;
        let longitude = |p: Vec3| {
            let l = fr.local(p);
            let flip = matches!(surf, Surface::Cone(_)) && f.nappe < 0.0;
            (
                atan2(l.y, l.x) + if flip { PI } else { 0.0 },
                (l.x * l.x + l.y * l.y).sqrt(),
            )
        };
        Ok(match *surf {
            Surface::Plane(_) => (along(fr.x), along(fr.y)),
            // A ruling that no edge touches lies outside a bounded face.
            Surface::Cyl(..) => (self.turn(face, None, &longitude, &|_| false)?, along(fr.z)),
            Surface::Cone(c) => {
                let (lo, hi) = along(fr.z);
                (
                    self.turn(face, None, &longitude, &|_| false)?,
                    (lo / c.ca, hi / c.ca),
                )
            }
            Surface::Sphere(_, r) => {
                let (lo, hi) = along(fr.z);
                let latitude = |h: f64| {
                    let h = h.clamp(-r, r);
                    atan2(h, (r * r - h * h).max(0.0).sqrt())
                };
                let v = |h: f64, pole: f64| {
                    let p = fr.o + fr.z * (pole * r);
                    if f.edges.is_empty() || on_face(p) {
                        pole * 0.5 * PI
                    } else {
                        latitude(h)
                    }
                };
                let u = self.turn(face, None, &longitude, &|u| {
                    on_face(fr.o + fr.radial(u) * r)
                })?;
                (u, (v(lo, -1.0), v(hi, 1.0)))
            }
            Surface::Torus(_, big, small) => {
                let tube = |p: Vec3| {
                    let l = fr.local(p);
                    (atan2(l.z, (l.x * l.x + l.y * l.y).sqrt() - big), small)
                };
                (
                    self.turn(face, None, &longitude, &|u| {
                        on_face(torus_eval(&fr, big, small, u, 0.7))
                    })?,
                    self.turn(face, Some(big), &tube, &|v| {
                        on_face(torus_eval(&fr, big, small, 0.7, v))
                    })?,
                )
            }
        })
    }

    /// Range of an angle over a face: the arcs its edges cover, joined with
    /// the gaps between them that `inside` places on the face. `angle` gives
    /// the angle of a point and its distance from the angle's axis; the tube
    /// angle of a torus is told by the radius of its spine.
    fn turn(
        &self,
        face: usize,
        spine: Option<f64>,
        angle: &dyn Fn(Vec3) -> (f64, f64),
        inside: &dyn Fn(f64) -> bool,
    ) -> Result<(f64, f64), QueryError> {
        let full = (0.0, TAU);
        let mut arcs: Vec<(f64, f64)> = Vec::new();
        for &e in &self.faces[face].edges {
            let edge = &self.edges[e];
            let (t0, t1) = edge.range;
            let at = |t: f64| angle(edge.curve.eval(t)).0;
            // Follow the angle; start a new arc where the edge passes the
            // axis and the angle jumps by half a turn.
            let mut lift = at(t0);
            let (mut lo, mut hi) = (lift, lift);
            let mut knots: Vec<f64> = (1..=STEPS)
                .map(|k| t0 + (t1 - t0) * (k as f64) / (STEPS as f64))
                .collect();
            knots.extend(self.turning_points(face, spine, e)?);
            if let Track::Section(m) = &edge.curve {
                knots.extend(m.pieces(edge.range).into_iter().map(|p| p.1));
            }
            knots.sort_by(f64::total_cmp);
            for t in knots {
                let step = norm_angle(at(t) - lift + PI) - PI;
                lift += step;
                if step.abs() > 3.0 {
                    arcs.push((lo, hi));
                    (lo, hi) = (lift, lift);
                } else {
                    (lo, hi) = (lo.min(lift), hi.max(lift));
                }
            }
            arcs.push((lo, hi));
        }
        if arcs.is_empty() || arcs.iter().any(|a| a.1 - a.0 >= TAU - ANGLE) {
            return Ok(full);
        }
        for a in &mut arcs {
            let start = norm_angle(a.0);
            *a = (start, start + a.1 - a.0);
        }
        arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The widest gap off the face bounds the range.
        let mut widest: Option<(f64, f64)> = None;
        let mut end = arcs.iter().fold(0.0_f64, |m, a| m.max(a.1)) - TAU;
        for &(lo, hi) in &arcs {
            if lo > end + ANGLE
                && !inside(0.5 * (lo + end))
                && widest.is_none_or(|w| lo - end > w.1 - w.0)
            {
                widest = Some((end, lo));
            }
            end = end.max(hi);
        }
        Ok(match widest {
            None => full,
            Some((from, to)) => {
                let start = norm_angle(to);
                (start, start + TAU - (to - from))
            }
        })
    }

    /// Parameters where the angle about the axis of a face's carrier turns
    /// back along an edge: `(Q × Q')·z = 0`.
    fn turning_points(
        &self,
        face: usize,
        spine: Option<f64>,
        e: usize,
    ) -> Result<Vec<f64>, QueryError> {
        let Some(surf) = self.faces[face].surf.plain() else {
            return Ok(Vec::new());
        };
        let fr = surf.frame();
        let edge = &self.edges[e];
        if let Track::Section(m) = &edge.curve {
            return section_turns(m, fr, spine).ok_or(QueryError::Ambiguous {
                what: "where an edge turns back about a face's axis",
                at: m.eval(edge.range.0).to_array(),
            });
        }
        let super::pieces::Piece3::Conic { o, a, b } = edge.piece.piece else {
            return Ok(Vec::new());
        };
        let w = o - fr.o;
        let (p, q, c) = (
            w.cross(b).dot(fr.z),
            -w.cross(a).dot(fr.z),
            a.cross(b).dot(fr.z),
        );
        let amplitude = (p * p + q * q).sqrt();
        if amplitude <= c.abs() || amplitude == 0.0 {
            return Ok(Vec::new());
        }
        let ratio = -c / amplitude;
        let half = atan2((1.0 - ratio * ratio).sqrt(), ratio);
        let phase = atan2(q, p);
        Ok([phase - half, phase + half]
            .into_iter()
            .map(|t| edge.range.0 + norm_angle(t - edge.range.0))
            .filter(|t| *t < edge.range.1)
            .collect())
    }
}

/// Parameters covering every place where an angle turns back along an
/// intersection curve: the longitude about the frame's axis, or the tube
/// angle about a spine of radius `spine`. Empty when the angle is constant.
fn section_turns(m: &Strand, fr: &crate::geom::Fr, spine: Option<f64>) -> Option<Vec<f64>> {
    let rate = |t: Iv| -> Jet<Iv, 2> {
        let p: JV<Iv, 3> = m.jets(t);
        let o = fr.o.to_array();
        let w = [0, 1, 2].map(|i| p[i].add_s(Iv::pt(-o[i])));
        let part = |d: Vec3| jdot(&w, &jvec(d.to_array()));
        let (a, b) = match spine {
            None => (part(fr.x), part(fr.y)),
            Some(big) => {
                let (x, y) = (part(fr.x), part(fr.y));
                ((x.sq() + y.sq()).sqrt().add_s(Iv::pt(-big)), part(fr.z))
            }
        };
        let two = Iv::pt(2.0);
        // `a b' − b a'` and its derivative `a b'' − b a''`.
        Jet {
            c: [
                a.c[0] * b.c[1] - b.c[0] * a.c[1],
                (a.c[0] * b.c[2] - b.c[0] * a.c[2]) * two,
            ],
        }
    };
    let f = |t| {
        let r = rate(Iv::of(t));
        (r.c[0].to_interval(), r.c[1].to_interval())
    };
    match cover_cells(&f, &|_| false, m.pieces(m.range()), 1e-9) {
        Cover::All => Some(Vec::new()),
        Cover::Cells(cells) => Some(cells.iter().map(|c| c.0).collect()),
        Cover::Unresolved => None,
    }
}
