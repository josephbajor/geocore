//! Plane sections of solids.
//!
//! The outline is traced on the solid ([`super::cut`]): the plane cuts every
//! face's carrier in the exact components of [`crate::ssi`], split where the
//! plane passes the face's edges. The outlines make up the section's
//! regions, each one outer outline (counter-clockwise in the plane's
//! `(x, y)` coordinates) and its holes (clockwise), made of line,
//! circle-arc, ellipse-arc, intersection-curve and spline pieces.
//!
//! Area and centroid are exact up to rounding (the planar moments of
//! [`crate::measure`]); the perimeter is exact for lines and circular arcs
//! and resolved by adaptive Gauss–Legendre quadrature to about `1e-14`
//! relative for elliptical arcs. Pieces on intersection curves contribute to
//! all three by the same quadrature.
//!
//! A plane that misses the solid gives an empty section. A plane that
//! contains a planar face is refused as [`QueryError::Coincident`]; one that
//! touches the solid only at its extreme in the plane's normal direction,
//! or touches a curved face tangentially, as [`QueryError::Tangent`].

use super::bounds::{GUARD, loose, tight};
use super::cut::{chains, encloses};
use super::index::Inquiry;
use super::pieces::{Piece3, Use, face_surface};
use super::thread::Thread;
use super::track::Strand;
use super::{QueryError, finite_frame};
use crate::brep::{Brep, BrepSurface};
use crate::freeform::SplineCurve;
use crate::geom::Fr;
use crate::measure::planar::{Moments, Piece2, moments};
use crate::measure::quad::adaptive;
use crate::ssi::SsiCurve;
use crate::ssi::model::Model;
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::{Point2, Vec2, Vec3};
use std::sync::Arc;

/// One piece of a section outline, in the plane's `(x, y)` coordinates.
// Plain values by design, like the carriers of the neutral form.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OutlinePiece {
    /// Straight piece.
    Line {
        /// Start point.
        start: Point2,
        /// End point.
        end: Point2,
    },
    /// Circular arc `center + radius·(cos θ, sin θ)` for `θ` from
    /// `start_angle` to `start_angle + sweep` (negative sweep: clockwise).
    Arc {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
        /// Angle of the start point.
        start_angle: f64,
        /// Signed swept angle, at most a full turn in magnitude.
        sweep: f64,
    },
    /// Elliptical arc `center + a cos τ·m + b sin τ·m⊥` (with `m⊥` the
    /// counter-clockwise perpendicular of the unit major axis `m`) for `τ`
    /// from `start` to `start + sweep`.
    EllipseArc {
        /// Center.
        center: Point2,
        /// Unit major axis.
        major_axis: Vec2,
        /// Major radius `a`.
        major_radius: f64,
        /// Minor radius `b`.
        minor_radius: f64,
        /// Start parameter.
        start: f64,
        /// Signed swept parameter.
        sweep: f64,
    },
    /// Arc of an intersection curve lying in the plane, for the curve's
    /// parameter from `start` to `start + sweep`.
    Intersection {
        /// The curve, in space.
        curve: SsiCurve,
        /// The section plane's frame, whose `(x, y)` are the coordinates.
        plane: Frame,
        /// Parameter of the start point.
        start: f64,
        /// Signed swept parameter, at most one period in magnitude.
        sweep: f64,
    },
    /// Arc of a spline lying in the plane, for the spline's parameter from
    /// `start` to `start + sweep`: an edge in the plane, or the plane's
    /// section of a face on a spline surface.
    Spline {
        /// The curve, in space.
        curve: Arc<SplineCurve>,
        /// The section plane's frame, whose `(x, y)` are the coordinates.
        plane: Frame,
        /// Parameter of the start point.
        start: f64,
        /// Signed swept parameter, at most one period in magnitude.
        sweep: f64,
    },
}

/// Increasing parameter range of a piece.
fn increasing(start: f64, sweep: f64) -> (f64, f64) {
    (start.min(start + sweep), start.max(start + sweep))
}

/// The strand of a piece on an intersection curve.
fn piece_model(curve: &SsiCurve, start: f64, sweep: f64) -> Option<Strand> {
    Model::new(curve, increasing(start, sweep), false).map(|m| Strand::Model(Arc::new(m)))
}

/// The strand of a piece on a spline.
fn piece_thread(curve: &Arc<SplineCurve>, start: f64, sweep: f64) -> Option<Strand> {
    Thread::new(curve, increasing(start, sweep), false).map(|t| Strand::Thread(Arc::new(t)))
}

fn section_length(m: &Strand) -> Option<f64> {
    let mut total = 0.0;
    for (a, b) in m.pieces(m.range()) {
        let tolerance = [1e-13 * m.speed() * (b - a)];
        total += adaptive(&mut |t| Some([m.deriv(t).norm()]), a, b, 1, tolerance)?[0];
    }
    Some(total)
}

/// Area and first moments left of an arc in the plane's chart.
fn section_moments(m: &Strand, fr: &Fr, forward: bool) -> Option<Moments> {
    let mut sum = [0.0; 3];
    for (a, b) in m.pieces(m.range()) {
        let reach = fr.local(m.eval(a)).norm() + m.speed() * (b - a);
        let size = 1e-15 * reach * m.speed() * (b - a);
        let found = adaptive(
            &mut |t| {
                let p = fr.local(m.eval(t));
                let dy = m.deriv(t).dot(fr.y);
                Some([p.x * dy, 0.5 * p.x * p.x * dy, p.x * p.y * dy])
            },
            a,
            b,
            1,
            [size, size * reach, size * reach],
        )?;
        for (x, y) in sum.iter_mut().zip(found) {
            *x += y;
        }
    }
    let sign = if forward { 1.0 } else { -1.0 };
    let mut out = Moments::default();
    (out[0][0], out[1][0], out[0][1]) = (sign * sum[0], sign * sum[1], sign * sum[2]);
    Some(out)
}

impl OutlinePiece {
    /// Point at fraction `s ∈ [0, 1]` of the piece.
    pub fn point_at(&self, s: f64) -> Point2 {
        match *self {
            OutlinePiece::Line { start, end } => start + (end - start) * s,
            OutlinePiece::Arc {
                center,
                radius,
                start_angle,
                sweep,
            } => {
                let (sn, cs) = sincos(start_angle + sweep * s);
                center + Vec2::new(cs, sn) * radius
            }
            OutlinePiece::EllipseArc {
                center,
                major_axis,
                major_radius,
                minor_radius,
                start,
                sweep,
            } => {
                let (sn, cs) = sincos(start + sweep * s);
                center + major_axis * (major_radius * cs) + major_axis.perp() * (minor_radius * sn)
            }
            OutlinePiece::Intersection {
                ref curve,
                ref plane,
                start,
                sweep,
            } => {
                let l = plane.to_local(curve.eval(start + sweep * s));
                Point2::new(l.x, l.y)
            }
            OutlinePiece::Spline {
                ref curve,
                ref plane,
                start,
                sweep,
            } => {
                let l = plane.to_local(curve.eval(start + sweep * s));
                Point2::new(l.x, l.y)
            }
        }
    }

    /// Length of the piece.
    pub fn length(&self) -> f64 {
        match *self {
            OutlinePiece::Line { start, end } => start.dist(end),
            OutlinePiece::Arc { radius, sweep, .. } => radius * sweep.abs(),
            OutlinePiece::EllipseArc {
                major_radius: a,
                minor_radius: b,
                start,
                sweep,
                ..
            } => {
                let panels = (sweep.abs() / (0.25 * core::f64::consts::PI)) as usize + 1;
                let speed = |t: f64| {
                    let (s, c) = sincos(t);
                    Some([(a * a * s * s + b * b * c * c).sqrt()])
                };
                let tolerance = [1e-15 * a * sweep.abs().max(1.0)];
                adaptive(&mut { speed }, start, start + sweep, panels, tolerance)
                    .map_or(f64::NAN, |v| v[0].abs())
            }
            OutlinePiece::Intersection {
                ref curve,
                start,
                sweep,
                ..
            } => piece_model(curve, start, sweep)
                .and_then(|m| section_length(&m))
                .unwrap_or(f64::NAN),
            OutlinePiece::Spline {
                ref curve,
                start,
                sweep,
                ..
            } => piece_thread(curve, start, sweep)
                .and_then(|m| section_length(&m))
                .unwrap_or(f64::NAN),
        }
    }

    fn piece2(&self) -> Piece2 {
        match *self {
            OutlinePiece::Line { start, end } => Piece2::Line {
                a: [start.x, start.y],
                b: [end.x, end.y],
            },
            OutlinePiece::Arc {
                center,
                radius,
                start_angle,
                sweep,
            } => Piece2::Conic {
                c0: [center.x, center.y],
                c1: [radius, 0.0],
                c2: [0.0, radius],
                t0: start_angle,
                t1: start_angle + sweep,
            },
            OutlinePiece::EllipseArc {
                center,
                major_axis: m,
                major_radius: a,
                minor_radius: b,
                start,
                sweep,
            } => {
                let p = m.perp();
                Piece2::Conic {
                    c0: [center.x, center.y],
                    c1: [a * m.x, a * m.y],
                    c2: [b * p.x, b * p.y],
                    t0: start,
                    t1: start + sweep,
                }
            }
            OutlinePiece::Intersection {
                ref curve,
                ref plane,
                start,
                sweep,
            } => Piece2::Integrated(
                piece_model(curve, start, sweep)
                    .and_then(|m| section_moments(&m, &Fr::of(plane), sweep > 0.0))
                    .unwrap_or([[f64::NAN; 4]; 4]),
            ),
            OutlinePiece::Spline {
                ref curve,
                ref plane,
                start,
                sweep,
            } => Piece2::Integrated(
                piece_thread(curve, start, sweep)
                    .and_then(|m| section_moments(&m, &Fr::of(plane), sweep > 0.0))
                    .unwrap_or([[f64::NAN; 4]; 4]),
            ),
        }
    }
}

/// A closed chain of pieces; each ends where the next begins.
#[derive(Debug, Clone, PartialEq)]
pub struct Outline {
    /// Pieces in traversal order.
    pub pieces: Vec<OutlinePiece>,
}

impl Outline {
    /// Signed enclosed area: positive counter-clockwise.
    pub fn signed_area(&self) -> f64 {
        let pieces: Vec<Piece2> = self.pieces.iter().map(OutlinePiece::piece2).collect();
        moments(&pieces)[0][0]
    }

    /// Length of the outline.
    pub fn length(&self) -> f64 {
        self.pieces.iter().map(OutlinePiece::length).sum()
    }
}

/// One connected region of a section: an outer outline and its holes.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionRegion {
    /// Counter-clockwise outer outline.
    pub outer: Outline,
    /// Clockwise hole outlines.
    pub holes: Vec<Outline>,
    /// Area (holes subtracted).
    pub area: f64,
    /// Total length of the outer outline and the holes.
    pub perimeter: f64,
    /// Centroid of the region.
    pub centroid: Point2,
}

/// The section of a solid by a plane, in the plane's `(x, y)` coordinates.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Section {
    /// Regions, in the order in which the faces of the solid reach them.
    pub regions: Vec<SectionRegion>,
    /// Total area.
    pub area: f64,
    /// Total perimeter.
    pub perimeter: f64,
    /// Centroid of the whole section; `None` when it is empty.
    pub centroid: Option<Point2>,
}

impl Section {
    /// Whether the plane misses the solid.
    pub fn is_empty(&self) -> bool {
        self.regions.is_empty()
    }
}

/// The section of `b` by the plane through `plane.origin()` with normal
/// `plane.z()`, in the plane's `(x, y)` coordinates.
pub fn section(b: &Brep, plane: &Frame) -> Result<Section, QueryError> {
    Inquiry::new(b)?.section(plane)
}

impl Inquiry {
    /// The section by a plane (see [`section()`]). Cutting one prepared solid
    /// many times prepares its edges once.
    pub fn section(&self, plane: &Frame) -> Result<Section, QueryError> {
        cut(self, plane)
    }
}

fn cut(solid: &Inquiry, plane: &Frame) -> Result<Section, QueryError> {
    let fr = finite_frame(plane)?;
    // The tight box decides misses and extreme contacts when it can be
    // certified; otherwise the loose box, which holds every sphere and torus
    // carrier whole, decides misses.
    let pieces = solid.pieces();
    let tight = match tight(&pieces, &fr) {
        Ok(found) => Some(found),
        Err(QueryError::Ambiguous { .. }) => None,
        Err(error) => return Err(error),
    };
    let loose = loose(&pieces, &fr)?;
    let b = &solid.brep;
    let reach = loose.min.norm().max(loose.max.norm());
    let guard = GUARD * (1.0 + reach);
    let reached = tight.unwrap_or(loose);
    if reached.max.z < -guard || reached.min.z > guard {
        return Ok(Section::default());
    }
    for face in 0..b.faces.len() {
        let (surface, _) = face_surface(b, face)?;
        if let BrepSurface::Plane(p) = surface
            && on_plane(&Fr::of(p.frame()), &fr, guard)
        {
            return Err(QueryError::Coincident { face });
        }
    }
    if let Some(found) = tight
        && (found.max.z.abs() <= guard || found.min.z.abs() <= guard)
    {
        let z = if found.max.z.abs() <= guard {
            found.max.z
        } else {
            found.min.z
        };
        let c = found.center();
        return Err(QueryError::Tangent {
            at: fr.at(c.x, c.y, z).to_array(),
        });
    }

    let found = chains(solid, BrepSurface::Plane(Plane::new(*plane)), fr)?;
    assemble(found, plane, &fr)
}

/// Whether plane frame `f` is the plane of `fr` within `guard`.
fn on_plane(f: &Fr, fr: &Fr, guard: f64) -> bool {
    f.z.cross(fr.z).norm() <= 1e-9 && fr.z.dot(f.o - fr.o).abs() <= guard
}

/// One closed chain with its measures.
struct Traced {
    path: Vec<Use>,
    outline: Outline,
    moments: Moments,
    length: f64,
}

/// Regions from the boundary chains.
fn assemble(chains: Vec<Vec<Use>>, plane: &Frame, fr: &Fr) -> Result<Section, QueryError> {
    let mut outers: Vec<(Traced, Vec<Traced>)> = Vec::new();
    let mut holes = Vec::new();
    for path in chains {
        let start = path[0].piece.eval(path[0].range.0);
        let failed = QueryError::Ambiguous {
            what: "measure of a section outline",
            at: start.to_array(),
        };
        let traced = trace(path, plane, fr).ok_or(failed.clone())?;
        let area = traced.moments[0][0];
        if !area.is_finite() || area == 0.0 {
            return Err(failed);
        }
        if area > 0.0 {
            outers.push((traced, Vec::new()));
        } else {
            holes.push(traced);
        }
    }
    for hole in holes {
        // The smallest outer outline around the hole owns it.
        let mut owner: Option<(f64, usize)> = None;
        for (k, (outer, _)) in outers.iter().enumerate() {
            let area = outer.moments[0][0];
            if owner.is_none_or(|o| area < o.0) && encloses(fr, &outer.path, &hole.path)? {
                owner = Some((area, k));
            }
        }
        let Some((_, k)) = owner else {
            return Err(QueryError::Ambiguous {
                what: "hole outside every outline",
                at: hole.path[0].piece.eval(hole.path[0].range.0).to_array(),
            });
        };
        outers[k].1.push(hole);
    }
    let mut out = Section::default();
    let (mut sx, mut sy) = (0.0, 0.0);
    for (outer, holes) in outers {
        let sum = |a: usize, b: usize| {
            outer.moments[a][b] + holes.iter().map(|h| h.moments[a][b]).sum::<f64>()
        };
        let (area, mx, my) = (sum(0, 0), sum(1, 0), sum(0, 1));
        let perimeter = outer.length + holes.iter().map(|h| h.length).sum::<f64>();
        sx += mx;
        sy += my;
        out.area += area;
        out.perimeter += perimeter;
        out.regions.push(SectionRegion {
            outer: outer.outline,
            holes: holes.into_iter().map(|h| h.outline).collect(),
            area,
            perimeter,
            centroid: Point2::new(mx / area, my / area),
        });
    }
    if out.area > 0.0 {
        out.centroid = Some(Point2::new(sx / out.area, sy / out.area));
    }
    Ok(out)
}

fn trace(path: Vec<Use>, plane: &Frame, fr: &Fr) -> Option<Traced> {
    let mut pieces = Vec::new();
    let mut flat = Vec::new();
    let mut length = 0.0;
    for u in &path {
        let piece = outline_piece(u, plane, fr)?;
        if let Piece3::Section(m) = &u.piece {
            flat.push(Piece2::Integrated(section_moments(m, fr, u.forward)?));
            length += section_length(m)?;
        } else {
            flat.push(piece.piece2());
            length += piece.length();
        }
        pieces.push(piece);
    }
    Some(Traced {
        path,
        outline: Outline { pieces },
        moments: moments(&flat),
        length,
    })
}

/// One traversed edge use as an outline piece in the chart of `fr`, or
/// `None` when a conic does not lie in a plane parallel to the chart.
fn outline_piece(u: &Use, plane: &Frame, fr: &Fr) -> Option<OutlinePiece> {
    let (ts, te) = if u.forward {
        u.range
    } else {
        (u.range.1, u.range.0)
    };
    let chart = |p: Vec3| {
        let l = fr.local(p);
        Point2::new(l.x, l.y)
    };
    match u.piece {
        Piece3::Section(Strand::Model(ref m)) => Some(OutlinePiece::Intersection {
            curve: *m.curve(),
            plane: *plane,
            start: ts,
            sweep: te - ts,
        }),
        Piece3::Section(Strand::Thread(ref t)) => Some(OutlinePiece::Spline {
            curve: t.curve().clone(),
            plane: *plane,
            start: ts,
            sweep: te - ts,
        }),
        Piece3::Line { .. } => Some(OutlinePiece::Line {
            start: chart(u.piece.eval(ts)),
            end: chart(u.piece.eval(te)),
        }),
        Piece3::Conic { o, a, b } => {
            let (la, lb) = (fr.local_dir(a), fr.local_dir(b));
            let size = a.norm().max(b.norm());
            if la.z.abs() > 1e-9 * size || lb.z.abs() > 1e-9 * size {
                return None;
            }
            let (a2, b2) = (Vec2::new(la.x, la.y), Vec2::new(lb.x, lb.y));
            let (ra, rb) = (a2.norm(), b2.norm());
            // `σ = +1` when the carrier runs counter-clockwise in the chart.
            let sigma = if a2.cross(b2) > 0.0 { 1.0 } else { -1.0 };
            let center = chart(o);
            if (ra - rb).abs() <= 1e-12 * ra {
                let base = atan2(a2.y, a2.x);
                Some(OutlinePiece::Arc {
                    center,
                    radius: 0.5 * (ra + rb),
                    start_angle: base + sigma * ts,
                    sweep: sigma * (te - ts),
                })
            } else {
                Some(OutlinePiece::EllipseArc {
                    center,
                    major_axis: a2 * (1.0 / ra),
                    major_radius: ra,
                    minor_radius: rb,
                    start: sigma * ts,
                    sweep: sigma * (te - ts),
                })
            }
        }
    }
}
