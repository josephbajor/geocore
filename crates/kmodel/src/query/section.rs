//! Plane sections of solids.
//!
//! The section of a solid by a plane is read off the general Boolean: the
//! solid is intersected with a block standing below the plane (its top face
//! on the plane, its other faces clear of the solid's tight box), and the
//! faces of the result that lie on the plane, with outward normal along the
//! plane's `z`, are the section's regions. Each region is one outer outline
//! (counter-clockwise in the plane's `(x, y)` coordinates) and its holes
//! (clockwise), made of line, circle-arc and ellipse-arc pieces.
//!
//! Area and centroid are exact up to rounding (the planar moments of
//! [`crate::measure`]); the perimeter is exact for lines and circular arcs
//! and resolved by adaptive Gauss–Legendre quadrature to about `1e-14`
//! relative for elliptical arcs.
//!
//! A plane that misses the solid gives an empty section. A plane that
//! contains a planar face is refused as [`QueryError::Coincident`]; one that
//! touches the solid only at its extreme in the plane's normal direction,
//! or touches a curved face tangentially, as [`QueryError::Tangent`].

use super::bounds::{GUARD, bounds_in, loose_bounds_in};
use super::pieces::{Piece3, Use, face_loops, face_surface};
use super::{QueryError, finite_frame};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepSurface};
use crate::build;
use crate::geom::Fr;
use crate::measure::planar::{Piece2, moments};
use crate::measure::quad::adaptive;
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2, Vec3};

/// One piece of a section outline, in the plane's `(x, y)` coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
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
    /// Regions, in the order of the faces of the cut solid.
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
    let fr = finite_frame(plane)?;
    // The tight box decides misses and extreme contacts when it can be
    // certified; the cutting block is placed clear of the loose box, which
    // holds every sphere and torus carrier whole, so that its side and
    // bottom faces meet no carrier of the solid.
    let tight = match bounds_in(b, plane) {
        Ok(found) => Some(found),
        Err(QueryError::Ambiguous { .. }) => None,
        Err(error) => return Err(error),
    };
    let loose = loose_bounds_in(b, &fr)?;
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

    let extents = loose.extents();
    let margin = 0.25 * extents.norm() + guard;
    let low = loose.min.z - margin;
    let c = loose.center();
    let centre = fr.at(c.x, c.y, 0.5 * low);
    let block_frame = Frame::new(centre, fr.z, fr.x).map_err(|_| QueryError::InvalidFrame)?;
    let block = build::block(
        &block_frame,
        [extents.x + 2.0 * margin, extents.y + 2.0 * margin, -low],
    )
    .map_err(|_| QueryError::InvalidFrame)?;
    let cut = boolean(b, &block, BoolOp::Intersect).map_err(|error| match error {
        BooleanError::TangentContact { at, .. } => QueryError::Tangent { at },
        BooleanError::AmbiguousGeometry { predicate, at } => QueryError::Ambiguous {
            what: predicate,
            at,
        },
        BooleanError::DegenerateSliver { at } => QueryError::Ambiguous {
            what: "degenerate sliver",
            at,
        },
        other => QueryError::Boolean(other),
    })?;
    read_section(&cut, &fr, guard)
}

/// Whether plane frame `f` is the plane of `fr` within `guard`.
fn on_plane(f: &Fr, fr: &Fr, guard: f64) -> bool {
    f.z.cross(fr.z).norm() <= 1e-9 && fr.z.dot(f.o - fr.o).abs() <= guard
}

/// The regions of `cut` lying on the plane `fr`.
fn read_section(cut: &Brep, fr: &Fr, guard: f64) -> Result<Section, QueryError> {
    let mut out = Section::default();
    let (mut sx, mut sy) = (0.0, 0.0);
    for face in 0..cut.faces.len() {
        let (surface, sign) = face_surface(cut, face)?;
        let BrepSurface::Plane(p) = surface else {
            continue;
        };
        let pf = Fr::of(p.frame());
        if !on_plane(&pf, fr, guard) {
            continue;
        }
        if sign * pf.z.dot(fr.z) <= 0.0 {
            return Err(QueryError::Boolean(BooleanError::InternalInconsistency {
                reason: "section face faces into the cut solid",
            }));
        }
        let region = region(cut, face, fr)?;
        sx += region.area * region.centroid.x;
        sy += region.area * region.centroid.y;
        out.area += region.area;
        out.perimeter += region.perimeter;
        out.regions.push(region);
    }
    if out.area > 0.0 {
        out.centroid = Some(Point2::new(sx / out.area, sy / out.area));
    }
    Ok(out)
}

fn region(cut: &Brep, face: usize, fr: &Fr) -> Result<SectionRegion, QueryError> {
    let mut outer = None;
    let mut holes = Vec::new();
    let mut all = Vec::new();
    for uses in face_loops(cut, face)? {
        let outline = Outline {
            pieces: uses
                .iter()
                .map(|u| outline_piece(u, fr))
                .collect::<Option<Vec<_>>>()
                .ok_or(QueryError::InvalidForm { face })?,
        };
        all.extend(outline.pieces.iter().map(OutlinePiece::piece2));
        if outline.signed_area() > 0.0 {
            if outer.is_some() {
                return Err(QueryError::InvalidForm { face });
            }
            outer = Some(outline);
        } else {
            holes.push(outline);
        }
    }
    let outer = outer.ok_or(QueryError::InvalidForm { face })?;
    let m = moments(&all);
    let area = m[0][0];
    if !(area > 0.0 && area.is_finite()) {
        return Err(QueryError::InvalidForm { face });
    }
    let perimeter = outer.length() + holes.iter().map(Outline::length).sum::<f64>();
    Ok(SectionRegion {
        outer,
        holes,
        area,
        perimeter,
        centroid: Point2::new(m[1][0] / area, m[0][1] / area),
    })
}

/// One traversed edge use as an outline piece in the chart of `fr`, or
/// `None` when a conic does not lie in a plane parallel to the chart.
fn outline_piece(u: &Use, fr: &Fr) -> Option<OutlinePiece> {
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
