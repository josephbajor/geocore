//! Certified clearance between tool bodies, from their extents along
//! directions.
//!
//! A linear function over a plane, cylinder or cone face takes its extremes
//! on the face's boundary, so the edges, and whole spheres and tori, bound a
//! body's extent along any direction from outside. Two bodies whose extents
//! along some direction leave a gap are clear of each other. Bodies with
//! other surfaces or curves are clear of nothing: "not certified" only costs
//! time.

use kernel::{AnalyticCurve, AnalyticSurface, BodyId, Part, Point3, Vec3};

use crate::geom::{GeomError, tolerance};

/// Gap, in units of [`tolerance`], below which bodies count as touching.
const GAP: f64 = 1000.0;
/// Most distinct directions kept per body; more only find more gaps.
const MAX_DIRECTIONS: usize = 12;

/// A convex set whose extent along a direction has a closed form.
enum Piece {
    Point(Point3),
    /// `center + cos t * a + sin t * b`.
    Oval {
        center: Point3,
        a: Vec3,
        b: Vec3,
    },
    Ball {
        center: Point3,
        radius: f64,
    },
    /// Torus: a ball of `tube` swept along a circle about `axis`.
    Ring {
        center: Point3,
        axis: Vec3,
        major: f64,
        tube: f64,
    },
}

impl Piece {
    fn center(&self) -> Point3 {
        match self {
            Piece::Point(center)
            | Piece::Oval { center, .. }
            | Piece::Ball { center, .. }
            | Piece::Ring { center, .. } => *center,
        }
    }

    /// Half the extent along the unit direction `d`.
    fn reach(&self, d: Vec3) -> f64 {
        match self {
            Piece::Point(_) => 0.0,
            Piece::Oval { a, b, .. } => (a.dot(d) * a.dot(d) + b.dot(d) * b.dot(d)).sqrt(),
            Piece::Ball { radius, .. } => *radius,
            Piece::Ring {
                axis, major, tube, ..
            } => major * (d - *axis * axis.dot(d)).norm() + tube,
        }
    }
}

/// Bounds of one body for clearance tests.
pub(super) struct Extents {
    /// `None` for a body with geometry outside the closed forms.
    bounds: Option<Bounds>,
}

struct Bounds {
    pieces: Vec<Piece>,
    directions: Vec<Vec3>,
    center: Point3,
    /// Radius about `center` of a ball holding the body.
    radius: f64,
}

impl Extents {
    pub(super) fn of(part: &Part<'_>, body: &BodyId) -> Result<Extents, GeomError> {
        Ok(Extents {
            bounds: bounds(part, body)?,
        })
    }

    /// Whether the bodies are certified to have a gap between them.
    pub(super) fn clear_of(&self, other: &Extents) -> bool {
        let (Some(a), Some(b)) = (&self.bounds, &other.bounds) else {
            return false;
        };
        let between = b.center - a.center;
        let scale = a.center.norm().max(b.center.norm()) + a.radius + b.radius;
        let gap = GAP * tolerance(scale);
        if between.norm() > a.radius + b.radius + gap {
            return true;
        }
        let across = |axis: &Vec3| between - *axis * between.dot(*axis);
        let own = || a.directions.iter().chain(&b.directions);
        std::iter::once(between)
            .chain(own().map(across))
            .chain(own().copied())
            .filter_map(unit)
            .any(|d| {
                let ((a_lo, a_hi), (b_lo, b_hi)) = (a.extent(d), b.extent(d));
                b_lo - a_hi > gap || a_lo - b_hi > gap
            })
    }
}

fn unit(v: Vec3) -> Option<Vec3> {
    let norm = v.norm();
    (norm > 0.0 && norm.is_finite()).then(|| v / norm)
}

impl Bounds {
    fn extent(&self, d: Vec3) -> (f64, f64) {
        let mut out = (f64::INFINITY, f64::NEG_INFINITY);
        for piece in &self.pieces {
            let (at, reach) = ((piece.center() - self.center).dot(d), piece.reach(d));
            out = (out.0.min(at - reach), out.1.max(at + reach));
        }
        let base = self.center.dot(d);
        (out.0 + base, out.1 + base)
    }
}

fn bounds(part: &Part<'_>, body: &BodyId) -> Result<Option<Bounds>, GeomError> {
    let mut pieces = Vec::new();
    let mut directions = vec![
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for face in part.body(body.clone())?.faces()? {
        let surface = part.surface(part.face(face)?.surface())?;
        let axis = match surface.analytic() {
            Some(
                AnalyticSurface::Plane { frame }
                | AnalyticSurface::Cylinder { frame, .. }
                | AnalyticSurface::Cone { frame, .. },
            ) => frame.z(),
            Some(AnalyticSurface::Sphere { frame, radius }) => {
                pieces.push(Piece::Ball {
                    center: frame.origin(),
                    radius: radius.abs(),
                });
                continue;
            }
            Some(AnalyticSurface::Torus {
                frame,
                major_radius,
                minor_radius,
            }) => {
                pieces.push(Piece::Ring {
                    center: frame.origin(),
                    axis: frame.z(),
                    major: major_radius.abs(),
                    tube: minor_radius.abs(),
                });
                frame.z()
            }
            _ => return Ok(None),
        };
        let known = |d: &Vec3| d.dot(axis).abs() > 1.0 - tolerance(0.0);
        if directions.len() < MAX_DIRECTIONS && !directions.iter().any(known) {
            directions.push(axis);
        }
    }
    for edge in part.body(body.clone())?.edges()? {
        let view = part.edge(edge)?;
        let Some(curve) = view.curve() else {
            return Ok(None);
        };
        let oval = |frame: kernel::Frame, a: f64, b: f64| Piece::Oval {
            center: frame.origin(),
            a: frame.x() * a,
            b: frame.y() * b,
        };
        match part.curve(curve)?.analytic() {
            Some(AnalyticCurve::Line { .. }) => {
                for vertex in view.vertices().into_iter().flatten() {
                    pieces.push(Piece::Point(part.vertex(vertex)?.position()?));
                }
            }
            Some(AnalyticCurve::Circle { frame, radius }) => {
                pieces.push(oval(frame, radius, radius));
            }
            Some(AnalyticCurve::Ellipse {
                frame,
                major_radius,
                minor_radius,
            }) => pieces.push(oval(frame, major_radius, minor_radius)),
            _ => return Ok(None),
        }
    }
    let Some(first) = pieces.first().map(Piece::center) else {
        return Ok(None);
    };
    let sum = (pieces.iter()).fold(Vec3::default(), |sum, piece| sum + (piece.center() - first));
    #[expect(clippy::cast_precision_loss, reason = "a count of pieces")]
    let center = first + sum / pieces.len() as f64;
    let radius = pieces.iter().fold(0.0_f64, |radius, piece| {
        let size = match piece {
            Piece::Point(_) => 0.0,
            Piece::Oval { a, b, .. } => a.norm().max(b.norm()),
            Piece::Ball { radius, .. } => *radius,
            Piece::Ring { major, tube, .. } => major + tube,
        };
        radius.max((piece.center() - center).norm() + size)
    });
    let finite = radius.is_finite() && center.norm().is_finite();
    Ok(finite.then_some(Bounds {
        pieces,
        directions,
        center,
        radius,
    }))
}
