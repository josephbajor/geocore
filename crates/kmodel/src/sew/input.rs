//! Validation of the input and its flat tables.

use core::ops::Range;
use std::collections::HashMap;

use kcore::tolerance::{LINEAR_RESOLUTION, SIZE_BOX_HALF};
use kgeom::surface::Dir;
use kgeom::vec::Point3;
use ktopo::entity::Sense;

use super::cluster::{Clusters, cluster};
use super::curve::Curves;
use super::{SewEdge, SewError, SewFace, UseAt};
use crate::brep::{BrepCurve, BrepSurface, SplineTable};
use crate::check::freeform::is_closed;
use crate::geom::{Surface, finite3};
use crate::numeric::point_distance;
use crate::ssi::Domain;

/// Largest usable tolerance: beyond it nothing is small any more.
const MAX_TOLERANCE: f64 = 1e-2;

/// One edge use.
pub(super) struct Use<'a> {
    pub at: UseAt,
    pub sense: Sense,
    pub edge: &'a SewEdge,
    /// Vertex clusters of the edge's ends, in its own direction; `None` for
    /// a ring.
    pub ends: Option<[usize; 2]>,
}

/// The validated input.
pub(super) struct Table<'a> {
    /// The carrier curves of the faces.
    pub curves: Curves<'a>,
    pub splines: &'a SplineTable,
    pub faces: &'a [SewFace],
    pub tolerance: f64,
    pub uses: Vec<Use<'a>>,
    /// Face and use range of every loop.
    pub loops: Vec<(usize, Range<usize>)>,
    /// Given end points: two per bounded use, in use order.
    pub points: Vec<(Point3, usize)>,
    pub vertices: Clusters,
    /// Surface class of every face: equal numbers for identical surfaces.
    pub surface: Vec<usize>,
}

fn bounded(p: Point3) -> bool {
    finite3(p) && p.to_array().iter().all(|c| c.abs() <= 2.0 * SIZE_BOX_HALF)
}

impl<'a> Table<'a> {
    pub fn new(
        faces: &'a [SewFace],
        splines: &'a SplineTable,
        tolerance: f64,
    ) -> Result<Table<'a>, SewError> {
        let curves = Curves(splines);
        if !(LINEAR_RESOLUTION..=MAX_TOLERANCE).contains(&tolerance) {
            return Err(SewError::Tolerance);
        }
        if faces.is_empty() {
            return Err(SewError::NoFaces);
        }
        let mut uses = Vec::new();
        let mut loops = Vec::new();
        let mut points = Vec::new();
        for (face, f) in faces.iter().enumerate() {
            let bad = |reason| SewError::InvalidFace { face, reason };
            let held = match &f.surface {
                BrepSurface::Spline(handle) => splines.surface(*handle).is_some(),
                surface => Surface::of(surface).is_some(),
            };
            if !held {
                return Err(bad("the surface is not finite or has no positive size"));
            }
            let closed = is_closed(&f.surface, splines);
            if f.loops.is_empty() && !closed {
                return Err(bad("no loop on a surface that is not closed"));
            }
            for (loop_index, l) in f.loops.iter().enumerate() {
                if l.is_empty() {
                    return Err(bad("an empty loop"));
                }
                let first = uses.len();
                for (use_index, u) in l.iter().enumerate() {
                    let at = UseAt {
                        face,
                        loop_index,
                        use_index,
                    };
                    let ends = check_edge(curves, &u.edge, tolerance)
                        .map_err(|reason| SewError::InvalidUse { at, reason })?;
                    if ends.is_none() && l.len() > 1 {
                        return Err(SewError::InvalidUse {
                            at,
                            reason: "a ring is not the only use of its loop",
                        });
                    }
                    points.extend(ends.into_iter().flatten().map(|p| (p, uses.len())));
                    uses.push(Use {
                        at,
                        sense: u.sense,
                        edge: &u.edge,
                        ends: None,
                    });
                }
                loops.push((face, first..uses.len()));
            }
        }
        let plain: Vec<Point3> = points.iter().map(|p| p.0).collect();
        let vertices = cluster(&plain, tolerance);
        for (k, pair) in points.chunks_exact(2).enumerate() {
            let ends = [vertices.of[2 * k], vertices.of[2 * k + 1]];
            uses[pair[0].1].ends = Some(ends);
        }
        let table = Table {
            surface: surface_classes(faces, splines),
            curves,
            splines,
            faces,
            tolerance,
            uses,
            loops,
            points,
            vertices,
        };
        table.check_loops()?;
        Ok(table)
    }

    /// First and last vertex of a use in the direction of its loop.
    fn directed(&self, u: usize) -> Option<[usize; 2]> {
        let u = &self.uses[u];
        u.ends.map(|[a, b]| match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    }

    fn check_loops(&self) -> Result<(), SewError> {
        for u in &self.uses {
            let (Some([a, b]), Some(full)) = (u.ends, is_full(u.edge)) else {
                continue;
            };
            if (a == b) != full {
                return Err(SewError::InvalidUse {
                    at: u.at,
                    reason: if full {
                        "a full turn that does not end where it starts"
                    } else {
                        "an edge no longer than the tolerance"
                    },
                });
            }
        }
        for (_, range) in &self.loops {
            let n = range.len();
            for k in 0..n {
                let (u, v) = (range.start + k, range.start + (k + 1) % n);
                let (Some([_, end]), Some([start, _])) = (self.directed(u), self.directed(v))
                else {
                    continue;
                };
                if end != start {
                    let gap =
                        point_distance(self.vertices.points[end], self.vertices.points[start]);
                    return Err(SewError::LoopOpen {
                        at: self.uses[u].at,
                        gap: gap.hi(),
                    });
                }
            }
        }
        Ok(())
    }
}

/// Whether an exact arc runs once around its carrier; `None` where the ends
/// decide (approximations) and for rings.
fn is_full(edge: &SewEdge) -> Option<bool> {
    match edge {
        SewEdge::Arc { curve, range, .. } => {
            Some(curve.period().is_some_and(|p| full_turn(*range, p)))
        }
        _ => None,
    }
}

/// Whether a range is one period, up to rounding of its ends.
pub(super) fn full_turn(range: (f64, f64), period: f64) -> bool {
    ((range.1 - range.0) - period).abs() <= 1e-6 * period
}

/// The end points of a usable edge, `None` for a ring.
fn check_edge(
    curves: Curves<'_>,
    edge: &SewEdge,
    tolerance: f64,
) -> Result<Option<[Point3; 2]>, &'static str> {
    match edge {
        SewEdge::Ring { curve } => {
            if !curves.usable(curve) {
                return Err("the curve is not finite or has no positive size");
            }
            if curve.period().is_none() {
                return Err("a ring on a curve that is not closed");
            }
            Ok(None)
        }
        SewEdge::Approximate { ends, .. } => {
            if !ends.iter().copied().all(bounded) {
                return Err("an end point is not finite or too far away");
            }
            Ok(Some(*ends))
        }
        SewEdge::Arc { curve, range, ends } => {
            if !curves.usable(curve) {
                return Err("the curve is not finite or has no positive size");
            }
            if !ends.iter().copied().all(bounded) {
                return Err("an end point is not finite or too far away");
            }
            let (lo, hi) = *range;
            if !(lo.is_finite() && hi.is_finite() && lo < hi) {
                return Err("the parameter range is not finite and increasing");
            }
            if let Some(period) = curve.period()
                && hi - lo > period
                && !full_turn(*range, period)
            {
                return Err("the parameter range is longer than one turn");
            }
            if let BrepCurve::Intersection(k) = curve.as_ref()
                && let Domain::Open { lo: a, hi: b } = k.domain()
                && !(a < lo && hi < b)
            {
                return Err("the parameter range leaves the curve");
            }
            if let Some((a, b)) = curves.domain(curve)
                && !(a <= lo && hi <= b)
            {
                return Err("the parameter range leaves the curve");
            }
            for (t, p) in [lo, hi].into_iter().zip(ends) {
                // Not-a-number compares false.
                let near = point_distance(curves.eval(curve, t), *p).hi() <= tolerance;
                if !near {
                    return Err("an end point is off the curve at the end of its range");
                }
            }
            Ok(Some(*ends))
        }
    }
}

/// Number the distinct surfaces, bit for bit.
fn surface_classes(faces: &[SewFace], splines: &SplineTable) -> Vec<usize> {
    let mut seen: HashMap<Vec<u64>, usize> = HashMap::new();
    faces
        .iter()
        .map(|f| {
            let next = seen.len();
            *seen
                .entry(surface_bits(&f.surface, splines))
                .or_insert(next)
        })
        .collect()
}

fn surface_bits(s: &BrepSurface, splines: &SplineTable) -> Vec<u64> {
    let (class, f, a, b) = match s {
        BrepSurface::Plane(p) => (0, p.frame(), 0.0, 0.0),
        BrepSurface::Cylinder(c) => (1, c.frame(), c.radius(), 0.0),
        BrepSurface::Cone(c) => (2, c.frame(), c.radius(), c.half_angle()),
        BrepSurface::Sphere(c) => (3, c.frame(), c.radius(), 0.0),
        BrepSurface::Torus(c) => (4, c.frame(), c.major_radius(), c.minor_radius()),
        BrepSurface::Spline(handle) => {
            let Some(s) = splines.surface(*handle) else {
                return vec![5];
            };
            let s = s.nurbs();
            let size = [
                5,
                s.degree_u(),
                s.degree_v(),
                s.net_size().0,
                s.net_size().1,
            ];
            let knots = s
                .knots(Dir::U)
                .as_slice()
                .iter()
                .chain(s.knots(Dir::V).as_slice());
            let points = s.points().iter().flat_map(|p| p.to_array());
            let weights = s.weights().unwrap_or_default().iter();
            let rest = knots.copied().chain(points).chain(weights.copied());
            return size
                .into_iter()
                .map(|n| n as u64)
                .chain(rest.map(f64::to_bits))
                .collect();
        }
    };
    let (o, x, z) = (f.origin().to_array(), f.x().to_array(), f.z().to_array());
    let numbers = o.into_iter().chain(x).chain(z).chain([a, b]);
    [class]
        .into_iter()
        .chain(numbers.map(f64::to_bits))
        .collect()
}
