//! Closed-profile extraction for sweep features.
//!
//! # Rules
//!
//! * Only non-construction curves participate, at their
//!   current (normally just-solved) coordinates.
//! * Tolerance: `tol = t * S`, `S` the extent of the participating geometry
//!   (floored at `1e-6`) and `t` the relative tolerance of
//!   [`ProfileOptions`] (default [`PROFILE_TOLERANCE`], admissible range
//!   [`ProfileOptions::MIN_RELATIVE_TOLERANCE`]..=
//!   [`ProfileOptions::MAX_RELATIVE_TOLERANCE`], else
//!   [`ProfileError::InvalidTolerance`]). Every geometric decision below
//!   compares a closed-form distance with `tol`; nothing else is tuned.
//! * Junctions: endpoint point ids are merged by a union-find, first
//!   topologically (identical [`PointId`], or a [`Constraint::Coincident`]
//!   between the two points), then geometrically (endpoints within `tol`).
//!   A junction's coordinates are those of its smallest point id, so
//!   consecutive segments share bit-identical end/start points.
//! * Every junction must have exactly two profile edges (else
//!   [`ProfileError::OpenChain`] / [`ProfileError::Branching`], reported for
//!   the first offending junction by smallest point id;
//!   [`Sketch::junction_entities`] lists the edges there).
//! * Contacts: for each pair of segments, the closest pairs of points are
//!   enumerated in closed form (piece ends against the other piece, carrier
//!   intersections and carrier normal pairs on both pieces, membership
//!   decided without tolerance). A pair within `tol` is ignored when it is
//!   a shared junction seen through the tolerance band: both sub-segments
//!   from the junction to the pair stay within `tol` of the other
//!   segment's carrier (this covers transversal corners, G1 line/arc and
//!   arc/arc joins, and tangent cusps alike; it never applies at an
//!   unshared end). Any other pair within `tol` is a conflict:
//!   [`ProfileError::Crossing`] when it is a carrier intersection with
//!   crossing depth above `tol` clear of every segment end (line/line by
//!   the exact `orient2d` predicate), or when two segments share a carrier
//!   over a length above `tol`; otherwise [`ProfileError::NearContact`]
//!   (touching, or a near-contact that neither provably crosses nor
//!   provably separates).
//! * Pairs with an elliptical arc, ellipse, or spline are decided by
//!   certified subdivision with the same meaning of `tol`: chords with
//!   rigorous deviation bounds prove separation, tangent cones prove that
//!   two segments meet only at their shared junction. A cusp at a junction
//!   is refused ([`ProfileError::NearContact`]). A spline that is not
//!   provably free of self-contact is [`ProfileError::SelfContact`].
//! * Orientation uses the exact-formula signed area (shoelace chords plus
//!   circular-segment terms); a loop with `|area| <= tol * S` is
//!   [`ProfileError::Degenerate`].
//! * Nesting: a loop's depth is the number of loops whose winding number
//!   about a sample point of it is non-zero. Even depth starts a profile
//!   (outer loop, counter-clockwise); odd depth is a hole (clockwise) of its
//!   smallest enclosing loop.
//! * Order: loops are discovered from the first unvisited edge in the order
//!   lines, arcs, elliptical arcs, splines, circles, ellipses (each by id),
//!   traversed from that edge's natural
//!   start, and keep that edge first after orientation. Profiles and holes
//!   are listed in discovery order.

mod contact;
pub(crate) mod free;
pub(crate) mod geom;

use std::collections::BTreeSet;
use std::rc::Rc;

use crate::constraint::Constraint;
use crate::error::ProfileError;
use crate::id::{ArcId, CircleId, EllipseId, EllipticArcId, LineId, PointId, SplineId};
use crate::sketch::Sketch;
use crate::spline::SplineCurve;
use contact::Contact;
use geom::{Pt, Seg, Shape};

/// Default relative tolerance of profile extraction (see the module docs).
pub const PROFILE_TOLERANCE: f64 = 1e-9;

/// Options of [`Sketch::profiles_with`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfileOptions {
    /// Tolerance relative to the extent `S` of the profile geometry; the
    /// absolute tolerance is `relative_tolerance * S`.
    pub relative_tolerance: f64,
}

impl ProfileOptions {
    /// Smallest admissible [`ProfileOptions::relative_tolerance`].
    pub const MIN_RELATIVE_TOLERANCE: f64 = f64::EPSILON;
    /// Largest admissible [`ProfileOptions::relative_tolerance`].
    pub const MAX_RELATIVE_TOLERANCE: f64 = 1e-2;

    /// Options with the given relative tolerance.
    #[must_use]
    pub const fn with_relative_tolerance(relative_tolerance: f64) -> Self {
        Self { relative_tolerance }
    }
}

impl Default for ProfileOptions {
    fn default() -> Self {
        Self {
            relative_tolerance: PROFILE_TOLERANCE,
        }
    }
}

/// The sketch entity a profile segment came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ProfileSource {
    /// A line.
    Line(LineId),
    /// An arc.
    Arc(ArcId),
    /// A circle.
    Circle(CircleId),
    /// An ellipse.
    Ellipse(EllipseId),
    /// An elliptical arc.
    EllipticArc(EllipticArcId),
    /// A spline.
    Spline(SplineId),
}

/// One oriented segment of a profile loop. Points are `[x, y]`.
#[derive(Debug, Clone, PartialEq)]
pub enum ProfileSegment {
    /// A straight segment.
    Line {
        /// Start point.
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
        /// Originating line.
        source: LineId,
    },
    /// A circular arc from `start` to `end`.
    Arc {
        /// Start point.
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
        /// Center.
        center: [f64; 2],
        /// Radius.
        radius: f64,
        /// Traversal sense: counter-clockwise when `true`.
        ccw: bool,
        /// Originating arc.
        source: ArcId,
    },
    /// A full circle (a loop by itself).
    Circle {
        /// Center.
        center: [f64; 2],
        /// Radius.
        radius: f64,
        /// Traversal sense: counter-clockwise when `true`.
        ccw: bool,
        /// Originating circle.
        source: CircleId,
    },
    /// An arc of an ellipse from `start` to `end`.
    EllipticArc {
        /// Start point.
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
        /// Center.
        center: [f64; 2],
        /// First semi-axis (vector from the center to the vertex). It may
        /// be the shorter one.
        axis: [f64; 2],
        /// Length of the perpendicular semi-axis.
        minor: f64,
        /// Traversal sense: counter-clockwise when `true`.
        ccw: bool,
        /// Originating elliptical arc.
        source: EllipticArcId,
    },
    /// A full ellipse (a loop by itself).
    Ellipse {
        /// Center.
        center: [f64; 2],
        /// First semi-axis (see [`ProfileSegment::EllipticArc`]).
        axis: [f64; 2],
        /// Length of the perpendicular semi-axis.
        minor: f64,
        /// Traversal sense: counter-clockwise when `true`.
        ccw: bool,
        /// Originating ellipse.
        source: EllipseId,
    },
    /// A spline from `start` to `end` (one segment however many pieces).
    Spline {
        /// Start point (bit-identical to the first Bézier point).
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
        /// The curve, oriented from `start` to `end`.
        curve: SplineCurve,
        /// Whether that is against the spline's own direction.
        reversed: bool,
        /// Originating spline.
        source: SplineId,
    },
}

impl ProfileSegment {
    /// The sketch entity the segment came from.
    #[must_use]
    pub fn source(&self) -> ProfileSource {
        match self {
            Self::Line { source, .. } => ProfileSource::Line(*source),
            Self::Arc { source, .. } => ProfileSource::Arc(*source),
            Self::Circle { source, .. } => ProfileSource::Circle(*source),
            Self::EllipticArc { source, .. } => ProfileSource::EllipticArc(*source),
            Self::Ellipse { source, .. } => ProfileSource::Ellipse(*source),
            Self::Spline { source, .. } => ProfileSource::Spline(*source),
        }
    }
}

/// A closed loop of consecutive segments (end of each = start of next).
#[derive(Debug, Clone, PartialEq)]
pub struct ProfileLoop {
    /// Segments in traversal order.
    pub segments: Vec<ProfileSegment>,
}

/// A region: a counter-clockwise outer loop and clockwise holes.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    /// Outer boundary (counter-clockwise).
    pub outer: ProfileLoop,
    /// Holes directly inside the outer loop (clockwise).
    pub holes: Vec<ProfileLoop>,
}

/// A profile edge between junctions.
#[derive(Debug, Clone)]
struct Edge {
    source: ProfileSource,
    start: PointId,
    end: PointId,
    /// Shape in the entity's own direction.
    shape: Shape,
    curve: Option<Rc<SplineCurve>>,
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        // Path halving keeps long coincidence chains cheap.
        let grand = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(i) {
            *slot = grand;
        }
        i = grand;
    }
    i
}

fn union(parent: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
    if let Some(slot) = parent.get_mut(hi) {
        *slot = lo;
    }
}

struct Extractor<'a> {
    sketch: &'a Sketch,
    tol: f64,
    scale: f64,
}

impl Sketch {
    /// Extracts closed profiles from the non-construction geometry with the
    /// default [`ProfileOptions`].
    pub fn profiles(&self) -> Result<Vec<Profile>, ProfileError> {
        self.profiles_with(&ProfileOptions::default())
    }

    /// Extracts closed profiles with explicit options (see the module
    /// docs for the rules).
    pub fn profiles_with(&self, options: &ProfileOptions) -> Result<Vec<Profile>, ProfileError> {
        self.extractor(options)?.run()
    }

    /// The profile entities (non-construction lines and arcs, by id) whose
    /// ends lie on the junction containing `point`, under the junction rules
    /// of [`Sketch::profiles_with`]. Names the edges behind
    /// [`ProfileError::OpenChain`] and [`ProfileError::Branching`]; empty
    /// when `point` is not a profile end or the options are invalid.
    #[must_use]
    pub fn junction_entities(
        &self,
        point: PointId,
        options: &ProfileOptions,
    ) -> Vec<ProfileSource> {
        let Ok(ex) = self.extractor(options) else {
            return Vec::new();
        };
        let Ok(edges) = ex.edges(false) else {
            return Vec::new();
        };
        let (ends, ids, mut parent) = ex.junctions(&edges);
        let Ok(index) = ids.binary_search(&point) else {
            return Vec::new();
        };
        let root = find(&mut parent, index);
        let mut out: Vec<ProfileSource> = edges
            .iter()
            .zip(&ends)
            .filter(|(_, ends)| ends.0 == root || ends.1 == root)
            .map(|(e, _)| e.source)
            .collect();
        out.sort();
        out.dedup();
        out
    }

    fn extractor(&self, options: &ProfileOptions) -> Result<Extractor<'_>, ProfileError> {
        let t = options.relative_tolerance;
        if !(ProfileOptions::MIN_RELATIVE_TOLERANCE..=ProfileOptions::MAX_RELATIVE_TOLERANCE)
            .contains(&t)
        {
            return Err(ProfileError::InvalidTolerance { value: t });
        }
        let scale = self.profile_scale();
        Ok(Extractor {
            sketch: self,
            tol: t * scale,
            scale,
        })
    }

    fn profile_scale(&self) -> f64 {
        let mut pts: Vec<Pt> = Vec::new();
        let p = |id| self.point(id).ok().map(|p| [p.x, p.y]);
        for (_, l) in self.lines().filter(|(_, l)| !l.construction) {
            pts.extend(p(l.start));
            pts.extend(p(l.end));
        }
        for (_, a) in self.arcs().filter(|(_, a)| !a.construction) {
            pts.extend([p(a.center), p(a.start), p(a.end)].into_iter().flatten());
        }
        for (_, c) in self.circles().filter(|(_, c)| !c.construction) {
            if let Some(q) = p(c.center) {
                pts.push([q[0] - c.radius, q[1] - c.radius]);
                pts.push([q[0] + c.radius, q[1] + c.radius]);
            }
        }
        let carriers: BTreeSet<EllipseId> = self
            .elliptic_arcs()
            .filter(|(_, a)| !a.construction)
            .map(|(_, a)| a.ellipse)
            .collect();
        for (id, e) in self.ellipses() {
            if (!e.construction || carriers.contains(&id))
                && let (Some(c), Some(v)) = (p(e.center), p(e.vertex))
            {
                let r = geom::dist(c, v).max(e.minor);
                pts.push([c[0] - r, c[1] - r]);
                pts.push([c[0] + r, c[1] + r]);
            }
        }
        for (_, s) in self.splines().filter(|(_, s)| !s.construction) {
            pts.extend(s.points.iter().filter_map(|&q| p(q)));
        }
        let mut extent: f64 = 0.0;
        for axis in 0..2 {
            let lo = pts.iter().map(|q| q[axis]).fold(f64::INFINITY, f64::min);
            let hi = pts
                .iter()
                .map(|q| q[axis])
                .fold(f64::NEG_INFINITY, f64::max);
            if lo <= hi {
                extent = extent.max(hi - lo);
            }
        }
        extent.max(1e-6)
    }
}

impl Extractor<'_> {
    fn pt(&self, id: PointId) -> Pt {
        self.sketch
            .point(id)
            .map(|p| [p.x, p.y])
            .unwrap_or([f64::NAN, f64::NAN])
    }

    /// Center and first semi-axis vector.
    fn axis(&self, e: &crate::Ellipse) -> (Pt, Pt) {
        let c = self.pt(e.center);
        (c, geom::sub(self.pt(e.vertex), c))
    }

    fn has_extent(&self, axis: Pt, minor: f64) -> bool {
        geom::dist(axis, [0.0; 2]) > self.tol && minor > self.tol
    }

    /// Profile edges; with `validate`, degenerate and unsolved entities are
    /// refused.
    fn edges(&self, validate: bool) -> Result<Vec<Edge>, ProfileError> {
        let mut edges = Vec::new();
        for (id, l) in self.sketch.lines().filter(|(_, l)| !l.construction) {
            let source = ProfileSource::Line(id);
            if validate && geom::dist(self.pt(l.start), self.pt(l.end)) <= self.tol {
                return Err(ProfileError::Degenerate { source });
            }
            edges.push(Edge {
                source,
                start: l.start,
                end: l.end,
                shape: Shape::Line,
                curve: None,
            });
        }
        for (id, a) in self.sketch.arcs().filter(|(_, a)| !a.construction) {
            let source = ProfileSource::Arc(id);
            let c = self.pt(a.center);
            let r = geom::dist(self.pt(a.start), c);
            if validate && (r.is_nan() || r <= self.tol) {
                return Err(ProfileError::Degenerate { source });
            }
            let drift = (geom::dist(self.pt(a.end), c) - r).abs();
            if validate && (drift.is_nan() || drift > self.tol) {
                return Err(ProfileError::InconsistentArc { arc: id });
            }
            edges.push(Edge {
                source,
                start: a.start,
                end: a.end,
                shape: Shape::Arc {
                    center: c,
                    radius: r,
                    ccw: true,
                },
                curve: None,
            });
        }
        for (id, a) in self.sketch.elliptic_arcs().filter(|(_, a)| !a.construction) {
            let source = ProfileSource::EllipticArc(id);
            let Ok(e) = self.sketch.ellipse(a.ellipse) else {
                continue;
            };
            let (center, axis) = self.axis(&e);
            if validate {
                if !self.has_extent(axis, e.minor) {
                    return Err(ProfileError::Degenerate { source });
                }
                let far = [a.start, a.end]
                    .into_iter()
                    .map(|p| ellipse_distance(self.pt(p), center, axis, e.minor))
                    .fold(0.0, f64::max);
                if far.is_nan() || far > self.tol {
                    return Err(ProfileError::InconsistentEllipticArc { arc: id });
                }
            }
            edges.push(Edge {
                source,
                start: a.start,
                end: a.end,
                shape: Shape::EllipticArc {
                    center,
                    axis,
                    minor: e.minor,
                    ccw: true,
                },
                curve: None,
            });
        }
        for (id, s) in self.sketch.splines().filter(|(_, s)| !s.construction) {
            let source = ProfileSource::Spline(id);
            let (Some(&start), Some(&end)) = (s.points.first(), s.points.last()) else {
                continue;
            };
            let curve = match self.sketch.spline_curve(id) {
                Ok(curve) => Some(Rc::new(curve)),
                Err(_) if validate => return Err(ProfileError::Degenerate { source }),
                Err(_) => None,
            };
            edges.push(Edge {
                source,
                start,
                end,
                shape: Shape::Spline,
                curve,
            });
        }
        Ok(edges)
    }

    /// Junction index per edge end, plus the sorted end point ids (a
    /// junction's index is that of its smallest point id) and the merged
    /// union-find forest over them.
    fn junctions(&self, edges: &[Edge]) -> (Vec<(usize, usize)>, Vec<PointId>, Vec<usize>) {
        let mut ids: Vec<PointId> = edges.iter().flat_map(|e| [e.start, e.end]).collect();
        ids.sort();
        ids.dedup();
        let index = |id: PointId| ids.binary_search(&id).unwrap_or(0);
        let mut parent: Vec<usize> = (0..ids.len()).collect();
        for (_, c) in self.sketch.constraints() {
            if let Constraint::Coincident { a, b } = c
                && let (Ok(i), Ok(j)) = (ids.binary_search(&a), ids.binary_search(&b))
            {
                union(&mut parent, i, j);
            }
        }
        // Sorted by x, only points within `tol` in x are compared.
        let mut by_x: Vec<(Pt, usize)> = ids
            .iter()
            .enumerate()
            .map(|(i, &id)| (self.pt(id), i))
            .collect();
        by_x.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]).then(a.1.cmp(&b.1)));
        for (k, &(a, i)) in by_x.iter().enumerate() {
            for &(b, j) in by_x.iter().skip(k + 1) {
                if b[0] - a[0] > self.tol {
                    break;
                }
                if geom::dist(a, b) <= self.tol {
                    union(&mut parent, i, j);
                }
            }
        }
        // Roots are the smallest index (= smallest point id) of each set.
        let ends = edges
            .iter()
            .map(|e| {
                (
                    find(&mut parent, index(e.start)),
                    find(&mut parent, index(e.end)),
                )
            })
            .collect();
        (ends, ids, parent)
    }

    fn run(&self) -> Result<Vec<Profile>, ProfileError> {
        let edges = self.edges(true)?;
        let (ends, ids, _) = self.junctions(&edges);
        let rep = |j: usize| ids.get(j).copied().unwrap_or(PointId::from_raw(0));
        let mut incident: Vec<Vec<usize>> = vec![Vec::new(); ids.len()];
        for (e, &(a, b)) in ends.iter().enumerate() {
            let closed = matches!(edges.get(e).map(|x| &x.shape), Some(Shape::Spline));
            if a == b && !closed {
                let source = edges.get(e).map(|x| x.source);
                if let Some(source) = source {
                    return Err(ProfileError::Degenerate { source });
                }
            }
            for j in [a, b] {
                if let Some(list) = incident.get_mut(j) {
                    list.push(e);
                }
            }
        }
        for (j, list) in incident.iter().enumerate() {
            match list.len() {
                0 | 2 => {}
                1 => return Err(ProfileError::OpenChain { point: rep(j) }),
                _ => return Err(ProfileError::Branching { point: rep(j) }),
            }
        }
        let mut loops = self.trace(&edges, &ends, &incident, &rep);
        for (id, c) in self.sketch.circles().filter(|(_, c)| !c.construction) {
            let source = ProfileSource::Circle(id);
            if c.radius.is_nan() || c.radius <= self.tol {
                return Err(ProfileError::Degenerate { source });
            }
            let center = self.pt(c.center);
            let start = [center[0] + c.radius, center[1]];
            loops.push(vec![Seg {
                source,
                start,
                end: start,
                nodes: None,
                shape: Shape::Circle {
                    center,
                    radius: c.radius,
                    ccw: true,
                },
                curve: None,
                reversed: false,
            }]);
        }
        for (id, e) in self.sketch.ellipses().filter(|(_, e)| !e.construction) {
            let source = ProfileSource::Ellipse(id);
            let (center, axis) = self.axis(&e);
            if !self.has_extent(axis, e.minor) {
                return Err(ProfileError::Degenerate { source });
            }
            let start = self.pt(e.vertex);
            loops.push(vec![Seg {
                source,
                start,
                end: start,
                nodes: None,
                shape: Shape::Ellipse {
                    center,
                    axis,
                    minor: e.minor,
                    ccw: true,
                },
                curve: None,
                reversed: false,
            }]);
        }
        self.check_crossings(&loops)?;
        self.assemble(loops)
    }

    fn trace(
        &self,
        edges: &[Edge],
        ends: &[(usize, usize)],
        incident: &[Vec<usize>],
        rep: &dyn Fn(usize) -> PointId,
    ) -> Vec<Vec<Seg>> {
        let mut visited = vec![false; edges.len()];
        let mut loops = Vec::new();
        for first in 0..edges.len() {
            if visited.get(first).copied().unwrap_or(true) {
                continue;
            }
            let mut segs = Vec::new();
            let mut current = first;
            let Some(&(start_node, _)) = ends.get(first) else {
                continue;
            };
            let mut at = start_node;
            loop {
                let (Some(edge), Some(&(a, b))) = (edges.get(current), ends.get(current)) else {
                    break;
                };
                if let Some(v) = visited.get_mut(current) {
                    *v = true;
                }
                let forward = a == at;
                let seg = self.segment(edge, (a, b), rep);
                let next_node = if forward { b } else { a };
                segs.push(if forward { seg } else { seg.reversed() });
                at = next_node;
                let next = incident.get(at).and_then(|list| {
                    list.iter()
                        .copied()
                        .find(|&e| !visited.get(e).copied().unwrap_or(true))
                });
                match next {
                    Some(e) => current = e,
                    None => break,
                }
            }
            loops.push(segs);
        }
        loops
    }

    fn segment(&self, edge: &Edge, nodes: (usize, usize), rep: &dyn Fn(usize) -> PointId) -> Seg {
        let start = self.pt(rep(nodes.0));
        let end = self.pt(rep(nodes.1));
        // The curve's ends are the junctions' points.
        let curve = edge.curve.as_ref().map(|c| {
            let mut c = SplineCurve::clone(c);
            if let Some(b) = c.pieces.first_mut() {
                b[0] = start;
            }
            if let Some(b) = c.pieces.last_mut() {
                b[3] = end;
            }
            Rc::new(c)
        });
        Seg {
            source: edge.source,
            start,
            end,
            nodes: Some(nodes),
            shape: edge.shape,
            curve,
            reversed: false,
        }
    }

    fn check_crossings(&self, loops: &[Vec<Seg>]) -> Result<(), ProfileError> {
        let all: Vec<&Seg> = loops.iter().flatten().collect();
        for seg in &all {
            if let ProfileSource::Spline(spline) = seg.source
                && !free::is_simple(seg, self.tol)
            {
                return Err(ProfileError::SelfContact { spline });
            }
        }
        for (i, j) in close_pairs(&all, self.tol) {
            if let (Some(a), Some(b)) = (all.get(i), all.get(j)) {
                let contact = contact::classify(a, b, self.tol);
                if contact == Contact::Clear {
                    continue;
                }
                let (first, second) = if a.source <= b.source {
                    (a.source, b.source)
                } else {
                    (b.source, a.source)
                };
                return Err(if contact == Contact::Crossing {
                    ProfileError::Crossing { first, second }
                } else {
                    ProfileError::NearContact { first, second }
                });
            }
        }
        Ok(())
    }

    fn assemble(&self, loops: Vec<Vec<Seg>>) -> Result<Vec<Profile>, ProfileError> {
        let mut oriented = Vec::with_capacity(loops.len());
        let mut areas = Vec::with_capacity(loops.len());
        for segs in loops {
            let area = geom::signed_area(&segs);
            let Some(first) = segs.first().map(|s| s.source) else {
                continue;
            };
            if area.is_nan() || area.abs() <= self.tol * self.scale {
                return Err(ProfileError::Degenerate { source: first });
            }
            oriented.push(if area > 0.0 { segs } else { reverse_loop(segs) });
            areas.push(area.abs());
        }
        let samples: Vec<Pt> = oriented
            .iter()
            .map(|segs| segs.first().map(geom::sample).unwrap_or([0.0, 0.0]))
            .collect();
        let boxes: Vec<[Pt; 2]> = oriented
            .iter()
            .map(|segs| {
                let all = segs.iter().map(Seg::bounds);
                all.reduce(|a, b| {
                    [
                        [a[0][0].min(b[0][0]), a[0][1].min(b[0][1])],
                        [a[1][0].max(b[1][0]), a[1][1].max(b[1][1])],
                    ]
                })
                .unwrap_or([[f64::NAN; 2]; 2])
            })
            .collect();
        let n = oriented.len();
        let mut depth = vec![0usize; n];
        let mut parent: Vec<Option<usize>> = vec![None; n];
        for i in 0..n {
            for j in 0..n {
                let (Some(q), Some(segs)) = (samples.get(i), oriented.get(j)) else {
                    continue;
                };
                let outside = boxes
                    .get(j)
                    .is_some_and(|b| free::boxes_apart(b, &[*q; 2], 0.0));
                if i == j || outside || geom::winding(segs, *q) == 0 {
                    continue;
                }
                if let Some(d) = depth.get_mut(i) {
                    *d += 1;
                }
                let aj = areas.get(j).copied().unwrap_or(f64::INFINITY);
                let better = match parent.get(i).copied().flatten() {
                    None => true,
                    Some(p) => aj < areas.get(p).copied().unwrap_or(f64::INFINITY),
                };
                if better && let Some(slot) = parent.get_mut(i) {
                    *slot = Some(j);
                }
            }
        }
        let mut profiles = Vec::new();
        for i in 0..n {
            if depth.get(i).copied().unwrap_or(0) % 2 != 0 {
                continue;
            }
            let Some(outer) = oriented.get(i) else {
                continue;
            };
            let holes = (0..n)
                .filter(|&h| {
                    depth.get(h).copied().unwrap_or(0) % 2 == 1
                        && parent.get(h).copied().flatten() == Some(i)
                })
                .filter_map(|h| oriented.get(h))
                .map(|segs| to_public(&reverse_loop(segs.clone())))
                .collect();
            profiles.push(Profile {
                outer: to_public(outer),
                holes,
            });
        }
        Ok(profiles)
    }
}

/// Index pairs `(i, j)`, `i < j`, in lexicographic order, of the segments
/// whose boxes come within `tol` (sweep along x).
fn close_pairs(segs: &[&Seg], tol: f64) -> Vec<(usize, usize)> {
    let mut boxes: Vec<([Pt; 2], usize)> = segs
        .iter()
        .enumerate()
        .map(|(i, s)| (s.bounds(), i))
        .collect();
    boxes.sort_by(|a, b| a.0[0][0].total_cmp(&b.0[0][0]).then(a.1.cmp(&b.1)));
    let reach = boxes
        .iter()
        .flat_map(|(b, _)| b.iter().flatten())
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    // Rounding of the box corners themselves.
    let margin = tol + 64.0 * f64::EPSILON * reach;
    let mut pairs = Vec::new();
    let mut open: Vec<([Pt; 2], usize)> = Vec::new();
    for (b, i) in boxes {
        open.retain(|(a, _)| b[0][0] - a[1][0] <= margin);
        for (a, j) in &open {
            if !free::boxes_apart(a, &b, margin) {
                pairs.push((i.min(*j), i.max(*j)));
            }
        }
        open.push((b, i));
    }
    pairs.sort_unstable();
    pairs
}

/// First-order distance of `p` from an ellipse.
fn ellipse_distance(p: Pt, center: Pt, axis: Pt, minor: f64) -> f64 {
    let v = geom::sub(p, center);
    let a = geom::dist(axis, [0.0; 2]);
    let (x, y) = (
        geom::dot(v, axis) / (a * a),
        geom::cross(axis, v) / (a * minor),
    );
    let rho = (x * x + y * y).sqrt();
    let (gx, gy) = (x / a, y / minor);
    (rho * (rho - 1.0) / (gx * gx + gy * gy).sqrt()).abs()
}

/// Reverses traversal, keeping the originally-first segment first.
fn reverse_loop(segs: Vec<Seg>) -> Vec<Seg> {
    let mut out: Vec<Seg> = segs.into_iter().rev().map(Seg::reversed).collect();
    if !out.is_empty() {
        out.rotate_right(1);
    }
    out
}

fn to_public(segs: &[Seg]) -> ProfileLoop {
    let segments = segs
        .iter()
        .filter_map(|s| match (s.shape, s.source) {
            (Shape::Line, ProfileSource::Line(source)) => Some(ProfileSegment::Line {
                start: s.start,
                end: s.end,
                source,
            }),
            (
                Shape::Arc {
                    center,
                    radius,
                    ccw,
                },
                ProfileSource::Arc(source),
            ) => Some(ProfileSegment::Arc {
                start: s.start,
                end: s.end,
                center,
                radius,
                ccw,
                source,
            }),
            (
                Shape::Circle {
                    center,
                    radius,
                    ccw,
                },
                ProfileSource::Circle(source),
            ) => Some(ProfileSegment::Circle {
                center,
                radius,
                ccw,
                source,
            }),
            (
                Shape::EllipticArc {
                    center,
                    axis,
                    minor,
                    ccw,
                },
                ProfileSource::EllipticArc(source),
            ) => Some(ProfileSegment::EllipticArc {
                start: s.start,
                end: s.end,
                center,
                axis,
                minor,
                ccw,
                source,
            }),
            (
                Shape::Ellipse {
                    center,
                    axis,
                    minor,
                    ccw,
                },
                ProfileSource::Ellipse(source),
            ) => Some(ProfileSegment::Ellipse {
                center,
                axis,
                minor,
                ccw,
                source,
            }),
            (Shape::Spline, ProfileSource::Spline(source)) => {
                s.curve.as_ref().map(|curve| ProfileSegment::Spline {
                    start: s.start,
                    end: s.end,
                    curve: SplineCurve::clone(curve),
                    reversed: s.reversed,
                    source,
                })
            }
            _ => None,
        })
        .collect();
    ProfileLoop { segments }
}
