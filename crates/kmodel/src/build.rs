//! Plain-value generators producing [`Brep`] solids directly.
//!
//! [`extrude_profile`] is the general generator: a validated planar profile
//! of lines, circular arcs, and whole circles is swept along its frame `z`.
//! Lines become planar side faces, arcs partial cylindrical faces bounded by
//! two rulings and two arcs, whole circles complete cylindrical bands with
//! ring edges, and the two caps are planar faces with one loop per profile
//! loop. [`block`] and [`cylinder`] are extrusions of a rectangle and a
//! circle.
//!
//! [`revolve_profile`] turns the same kind of profile about an axis in its
//! plane, through a whole or a partial turn, into faces on planes,
//! cylinders, cones, spheres and tori.
//!
//! [`sweep_profile`] carries the profile along a tangent-continuous path of
//! lines and circular arcs, one extrusion or partial revolve per piece,
//! assembled into one solid.
//!
//! [`extrude_traced`] adds two-sided and symmetric extents and drafted
//! sides (planes and cones) to the extrusion, and [`extrude_wall_traced`]
//! extrudes a wall along the outline. The profile operations under them are
//! [`mitre_profile`], which keeps every segment and its corners, and
//! [`offset_profile`] and [`stroke_profile`], which round the corners that
//! open and trim the ones that close.
//!
//! [`extrude_curves`] and [`revolve_curves`] take a [`CurveProfile`], whose
//! segments may also be ellipses, elliptical arcs and splines; those sweep
//! faces on spline surfaces.
//!
//! [`loft`] joins profile sections in planes of their own, ruled or smooth;
//! [`sweep_curves`] carries a profile along lines, arcs and splines in space
//! and [`sweep_helix`] along a helix. They certify that the solid does not
//! meet itself, and bound the deviation where a motion is fitted.
//!
//! The `_traced` generators also return the [`Lineage`] of the solid: the
//! profile segment and path piece every face and edge comes from.
//!
//! A profile is accepted only when certified distances between its actual
//! curves separate its loops and segments, and certified winding numbers
//! nest its holes; inside the numerical guard band it is refused.

use core::fmt;

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point2, Point3, Vec2};
use ktopo::entity::Sense;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::freeform::FreeformError;

mod carry;
mod curved;
mod draft;
mod helix;
mod lineage;
mod loft;
mod offset;
mod path;
mod planar;
mod profile;
mod revolve;
mod revolved;
mod runs;
mod skin;
mod sweep;

pub use carry::{extrude_curves, revolve_curves};
pub use curved::{CurveProfile, CurveSegment};
pub use draft::{Draft, DraftPlane, ExtrudeExtent, Extrusion, extrude_traced, mitre_profile};
pub use helix::{Helix, sweep_helix};
pub use lineage::{EdgeSource, FaceSource, Generated, Lineage, Lowering, lowered_entities};
pub use loft::{LoftEnd, LoftSection, LoftStyle, loft};
pub use offset::{
    OffsetOrigin, OffsetRegion, extrude_wall_traced, offset_profile, stroke_profile, wall_profiles,
};
pub use path::{FrameRule, PathCurve, Swept, sweep_curves};
pub use revolve::{RevolveAxis, RevolveSweep, revolve_profile, revolve_traced};
pub use revolved::{cone, sphere, torus};
pub use skin::SkinError;
pub use sweep::{PathPiece, sweep_profile, sweep_traced};
#[cfg(test)]
pub(crate) mod curved_solids;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_curved;
#[cfg(test)]
mod tests_draft;
#[cfg(test)]
mod tests_lineage;
#[cfg(test)]
mod tests_loft;
#[cfg(test)]
mod tests_offset;
#[cfg(test)]
mod tests_path;
#[cfg(test)]
mod tests_profile;
#[cfg(test)]
mod tests_revolve;
#[cfg(test)]
mod tests_skin_oracle;
#[cfg(test)]
mod tests_sweep;

use lineage::LoopOrder;
use profile::Outline;
pub(crate) use profile::Seg;

/// One segment of a closed profile loop, starting where the previous
/// segment (cyclically, the last one) ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ProfileSegment {
    /// Straight segment to `to`.
    Line {
        /// End point in profile coordinates.
        to: Point2,
    },
    /// Circular arc about `center` from the previous point to `to`.
    Arc {
        /// End point; must be at the start point's distance from `center`.
        to: Point2,
        /// Arc center.
        center: Point2,
        /// Counter-clockwise (positive) traversal in profile coordinates.
        ccw: bool,
    },
    /// A whole circle; must be the only segment of its loop.
    Circle {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
    },
}

/// A planar region: one outer loop and zero or more holes, in the frame's
/// `(x, y)` coordinates. Orientation is normalized during validation.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Profile {
    /// Outer boundary.
    pub outer: Vec<ProfileSegment>,
    /// Hole boundaries, each strictly inside the outer one and disjoint.
    pub holes: Vec<Vec<ProfileSegment>>,
}

/// Typed refusal of a generator input. `loop_index` is `0` for the outer
/// loop and `1 + k` for hole `k`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BuildError {
    /// A dimension is not finite and positive.
    InvalidDimension(&'static str),
    /// The frame has non-finite placement.
    InvalidFrame,
    /// A loop has no segment.
    EmptyLoop {
        /// Offending loop.
        loop_index: usize,
    },
    /// A loop of bounded segments has fewer than two segments.
    TooFewSegments {
        /// Offending loop.
        loop_index: usize,
    },
    /// A coordinate or radius is not finite.
    NonFinite {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// A whole circle shares its loop with other segments.
    CircleNotAlone {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// A segment has (near) zero length or radius.
    DegenerateSegment {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// An arc's end point is not at its start point's radius.
    ArcRadiusMismatch {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// Two consecutive segments lie on one carrier (collinear lines or arcs
    /// of one circle) and must be merged by the caller.
    CollinearJoin {
        /// Offending loop.
        loop_index: usize,
        /// Second segment of the pair.
        segment: usize,
    },
    /// A loop encloses no area.
    DegenerateLoop {
        /// Offending loop.
        loop_index: usize,
    },
    /// Two segments of one loop cross, touch, overlap, or come closer than
    /// the modelling guard band away from a shared vertex.
    SelfIntersection {
        /// Offending loop.
        loop_index: usize,
        /// First segment.
        first: usize,
        /// Second segment.
        second: usize,
    },
    /// Two different loops cross, touch, or come closer than the modelling
    /// guard band.
    LoopsIntersect {
        /// First loop.
        first_loop: usize,
        /// Second loop.
        second_loop: usize,
    },
    /// A hole is not inside the outer loop.
    HoleOutsideOuter {
        /// Hole index.
        hole: usize,
    },
    /// One hole lies inside another.
    NestedHoles {
        /// First hole.
        first: usize,
        /// Second hole.
        second: usize,
    },
    /// Whether one loop lies inside another could not be certified.
    UndecidedNesting {
        /// First loop.
        first_loop: usize,
        /// Second loop.
        second_loop: usize,
    },
    /// An arc meets its neighbour at an angle where a mitred offset was
    /// asked for: the edge swept by the corner of a drafted extrusion would
    /// not be a line.
    CornerNotMitred {
        /// Offending loop.
        loop_index: usize,
        /// Vertex of the loop: the start of the segment of that index.
        vertex: usize,
    },
    /// Along a mitred offset or a draft, a segment shrinks to nothing or
    /// meets another part of the outline.
    SectionCollapses {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// The trim of an offset outline could not be certified: at this
    /// distance features touch, coincide, or have only just vanished.
    OffsetUndecided,
    /// Nothing is left of a region eroded by this distance.
    OffsetVanishes,
    /// The frame-to-model construction produced invalid geometry.
    Geometry(&'static str),
    /// A revolve axis has a non-finite point or a direction that is not
    /// finite and non-zero.
    InvalidAxis,
    /// A revolved profile has points on both sides of its axis.
    CrossesAxis,
    /// A revolved profile touches its axis at an isolated point, where the
    /// swept solid would pinch to a point.
    AxisContact {
        /// Offending loop.
        loop_index: usize,
    },
    /// A slanted line of a revolved profile ends on the axis: its cone face
    /// would reach the apex, which the neutral form does not hold.
    ConeApex {
        /// Offending loop.
        loop_index: usize,
    },
    /// An arc or circle of a revolved profile, not centred on the axis,
    /// lies on a circle that reaches or crosses the axis: it sweeps a horn
    /// or spindle torus, which no carrier represents.
    SpindleTorus {
        /// Offending loop.
        loop_index: usize,
    },
    /// A spline or ellipse of a profile, or the surface it sweeps, is
    /// outside the canonical form of the spline carriers.
    Spline {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
        /// What the carrier refused.
        reason: FreeformError,
    },
    /// A closed spline does not return to its start with one tangent; split
    /// it at the corner.
    OpenSpline {
        /// Offending loop.
        loop_index: usize,
        /// Offending segment.
        segment: usize,
    },
    /// A sweep path has no piece.
    EmptyPath,
    /// A sweep path piece has a non-finite length, radius, angle, or
    /// direction.
    PathNonFinite {
        /// Offending path piece.
        piece: usize,
    },
    /// A sweep path piece has (near) zero length, radius, or angle, a
    /// negative angle, or a zero direction.
    DegeneratePathPiece {
        /// Offending path piece.
        piece: usize,
    },
    /// A sweep path arc, alone or merged with the arcs about the same axis
    /// that it continues, turns a full turn or more.
    FullTurnArc {
        /// Path piece completing the turn.
        piece: usize,
    },
    /// The swept profile reaches or crosses the axis of a path arc: the
    /// arc's radius is too small for the profile.
    ProfileReachesAxis {
        /// Offending path piece.
        piece: usize,
    },
    /// Two pieces of a sweep certifiably overlap in volume.
    SweepSelfIntersection {
        /// First path piece.
        first: usize,
        /// Second path piece.
        second: usize,
    },
    /// Certified: the swept boundary passes through or touches itself.
    NotEmbedded {
        /// How.
        kind: crate::embed::ViolationKind,
        /// First and last path piece at that point, when they were told.
        pieces: Option<[usize; 2]>,
        /// A point where it does.
        at: [f64; 3],
    },
    /// Whether the swept boundary meets itself could not be decided.
    EmbeddingUndecided {
        /// The undecided predicate.
        what: &'static str,
        /// First and last path piece near that point, when they were told.
        pieces: Option<[usize; 2]>,
        /// A point nearby, when one is known.
        near: Option<[f64; 3]>,
    },
    /// A sweep path returns to its start without matching the start frame,
    /// so its end would meet its start.
    ClosureMismatch,
}

impl fmt::Display for BuildError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "neutral B-rep generator refused input: {self:?}")
    }
}

impl std::error::Error for BuildError {}

fn positive(value: f64, what: &'static str) -> Result<f64, BuildError> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(BuildError::InvalidDimension(what))
    }
}

/// A block centered at `frame`'s origin with side lengths `extents` along
/// the frame axes, matching `ktopo::make::block`.
pub fn block(frame: &Frame, extents: [f64; 3]) -> Result<Brep, BuildError> {
    let [dx, dy, dz] = [
        positive(extents[0], "block x extent")?,
        positive(extents[1], "block y extent")?,
        positive(extents[2], "block z extent")?,
    ];
    let base = frame.with_origin(frame.point_at(0.0, 0.0, -0.5 * dz));
    let (hx, hy) = (0.5 * dx, 0.5 * dy);
    let corner = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    let profile = Profile {
        outer: vec![
            corner(hx, -hy),
            corner(hx, hy),
            corner(-hx, hy),
            corner(-hx, -hy),
        ],
        holes: Vec::new(),
    };
    extrude_profile(&base, &profile, dz)
}

/// A solid cylinder with its base disc at `frame`'s origin and axis
/// `frame.z`, matching `ktopo::make::cylinder`.
pub fn cylinder(frame: &Frame, radius: f64, height: f64) -> Result<Brep, BuildError> {
    let radius = positive(radius, "cylinder radius")?;
    let profile = Profile {
        outer: vec![ProfileSegment::Circle {
            center: Point2::new(0.0, 0.0),
            radius,
        }],
        holes: Vec::new(),
    };
    extrude_profile(frame, &profile, height)
}

/// Sweep `profile` by `height` along `frame.z` into one solid.
pub fn extrude_profile(frame: &Frame, profile: &Profile, height: f64) -> Result<Brep, BuildError> {
    Ok(extrude_straight(frame, profile, height)?.brep)
}

/// [`extrude_profile`] with the sources of the faces and edges.
fn extrude_straight(
    frame: &Frame,
    profile: &Profile,
    height: f64,
) -> Result<Generated, BuildError> {
    let height = positive(height, "extrusion height")?;
    if !crate::check::finite_point(frame.origin())
        || !crate::check::finite_point(frame.x())
        || !crate::check::finite_point(frame.z())
    {
        return Err(BuildError::InvalidFrame);
    }
    let loops = profile::outlines(profile)?;
    let mut builder = Builder {
        frame: *frame,
        height,
        brep: Brep::default(),
        lineage: Lineage::default(),
        cylinders: Vec::new(),
    };
    builder.sweep(&loops)?;
    Ok(Generated {
        brep: builder.brep,
        lineage: builder.lineage,
    })
}

/// Edges generated for one profile segment.
struct SegmentEdges {
    bottom: EdgeIx,
    top: EdgeIx,
    /// Profile-direction traversal of the bottom/top edges.
    sense: Sense,
}

struct Builder {
    frame: Frame,
    height: f64,
    brep: Brep,
    lineage: Lineage,
    /// Interned cylinders by exact `(cx, cy, r)` bits.
    cylinders: Vec<([u64; 3], SurfaceIx)>,
}

impl Builder {
    fn at(&self, point: Point2, level: f64) -> Point3 {
        self.frame.point_at(point.x, point.y, level)
    }

    fn surface(&mut self, surface: BrepSurface) -> SurfaceIx {
        self.brep.surfaces.push(surface);
        SurfaceIx(self.brep.surfaces.len() - 1)
    }

    fn curve(&mut self, curve: BrepCurve) -> CurveIx {
        self.brep.curves.push(curve);
        CurveIx(self.brep.curves.len() - 1)
    }

    fn vertex(&mut self, point: Point3) -> VertexIx {
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(self.brep.vertices.len() - 1)
    }

    fn edge(&mut self, curve: BrepCurve, span: EdgeSpan, source: EdgeSource) -> EdgeIx {
        self.lineage.edges.push(vec![source]);
        let curve = self.curve(curve);
        self.brep.edges.push(BrepEdge {
            curve,
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.brep.edges.len() - 1)
    }

    fn face(
        &mut self,
        source: FaceSource,
        surface: SurfaceIx,
        sense: Sense,
        loops: Vec<Vec<EdgeUse>>,
    ) -> FaceIx {
        self.lineage.faces.push(vec![source]);
        self.brep.faces.push(BrepFace {
            surface,
            sense,
            loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
            sources: Vec::new(),
        });
        FaceIx(self.brep.faces.len() - 1)
    }

    fn line_edge(
        &mut self,
        a: Point3,
        b: Point3,
        ends: [VertexIx; 2],
        source: EdgeSource,
    ) -> Result<EdgeIx, BuildError> {
        let line = Line::new(a, b - a).map_err(|_| BuildError::Geometry("degenerate line edge"))?;
        let length = (b - a).norm();
        Ok(self.edge(
            BrepCurve::Line(line),
            EdgeSpan::Bounded {
                range: (0.0, length),
                vertices: ends,
            },
            source,
        ))
    }

    fn circle_at(&self, center: Point2, radius: f64, level: f64) -> Result<Circle, BuildError> {
        Circle::new(self.frame.with_origin(self.at(center, level)), radius)
            .map_err(|_| BuildError::Geometry("degenerate circle carrier"))
    }

    fn cylinder_surface(&mut self, center: Point2, radius: f64) -> Result<SurfaceIx, BuildError> {
        let key = [center.x.to_bits(), center.y.to_bits(), radius.to_bits()];
        if let Some((_, surface)) = self.cylinders.iter().find(|(k, _)| *k == key) {
            return Ok(*surface);
        }
        let cylinder = Cylinder::new(self.frame.with_origin(self.at(center, 0.0)), radius)
            .map_err(|_| BuildError::Geometry("degenerate cylinder surface"))?;
        let surface = self.surface(BrepSurface::Cylinder(cylinder));
        self.cylinders.push((key, surface));
        Ok(surface)
    }

    /// Edge of a segment at height `level` between vertices `ends`, and the
    /// sense in which the profile traverses it.
    fn level_edge(
        &mut self,
        seg: Seg,
        level: f64,
        ends: [VertexIx; 2],
        source: EdgeSource,
    ) -> Result<(EdgeIx, Sense), BuildError> {
        let forward = |ccw: bool| if ccw { Sense::Forward } else { Sense::Reversed };
        match seg {
            Seg::Line { a, b } => Ok((
                self.line_edge(self.at(a, level), self.at(b, level), ends, source)?,
                Sense::Forward,
            )),
            Seg::Arc {
                center,
                radius,
                ccw,
                start: angle,
                sweep,
                ..
            } => {
                let circle = self.circle_at(center, radius, level)?;
                let (lo, vertices) = if ccw {
                    (angle, ends)
                } else {
                    let lo = angle - sweep;
                    let lo = if lo < 0.0 {
                        lo + crate::check::FULL_TURN
                    } else {
                        lo
                    };
                    (lo, [ends[1], ends[0]])
                };
                let span = EdgeSpan::Bounded {
                    range: (lo, lo + sweep),
                    vertices,
                };
                Ok((
                    self.edge(BrepCurve::Circle(circle), span, source),
                    forward(ccw),
                ))
            }
            Seg::Circle {
                center,
                radius,
                ccw,
            } => {
                let circle = self.circle_at(center, radius, level)?;
                Ok((
                    self.edge(BrepCurve::Circle(circle), EdgeSpan::Ring, source),
                    forward(ccw),
                ))
            }
        }
    }

    /// Bottom and top edges of one segment between vertex pairs.
    fn segment_edges(
        &mut self,
        seg: Seg,
        start: [VertexIx; 2],
        end: [VertexIx; 2],
        sources: [EdgeSource; 2],
    ) -> Result<SegmentEdges, BuildError> {
        let (bottom, sense) = self.level_edge(seg, 0.0, [start[0], end[0]], sources[0])?;
        let (top, _) = self.level_edge(seg, self.height, [start[1], end[1]], sources[1])?;
        Ok(SegmentEdges { bottom, top, sense })
    }

    fn side_surface(&mut self, seg: Seg) -> Result<(SurfaceIx, Sense), BuildError> {
        match seg {
            Seg::Line { a, b } => {
                let direction = b - a;
                let outward = Vec2::new(direction.y, -direction.x);
                let origin = self.at(a, 0.0);
                let normal = self.frame.x() * outward.x + self.frame.y() * outward.y;
                let along = self.frame.x() * direction.x + self.frame.y() * direction.y;
                let plane = Frame::new(origin, normal, along)
                    .map_err(|_| BuildError::Geometry("degenerate side plane"))?;
                Ok((
                    self.surface(BrepSurface::Plane(Plane::new(plane))),
                    Sense::Forward,
                ))
            }
            Seg::Arc {
                center,
                radius,
                ccw,
                ..
            }
            | Seg::Circle {
                center,
                radius,
                ccw,
            } => {
                let surface = self.cylinder_surface(center, radius)?;
                Ok((surface, if ccw { Sense::Forward } else { Sense::Reversed }))
            }
        }
    }

    fn sweep(&mut self, loops: &[Outline]) -> Result<(), BuildError> {
        let bottom_plane = self.surface(BrepSurface::Plane(Plane::new(self.frame)));
        let top_frame = self
            .frame
            .with_origin(self.frame.point_at(0.0, 0.0, self.height));
        let top_plane = self.surface(BrepSurface::Plane(Plane::new(top_frame)));
        let mut top_loops = Vec::with_capacity(loops.len());
        let mut bottom_loops = Vec::with_capacity(loops.len());
        let mut side_faces: Vec<(FaceSource, SurfaceIx, Sense, Vec<Vec<EdgeUse>>)> = Vec::new();
        for (order, outline) in LoopOrder::of(loops, false).into_iter().zip(loops) {
            let segs = &outline.segs;
            // Vertex pair (bottom, top) at the start of each segment.
            let starts: Vec<[VertexIx; 2]> = segs
                .iter()
                .filter_map(|seg| seg.ends())
                .map(|(a, _)| {
                    [
                        self.vertex(self.at(a, 0.0)),
                        self.vertex(self.at(a, self.height)),
                    ]
                })
                .collect();
            let count = starts.len();
            let mut verticals = Vec::with_capacity(count);
            for (index, pair) in starts.iter().enumerate() {
                let (Some(seg), [bottom, top]) = (segs.get(index), *pair) else {
                    continue;
                };
                let Some((a, _)) = seg.ends() else { continue };
                let ruling = Line::new(self.at(a, 0.0), self.frame.z())
                    .map_err(|_| BuildError::Geometry("degenerate ruling edge"))?;
                verticals.push(self.edge(
                    BrepCurve::Line(ruling),
                    EdgeSpan::Bounded {
                        range: (0.0, self.height),
                        vertices: [bottom, top],
                    },
                    order.lateral(index, 0),
                ));
            }
            let mut top_uses = Vec::with_capacity(segs.len());
            for (index, seg) in segs.iter().enumerate() {
                let (start, end, vertical_start, vertical_end) = if count == 0 {
                    ([VertexIx(0); 2], [VertexIx(0); 2], None, None)
                } else {
                    let next = (index + 1) % count;
                    (
                        starts[index],
                        starts[next],
                        verticals.get(index).copied(),
                        verticals.get(next).copied(),
                    )
                };
                let edges =
                    self.segment_edges(*seg, start, end, [order.start(index), order.end(index)])?;
                let (surface, sense) = self.side_surface(*seg)?;
                let use_ = |edge, sense| EdgeUse { edge, sense };
                let side_loops = match (vertical_start, vertical_end) {
                    (Some(up_start), Some(up_end)) => vec![vec![
                        use_(edges.bottom, edges.sense),
                        use_(up_end, Sense::Forward),
                        use_(edges.top, edges.sense.flipped()),
                        use_(up_start, Sense::Reversed),
                    ]],
                    _ => vec![
                        vec![use_(edges.bottom, edges.sense)],
                        vec![use_(edges.top, edges.sense.flipped())],
                    ],
                };
                side_faces.push((order.side(index, 0), surface, sense, side_loops));
                top_uses.push(use_(edges.top, edges.sense));
                bottom_loops_push(&mut bottom_loops, index, edges.bottom, edges.sense);
            }
            top_loops.push(top_uses);
        }
        let mut faces = vec![
            self.face(
                FaceSource::StartCap,
                bottom_plane,
                Sense::Reversed,
                bottom_loops,
            ),
            self.face(FaceSource::EndCap, top_plane, Sense::Forward, top_loops),
        ];
        for (source, surface, sense, side_loops) in side_faces {
            faces.push(self.face(source, surface, sense, side_loops));
        }
        self.brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        Ok(())
    }
}

/// Append one bottom-edge use: the bottom cap traverses each loop backwards.
fn bottom_loops_push(loops: &mut Vec<Vec<EdgeUse>>, index: usize, edge: EdgeIx, sense: Sense) {
    if index == 0 {
        loops.push(Vec::new());
    }
    if let Some(current) = loops.last_mut() {
        current.insert(
            0,
            EdgeUse {
                edge,
                sense: sense.flipped(),
            },
        );
    }
}
