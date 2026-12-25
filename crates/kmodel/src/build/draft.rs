//! Extrusions with an extent on either side of the profile plane and with
//! drafted sides.
//!
//! A drafted solid's section at every height is the *mitred offset* of the
//! profile: each line shifted along its normal, each arc on a concentric
//! circle, neighbours meeting where they did. A line then sweeps a plane
//! tilted by the draft angle and an arc a cone about the extrusion
//! direction through its centre, with the draft angle as half angle.
//!
//! What the carrier set holds is decided by the corners:
//!
//! * two lines meet in a line at any angle;
//! * a joint tangent to an arc moves along the common normal, on a ruling
//!   of the cone, so it sweeps a line too;
//! * an arc meeting a line at an angle would sweep a parabola, because the
//!   plane is parallel to a ruling of the cone; two arcs at an angle would
//!   sweep a branch of a hyperbola when they bend the same way. These are
//!   refused ([`BuildError::CornerNotMitred`]), as is the remaining case,
//!   two arcs bending opposite ways, whose edge is an ellipse.
//!
//! The faces stay those of the profile's segments as long as no two
//! features of the section meet at any height. That is certified over the
//! whole range of offsets, not at the end sections: the distance between
//! two features at one offset, less the farthest both can travel, bounds it
//! over an interval of offsets, and intervals are halved until every pair
//! is decided or the build is refused ([`BuildError::SectionCollapses`]).

use kcore::math::atan2;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Plane};
use kgeom::vec::{Point2, Vec2};
use ktopo::entity::Sense;

use super::lineage::LoopOrder;
use super::planar::{apart, point_gap};
use super::profile::{Outline, Seg, outlines};
use super::{
    BuildError, Builder, FaceSource, Generated, Lineage, Profile, bottom_loops_push,
    extrude_straight,
};
use crate::brep::{Brep, BrepShell, BrepSolid, BrepSurface, EdgeIx, EdgeUse, SurfaceIx, VertexIx};
use crate::check::check_brep;
use crate::numeric::{EPS_OFF, EPS_ON};

/// Most intervals of offsets examined for one pair of features.
const MAX_INTERVALS: usize = 256;

/// How far an extrusion reaches on either side of the profile plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ExtrudeExtent {
    /// From the profile plane along the frame's `z`.
    Forward(f64),
    /// This total height, half on each side of the profile plane.
    Symmetric(f64),
    /// Independent heights, not both zero and neither negative.
    TwoSided {
        /// Height along the frame's `z`.
        forward: f64,
        /// Height against the frame's `z`.
        backward: f64,
    },
}

impl ExtrudeExtent {
    /// Validated `(backward, forward)` heights.
    fn heights(self) -> Result<(f64, f64), BuildError> {
        let (backward, forward) = match self {
            ExtrudeExtent::Forward(height) => (0.0, height),
            ExtrudeExtent::Symmetric(height) => (0.5 * height, 0.5 * height),
            ExtrudeExtent::TwoSided { forward, backward } => (backward, forward),
        };
        let valid = |height: f64| height.is_finite() && height >= 0.0;
        if valid(backward) && valid(forward) && backward + forward > 0.0 {
            Ok((backward, forward))
        } else {
            Err(BuildError::InvalidDimension("extrusion height"))
        }
    }
}

/// Which section of a drafted extrusion is the profile, and how the sides
/// lean on the far side of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DraftPlane {
    /// The sides lean the same way on both sides of the profile plane: they
    /// are single faces through it.
    Through,
    /// The sides lean toward the material, for a positive angle, on both
    /// sides of the profile plane, and meet in edges on it.
    Split,
}

/// Lean of the sides of an extrusion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Draft {
    /// Angle between the sides and the extrusion direction, in radians,
    /// below a right angle; the section shrinks along the direction when it
    /// is positive and grows when it is negative.
    pub angle: f64,
    /// Behaviour across the profile plane.
    pub plane: DraftPlane,
}

/// Shape of an extrusion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extrusion {
    /// Reach on either side of the profile plane.
    pub extent: ExtrudeExtent,
    /// Lean of the sides; `None` for sides along the direction.
    pub draft: Option<Draft>,
}

/// A section of the solid: height over the profile plane and outward offset
/// of the profile there.
#[derive(Debug, Clone, Copy)]
struct Level {
    height: f64,
    offset: f64,
}

/// Extrude `profile` as described by `extrusion`, with the sources of the
/// faces and edges. The start cap is the one farthest against the frame's
/// `z`.
pub fn extrude_traced(
    frame: &Frame,
    profile: &Profile,
    extrusion: &Extrusion,
) -> Result<Generated, BuildError> {
    let (backward, forward) = extrusion.extent.heights()?;
    let slope = match extrusion.draft {
        None => 0.0,
        Some(draft) => {
            let limit = 0.5 * core::f64::consts::PI;
            if !(draft.angle.is_finite() && draft.angle.abs() < limit - EPS_ON) {
                return Err(BuildError::InvalidDimension("draft angle"));
            }
            let (sin, cos) = kcore::math::sincos(draft.angle);
            sin / cos
        }
    };
    let Some(draft) = extrusion.draft.filter(|_| slope != 0.0) else {
        let base = if backward > 0.0 {
            frame.with_origin(frame.point_at(0.0, 0.0, -backward))
        } else {
            *frame
        };
        return extrude_straight(&base, profile, backward + forward);
    };
    if !crate::check::finite_point(frame.origin()) {
        return Err(BuildError::InvalidFrame);
    }
    let lean = match draft.plane {
        DraftPlane::Through => -1.0,
        DraftPlane::Split => 1.0,
    };
    let mut levels = Vec::with_capacity(3);
    if backward > 0.0 {
        levels.push(Level {
            height: -backward,
            offset: -slope * lean * backward,
        });
    }
    if draft.plane == DraftPlane::Split || backward == 0.0 || forward == 0.0 {
        levels.push(Level {
            height: 0.0,
            offset: 0.0,
        });
    }
    if forward > 0.0 {
        levels.push(Level {
            height: forward,
            offset: -slope * forward,
        });
    }
    let loops = outlines(profile)?;
    let span = levels.iter().fold((0.0_f64, 0.0_f64), |span, level| {
        (span.0.min(level.offset), span.1.max(level.offset))
    });
    let family = Family::new(&loops, span)?;
    let mut builder = Builder {
        frame: *frame,
        height: 0.0,
        brep: Brep::default(),
        lineage: Lineage::default(),
        cylinders: Vec::new(),
    };
    builder.leaning(&loops, &family, &levels)?;
    check_brep(&builder.brep, Tolerances::default())
        .map_err(|_| BuildError::Geometry("drafted boundary violates the neutral form"))?;
    Ok(Generated {
        brep: builder.brep,
        lineage: builder.lineage,
    })
}

/// The mitred offset of `profile` by `distance`, outward when positive.
///
/// Corners between lines stay sharp and every segment keeps its place, so
/// the result has the loops and segments of the input, in its order and
/// direction whichever way round each loop runs. Refused when an arc
/// meets its neighbour at an angle ([`BuildError::CornerNotMitred`]) and
/// when features meet at any smaller offset
/// ([`BuildError::SectionCollapses`]); [`super::offset_profile`] trims
/// instead, rounding the corners it opens.
pub fn mitre_profile(profile: &Profile, distance: f64) -> Result<Profile, BuildError> {
    if !distance.is_finite() {
        return Err(BuildError::InvalidDimension("offset distance"));
    }
    let loops = outlines(profile)?;
    let family = Family::new(&loops, (distance.min(0.0), distance.max(0.0)))?;
    let sections = family.section(distance).into_iter().zip(&loops);
    let mut out = sections.map(|(segs, outline)| {
        let segs: Vec<Seg> = if outline.reversed {
            segs.into_iter().rev().map(Seg::reversed).collect()
        } else {
            segs
        };
        segs.into_iter()
            .map(super::profile::to_segment)
            .collect::<Vec<_>>()
    });
    let profile = Profile {
        outer: out.next().unwrap_or_default(),
        holes: out.collect(),
    };
    outlines(&profile)?;
    Ok(profile)
}

/// Outward unit normal of a segment, with material on its left, at `p`.
pub(super) fn outward(seg: Seg, p: Point2) -> Vec2 {
    match seg {
        Seg::Line { a, b } => {
            let d = b - a;
            Vec2::new(d.y, -d.x) / d.norm()
        }
        Seg::Arc { center, ccw, .. } | Seg::Circle { center, ccw, .. } => {
            let v = p - center;
            v / if ccw { v.norm() } else { -v.norm() }
        }
    }
}

/// Outward growth of the radius of a round segment per unit of offset.
fn growth(ccw: bool) -> f64 {
    if ccw { 1.0 } else { -1.0 }
}

/// The mitred offsets of a profile over a range of offsets.
struct Family {
    loops: Vec<Vec<Seg>>,
    /// Displacement of each segment's start per unit of offset.
    velocity: Vec<Vec<Vec2>>,
}

/// A vertex or a segment of the section, by loop and index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Feature {
    Vertex(usize, usize),
    Segment(usize, usize),
}

impl Family {
    /// Certify the family over offsets `span`, which contains zero.
    fn new(loops: &[Outline], span: (f64, f64)) -> Result<Family, BuildError> {
        let reach = span.1.max(-span.0);
        let mut family = Family {
            loops: loops.iter().map(|outline| outline.segs.clone()).collect(),
            velocity: Vec::with_capacity(loops.len()),
        };
        let orders = LoopOrder::of(loops, false);
        for (loop_index, segs) in family.loops.iter().enumerate() {
            let mut velocity = Vec::with_capacity(segs.len());
            for (index, seg) in segs.iter().enumerate() {
                if let Seg::Arc { radius, ccw, .. } | Seg::Circle { radius, ccw, .. } = *seg {
                    let least = [span.0, span.1]
                        .map(|offset| radius + growth(ccw) * offset)
                        .into_iter()
                        .fold(f64::INFINITY, f64::min);
                    if least.is_nan() || least <= EPS_OFF {
                        return Err(BuildError::SectionCollapses {
                            loop_index,
                            segment: orders[loop_index].segment(index),
                        });
                    }
                }
                let Some((joint, _)) = seg.ends() else {
                    continue;
                };
                let previous = segs[(index + segs.len() - 1) % segs.len()];
                let moved = mitre(previous, *seg, joint, reach, span);
                velocity.push(moved.ok_or(BuildError::CornerNotMitred {
                    loop_index,
                    vertex: orders[loop_index].vertex(index),
                })?);
            }
            family.velocity.push(velocity);
        }
        family.certify(&orders, span)?;
        Ok(family)
    }

    fn vertex(&self, loop_index: usize, index: usize, offset: f64) -> Option<Point2> {
        let segs = &self.loops[loop_index];
        let index = index % segs.len();
        let (start, _) = segs[index].ends()?;
        Some(start + self.velocity[loop_index][index] * offset)
    }

    fn segment(&self, loop_index: usize, index: usize, offset: f64) -> Seg {
        let seg = self.loops[loop_index][index];
        let ends =
            self.vertex(loop_index, index, offset)
                .zip(self.vertex(loop_index, index + 1, offset));
        match (seg, ends) {
            (Seg::Line { .. }, Some((a, b))) => Seg::Line { a, b },
            (
                Seg::Arc {
                    center,
                    radius,
                    ccw,
                    start,
                    sweep,
                    ..
                },
                Some((a, b)),
            ) => Seg::Arc {
                a,
                b,
                center,
                radius: radius + growth(ccw) * offset,
                ccw,
                start,
                sweep,
            },
            (
                Seg::Circle {
                    center,
                    radius,
                    ccw,
                },
                _,
            ) => Seg::Circle {
                center,
                radius: radius + growth(ccw) * offset,
                ccw,
            },
            (seg, None) => seg,
        }
    }

    /// The loops at one offset.
    fn section(&self, offset: f64) -> Vec<Vec<Seg>> {
        self.loops
            .iter()
            .enumerate()
            .map(|(loop_index, segs)| {
                (0..segs.len())
                    .map(|index| self.segment(loop_index, index, offset))
                    .collect()
            })
            .collect()
    }

    /// Farthest a point of the feature moves per unit of offset.
    fn speed(&self, feature: Feature) -> f64 {
        let of = |loop_index: usize, index: usize| {
            let velocity = &self.velocity[loop_index];
            match velocity.len() {
                0 => 1.0,
                count => velocity[index % count].norm(),
            }
        };
        match feature {
            Feature::Vertex(l, i) => of(l, i),
            Feature::Segment(l, i) => of(l, i).max(of(l, i + 1)).max(1.0),
        }
    }

    /// Whether two features are certified farther apart than `room` at
    /// `offset`.
    fn apart(&self, p: Feature, q: Feature, offset: f64, room: f64) -> bool {
        match (p, q) {
            (Feature::Segment(l, i), Feature::Segment(m, j)) => {
                apart(self.segment(l, i, offset), self.segment(m, j, offset), room)
            }
            (Feature::Vertex(l, i), Feature::Segment(m, j))
            | (Feature::Segment(m, j), Feature::Vertex(l, i)) => self
                .vertex(l, i, offset)
                .is_some_and(|v| point_gap(v, self.segment(m, j, offset)).lo() > room),
            (Feature::Vertex(l, i), Feature::Vertex(m, j)) => self
                .vertex(l, i, offset)
                .zip(self.vertex(m, j, offset))
                .is_some_and(|(v, w)| {
                    // A bound with the rounding of the difference inside the
                    // guard band.
                    (v - w).norm() > room + EPS_ON
                }),
        }
    }

    /// Certify that no two features that are apart in the profile meet at
    /// any offset of `span`: then every section is a simple outline with
    /// the profile's segments in the profile's order.
    fn certify(&self, orders: &[LoopOrder], span: (f64, f64)) -> Result<(), BuildError> {
        let mut segments = Vec::new();
        for (l, segs) in self.loops.iter().enumerate() {
            for i in 0..segs.len() {
                segments.push((l, i));
            }
        }
        for (k, &(l, i)) in segments.iter().enumerate() {
            let count = self.loops[l].len();
            let check = |p: Feature, q: Feature| {
                if self.stay_apart(p, q, span) {
                    Ok(())
                } else {
                    Err(BuildError::SectionCollapses {
                        loop_index: l,
                        segment: orders[l].segment(i),
                    })
                }
            };
            for &(m, j) in &segments[k + 1..] {
                let incident = l == m && (j == i + 1 || (i == 0 && j + 1 == count));
                if !incident {
                    check(Feature::Segment(l, i), Feature::Segment(m, j))?;
                }
            }
            if !self.velocity[l].is_empty() {
                check(Feature::Vertex(l, i), Feature::Vertex(l, (i + 1) % count))?;
                // Vertices that only neighbouring segments could hide.
                for v in [(i + 2) % count, (i + count - 1) % count] {
                    if v != i && v != (i + 1) % count {
                        check(Feature::Segment(l, i), Feature::Vertex(l, v))?;
                    }
                }
            }
        }
        Ok(())
    }

    fn stay_apart(&self, p: Feature, q: Feature, span: (f64, f64)) -> bool {
        let speed = self.speed(p) + self.speed(q);
        let mut pending = vec![span];
        let mut examined = 0;
        while let Some((low, high)) = pending.pop() {
            examined += 1;
            if examined > MAX_INTERVALS {
                return false;
            }
            let middle = 0.5 * (low + high);
            // The rounding of the travel is far inside the guard band.
            let travel = 0.5 * (high - low) * speed;
            if self.apart(p, q, middle, travel * (1.0 + 1.0e-9) + EPS_OFF) {
                continue;
            }
            if !self.apart(p, q, middle, EPS_OFF) {
                return false;
            }
            pending.push((middle, high));
            pending.push((low, middle));
        }
        true
    }
}

/// Displacement per unit of outward offset of the joint between `s` and
/// `t`, when over offsets up to `reach` it stays on both offset carriers to
/// a tenth of the resolution.
fn mitre(s: Seg, t: Seg, joint: Point2, reach: f64, span: (f64, f64)) -> Option<Vec2> {
    let (n, m) = (outward(s, joint), outward(t, joint));
    let round = |seg: Seg| !matches!(seg, Seg::Line { .. });
    let velocity = match (round(s), round(t)) {
        (true, false) => n,
        (false, true) => m,
        _ => {
            let spread = 1.0 + n.dot(m);
            if spread <= 1.0e-9 {
                return None;
            }
            (n + m) / spread
        }
    };
    let slack = 0.1 * EPS_ON;
    let holds = |seg: Seg, normal: Vec2| match seg {
        Seg::Line { .. } => reach * (normal.dot(velocity) - 1.0).abs() <= slack,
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
            reach * normal.cross(velocity).abs() <= slack
                && [span.0, span.1].into_iter().all(|offset| {
                    let moved = (joint + velocity * offset - center).norm();
                    (moved - radius - growth(ccw) * offset).abs() <= slack + 0.25 * EPS_ON
                })
        }
    };
    let exact = !round(s) && !round(t);
    (exact || (holds(s, n) && holds(t, m))).then_some(velocity)
}

/// The edges of one level: per loop, one per segment with its sense.
type LevelEdges = Vec<Vec<(EdgeIx, Sense)>>;

impl Builder {
    /// Build the solid whose sections at `levels`, ascending, are those of
    /// `family`.
    fn leaning(
        &mut self,
        loops: &[Outline],
        family: &Family,
        levels: &[Level],
    ) -> Result<(), BuildError> {
        let orders = LoopOrder::of(loops, false);
        let (Some(first), Some(last)) = (levels.first(), levels.last()) else {
            return Err(BuildError::Geometry("no extrusion level"));
        };
        let caps = [first, last].map(|level| {
            let origin = self.frame.point_at(0.0, 0.0, level.height);
            self.surface(BrepSurface::Plane(Plane::new(
                self.frame.with_origin(origin),
            )))
        });
        let mut sections = Vec::with_capacity(levels.len());
        let mut vertices: Vec<Vec<Vec<VertexIx>>> = Vec::with_capacity(levels.len());
        let mut edges: Vec<LevelEdges> = Vec::with_capacity(levels.len());
        for (k, level) in levels.iter().enumerate() {
            let section = family.section(level.offset);
            let mut level_vertices = Vec::with_capacity(section.len());
            let mut level_edges = Vec::with_capacity(section.len());
            for (segs, order) in section.iter().zip(&orders) {
                let corners: Vec<VertexIx> = segs
                    .iter()
                    .filter_map(|seg| seg.ends())
                    .map(|(a, _)| self.vertex(self.at(a, level.height)))
                    .collect();
                let mut row = Vec::with_capacity(segs.len());
                for (index, seg) in segs.iter().enumerate() {
                    let ends = match corners.len() {
                        0 => [VertexIx(0); 2],
                        count => [corners[index], corners[(index + 1) % count]],
                    };
                    let source = if k == 0 {
                        order.start(index)
                    } else if k + 1 == levels.len() {
                        order.end(index)
                    } else {
                        order.junction(index, k)
                    };
                    row.push(self.level_edge(*seg, level.height, ends, source)?);
                }
                level_vertices.push(corners);
                level_edges.push(row);
            }
            sections.push(section);
            vertices.push(level_vertices);
            edges.push(level_edges);
        }
        let mut start_loops = Vec::new();
        let mut end_loops = Vec::new();
        for (start_row, end_row) in edges[0].iter().zip(&edges[levels.len() - 1]) {
            for (index, &(edge, sense)) in start_row.iter().enumerate() {
                bottom_loops_push(&mut start_loops, index, edge, sense);
            }
            end_loops.push(
                end_row
                    .iter()
                    .map(|&(edge, sense)| EdgeUse { edge, sense })
                    .collect(),
            );
        }
        let mut faces = vec![
            self.face(FaceSource::StartCap, caps[0], Sense::Reversed, start_loops),
            self.face(FaceSource::EndCap, caps[1], Sense::Forward, end_loops),
        ];
        for k in 0..levels.len() - 1 {
            for (l, order) in orders.iter().enumerate() {
                let mut laterals = Vec::with_capacity(vertices[k][l].len());
                for (index, (&low, &high)) in
                    vertices[k][l].iter().zip(&vertices[k + 1][l]).enumerate()
                {
                    let ends = [low, high];
                    let [a, b] = ends.map(|v| self.brep.vertices[v.0].point);
                    laterals.push(self.line_edge(a, b, ends, order.lateral(index, k))?);
                }
                for (index, seg) in sections[k][l].iter().enumerate() {
                    let (surface, sense) = self.leaning_surface(*seg, levels[k], levels[k + 1])?;
                    let use_ = |edge, sense| EdgeUse { edge, sense };
                    let (low, low_sense) = edges[k][l][index];
                    let (high, high_sense) = edges[k + 1][l][index];
                    let bounds = match laterals.len() {
                        0 => vec![
                            vec![use_(low, low_sense)],
                            vec![use_(high, high_sense.flipped())],
                        ],
                        count => vec![vec![
                            use_(low, low_sense),
                            use_(laterals[(index + 1) % count], Sense::Forward),
                            use_(high, high_sense.flipped()),
                            use_(laterals[index], Sense::Reversed),
                        ]],
                    };
                    faces.push(self.face(order.side(index, k), surface, sense, bounds));
                }
            }
        }
        self.brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        Ok(())
    }

    /// Carrier and sense of the side over `seg`, a segment of the section
    /// at `low`, up to the section at `high`.
    fn leaning_surface(
        &mut self,
        seg: Seg,
        low: Level,
        high: Level,
    ) -> Result<(SurfaceIx, Sense), BuildError> {
        let rise = high.height - low.height;
        let grow = high.offset - low.offset;
        match seg {
            Seg::Line { a, b } => {
                let lift = |v: Vec2| self.frame.x() * v.x + self.frame.y() * v.y;
                let normal = lift(outward(seg, a)) * rise - self.frame.z() * grow;
                let plane = Frame::new(self.at(a, low.height), normal, lift(b - a))
                    .map_err(|_| BuildError::Geometry("degenerate drafted plane"))?;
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
                let widen = growth(ccw) * grow;
                // The carrier's axis points the way the cone widens.
                let axis = if widen > 0.0 {
                    self.frame.z()
                } else {
                    -self.frame.z()
                };
                let frame = Frame::new(self.at(center, low.height), axis, self.frame.x())
                    .map_err(|_| BuildError::Geometry("degenerate drafted cone frame"))?;
                let cone = Cone::new(frame, radius, atan2(widen.abs(), rise))
                    .map_err(|_| BuildError::Geometry("degenerate drafted cone"))?;
                let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                Ok((self.surface(BrepSurface::Cone(cone)), sense))
            }
        }
    }
}
