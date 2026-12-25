//! The spherical patch where three fillets meet.
//!
//! At a vertex of three planar faces whose three edges are all filleted
//! with one radius `r`, a ball of that radius rolls into the corner until it
//! touches all three faces. Its centre `c` is at distance `r` from each
//! face; the fillet cylinders of the three edges all have axes through `c`.
//! The blend is then made of
//!
//! * each edge's fillet, starting not at the vertex but at the foot `eᵢ` of
//!   `c` on the edge (the *setback*), where its cross-section is the plane
//!   through `c` across the edge, and
//! * the corner itself: the cell bounded by the three faces and the three
//!   cross-section planes, less the ball.
//!
//! The cell less the ball is built here directly as a seven-face solid:
//! three quadrilaterals `V, eⱼ, fₖ, eₗ` in the faces (`fₖ` is the foot of
//! `c` on face `k`), three cross-sections `eᵢ, fⱼ, fₗ` closed by an arc of
//! the ball, and the spherical triangle `f₀ f₁ f₂`. It applies to corners
//! whose three edges are all convex or all concave.

use kcore::math::atan2;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Plane, Sphere};
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};

/// Smallest determinant of the three unit face normals for which the corner
/// is treated as a proper trihedral angle.
const MIN_SOLID_ANGLE: f64 = 1.0e-6;

/// The corner cell less the ball, and where each edge's fillet starts.
pub(super) struct Corner {
    /// Distance from the vertex to the start of each edge's fillet.
    pub(super) setback: [f64; 3],
    /// The seven-face tool.
    pub(super) tool: Brep,
}

/// One edge of the tool under construction: its ends and its index.
struct Made {
    ends: [usize; 2],
    edge: EdgeIx,
}

struct Builder {
    brep: Brep,
    points: [Point3; 7],
    made: Vec<Made>,
}

impl Builder {
    fn surface(&mut self, surface: BrepSurface) -> SurfaceIx {
        self.brep.surfaces.push(surface);
        SurfaceIx(self.brep.surfaces.len() - 1)
    }

    fn edge(&mut self, ends: [usize; 2], curve: BrepCurve, range: (f64, f64)) {
        self.brep.curves.push(curve);
        let curve = CurveIx(self.brep.curves.len() - 1);
        self.brep.edges.push(BrepEdge {
            curve,
            span: EdgeSpan::Bounded {
                range,
                vertices: [VertexIx(ends[0]), VertexIx(ends[1])],
            },
            sources: Vec::new(),
        });
        self.made.push(Made {
            ends,
            edge: EdgeIx(self.brep.edges.len() - 1),
        });
    }

    fn line(&mut self, from: usize, to: usize) -> Option<()> {
        let span = self.points[to] - self.points[from];
        let line = Line::new(self.points[from], span).ok()?;
        self.edge([from, to], BrepCurve::Line(line), (0.0, span.norm()));
        Some(())
    }

    /// The use of the edge between two points, traversed `from → to`.
    fn along(&self, from: usize, to: usize) -> Option<EdgeUse> {
        self.made.iter().find_map(|made| {
            if made.ends == [from, to] {
                Some(EdgeUse {
                    edge: made.edge,
                    sense: Sense::Forward,
                })
            } else if made.ends == [to, from] {
                Some(EdgeUse {
                    edge: made.edge,
                    sense: Sense::Reversed,
                })
            } else {
                None
            }
        })
    }

    /// A face through the points `around`, counter-clockwise seen along
    /// `-outward`.
    fn face(
        &mut self,
        surface: SurfaceIx,
        sense: Sense,
        around: [usize; 3],
        fourth: Option<usize>,
        outward: Vec3,
    ) -> Option<()> {
        let mut order: Vec<usize> = around.to_vec();
        order.extend(fourth);
        let [a, b, c] = around.map(|index| self.points[index]);
        if (b - a).cross(c - a).dot(outward) < 0.0 {
            order.reverse();
        }
        let mut uses = Vec::with_capacity(order.len());
        for (position, &from) in order.iter().enumerate() {
            let to = order[(position + 1) % order.len()];
            uses.push(self.along(from, to)?);
        }
        self.brep.faces.push(BrepFace {
            surface,
            sense,
            loops: vec![BrepLoop { uses }],
            sources: Vec::new(),
        });
        Some(())
    }
}

/// Build the corner at `vertex`.
///
/// `leave[i]` is the unit direction of edge `i` away from the vertex and
/// `normals[k]` the outward normal of the face opposite edge `k` (the face
/// holding the other two edges). `convex` says whether material fills the
/// corner (the tool is removed) or the corner is a pocket (the tool is
/// added). Returns `None` when the three faces do not form a proper corner
/// for a ball of this radius.
pub(super) fn corner(
    vertex: Point3,
    leave: [Vec3; 3],
    normals: [Vec3; 3],
    radius: f64,
    convex: bool,
) -> Option<Corner> {
    let [n0, n1, n2] = normals;
    let solid_angle = n0.dot(n1.cross(n2));
    if solid_angle.abs() < MIN_SOLID_ANGLE {
        return None;
    }
    // The centre is `radius` below each face in a filled corner and above
    // each face in a pocket: `nₖ · (c − V) = ∓r`.
    let height = if convex { -radius } else { radius };
    let offset = (n1.cross(n2) + n2.cross(n0) + n0.cross(n1)) * (height / solid_angle);
    let center = vertex + offset;
    let mut setback = [0.0; 3];
    for (slot, direction) in setback.iter_mut().zip(leave) {
        *slot = offset.dot(direction);
        if !(slot.is_finite() && *slot > 0.0) {
            return None;
        }
    }
    let foot_on_edge = |i: usize| vertex + leave[i] * setback[i];
    let foot_on_face = |k: usize| center - normals[k] * height;
    // Points: the vertex, the three feet on the edges, the three on the faces.
    let points = [
        vertex,
        foot_on_edge(0),
        foot_on_edge(1),
        foot_on_edge(2),
        foot_on_face(0),
        foot_on_face(1),
        foot_on_face(2),
    ];
    let (on_edge, on_face) = (|i: usize| 1 + i, |k: usize| 4 + k);
    let mut builder = Builder {
        brep: Brep::default(),
        points,
        made: Vec::with_capacity(12),
    };
    for point in points {
        builder.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
    }
    for i in 0..3 {
        let (j, l) = ((i + 1) % 3, (i + 2) % 3);
        builder.line(0, on_edge(i))?;
        builder.line(on_edge(i), on_face(j))?;
        builder.line(on_edge(i), on_face(l))?;
        // The ball's arc in the cross-section of edge `i`, the short way
        // from the foot on face `j` to the foot on face `l`.
        let (from, to) = (points[on_face(j)] - center, points[on_face(l)] - center);
        let axis = from.cross(to);
        let frame = Frame::new(center, axis, from).ok()?;
        let circle = Circle::new(frame, radius).ok()?;
        let angle = atan2(axis.norm(), from.dot(to));
        builder.edge(
            [on_face(j), on_face(l)],
            BrepCurve::Circle(circle),
            (0.0, angle),
        );
    }
    for k in 0..3 {
        let (j, l) = ((k + 1) % 3, (k + 2) % 3);
        // In face `k`: the tool lies on the ball's side of it.
        let outward = (points[on_face(k)] - center) * (1.0 / radius);
        let frame = Frame::new(points[on_face(k)], outward, leave[j]).ok()?;
        let plane = builder.surface(BrepSurface::Plane(Plane::new(frame)));
        builder.face(
            plane,
            Sense::Forward,
            [0, on_edge(j), on_face(k)],
            Some(on_edge(l)),
            outward,
        )?;
        // The cross-section of edge `k`, facing away from the vertex.
        let frame = Frame::new(points[on_edge(k)], leave[k], leave[j]).ok()?;
        let plane = builder.surface(BrepSurface::Plane(Plane::new(frame)));
        builder.face(
            plane,
            Sense::Forward,
            [on_edge(k), on_face(j), on_face(l)],
            None,
            leave[k],
        )?;
    }
    // The ball's face: the tool is outside the ball.
    let toward_vertex = vertex - center;
    let frame = Frame::from_z(center, toward_vertex).ok()?;
    let sphere = Sphere::new(frame, radius).ok()?;
    let sphere = builder.surface(BrepSurface::Sphere(sphere));
    let middle = points[4] + ((points[5] - points[4]) + (points[6] - points[4])) * (1.0 / 3.0);
    builder.face(
        sphere,
        Sense::Reversed,
        [on_face(0), on_face(1), on_face(2)],
        None,
        center - middle,
    )?;
    let mut tool = builder.brep;
    tool.solids.push(BrepSolid {
        outer: BrepShell {
            faces: (0..tool.faces.len()).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    });
    Some(Corner { setback, tool })
}
