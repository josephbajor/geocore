//! Conforming triangle meshes of neutral solids with a certified chord
//! tolerance.
//!
//! [`tessellate`] turns every solid of a [`Brep`] into triangles for display
//! and export:
//!
//! * **Watertight by construction.** Each edge is divided once, into points
//!   of its exact curve, and both faces use those points as constraints of
//!   their triangulations; each vertex is one mesh vertex. Every mesh edge
//!   is used by two triangles in opposite directions, and triangles are
//!   counter-clockwise seen from outside.
//! * **Certified tolerance.** Every triangle satisfies a closed-form upper
//!   bound of its distance to the face's surface, every polyline segment one
//!   of its distance to the edge's curve, both including the distance of the
//!   mesh points themselves; the bounds are derived in [`surface`],
//!   [`edges`] and, for intersection curves, [`section`]. The angle and length limits hold for every triangle too.
//! * **No more points than curvature asks for.** Planes get no interior
//!   points, cylinders and cones are divided only around their axis, and
//!   spheres and tori receive a lattice matched to their radii.
//! * **Any edge curve.** Lines, circles, ellipses and general intersection
//!   curves; the latter are divided evenly by what each part of the curve
//!   needs, not by their parameter.
//! * **Any admissible face.** Loops are handled in the surface's chart by an
//!   exact constrained triangulation whatever their number, nesting, or
//!   winding; see [`face`].
//!
//! What is not certified: that the facets of *different* faces do not
//! intersect in space. A wall thinner than the chord tolerance may be
//! crossed by its neighbour's facets, although the mesh stays closed.

mod cdt;
mod edges;
mod export;
mod face;
mod section;
mod surface;

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_rate;
#[cfg(test)]
mod tests_section;

use core::fmt;
use core::ops::Range;
use std::collections::BTreeSet;

use kcore::tolerance::Tolerances;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

use crate::brep::{Brep, EdgeIx, EdgeSpan, FaceIx};
use crate::check::{BrepCheckError, check_brep, edge_uses};
use edges::{Demand, EdgeError, Path};
use face::{FaceError, FaceMesh, Job, LOCAL};
use surface::{Chart, Kind, Limits};

/// Default of [`TessOptions::max_triangles`].
pub const DEFAULT_MAX_TRIANGLES: usize = 1 << 23;
/// Largest admissible [`TessOptions::max_triangles`]; indices are `u32`.
pub const LARGEST_MAX_TRIANGLES: usize = 1 << 29;
/// Times a face's boundary may be divided more finely than the tolerance
/// asks, or one of its chords split, before it is refused.
const RETRIES: usize = 6;

/// Quality and resource limits of a tessellation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TessOptions {
    /// Largest distance of a triangle from its surface and of a polyline
    /// segment from its curve.
    pub chord_tol: f64,
    /// Largest angle, in radians, between the surface normals at two corners
    /// of a triangle and between the tangents at the ends of a segment.
    pub angle_tol: Option<f64>,
    /// Largest length of a mesh edge.
    pub max_edge_len: Option<f64>,
    /// Most triangles produced before the call is refused.
    pub max_triangles: usize,
}

impl TessOptions {
    /// Only a chord tolerance, and the default triangle budget.
    pub const fn new(chord_tol: f64) -> TessOptions {
        TessOptions {
            chord_tol,
            angle_tol: None,
            max_edge_len: None,
            max_triangles: DEFAULT_MAX_TRIANGLES,
        }
    }
}

/// Why no mesh was produced.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TessError {
    /// A tolerance or limit is not positive and finite (an angle must be at
    /// most a half turn), or the triangle budget is zero or beyond
    /// [`LARGEST_MAX_TRIANGLES`].
    InvalidOption(&'static str),
    /// The form violates the neutral conventions.
    InvalidForm(BrepCheckError),
    /// More triangles than [`TessOptions::max_triangles`] are needed.
    TriangleBudget {
        /// The budget.
        limit: usize,
    },
    /// The boundary polylines of a face cross or touch in its chart even
    /// when finely divided, or do not bound a region.
    FaceBoundary {
        /// Offending face.
        face: FaceIx,
    },
    /// A sphere face whose complement leaves no point to project from.
    NoProjection {
        /// Offending face.
        face: FaceIx,
    },
    /// No division certifies the limits on a face, as when its boundary is
    /// farther from the surface than the chord tolerance.
    FaceUnresolved {
        /// Offending face.
        face: FaceIx,
    },
    /// No division certifies the limits on an edge, as when a vertex is
    /// farther from the curve than the chord tolerance or the course of an
    /// intersection curve cannot be certified.
    EdgeUnresolved {
        /// Offending edge.
        edge: EdgeIx,
    },
}

impl fmt::Display for TessError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "tessellation refused: {self:?}")
    }
}

impl std::error::Error for TessError {}

/// A closed triangle mesh of the solids of a form.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Mesh {
    /// Mesh vertices.
    pub positions: Vec<Point3>,
    /// Triangles, counter-clockwise seen from outside, grouped by face.
    pub triangles: Vec<[u32; 3]>,
    /// Triangles of each face of the form, in face order.
    pub face_triangles: Vec<Range<usize>>,
    /// Polyline of each edge of the form, in edge direction; the first and
    /// last index of a ring are equal.
    pub edge_polylines: Vec<Vec<u32>>,
    /// Mesh vertex of each vertex of the form.
    pub vertex_indices: Vec<u32>,
}

impl Mesh {
    /// The mesh of every solid of `brep`: [`tessellate`] as a constructor.
    pub fn of(brep: &Brep, options: &TessOptions) -> Result<Mesh, TessError> {
        tessellate(brep, options)
    }

    /// Volume enclosed by the triangles.
    pub fn volume(&self) -> f64 {
        // About a point of the mesh, to keep the terms small.
        let origin = self.positions.first().copied().unwrap_or_default();
        self.corners()
            .map(|[a, b, c]| (a - origin).dot((b - origin).cross(c - origin)))
            .sum::<f64>()
            / 6.0
    }

    /// Total area of the triangles.
    pub fn area(&self) -> f64 {
        self.corners()
            .map(|[a, b, c]| 0.5 * (b - a).cross(c - a).norm())
            .sum()
    }

    fn corners(&self) -> impl Iterator<Item = [Point3; 3]> + '_ {
        self.triangles
            .iter()
            .map(|t| t.map(|v| self.positions[v as usize]))
    }
}

fn validate(options: &TessOptions) -> Result<(), TessError> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !positive(options.chord_tol) {
        return Err(TessError::InvalidOption("chord_tol"));
    }
    if options
        .angle_tol
        .is_some_and(|x| !positive(x) || x > core::f64::consts::PI)
    {
        return Err(TessError::InvalidOption("angle_tol"));
    }
    if options.max_edge_len.is_some_and(|x| !positive(x)) {
        return Err(TessError::InvalidOption("max_edge_len"));
    }
    if !(1..=LARGEST_MAX_TRIANGLES).contains(&options.max_triangles) {
        return Err(TessError::InvalidOption("max_triangles"));
    }
    Ok(())
}

/// Triangulate the boundary of every solid of `brep`.
///
/// The form must satisfy [`check_brep`]; see the module documentation for
/// what the mesh guarantees. The result is a function of the input alone,
/// bit for bit.
pub fn tessellate(brep: &Brep, options: &TessOptions) -> Result<Mesh, TessError> {
    validate(options)?;
    check_brep(brep, Tolerances::default()).map_err(TessError::InvalidForm)?;
    refuse_splines(brep)?;
    let mut work = Work::new(brep, options)?;
    work.mesh_faces()?;
    work.part_chords()?;
    Ok(work.assemble())
}

/// Spline carriers have no mesh yet.
fn refuse_splines(brep: &Brep) -> Result<(), TessError> {
    use crate::brep::{BrepCurve, BrepSurface};
    let face = |f: &crate::brep::BrepFace| {
        matches!(brep.surfaces.get(f.surface.0), Some(BrepSurface::Spline(_)))
    };
    let edge = |e: &crate::brep::BrepEdge| {
        matches!(brep.curves.get(e.curve.0), Some(BrepCurve::Spline(_)))
    };
    if let Some(index) = brep.faces.iter().position(face) {
        return Err(TessError::FaceUnresolved {
            face: FaceIx(index),
        });
    }
    match brep.edges.iter().position(edge) {
        Some(index) => Err(TessError::EdgeUnresolved {
            edge: EdgeIx(index),
        }),
        None => Ok(()),
    }
}

/// Everything known while meshing.
struct Work<'a> {
    brep: &'a Brep,
    options: &'a TessOptions,
    limits: Limits,
    paths: Vec<Path>,
    /// Faces on the two sides of each edge.
    sides: Vec<Vec<usize>>,
    charts: Vec<Chart>,
    /// Fewest segments of each edge.
    least: Vec<usize>,
    boost: Vec<f64>,
    /// Points on vertices and edges. Dividing an edge again adds new ones,
    /// so indices stay valid; unused points are dropped at the end.
    shared: Vec<Vec3>,
    /// Shared points along each edge, ends included.
    lines: Vec<Option<Vec<u32>>>,
    retries: Vec<usize>,
    meshes: Vec<Option<FaceMesh>>,
    /// Per face, pairs of boundary points not to be joined across it.
    apart: Vec<BTreeSet<(u32, u32)>>,
    /// Triangles in all current meshes.
    triangles: usize,
}

impl<'a> Work<'a> {
    fn new(brep: &'a Brep, options: &'a TessOptions) -> Result<Work<'a>, TessError> {
        let limits = Limits::of(options);
        let sides: Vec<Vec<usize>> = edge_uses(brep)
            .into_iter()
            .map(|uses| uses.into_iter().map(|(face, _)| face.0).collect())
            .collect();
        let paths: Vec<Path> = brep
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                let surfaces: Vec<_> = sides[index]
                    .iter()
                    .map(|&f| &brep.surfaces[brep.faces[f].surface.0])
                    .collect();
                Path::of(&brep.curves[edge.curve.0], edge, &surfaces).ok_or(
                    TessError::EdgeUnresolved {
                        edge: EdgeIx(index),
                    },
                )
            })
            .collect::<Result<_, _>>()?;
        let mut charts = Vec::with_capacity(brep.faces.len());
        for (index, face) in brep.faces.iter().enumerate() {
            let mut corners = Vec::new();
            let mut loops = Vec::with_capacity(face.loops.len());
            for uses in face.loops.iter().map(|l| &l.uses) {
                let mut samples = Vec::new();
                for use_ in uses {
                    let edge = &brep.edges[use_.edge.0];
                    let path = &paths[use_.edge.0];
                    let (s, t) = edges::span(edge, path);
                    let mut piece: Vec<Vec3> = edges::samples(path, s, t)
                        .into_iter()
                        .map(|(_, p)| p)
                        .collect();
                    if use_.sense == Sense::Reversed {
                        piece.reverse();
                    }
                    piece.pop();
                    samples.append(&mut piece);
                    if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                        corners.extend(vertices.map(|v| brep.vertices[v.0].point));
                    }
                }
                loops.push(samples);
            }
            let surface = &brep.surfaces[face.surface.0];
            charts.push(
                Chart::new(surface, face.sense, &loops, &corners, limits).ok_or(
                    TessError::NoProjection {
                        face: FaceIx(index),
                    },
                )?,
            );
        }
        // Two edges between the same vertices must not both become the
        // segment that joins them.
        let ends = |index: usize| match brep.edges[index].span {
            EdgeSpan::Bounded { vertices, .. } => {
                let [a, b] = vertices.map(|v| v.0);
                Some((a.min(b), a.max(b)))
            }
            EdgeSpan::Ring => None,
        };
        let mut pairs: Vec<(usize, usize)> = (0..brep.edges.len()).filter_map(ends).collect();
        pairs.sort_unstable();
        let least = (0..brep.edges.len())
            .map(|index| {
                let shared = ends(index).is_some_and(|pair| {
                    pairs.partition_point(|x| *x <= pair) - pairs.partition_point(|x| *x < pair) > 1
                });
                if shared && paths[index].is_curved() {
                    2
                } else {
                    1
                }
            })
            .collect();
        Ok(Work {
            brep,
            options,
            limits,
            paths,
            sides,
            charts,
            least,
            boost: vec![1.0; brep.edges.len()],
            shared: brep.vertices.iter().map(|v| v.point).collect(),
            lines: vec![None; brep.edges.len()],
            retries: vec![0; brep.faces.len()],
            meshes: brep.faces.iter().map(|_| None).collect(),
            apart: vec![BTreeSet::new(); brep.faces.len()],
            triangles: 0,
        })
    }

    fn over_budget(&self) -> TessError {
        TessError::TriangleBudget {
            limit: self.options.max_triangles,
        }
    }

    /// Divide edge `index` unless its current division still stands.
    fn divide(&mut self, index: usize) -> Result<(), TessError> {
        if self.lines[index].is_some() {
            return Ok(());
        }
        let edge = &self.brep.edges[index];
        let charts: Vec<Chart> = self.sides[index].iter().map(|f| self.charts[*f]).collect();
        let ends = match edge.span {
            EdgeSpan::Bounded { vertices, .. } => Some(vertices.map(|v| v.0)),
            EdgeSpan::Ring => None,
        };
        let demand = Demand {
            charts: &charts,
            limits: &self.limits,
            least: self.least[index],
            boost: self.boost[index],
            budget: self.options.max_triangles,
        };
        let points = edges::divide(
            edge,
            &self.paths[index],
            ends.map(|v| v.map(|v| self.shared[v])),
            &demand,
        )
        .map_err(|error| match error {
            EdgeError::Budget => self.over_budget(),
            EdgeError::Unresolved => TessError::EdgeUnresolved {
                edge: EdgeIx(index),
            },
        })?;
        if self.shared.len() + points.len() >= LOCAL as usize {
            return Err(self.over_budget());
        }
        let first = self.shared.len() as u32;
        let inner = first..first + points.len() as u32;
        self.shared.extend(points);
        let line = match ends {
            Some([start, end]) => std::iter::once(start as u32)
                .chain(inner)
                .chain([end as u32])
                .collect(),
            None => inner.chain([first]).collect(),
        };
        self.lines[index] = Some(line);
        Ok(())
    }

    /// Mesh every face that has no current mesh.
    fn mesh_faces(&mut self) -> Result<(), TessError> {
        while let Some(face) = self.meshes.iter().position(Option::is_none) {
            let edges: Vec<usize> = self.brep.faces[face]
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge.0))
                .collect();
            for &edge in &edges {
                self.divide(edge)?;
            }
            let error = match self.mesh_face(face) {
                Ok(mesh) => {
                    self.triangles += mesh.triangles.len();
                    self.meshes[face] = Some(mesh);
                    continue;
                }
                Err(FaceError::Budget) => return Err(self.over_budget()),
                Err(error) => error,
            };
            self.retries[face] += 1;
            if edges.is_empty() || self.retries[face] > RETRIES {
                let face = FaceIx(face);
                return Err(match error {
                    FaceError::Boundary => TessError::FaceBoundary { face },
                    _ => TessError::FaceUnresolved { face },
                });
            }
            // Coarse chords may cross where the curves do not.
            for edge in edges {
                self.boost[edge] *= 2.0;
                self.lines[edge] = None;
                for side in self.sides[edge].clone() {
                    self.discard(side);
                }
            }
        }
        Ok(())
    }

    fn discard(&mut self, face: usize) {
        if let Some(mesh) = self.meshes[face].take() {
            self.triangles -= mesh.triangles.len();
        }
        // Its pairs may name points that no longer exist.
        self.apart[face].clear();
    }

    fn mesh_face(&self, index: usize) -> Result<FaceMesh, FaceError> {
        let mut loops = Vec::with_capacity(self.brep.faces[index].loops.len());
        for uses in self.brep.faces[index].loops.iter().map(|l| &l.uses) {
            let mut points = Vec::new();
            for use_ in uses {
                let Some(line) = &self.lines[use_.edge.0] else {
                    return Err(FaceError::Boundary);
                };
                let mut piece: Vec<(u32, Vec3)> = line
                    .iter()
                    .map(|&id| (id, self.shared[id as usize]))
                    .collect();
                if use_.sense == Sense::Reversed {
                    piece.reverse();
                }
                piece.pop();
                points.append(&mut piece);
            }
            loops.push(points);
        }
        face::mesh(&Job {
            chart: &self.charts[index],
            loops: &loops,
            budget: self.options.max_triangles.saturating_sub(self.triangles),
            apart: &self.apart[index],
        })
    }

    /// Two faces may each join the same two boundary points across their
    /// interior, which would leave one mesh edge with four triangles. Have
    /// one of them split its chord until no such pair is left.
    fn part_chords(&mut self) -> Result<(), TessError> {
        let mut last = 0;
        for _ in 0..RETRIES {
            let mut sides: Vec<((u32, u32), usize)> = Vec::new();
            for (face, mesh) in self.meshes.iter().enumerate() {
                for t in mesh.iter().flat_map(|m| &m.triangles) {
                    for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                        if a < LOCAL && b < LOCAL {
                            sides.push((face::key(a, b), face));
                        }
                    }
                }
            }
            sides.sort_unstable();
            let mut again = BTreeSet::new();
            for group in sides.chunk_by(|a, b| a.0 == b.0) {
                if group.len() <= 2 {
                    continue;
                }
                // The last face holding the chord on both sides, a curved
                // one if there is any.
                let across = group
                    .windows(2)
                    .filter(|w| w[0].1 == w[1].1)
                    .map(|w| w[0].1)
                    .max_by_key(|&f| (self.charts[f].kind != Kind::Plane, f));
                if let Some(face) = across {
                    self.apart[face].insert(group[0].0);
                    again.insert(face);
                }
            }
            if again.is_empty() {
                return Ok(());
            }
            for face in again {
                last = face;
                let mesh = self.mesh_face(face).map_err(|error| match error {
                    FaceError::Budget => self.over_budget(),
                    _ => TessError::FaceUnresolved { face: FaceIx(face) },
                })?;
                let old = self.meshes[face].replace(mesh);
                self.triangles -= old.map_or(0, |m| m.triangles.len());
                self.triangles += self.meshes[face].as_ref().map_or(0, |m| m.triangles.len());
            }
        }
        Err(TessError::FaceUnresolved { face: FaceIx(last) })
    }

    /// Number the points: vertices, then edge points, then face points.
    fn assemble(self) -> Mesh {
        let vertices = self.brep.vertices.len();
        let mut mesh = Mesh {
            positions: self.shared[..vertices].to_vec(),
            triangles: Vec::with_capacity(self.triangles),
            face_triangles: Vec::with_capacity(self.meshes.len()),
            edge_polylines: Vec::with_capacity(self.lines.len()),
            vertex_indices: (0..vertices as u32).collect(),
        };
        let mut place = vec![u32::MAX; self.shared.len()];
        let put = |positions: &mut Vec<Vec3>, slot: &mut u32, p: Vec3| {
            if *slot == u32::MAX {
                *slot = positions.len() as u32;
                positions.push(p);
            }
            *slot
        };
        for (index, slot) in place.iter_mut().take(vertices).enumerate() {
            *slot = index as u32;
        }
        for line in self.lines.into_iter().map(Option::unwrap_or_default) {
            let line = line
                .into_iter()
                .map(|id| {
                    let p = self.shared[id as usize];
                    put(&mut mesh.positions, &mut place[id as usize], p)
                })
                .collect();
            mesh.edge_polylines.push(line);
        }
        for face in self.meshes.into_iter().map(Option::unwrap_or_default) {
            let start = mesh.triangles.len();
            let mut own = vec![u32::MAX; face.points.len()];
            for t in &face.triangles {
                mesh.triangles.push(t.map(|id| {
                    if id < LOCAL {
                        place[id as usize]
                    } else {
                        let index = (id & !LOCAL) as usize;
                        put(&mut mesh.positions, &mut own[index], face.points[index])
                    }
                }));
            }
            mesh.face_triangles.push(start..mesh.triangles.len());
        }
        mesh
    }
}
