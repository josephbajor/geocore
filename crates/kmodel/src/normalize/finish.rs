//! Final validation and compaction (step 8).

use std::f64::consts::TAU;

use super::curves::conic_radius;
use super::{NormalizeError, Normalized, Work};
use crate::brep::{
    Brep, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};

impl Work<'_> {
    pub(super) fn validate(&self) -> Result<(), NormalizeError> {
        self.check_use_counts()?;
        for (fx, face) in self.faces.iter().enumerate() {
            if !self.face_alive[fx] {
                continue;
            }
            let broken = NormalizeError::BrokenLoop { face: FaceIx(fx) };
            if face.loops.is_empty()
                && !matches!(
                    self.brep.surfaces[face.surface.0],
                    BrepSurface::Sphere(_) | BrepSurface::Torus(_)
                )
            {
                return Err(NormalizeError::EmptyFace { face: FaceIx(fx) });
            }
            for l in &face.loops {
                let n = l.uses.len();
                if n == 0 {
                    return Err(broken);
                }
                for i in 0..n {
                    let (a, b) = (l.uses[i], l.uses[(i + 1) % n]);
                    if !self.alive[a.edge.0] {
                        return Err(broken);
                    }
                    match (self.use_ends(a), self.use_ends(b)) {
                        (None, _) | (_, None) if n != 1 => return Err(broken),
                        (Some((_, end)), Some((start, _))) if end != start => return Err(broken),
                        _ => {}
                    }
                }
            }
        }
        for (ix, e) in self.edges.iter().enumerate() {
            // Only an angular range can wrap; a line's parameter is a length.
            if let (true, EdgeSpan::Bounded { range, .. }) = (self.alive[ix], e.span)
                && conic_radius(self.curve(e.curve)).is_some()
                && range.1 - range.0 >= TAU
            {
                return Err(NormalizeError::ArcTooLong { edge: EdgeIx(ix) });
            }
        }
        Ok(())
    }

    pub(super) fn compact(self) -> Normalized {
        let brep = self.brep;
        let mut edge_map = vec![usize::MAX; self.edges.len()];
        let mut vertex_map = vec![usize::MAX; brep.vertices.len()];
        let mut curve_map = vec![usize::MAX; brep.curves.len()];
        let mut surface_map = vec![usize::MAX; brep.surfaces.len()];
        let mut face_map = vec![usize::MAX; self.faces.len()];
        let mut next_edge = 0;
        for (ix, e) in self.edges.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            edge_map[ix] = next_edge;
            next_edge += 1;
            curve_map[e.curve.0] = 0;
            if let EdgeSpan::Bounded { vertices, .. } = e.span {
                vertex_map[vertices[0].0] = 0;
                vertex_map[vertices[1].0] = 0;
            }
        }
        let mut face_origin = Vec::new();
        for (fx, f) in self.faces.iter().enumerate() {
            if self.face_alive[fx] {
                surface_map[f.surface.0] = 0;
                face_map[fx] = face_origin.len();
                face_origin.push(FaceIx(fx));
            }
        }
        let renumber = |map: &mut Vec<usize>| {
            for (next, slot) in map.iter_mut().filter(|s| **s == 0).enumerate() {
                *slot = next;
            }
        };
        renumber(&mut vertex_map);
        renumber(&mut curve_map);
        renumber(&mut surface_map);
        let keep = |map: &[usize], i: usize| map[i] != usize::MAX;
        let vertices: Vec<BrepVertex> = (0..brep.vertices.len())
            .filter(|&i| keep(&vertex_map, i))
            .map(|i| brep.vertices[i].clone())
            .collect();
        let curves = (0..brep.curves.len())
            .filter(|&i| keep(&curve_map, i))
            .map(|i| brep.curves[i])
            .collect();
        let surfaces = (0..brep.surfaces.len())
            .filter(|&i| keep(&surface_map, i))
            .map(|i| brep.surfaces[i])
            .collect();
        let edges = self
            .edges
            .iter()
            .enumerate()
            .filter(|(ix, _)| self.alive[*ix])
            .map(|(_, e)| BrepEdge {
                curve: CurveIx(curve_map[e.curve.0]),
                span: match e.span {
                    EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                        range,
                        vertices: vertices.map(|v| VertexIx(vertex_map[v.0])),
                    },
                    EdgeSpan::Ring => EdgeSpan::Ring,
                },
                sources: e.sources.clone(),
            })
            .collect();
        let faces = self
            .faces
            .iter()
            .enumerate()
            .filter(|(fx, _)| self.face_alive[*fx])
            .map(|(_, f)| BrepFace {
                surface: SurfaceIx(surface_map[f.surface.0]),
                sense: f.sense,
                loops: f
                    .loops
                    .iter()
                    .map(|l| BrepLoop {
                        uses: l
                            .uses
                            .iter()
                            .map(|u| EdgeUse {
                                edge: EdgeIx(edge_map[u.edge.0]),
                                sense: u.sense,
                            })
                            .collect(),
                    })
                    .collect(),
                sources: f.sources.clone(),
            })
            .collect();
        let shell = |s: &BrepShell| BrepShell {
            faces: s
                .faces
                .iter()
                .filter(|f| face_map[f.0] != usize::MAX)
                .map(|f| FaceIx(face_map[f.0]))
                .collect(),
        };
        let solids = brep
            .solids
            .iter()
            .map(|s| BrepSolid {
                outer: shell(&s.outer),
                cavities: s.cavities.iter().map(shell).collect(),
            })
            .collect();
        Normalized {
            brep: Brep {
                surfaces,
                curves,
                vertices,
                edges,
                faces,
                solids,
            },
            face_origin,
        }
    }
}
