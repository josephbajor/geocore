//! Faces that share no edges in the file, handed to [`kmodel::sew`].

use std::collections::BTreeMap;
use std::sync::Arc;

use kmodel::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SplineTable, SurfaceIx, VertexIx,
};
use kmodel::sew::{SewEdge, SewError, SewFace, SewUse, Sewn, Side, sew, sides};

use super::model::Model;
use super::placement::Rigid;
use super::topo::SolidBuilder;
use super::{orient, region, shells};
use crate::error::{At, StepReadError};

/// Loose faces read by one builder, and where they go.
pub(super) struct Sheet<'m, 'a> {
    pub builder: SolidBuilder<'m, 'a>,
    pub motion: Rigid,
}

/// Loose faces sewn together.
pub(super) struct Soup {
    pub sewn: Sewn,
    /// Instance of every face, in the order sewn.
    pub ids: Vec<u64>,
    /// Faces whose bounds were taken in the other direction.
    pub reversed: usize,
}

/// Sew the faces of `sheets` within `tolerance`.
pub(super) fn sewn(
    m: &Model<'_>,
    sheets: &mut [Sheet<'_, '_>],
    model: At,
    tolerance: f64,
) -> Result<Soup, StepReadError> {
    let mut soup = Vec::new();
    let mut ids = Vec::new();
    let mut splines = SplineTable::default();
    let on_spline = |s: &Sheet<'_, '_>| {
        let mut surfaces = s.builder.brep.surfaces.iter();
        surfaces.any(|s| matches!(s, BrepSurface::Spline(_)))
    };
    // No intersection defines the edges of a spline surface, so approximate
    // edges next to one are given as the splines they are. Between analytic
    // faces sewing replaces those by the exact curve all the same.
    if sheets.iter().any(on_spline) {
        sheets.iter_mut().for_each(|s| s.builder.keep_all());
    }
    for s in sheets.iter() {
        soup.extend(faces(&s.builder, &s.motion, &mut splines)?);
        ids.extend(&s.builder.face_ids);
    }
    // What the seams tell goes before what the other faces say.
    let mut reversed = 0;
    let mut told = vec![false; soup.len()];
    for (face, told) in soup.iter_mut().zip(&mut told) {
        if let Some(area) = region::seamed_area(face, &splines, tolerance) {
            *told = true;
            if area < 0.0 {
                reverse(&mut face.loops);
                reversed += 1;
            }
        }
    }
    let refused = |error| StepReadError::Sewing {
        model,
        error: Box::new(error),
        faces: ids.iter().map(|id| m.at(*id)).collect(),
    };
    let suspects = against(&soup, &splines, &told, tolerance).map_err(refused)?;
    for &f in &suspects {
        reverse(&mut soup[f].loops);
    }
    let sewn = sew(&soup, &splines, tolerance).map_err(refused)?;
    Ok(Soup {
        sewn,
        ids,
        reversed: reversed + suspects.len(),
    })
}

/// Sphere and torus faces without a seam whose loops are listed against the
/// side they show.
///
/// Loops cut such a carrier into two bounded regions, so the face alone does
/// not tell. Some writers invert the bound flag of faces on placements they
/// hold left-handed (see [`super::repair`]). Where all other faces of a body
/// agree about its sides, the face that does not is read that way; in a body
/// of such faces only, the smaller part is.
fn against(
    soup: &[SewFace],
    splines: &SplineTable,
    told: &[bool],
    tolerance: f64,
) -> Result<Vec<usize>, SewError> {
    let closed = |(f, told): (&SewFace, &bool)| {
        matches!(f.surface, BrepSurface::Sphere(_) | BrepSurface::Torus(_))
            && !f.loops.is_empty()
            && !told
    };
    let closed: Vec<bool> = soup.iter().zip(told).map(closed).collect();
    if !closed.contains(&true) {
        return Ok(Vec::new());
    }
    let sides = sides(soup, splines, tolerance)?;
    // Per body: faces by kind (open, closed carrier) and side.
    let mut count = vec![[[0usize; 2]; 2]; sides.len()];
    for (closed, s) in closed.iter().zip(&sides) {
        count[s.body][usize::from(*closed)][usize::from(s.turned)] += 1;
    }
    let side = |body: usize| match count[body] {
        [[0, 0], [a, b]] if a != b => Some(b > a),
        [[0, 0], _] => None,
        [[_, 0], _] => Some(false),
        [[0, _], _] => Some(true),
        _ => None,
    };
    let suspect = |(f, s): (usize, &Side)| {
        (closed[f] && side(s.body).is_some_and(|side| side != s.turned)).then_some(f)
    };
    Ok(sides.iter().enumerate().filter_map(suspect).collect())
}

fn reverse(loops: &mut [Vec<SewUse>]) {
    for l in loops {
        l.reverse();
        for u in l {
            u.sense = u.sense.flipped();
        }
    }
}

/// The faces of a raw form as values of their own, moved; their splines go to
/// `splines`.
fn faces(
    builder: &SolidBuilder<'_, '_>,
    motion: &Rigid,
    splines: &mut SplineTable,
) -> Result<Vec<SewFace>, StepReadError> {
    let moved;
    let raw = if *motion == Rigid::IDENTITY {
        &builder.brep
    } else {
        let placed = motion.apply(&builder.brep);
        moved = placed.map_err(|reason| StepReadError::Placement {
            at: builder.first_face(),
            reason,
        })?;
        &moved
    };
    let waiting = builder.waiting();
    let surfaces: Vec<BrepSurface> = raw
        .surfaces
        .iter()
        .map(|s| match s {
            BrepSurface::Spline(handle) => {
                let held = raw.splines.surface(*handle);
                held.map_or(*s, |held| splines.add_surface(Arc::clone(held)))
            }
            s => *s,
        })
        .collect();
    let mut curves = raw.curves.clone();
    for curve in &mut curves {
        if let BrepCurve::Spline(handle) = *curve
            && let Some(held) = raw.splines.curve(handle)
        {
            *curve = splines.add_curve(Arc::clone(held));
        }
    }
    let mut approximants = BTreeMap::new();
    let mut out = Vec::with_capacity(raw.faces.len());
    for f in &raw.faces {
        let mut loops = Vec::with_capacity(f.loops.len());
        for l in &f.loops {
            let mut uses = Vec::with_capacity(l.uses.len());
            for u in &l.uses {
                let edge = &raw.edges[u.edge.0];
                // Poles and vertex loops bound nothing.
                if shells::is_point(edge) && !waiting.contains_key(&u.edge) {
                    continue;
                }
                let EdgeSpan::Bounded { range, vertices } = edge.span else {
                    continue;
                };
                let ends = vertices.map(|v| raw.vertices[v.0].point);
                if let Some(curve) = waiting.get(&u.edge) {
                    let known = approximants.get(&u.edge);
                    let curve = match known {
                        Some(known) => Arc::clone(known),
                        None => {
                            let made = match *motion {
                                Rigid::IDENTITY => curve.between(ends),
                                _ => curve.moved(motion).and_then(|c| c.between(ends)),
                            };
                            let made = made.map_err(|error| builder.no_curve(u.edge, error))?;
                            let made = Arc::new(made);
                            approximants.insert(u.edge, Arc::clone(&made));
                            made
                        }
                    };
                    uses.push(SewUse {
                        edge: SewEdge::Approximate { curve, ends },
                        sense: u.sense,
                    });
                    continue;
                }
                // A recovered edge may run against its carrier.
                let along = range.0 <= range.1;
                let turn = |x: [_; 2]| if along { x } else { [x[1], x[0]] };
                let [lo, hi] = if along {
                    [range.0, range.1]
                } else {
                    [range.1, range.0]
                };
                uses.push(SewUse {
                    edge: SewEdge::Arc {
                        curve: Box::new(curves[edge.curve.0]),
                        range: (lo, hi),
                        ends: turn(ends),
                    },
                    sense: if along { u.sense } else { u.sense.flipped() },
                });
            }
            if !uses.is_empty() {
                loops.push(uses);
            }
        }
        // Loops listed against the face's own side.
        if orient::face_area(raw, f).is_some_and(|a| a < 0.0) {
            reverse(&mut loops);
        }
        out.push(SewFace {
            surface: surfaces[f.surface.0],
            sense: f.sense,
            loops,
        });
    }
    Ok(out)
}

/// Every solid of a form as a form of its own, with the indices its faces had.
pub(super) fn separate(brep: &Brep) -> Vec<(Brep, Vec<usize>)> {
    brep.solids.iter().map(|s| excerpt(brep, s)).collect()
}

#[derive(Default)]
struct Tables {
    out: Brep,
    faces: Vec<usize>,
    surfaces: BTreeMap<usize, SurfaceIx>,
    curves: BTreeMap<usize, CurveIx>,
    vertices: BTreeMap<usize, VertexIx>,
    edges: BTreeMap<usize, EdgeIx>,
}

fn excerpt(brep: &Brep, solid: &BrepSolid) -> (Brep, Vec<usize>) {
    let mut t = Tables::default();
    let outer = t.shell(brep, &solid.outer);
    let cavities = solid.cavities.iter().map(|c| t.shell(brep, c)).collect();
    t.out.solids.push(BrepSolid { outer, cavities });
    (t.out, t.faces)
}

impl Tables {
    fn shell(&mut self, brep: &Brep, shell: &BrepShell) -> BrepShell {
        let mut faces = Vec::with_capacity(shell.faces.len());
        for f in &shell.faces {
            let face = &brep.faces[f.0];
            let surface = *self.surfaces.entry(face.surface.0).or_insert_with(|| {
                let mut surface = brep.surfaces[face.surface.0];
                if let BrepSurface::Spline(handle) = surface
                    && let Some(shared) = brep.splines.surface(handle)
                {
                    surface = self.out.splines.add_surface(Arc::clone(shared));
                }
                self.out.surfaces.push(surface);
                SurfaceIx(self.out.surfaces.len() - 1)
            });
            let mut loops = Vec::with_capacity(face.loops.len());
            for l in &face.loops {
                let uses = l.uses.iter().map(|u| EdgeUse {
                    edge: self.edge(brep, u.edge.0),
                    sense: u.sense,
                });
                loops.push(BrepLoop {
                    uses: uses.collect(),
                });
            }
            faces.push(FaceIx(self.out.faces.len()));
            self.faces.push(f.0);
            self.out.faces.push(BrepFace {
                surface,
                sense: face.sense,
                loops,
                sources: Vec::new(),
            });
        }
        BrepShell { faces }
    }

    fn edge(&mut self, brep: &Brep, ix: usize) -> EdgeIx {
        if let Some(e) = self.edges.get(&ix) {
            return *e;
        }
        let edge = &brep.edges[ix];
        let curve = *self.curves.entry(edge.curve.0).or_insert_with(|| {
            let mut curve: BrepCurve = brep.curves[edge.curve.0];
            if let BrepCurve::Spline(handle) = curve
                && let Some(shared) = brep.splines.curve(handle)
            {
                curve = self.out.splines.add_curve(Arc::clone(shared));
            }
            self.out.curves.push(curve);
            CurveIx(self.out.curves.len() - 1)
        });
        let span = match edge.span {
            EdgeSpan::Ring => EdgeSpan::Ring,
            EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                range,
                vertices: vertices.map(|v| {
                    *self.vertices.entry(v.0).or_insert_with(|| {
                        self.out.vertices.push(brep.vertices[v.0].clone());
                        VertexIx(self.out.vertices.len() - 1)
                    })
                }),
            },
        };
        self.out.edges.push(BrepEdge {
            curve,
            span,
            sources: Vec::new(),
        });
        let e = EdgeIx(self.out.edges.len() - 1);
        self.edges.insert(ix, e);
        e
    }
}
