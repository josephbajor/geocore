//! Solids whose side is a grid of faces between profile sections: the
//! common assembly of lofts, sweeps along paths and helices.
//!
//! Every profile loop gives a [`Sheet`]: its *runs* (one face each) follow
//! the loop counter-clockwise as seen from ahead, its *pieces* follow the
//! motion, and neighbouring faces share their edges. A sheet is certified
//! not to meet itself, the others or the caps before a solid is returned.

use core::fmt;
use std::sync::Arc as Shared;

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::{Point2, Point3};
use ktopo::entity::Sense;

use super::curved::Part;
use super::{BuildError, EdgeSource, FaceSource, Generated};
use crate::brep::{
    BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SplineTable, SurfaceIx, VertexIx,
};
use crate::freeform::arc::Arc;
use crate::freeform::skin_apart::{Cap, Trouble, Tube, certify};
use crate::freeform::{FreeformError, SplineCurve, SplineSurface};
use crate::ssi::num::Iv;

/// Typed refusal of a loft or of a sweep along curves.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SkinError {
    /// A profile was refused.
    Profile {
        /// Section of a loft; `0` for a sweep.
        section: usize,
        /// Why.
        reason: BuildError,
    },
    /// A number is outside its range.
    InvalidDimension(&'static str),
    /// A loft needs two sections, a closed one three, and takes at most 256.
    SectionCount,
    /// A section has another number of holes than the first.
    HoleCount {
        /// Offending section.
        section: usize,
    },
    /// A section reaches the plane of the next one, or comes closer to it
    /// than the guard band.
    SectionsMeet {
        /// First section.
        first: usize,
        /// The next one.
        second: usize,
    },
    /// The sections before and after this one are on the same side of it.
    TurnsBack {
        /// Offending section.
        section: usize,
    },
    /// A given start point is not on the loop.
    StartOffProfile {
        /// Offending section.
        section: usize,
        /// Offending loop.
        loop_index: usize,
    },
    /// The surface over a run of segments is outside the canonical form of
    /// the spline carriers: twisted sections make it irregular.
    Side {
        /// Offending loop.
        loop_index: usize,
        /// Segment, by its index in the first section.
        segment: usize,
        /// What the carrier refused.
        reason: FreeformError,
    },
    /// A path has no piece.
    EmptyPath,
    /// A path piece is not finite, too short, or turns too far.
    PathPiece {
        /// Offending piece.
        piece: usize,
    },
    /// A path piece does not start where the previous one ends.
    PathGap {
        /// Offending piece.
        piece: usize,
    },
    /// A path piece starts in another direction than the previous one ends,
    /// or than the profile's normal for the first.
    PathCorner {
        /// Offending piece.
        piece: usize,
    },
    /// The carrier of a path piece was refused.
    PathCurve {
        /// Offending piece.
        piece: usize,
        /// Why.
        reason: FreeformError,
    },
    /// The path runs along the fixed direction of the frame rule somewhere,
    /// or too close to it to follow.
    PathAlongDirection {
        /// Offending piece.
        piece: usize,
    },
    /// Certified: the profile reaches past the path's centre of curvature.
    Folds {
        /// Offending piece.
        piece: usize,
    },
    /// The profile reaches so close to the path's centre of curvature that
    /// a fold can neither be shown nor excluded.
    FoldUndecided {
        /// Offending piece.
        piece: usize,
    },
    /// The path returns to its start in another direction or with the frame
    /// turned against the start frame.
    ClosureMismatch,
    /// Turns of a helix overlap, touch, or come closer than the guard band.
    TurnsOverlap {
        /// Turns between the two.
        turns: usize,
    },
    /// Certified: the boundary passes through itself.
    NotEmbedded {
        /// Pieces of the motion that meet.
        pieces: [usize; 2],
        /// A point where they do.
        at: [f64; 3],
    },
    /// Whether the boundary meets itself could not be decided.
    EmbeddingUndecided {
        /// Pieces of the motion concerned.
        pieces: [usize; 2],
        /// A point nearby.
        near: [f64; 3],
    },
    /// The assembled boundary violates a convention of the neutral form.
    Geometry(&'static str),
}

impl fmt::Display for SkinError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "skinned solid refused: {self:?}")
    }
}

impl std::error::Error for SkinError {}

/// An edge carrier before it enters the form.
#[derive(Debug, Clone)]
pub(super) enum Track {
    Analytic(Box<BrepCurve>),
    Spline(Shared<SplineCurve>),
}

impl Track {
    fn arc(&self) -> Option<Arc> {
        match self {
            Track::Analytic(curve) => Arc::of(curve, &SplineTable::default()),
            Track::Spline(curve) => Some(Arc::Spline(curve.clone())),
        }
    }
}

/// An edge of a section; a closed one has a whole period as its range.
#[derive(Debug, Clone)]
pub(super) struct Rim {
    pub(super) track: Track,
    pub(super) range: (f64, f64),
    /// Whether the loop runs along increasing parameters.
    pub(super) forward: bool,
    pub(super) sources: Vec<EdgeSource>,
}

/// An edge along the motion, with increasing parameter.
#[derive(Debug, Clone)]
pub(super) struct Rail {
    pub(super) track: Track,
    pub(super) range: (f64, f64),
    pub(super) sources: Vec<EdgeSource>,
}

/// A side face: its spline, and an analytic carrier of the same points.
#[derive(Debug, Clone)]
pub(super) struct Side {
    pub(super) net: Shared<SplineSurface>,
    pub(super) carrier: Option<(BrepSurface, Sense)>,
    pub(super) sources: Vec<FaceSource>,
}

/// The faces and edges over one profile loop.
#[derive(Debug, Clone, Default)]
pub(super) struct Sheet {
    /// `[corner][station]`; empty over a closed curve.
    pub(super) points: Vec<Vec<Point3>>,
    /// `[run][piece]`.
    pub(super) sides: Vec<Vec<Side>>,
    /// `[station][run]`; none for a closed motion of one piece.
    pub(super) rims: Vec<Vec<Rim>>,
    /// `[corner][piece]`.
    pub(super) rails: Vec<Vec<Rail>>,
}

fn directed(edge: EdgeIx, forward: bool) -> EdgeUse {
    let sense = if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    EdgeUse { edge, sense }
}

struct Assembly {
    out: Generated,
}

impl Assembly {
    fn curve(&mut self, track: &Track) -> CurveIx {
        let brep = &mut self.out.brep;
        let curve = match track {
            Track::Analytic(curve) => **curve,
            Track::Spline(curve) => brep.splines.add_curve(curve.clone()),
        };
        brep.curves.push(curve);
        CurveIx(brep.curves.len() - 1)
    }

    fn edge(&mut self, track: &Track, span: EdgeSpan, mut sources: Vec<EdgeSource>) -> EdgeIx {
        let curve = self.curve(track);
        sources.sort_unstable();
        sources.dedup();
        self.out.lineage.edges.push(sources);
        self.out.brep.edges.push(BrepEdge {
            curve,
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.out.brep.edges.len() - 1)
    }

    fn face(
        &mut self,
        surface: BrepSurface,
        sense: Sense,
        loops: Vec<Vec<EdgeUse>>,
        mut sources: Vec<FaceSource>,
    ) -> FaceIx {
        sources.sort_unstable();
        sources.dedup();
        self.out.lineage.faces.push(sources);
        let brep = &mut self.out.brep;
        brep.surfaces.push(surface);
        brep.faces.push(BrepFace {
            surface: SurfaceIx(brep.surfaces.len() - 1),
            sense,
            loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
            sources: Vec::new(),
        });
        FaceIx(brep.faces.len() - 1)
    }

    /// Faces of a sheet, and its uses at the first and last station.
    fn sheet(&mut self, sheet: &Sheet, closed: bool) -> (Vec<FaceIx>, [Vec<EdgeUse>; 2]) {
        let runs = sheet.sides.len();
        let pieces = sheet.sides[0].len();
        let vertices: Vec<Vec<VertexIx>> = (sheet.points.iter())
            .map(|along| {
                (along.iter())
                    .map(|&point| {
                        self.out.brep.vertices.push(BrepVertex {
                            point,
                            source: None,
                        });
                        VertexIx(self.out.brep.vertices.len() - 1)
                    })
                    .collect()
            })
            .collect();
        // One closed piece has no section edges, and closed rails.
        let seamless = sheet.rims.is_empty();
        let station = |j: usize| if closed { j % pieces } else { j };
        let rails: Vec<Vec<EdgeIx>> = (sheet.rails.iter().enumerate())
            .map(|(corner, along)| {
                (along.iter().enumerate())
                    .map(|(j, rail)| {
                        let span = if seamless {
                            EdgeSpan::Ring
                        } else {
                            let ends = [j, station(j + 1)].map(|j| vertices[corner][j]);
                            EdgeSpan::Bounded {
                                range: rail.range,
                                vertices: ends,
                            }
                        };
                        self.edge(&rail.track, span, rail.sources.clone())
                    })
                    .collect()
            })
            .collect();
        let rims: Vec<Vec<EdgeUse>> = (sheet.rims.iter().enumerate())
            .map(|(j, around)| {
                (around.iter().enumerate())
                    .map(|(run, rim)| {
                        let span = if vertices.is_empty() {
                            EdgeSpan::Ring
                        } else {
                            let (a, b) = (vertices[run][j], vertices[(run + 1) % runs][j]);
                            EdgeSpan::Bounded {
                                range: rim.range,
                                vertices: if rim.forward { [a, b] } else { [b, a] },
                            }
                        };
                        directed(
                            self.edge(&rim.track, span, rim.sources.clone()),
                            rim.forward,
                        )
                    })
                    .collect()
            })
            .collect();
        let back = |u: &EdgeUse| directed(u.edge, u.sense == Sense::Reversed);
        let mut faces = Vec::with_capacity(runs * pieces);
        for piece in 0..pieces {
            for (run, along) in sheet.sides.iter().enumerate() {
                let side = &along[piece];
                let mut bounds = Vec::new();
                let next = (run + 1) % runs;
                if seamless {
                    if !rails.is_empty() {
                        bounds.push(vec![directed(rails[next][piece], true)]);
                        bounds.push(vec![directed(rails[run][piece], false)]);
                    }
                } else {
                    let (start, end) = (&rims[piece][run], &rims[station(piece + 1)][run]);
                    if rails.is_empty() {
                        bounds.extend([vec![*start], vec![back(end)]]);
                    } else {
                        bounds.push(vec![
                            *start,
                            directed(rails[next][piece], true),
                            back(end),
                            directed(rails[run][piece], false),
                        ]);
                    }
                }
                let (surface, sense) = match side.carrier {
                    Some(found) => found,
                    None => {
                        let splines = &mut self.out.brep.splines;
                        (splines.add_surface(side.net.clone()), Sense::Forward)
                    }
                };
                faces.push(self.face(surface, sense, bounds, side.sources.clone()));
            }
        }
        let first = rims
            .first()
            .map_or(Vec::new(), |r| r.iter().rev().map(back).collect());
        let last = rims.last().cloned().unwrap_or_default();
        (faces, [first, last])
    }
}

/// Certify the sheets and put them together. `caps` are the planes of the
/// two ends, `z` along the motion; without them the motion is closed.
pub(super) fn assemble(
    sheets: &[Sheet],
    caps: Option<[Frame; 2]>,
    proved: bool,
) -> Result<Generated, SkinError> {
    const FORM: SkinError = SkinError::Geometry("the boundary violates the neutral form");
    if !proved {
        embedded(sheets, caps.as_ref())?;
    }
    let mut assembly = Assembly {
        out: Generated::default(),
    };
    let mut ends = [Vec::new(), Vec::new()];
    let mut shells = Vec::new();
    for sheet in sheets {
        let (faces, [first, last]) = assembly.sheet(sheet, caps.is_none());
        shells.push(faces);
        ends[0].push(first);
        ends[1].push(last);
    }
    let shell = |faces| BrepShell { faces };
    let solid = if let Some(caps) = caps {
        let mut faces = shells.concat();
        for (k, bounds) in ends.into_iter().enumerate() {
            let plane = BrepSurface::Plane(Plane::new(caps[k]));
            let (sense, source) = [
                (Sense::Reversed, FaceSource::StartCap),
                (Sense::Forward, FaceSource::EndCap),
            ][k];
            faces.push(assembly.face(plane, sense, bounds, vec![source]));
        }
        BrepSolid {
            outer: shell(faces),
            cavities: Vec::new(),
        }
    } else {
        let mut shells = shells.into_iter().map(shell);
        BrepSolid {
            outer: shells.next().ok_or(FORM)?,
            cavities: shells.collect(),
        }
    };
    assembly.out.brep.solids.push(solid);
    let tolerances = Tolerances::default();
    crate::check::check_brep(&assembly.out.brep, tolerances).map_err(|_| FORM)?;
    Ok(assembly.out)
}

fn embedded(sheets: &[Sheet], caps: Option<&[Frame; 2]>) -> Result<(), SkinError> {
    let tubes: Vec<Tube> = (sheets.iter())
        .map(|s| Tube {
            faces: (s.sides.iter())
                .map(|along| along.iter().map(|side| side.net.clone()).collect())
                .collect(),
        })
        .collect();
    let cap = |k: usize, frame: &Frame| -> Option<Cap> {
        let loops = (sheets.iter())
            .map(|s| {
                let rims = if k == 0 {
                    s.rims.first()
                } else {
                    s.rims.last()
                }?;
                (rims.iter())
                    .map(|rim| Some((rim.track.arc()?, rim.range, rim.forward)))
                    .collect()
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Cap {
            frame: *frame,
            loops,
        })
    };
    let caps = match caps {
        None => None,
        Some([a, b]) => Some(
            (cap(0, a).zip(cap(1, b)).map(|(a, b)| [a, b]))
                .ok_or(SkinError::Geometry("degenerate cap"))?,
        ),
    };
    certify(&tubes, caps.is_none(), caps.as_ref()).map_err(|trouble: Trouble| {
        let (pieces, at) = (trouble.pieces, trouble.at.to_array());
        if trouble.proved {
            SkinError::NotEmbedded { pieces, at }
        } else {
            SkinError::EmbeddingUndecided { pieces, near: at }
        }
    })
}

/// Enclosure of the largest `d · p` over the points of parts, about
/// `1e-12` of their size wide.
pub(super) fn support<'a>(parts: impl Iterator<Item = &'a Part>, d: Point2) -> Iv {
    let along = |p: [Iv; 3]| p[0] * Iv::pt(d.x) + p[1] * Iv::pt(d.y);
    let mut low = f64::NEG_INFINITY;
    let mut stack: Vec<(&Part, (f64, f64), Iv)> = Vec::new();
    for part in parts {
        stack.push((part, part.range, along(part.arc().place(part.range))));
    }
    let size = stack.iter().fold(0.0_f64, |m, s| m.max(s.2.mag()));
    let mut high = f64::NEG_INFINITY;
    let mut count = 0;
    while let Some((part, (a, b), hull)) = stack.pop() {
        count += 1;
        let m = 0.5 * (a + b);
        let p = part.arc().eval(m);
        low = low.max(along([Iv::pt(p.x), Iv::pt(p.y), Iv::ZERO]).lo());
        if hull.hi() <= low.max(high) {
            continue;
        }
        if hull.hi() - low <= 1e-12 * size || count > 20_000 || !(a < m && m < b) {
            high = high.max(hull.hi());
            continue;
        }
        for r in [(a, m), (m, b)] {
            stack.push((part, r, along(part.arc().place(r))));
        }
    }
    Iv::new(low, high.max(low))
}

/// Boxes whose convex hull holds the outline of the parts: points of it,
/// widened by what the outline may bulge between them.
pub(super) fn outline<'a>(parts: impl Iterator<Item = &'a Part>) -> Vec<[Iv; 2]> {
    const CUTS: usize = 48;
    let mut out = Vec::new();
    for part in parts {
        let arc = part.arc();
        for span in arc.spans(part.range) {
            let cuts = if matches!(arc, Arc::Line { .. }) {
                1
            } else {
                CUTS
            };
            let at = |k: usize| {
                if k == cuts {
                    span.hi
                } else {
                    span.lo + (span.hi - span.lo) * k as f64 / cuts as f64
                }
            };
            for k in 0..cuts {
                let (a, b) = (at(k), at(k + 1));
                let slope = arc.over(&span, Iv::new(a, b))[1];
                for t in [a, b] {
                    let p = arc.over(&span, Iv::pt(t))[0];
                    out.push([0, 1].map(|k| p[k].inflate(0.25 * (b - a) * slope[k].width())));
                }
            }
        }
    }
    out
}
