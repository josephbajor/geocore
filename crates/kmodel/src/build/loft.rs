//! Lofts: a solid through planar sections in order.
//!
//! The segments of the sections are brought into correspondence by
//! [`super::runs`]. Every run of corresponding segments is then written on
//! one parameter interval with one degree and one set of knots, exactly, and
//! the controls are joined along the loft: by straight lines between
//! consecutive sections (ruled, one face per run and gap), or by a cubic
//! spline with continuous second derivative (smooth, one face per run).
//!
//! Two exact changes of a section curve make neighbouring faces tangent
//! wherever all sections are smooth at their common corner. The speeds of
//! the two runs there must have one ratio in all sections: if they do not,
//! the runs are reparametrized to a common speed at the corner. And the
//! weights of rational segments must not differ between sections: if they
//! do, each curve is multiplied by a function that gives it unit weight
//! with zero slope at both ends.

use std::sync::Arc as Shared;

use kgeom::curve::Line;
use kgeom::frame::Frame;
use kgeom::nurbs::{Interpolation, NurbsSurface, Piecewise, Quadratic, Row, curve_of, project};
use kgeom::surface::{Cone, Cylinder, Plane};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::entity::Sense;

use super::carry::placement;
use super::curved::{CurveProfile, Part, Shape, lift, loops};
use super::runs::{Chain, Run, correspond, end_slope};
use super::skin::{Rail, Sheet, Side, SkinError, Track, assemble};
use super::{EdgeSource, FaceSource, Generated};
use crate::brep::{BrepCurve, BrepSurface};
use crate::freeform::{FreeformError, SplineCurve, SplineSurface};
use crate::numeric::EPS_OFF;
use crate::ssi::num::Iv;
use crate::transform::Transform;

/// Most sections of one loft.
const MAX_SECTIONS: usize = 256;
/// Sine of the angle between tangents that counts as smooth, and relative
/// mismatch of speeds that needs no reparametrization.
const SMOOTH: f64 = 1e-9;
const SAME_SPEED: f64 = 1e-12;
/// Breaks this close on the unit interval are one.
const SAME_BREAK: f64 = 1e-11;
/// Relative distance within which a face lies on an analytic carrier.
const ON_CARRIER: f64 = 1e-13;

/// One section of a loft.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftSection {
    /// Placement of the profile's `(x, y)` plane; its `z` may point either
    /// way along the loft.
    pub frame: Frame,
    /// The profile.
    pub profile: CurveProfile,
    /// Points of the loops, in profile coordinates and by loop index, where
    /// the correspondence starts. A missing or `None` entry stands for the
    /// start of the loop's segment 0.
    pub starts: Vec<Option<Point2>>,
}

impl LoftSection {
    /// A section that starts where its loops do.
    pub fn new(frame: Frame, profile: CurveProfile) -> LoftSection {
        LoftSection {
            frame,
            profile,
            starts: Vec::new(),
        }
    }
}

/// How a smooth loft leaves an end section.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LoftEnd {
    /// As the sections suggest: the first two spans are one polynomial.
    Free,
    /// At a right angle to the section's plane, with this multiple (positive)
    /// of the loft's mean length as speed; one is a natural choice.
    Normal {
        /// Relative speed.
        strength: f64,
    },
}

/// The surfaces between the sections.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LoftStyle {
    /// Straight lines between corresponding points of consecutive sections.
    Ruled,
    /// Curvature continuous along the loft.
    Smooth {
        /// Start and end.
        ends: [LoftEnd; 2],
    },
    /// Ruled, and the last section joins the first.
    RuledClosed,
    /// Smooth, and the last section joins the first.
    SmoothClosed,
}

impl LoftStyle {
    fn closed(self) -> bool {
        matches!(self, LoftStyle::RuledClosed | LoftStyle::SmoothClosed)
    }
}

/// A placed section with its loops cut into runs.
struct Placed {
    place: Transform,
    /// Its plane with `z` along the loft.
    plane: Frame,
    /// Whether that is against the caller's `z`.
    flipped: bool,
    chains: Vec<Chain>,
}

/// Loft a solid through sections in order. See the module documentation for
/// the correspondence and [`LoftStyle`] for the surfaces.
///
/// Consecutive sections must lie strictly on one side of each other's
/// planes, and the loft must pass every section in one direction.
pub fn loft(sections: &[LoftSection], style: LoftStyle) -> Result<Generated, SkinError> {
    let least = if style.closed() { 3 } else { 2 };
    if sections.len() < least || sections.len() > MAX_SECTIONS {
        return Err(SkinError::SectionCount);
    }
    let placed = place(sections, style.closed())?;
    let mut sheets = Vec::new();
    for loop_index in 0..placed[0].chains.len() {
        let mut chains: Vec<Chain> = (placed.iter())
            .map(|p| p.chains[loop_index].clone())
            .collect();
        correspond(&mut chains);
        sheets.push(Loft {
            placed: &placed,
            chains,
            loop_index,
            style,
            params: Vec::new(),
        });
    }
    let nets = (sheets.iter().map(Loft::nets)).collect::<Result<Vec<_>, _>>()?;
    let params = params(&placed, &nets, style.closed());
    let made = (sheets.iter_mut().zip(&nets))
        .map(|(sheet, nets)| {
            sheet.params.clone_from(&params);
            sheet.sheet(nets)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let caps = (!style.closed()).then(|| [placed[0].plane, placed[placed.len() - 1].plane]);
    assemble(&made, caps, false)
}

/// Which side of a plane all points of the parts are on, certified.
fn side(parts: &[Part], place: &Transform, plane: &Frame) -> Option<bool> {
    // Height of the profile point `(x, y)`: `c + a x + b y`.
    let z = plane.z();
    let direction = |d: Vec3| place.direction(d).dot(z);
    let c = (place.offset() - plane.origin()).dot(z);
    let (a, b) = (
        direction(Vec3::new(1.0, 0.0, 0.0)),
        direction(Vec3::new(0.0, 1.0, 0.0)),
    );
    let mut found = None;
    for part in parts {
        let mut stack = vec![part.range];
        let mut count = 0;
        while let Some((lo, hi)) = stack.pop() {
            count += 1;
            let p = part.arc().place((lo, hi));
            let height = Iv::pt(c) + p[0] * Iv::pt(a) + p[1] * Iv::pt(b);
            if height.mig() > EPS_OFF {
                let ahead = height.lo() > 0.0;
                if found.is_some_and(|f| f != ahead) {
                    return None;
                }
                found = Some(ahead);
                continue;
            }
            let m = 0.5 * (lo + hi);
            if count > 4000 || !(lo < m && m < hi) {
                return None;
            }
            stack.extend([(lo, m), (m, hi)]);
        }
    }
    found
}

fn place(sections: &[LoftSection], closed: bool) -> Result<Vec<Placed>, SkinError> {
    let count = sections.len();
    let profile = |section: usize| move |reason| SkinError::Profile { section, reason };
    let mut places = Vec::with_capacity(count);
    let mut outer = Vec::with_capacity(count);
    for (k, s) in sections.iter().enumerate() {
        places.push(placement(&s.frame).map_err(profile(k))?);
        let l = loops(&s.profile, false).map_err(profile(k))?;
        if l.len() != sections[0].profile.holes.len() + 1 {
            return Err(SkinError::HoleCount { section: k });
        }
        outer.push(l);
    }
    // Whether the loft passes a section along its `z`.
    let mut along: Vec<Option<bool>> = vec![None; count];
    for k in 0..if closed { count } else { count - 1 } {
        let next = (k + 1) % count;
        let meet = SkinError::SectionsMeet {
            first: k,
            second: next,
        };
        let ahead = side(&outer[next][0].parts, &places[next], &sections[k].frame).ok_or(meet)?;
        let behind = side(&outer[k][0].parts, &places[k], &sections[next].frame).ok_or(meet)?;
        for (section, way) in [(k, ahead), (next, !behind)] {
            if along[section].is_some_and(|w| w != way) {
                return Err(SkinError::TurnsBack { section });
            }
            along[section] = Some(way);
        }
    }
    let mut out = Vec::with_capacity(count);
    for (k, ((s, place), mut l)) in sections.iter().zip(places).zip(outer).enumerate() {
        let forward = along[k] == Some(true);
        if !forward {
            l = loops(&s.profile, true).map_err(profile(k))?;
        }
        let z = if forward { s.frame.z() } else { -s.frame.z() };
        let plane = Frame::new(s.frame.origin(), z, s.frame.x())
            .map_err(|_| SkinError::Geometry("section frame"))?;
        let chains = (l.iter().enumerate())
            .map(|(loop_index, l)| {
                let start = s.starts.get(loop_index).copied().flatten();
                Chain::new(l, loop_index, start).ok_or(SkinError::StartOffProfile {
                    section: k,
                    loop_index,
                })
            })
            .collect::<Result<_, _>>()?;
        out.push(Placed {
            place,
            plane,
            flipped: !forward,
            chains,
        });
    }
    Ok(out)
}

/// The curves of one run in all sections, compatible.
struct Net {
    degree: usize,
    knots: Vec<f64>,
    /// `[section][control]`: placed point and weight.
    rows: Vec<Vec<(Point3, f64)>>,
    /// Whether every section has the same weights.
    plain: bool,
}

/// Parameters of the sections: the mean distance of corresponding controls,
/// on `[0, 1]`, and the mean length of the loft before that.
fn params(placed: &[Placed], nets: &[Vec<Net>], closed: bool) -> Vec<f64> {
    let count = placed.len();
    let mut out = vec![0.0];
    for k in 0..if closed { count } else { count - 1 } {
        let (mut sum, mut rows) = (0.0, 0.0);
        for net in nets.iter().flatten() {
            for (p, q) in net.rows[k].iter().zip(&net.rows[(k + 1) % count]) {
                sum += p.0.dist(q.0);
                rows += 1.0;
            }
        }
        out.push(out[k] + sum / rows);
    }
    out
}

struct Loft<'a> {
    placed: &'a [Placed],
    chains: Vec<Chain>,
    loop_index: usize,
    style: LoftStyle,
    params: Vec<f64>,
}

impl Loft<'_> {
    fn refused(&self, run: usize) -> impl Fn(FreeformError) -> SkinError + use<> {
        let (loop_index, segment) = (self.loop_index, self.chains[0].runs[run].segment);
        move |reason| SkinError::Side {
            loop_index,
            segment,
            reason,
        }
    }

    /// End slopes `[section][run]` of the reparametrizations that give
    /// tangent neighbours one ratio of speeds in all sections.
    fn speeds(&self, forms: &[Vec<Piecewise>]) -> Vec<Vec<[f64; 2]>> {
        let runs = self.chains[0].runs.len();
        let mut slopes = vec![vec![[1.0; 2]; runs]; forms.len()];
        for run in 0..runs {
            let before = (run + runs - 1) % runs;
            // Speeds on both sides of the corner where all are smooth.
            let pairs: Option<Vec<[f64; 2]>> = (forms.iter())
                .map(|f| {
                    let (a, b): (Vec2, Vec2) =
                        (end_slope(&f[before], true), end_slope(&f[run], false));
                    let (p, q) = (a.norm(), b.norm());
                    let turn = (a.x * b.y - a.y * b.x).abs();
                    (turn <= SMOOTH * p * q && a.dot(b) > 0.0).then_some([p, q])
                })
                .collect();
            let Some(pairs) = pairs else { continue };
            let ratio = pairs[0][0] / pairs[0][1];
            if (pairs.iter()).all(|[p, q]| (p / q / ratio - 1.0).abs() <= SAME_SPEED) {
                continue;
            }
            for (slopes, [p, q]) in slopes.iter_mut().zip(pairs) {
                // Both sides get the harmonic mean of the speeds.
                slopes[before][1] = 2.0 * q / (p + q);
                slopes[run][0] = 2.0 * p / (p + q);
            }
        }
        slopes
    }

    fn nets(&self) -> Result<Vec<Net>, SkinError> {
        let runs = self.chains[0].runs.len();
        let mut forms: Vec<Vec<Piecewise>> = Vec::with_capacity(self.chains.len());
        for chain in &self.chains {
            let one = (chain.runs.iter().enumerate())
                .map(|(k, run)| run.pieces().map_err(self.refused(k)))
                .collect::<Result<_, _>>()?;
            forms.push(one);
        }
        let slopes = self.speeds(&forms);
        for run in 0..runs {
            // One rule for all sections of a run keeps their breaks alike.
            if slopes.iter().all(|s| s[run] == [1.0; 2]) {
                continue;
            }
            for (form, slopes) in forms.iter_mut().zip(&slopes) {
                let g = Quadratic::reparametrization(slopes[run])
                    .map_err(|_| SkinError::Geometry("speeds at a corner"))?;
                form[run] = form[run].after(&g);
            }
        }
        (0..runs)
            .map(|run| {
                let curves = forms.iter().map(|f| f[run].clone()).collect();
                self.net(run, curves).map_err(self.refused(run))
            })
            .collect()
    }

    fn net(&self, run: usize, mut curves: Vec<Piecewise>) -> Result<Net, FreeformError> {
        const FAILED: FreeformError = FreeformError::Invalid("lofted section");
        Piecewise::compatible(&mut curves, SAME_BREAK);
        let weights =
            |c: &Piecewise| -> Vec<f64> { c.pieces().iter().flatten().map(|r| r[3]).collect() };
        let same = |curves: &[Piecewise]| {
            let first = weights(&curves[0]);
            curves[1..].iter().all(|c| {
                (weights(c).iter().zip(&first)).all(|(a, b)| (a - b).abs() <= 1e-13 * b.abs())
            })
        };
        let plain = same(&curves);
        if !plain {
            for c in &mut curves {
                let n = c.degree();
                let (first, last) = (&c.pieces()[0], &c.pieces()[c.pieces().len() - 1]);
                let breaks = c.breaks();
                let widths = [breaks[1], 1.0 - breaks[breaks.len() - 2]];
                let ends = [first[0][3], last[n][3]];
                let rates = [
                    (first[1][3] - ends[0]) * n as f64 / widths[0],
                    (ends[1] - last[n - 1][3]) * n as f64 / widths[1],
                ];
                let factor = Quadratic::positive(
                    ends.map(|w| 1.0 / w),
                    [0, 1].map(|k| -rates[k] / (ends[k] * ends[k])),
                )
                .map_err(|_| FAILED)?;
                *c = c.times(&factor);
            }
            Piecewise::compatible(&mut curves, SAME_BREAK);
        }
        let degree = curves[0].degree();
        if degree > crate::freeform::bern::MAX_DEGREE {
            return Err(FreeformError::NotSupported(
                "a tangent joint of segments of that degree",
            ));
        }
        let mut knots = Vec::new();
        let mut rows = Vec::with_capacity(curves.len());
        for (k, c) in curves.iter().enumerate() {
            let (kv, controls) = c.spline(c.orders()).map_err(|_| FAILED)?;
            knots = kv;
            let place = &self.placed[k].place;
            let mut row: Vec<(Point3, f64)> = (controls.iter())
                .map(|r| {
                    let (p, w) = project(r);
                    (place.point(p), w)
                })
                .collect();
            // Neighbours and edges share the corners bit for bit.
            let ends = self.chains[k].runs[run].ends;
            let last = row.len() - 1;
            row[0].0 = place.point(lift(ends[0]));
            row[last].0 = place.point(lift(ends[1]));
            if !plain {
                (row[0].1, row[last].1) = (1.0, 1.0);
            }
            rows.push(row);
        }
        let positive = rows.iter().flatten().all(|r| r.1 > 0.0);
        if !positive {
            return Err(FreeformError::NotSupported("weights of lofted sections"));
        }
        Ok(Net {
            degree,
            knots,
            rows,
            plain,
        })
    }

    /// The joining along the loft: sections of each piece and the map from
    /// their rows to controls.
    fn joints(&self) -> Result<Vec<(Vec<usize>, Interpolation)>, SkinError> {
        const FAILED: SkinError = SkinError::Geometry("sections at one place");
        let count = self.placed.len();
        let whole = self.params[self.params.len() - 1];
        let apart = whole > 0.0;
        if !apart {
            return Err(FAILED);
        }
        let params: Vec<f64> = self.params.iter().map(|p| p / whole).collect();
        let all = || (0..count).collect::<Vec<_>>();
        Ok(match self.style {
            LoftStyle::Ruled | LoftStyle::RuledClosed => {
                let line = Interpolation::open(&[0.0, 1.0], [false; 2]).map_err(|_| FAILED)?;
                (0..params.len() - 1)
                    .map(|k| (vec![k, (k + 1) % count], line.clone()))
                    .collect()
            }
            LoftStyle::Smooth { ends } => {
                let set = ends.map(|e| e != LoftEnd::Free);
                let map = Interpolation::open(&params, set).map_err(|_| FAILED)?;
                vec![(all(), map)]
            }
            LoftStyle::SmoothClosed => {
                let map = Interpolation::closed(&params).map_err(|_| FAILED)?;
                vec![(all(), map)]
            }
        })
    }

    /// Prescribed slopes at the ends, along the loft on `[0, 1]`.
    fn slopes(&self) -> Result<Vec<Vec3>, SkinError> {
        let LoftStyle::Smooth { ends } = self.style else {
            return Ok(Vec::new());
        };
        let whole = self.params[self.params.len() - 1];
        let mut out = Vec::new();
        for (end, section) in ends.iter().zip([0, self.placed.len() - 1]) {
            if let LoftEnd::Normal { strength } = end {
                if !(strength.is_finite() && *strength > 0.0) {
                    return Err(SkinError::InvalidDimension("end strength of a loft"));
                }
                out.push(self.placed[section].plane.z() * (whole * strength));
            }
        }
        Ok(out)
    }

    fn sheet(&self, nets: &[Net]) -> Result<Sheet, SkinError> {
        let joints = self.joints()?;
        let slopes = self.slopes()?;
        let ruled = matches!(self.style, LoftStyle::Ruled | LoftStyle::RuledClosed);
        let mut sheet = Sheet::default();
        for (run, net) in nets.iter().enumerate() {
            let along = (joints.iter())
                .map(|(sections, map)| {
                    let surface = self.surface(net, sections, map, &slopes);
                    let carrier = match (ruled, &sections[..]) {
                        (true, &[a, b]) => self.carrier(run, a, b),
                        _ => None,
                    };
                    Ok(Side {
                        net: Shared::new(surface.map_err(self.refused(run))?),
                        carrier,
                        sources: (sections.iter())
                            .map(|&section| FaceSource::Skin {
                                section,
                                loop_index: self.loop_index,
                                segment: self.chains[section].runs[run].segment,
                            })
                            .collect(),
                    })
                })
                .collect::<Result<_, SkinError>>()?;
            sheet.sides.push(along);
        }
        // Stations: every section of a ruled loft, the ends of a smooth one.
        let count = self.placed.len();
        let stations: Vec<usize> = match self.style {
            LoftStyle::Ruled | LoftStyle::RuledClosed => (0..count).collect(),
            LoftStyle::Smooth { .. } => vec![0, count - 1],
            LoftStyle::SmoothClosed => Vec::new(),
        };
        for corner in 0..self.chains[0].corners.len() {
            let point = |k: usize| {
                let p = self.chains[k].corners[corner].point;
                self.placed[k].place.point(lift(p))
            };
            sheet
                .points
                .push(stations.iter().map(|&k| point(k)).collect());
            let along = (joints.iter())
                .map(|(sections, map)| {
                    let points: Vec<Point3> = sections.iter().map(|&k| point(k)).collect();
                    let sources = self.rail_sources(sections, corner);
                    self.rail(&points, map, &slopes, ruled, sources)
                        .map_err(self.refused(corner))
                })
                .collect::<Result<_, _>>()?;
            sheet.rails.push(along);
        }
        for (j, &k) in stations.iter().enumerate() {
            let last = j + 1 == stations.len();
            let rims = (self.chains[k].runs.iter().enumerate())
                .map(|(index, run)| {
                    let (loop_index, segment) = (self.loop_index, run.segment);
                    let source = if self.style.closed() || (j > 0 && !last) {
                        EdgeSource::Junction {
                            loop_index,
                            segment,
                            piece: k,
                        }
                    } else if j == 0 {
                        EdgeSource::Start {
                            loop_index,
                            segment,
                        }
                    } else {
                        EdgeSource::End {
                            loop_index,
                            segment,
                        }
                    };
                    run.rim(&self.placed[k].place, vec![source])
                        .map_err(self.refused(index))
                })
                .collect::<Result<_, _>>()?;
            sheet.rims.push(rims);
        }
        Ok(sheet)
    }

    /// The corners a rail between `sections` comes from. The division of the
    /// loops is common to the whole loft, so between two sections there are
    /// rails neither has a corner at: those are named by the sections that do.
    fn rail_sources(&self, sections: &[usize], corner: usize) -> Vec<EdgeSource> {
        let at = |section: usize| {
            let c = self.chains[section].corners[corner];
            (c.vertex.is_some() || c.start).then_some(EdgeSource::Rail {
                section,
                loop_index: self.loop_index,
                vertex: c.vertex,
            })
        };
        let own: Vec<EdgeSource> = sections.iter().filter_map(|&s| at(s)).collect();
        if own.is_empty() {
            (0..self.chains.len()).filter_map(at).collect()
        } else {
            own
        }
    }

    fn rail(
        &self,
        points: &[Point3],
        map: &Interpolation,
        slopes: &[Vec3],
        ruled: bool,
        sources: Vec<EdgeSource>,
    ) -> Result<Rail, FreeformError> {
        const FAILED: FreeformError = FreeformError::Invalid("lofted edge");
        if let (true, &[a, b]) = (ruled, points) {
            let line = Line::new(a, b - a).map_err(|_| FAILED)?;
            return Ok(Rail {
                track: Track::Analytic(Box::new(BrepCurve::Line(line))),
                range: (0.0, (b - a).norm()),
                sources,
            });
        }
        let points: Vec<(Point3, f64)> = points.iter().map(|&p| (p, 1.0)).collect();
        let rows: Vec<Row> = (controls(points.iter().copied(), map, slopes, true).into_iter())
            .map(|(p, _)| [p.x, p.y, p.z, 1.0])
            .collect();
        let curve = curve_of(map.degree(), map.knots().to_vec(), &rows).map_err(|_| FAILED)?;
        let curve = SplineCurve::new(curve)?;
        Ok(Rail {
            range: curve.domain(),
            track: Track::Spline(Shared::new(curve)),
            sources,
        })
    }

    fn surface(
        &self,
        net: &Net,
        sections: &[usize],
        map: &Interpolation,
        slopes: &[Vec3],
    ) -> Result<SplineSurface, FreeformError> {
        let count = net.rows[0].len();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..count {
            // The edges carry no weights of their own.
            let plain = net.plain || i == 0 || i + 1 == count;
            let rows = sections.iter().map(|&k| net.rows[k][i]);
            for (p, w) in controls(rows, map, slopes, plain) {
                points.push(p);
                weights.push(w);
            }
        }
        let positive = weights.iter().all(|w| *w > 0.0);
        if !positive {
            return Err(FreeformError::NotSupported("weights of lofted sections"));
        }
        let polynomial = weights.iter().all(|w| *w == 1.0);
        NurbsSurface::new(
            net.degree,
            map.degree(),
            net.knots.clone(),
            map.knots().to_vec(),
            points,
            (!polynomial).then_some(weights),
        )
        .map_err(|_| FreeformError::Invalid("lofted surface"))
        .and_then(SplineSurface::new)
    }

    /// The plane, cylinder or cone a ruled face lies on, if it does.
    fn carrier(&self, run: usize, a: usize, b: usize) -> Option<(BrepSurface, Sense)> {
        let [p, q] = [a, b].map(|k| &self.chains[k].runs[run]);
        let [s, t] = [a, b].map(|k| &self.placed[k]);
        let at = |k: &Placed, p: Point2| k.place.point(lift(p));
        let ends = [
            at(s, p.ends[0]),
            at(s, p.ends[1]),
            at(t, q.ends[0]),
            at(t, q.ends[1]),
        ];
        let size = (ends.iter()).fold(0.0_f64, |m, e| m.max(e.dist(ends[0])));
        let far = (ends.iter().flat_map(|e| e.to_array())).fold(0.0_f64, |m, x| m.max(x.abs()));
        let near = ON_CARRIER * size + 8.0 * f64::EPSILON * far;
        match (&p.part.shape, &q.part.shape) {
            (Shape::Line(_), Shape::Line(_)) => {
                // Outward is the segment's direction across the loft's.
                let along = (ends[1] - ends[0]) + (ends[3] - ends[2]);
                let up = (ends[2] - ends[0]) + (ends[3] - ends[1]);
                let centre = (ends.iter()).fold(Vec3::new(0.0, 0.0, 0.0), |s, e| s + *e) * 0.25;
                let frame = Frame::new(centre, along.cross(up), along).ok()?;
                (ends
                    .iter()
                    .all(|e| (*e - centre).dot(frame.z()).abs() <= near))
                .then_some((BrepSurface::Plane(Plane::new(frame)), Sense::Forward))
            }
            (Shape::Circle(c), Shape::Circle(d)) => {
                let (o, e) = (
                    s.place.point(c.frame().origin()),
                    t.place.point(d.frame().origin()),
                );
                let (r, l) = (c.radius(), d.radius());
                let axis = (e - o).normalized()?;
                // As seen from ahead.
                let ccw = |run: &Run, place: &Placed| run.part.forward != place.flipped;
                // Coaxial, and the rulings meet the axis.
                let level = |z: Vec3| z.cross(axis).norm() * r.max(l) <= near;
                let radial = |i: usize| (ends[i] - o) * l;
                let fits = level(s.plane.z())
                    && level(t.plane.z())
                    && (0..2).all(|i| {
                        ((ends[i + 2] - e) * r - radial(i)).norm() <= 4.0 * near * r.max(l)
                    })
                    && ccw(p, s) == ccw(q, t);
                if !fits {
                    return None;
                }
                let sense = if ccw(p, s) {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let rise = (e - o).norm();
                let surface = if (r - l).abs() <= near {
                    let frame = Frame::new(o, axis, ends[0] - o).ok()?;
                    BrepSurface::Cylinder(Cylinder::new(frame, r).ok()?)
                } else {
                    let widens = if l > r { axis } else { -axis };
                    let frame = Frame::new(o, widens, ends[0] - o).ok()?;
                    let half = kcore::math::atan2((l - r).abs(), rise);
                    BrepSurface::Cone(Cone::new(frame, r, half).ok()?)
                };
                Some((surface, sense))
            }
            _ => None,
        }
    }
}

/// Controls along the loft for one row of data. Without weights the points
/// are joined as they are and the common weight is kept.
fn controls(
    rows: impl Iterator<Item = (Point3, f64)>,
    map: &Interpolation,
    slopes: &[Vec3],
    plain: bool,
) -> Vec<(Point3, f64)> {
    let rows: Vec<(Point3, f64)> = rows.collect();
    let weight = rows[0].1;
    let mut data: Vec<Row> = (rows.iter())
        .map(|&(p, w)| {
            let w = if plain { 1.0 } else { w };
            [p.x * w, p.y * w, p.z * w, w]
        })
        .collect();
    data.extend(slopes.iter().map(|d| [d.x, d.y, d.z, 0.0]));
    (map.controls(&data).iter())
        .map(|r| {
            if plain {
                (Point3::new(r[0], r[1], r[2]), weight)
            } else {
                project(r)
            }
        })
        .collect()
}
