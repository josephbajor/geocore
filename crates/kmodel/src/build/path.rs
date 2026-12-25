//! Profiles carried along a path of lines, arcs and splines in space.
//!
//! The profile's plane stays normal to the path and is held against turning
//! about it by a [`FrameRule`]. Where the frame moves by a translation or
//! turns about one axis the swept faces are exact: planes, cylinders, cones,
//! spheres, tori, and splines of the profile's own kind. Elsewhere the
//! motion is a spline with a certified distance from the ideal one (see
//! [`crate::freeform::sweep_motion`]); the solid returned is bounded by the
//! fitted surfaces exactly, and [`Swept::deviation`] bounds how far they are
//! from the ideal sweep.

use core::f64::consts::{PI, TAU};
use std::sync::Arc as Shared;

use kcore::math::atan2;
use kgeom::curve::Line;
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point2, Point3, Vec3};

use super::carry::{self, placement};
use super::curved::{CurveProfile, Loop, loops};
use super::runs::Chain;
use super::skin::{Rail, Rim, Sheet, Side, Track, assemble, outline, support};
use super::{EdgeSource, FaceSource, Generated, SkinError};
use crate::brep::BrepCurve;
use crate::freeform::arc::Arc;
use crate::freeform::sweep_motion::{
    Follow, Motion, MotionError, Section, Station, Turning, fixed_angle,
};
use crate::freeform::{FreeformError, SplineCurve};
use crate::numeric::EPS_OFF;
use crate::ssi::num::Iv;
use crate::transform::Transform;

/// Distance, and angle in radians, up to which path pieces join.
const JOINT: f64 = 1e-9;

/// Smallest angle between a fixed direction and the path.
const PARALLEL: f64 = 1e-3;

/// Angle to a direction below which a turn about it is taken as exact.
const ALIGNED: f64 = 1e-14;

/// A piece of a path in model coordinates. It starts where the previous one
/// ends, the first at the origin of the profile's frame.
#[derive(Debug, Clone, PartialEq)]
pub enum PathCurve {
    /// A straight segment.
    Line {
        /// End point.
        to: Point3,
    },
    /// A circular arc, right-handed about an axis.
    Arc {
        /// Centre, in the plane of the arc.
        center: Point3,
        /// Axis; its length has no meaning.
        axis: Vec3,
        /// Angle in `(0, 2π]`.
        angle: f64,
    },
    /// A spline, in the direction of its parameter, without corners. It
    /// carries its own start point.
    Spline(NurbsCurve),
}

/// How the profile's plane is held against turning about the path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FrameRule {
    /// It does not turn about the path's tangent at any instant: the
    /// rotation-minimizing frame.
    Minimal,
    /// The part of a direction normal to the path keeps its place in the
    /// profile: a bank angle fixed at the start. The path may not run along
    /// the direction.
    Fixed {
        /// The direction; its length has no meaning.
        up: Vec3,
    },
}

/// A solid with the distance its boundary keeps from the ideal sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct Swept {
    /// The solid and the sources of its faces and edges.
    pub solid: Generated,
    /// Certified bound of the distance between corresponding points of the
    /// solid's boundary and of the ideal one, rounding included.
    pub deviation: f64,
}

/// One face-to-face stretch of the motion.
pub(super) struct Stretch {
    pub(super) motion: Motion,
    pub(super) exact: Option<Exact>,
    /// Path piece, and the part of it when it is divided.
    pub(super) piece: usize,
    pub(super) part: Option<usize>,
}

/// A stretch with analytic carriers.
#[derive(Clone, Copy)]
pub(super) enum Exact {
    Along {
        shift: Vec3,
    },
    About {
        origin: Point3,
        axis: Vec3,
        angle: f64,
    },
}

/// The placement of profile coordinates at a station.
pub(super) fn plane(s: &Station) -> Result<(Frame, Transform), SkinError> {
    const FAILED: SkinError = SkinError::Geometry("frame of a swept section");
    let frame = Frame::new(s.o, s.u.cross(s.v), s.u).map_err(|_| FAILED)?;
    let place = placement(&frame).map_err(|_| FAILED)?;
    Ok((frame, place))
}

/// Largest distance of the profile from its axes.
pub(super) fn extent(loops: &[Loop]) -> [f64; 2] {
    let mut out = [0.0_f64; 2];
    for part in loops.iter().flat_map(|l| &l.parts) {
        let p = part.arc().place(part.range);
        for k in 0..2 {
            out[k] = out[k].max(p[k].mag());
        }
    }
    out
}

/// The faces over the loops along consecutive stretches, and the caps.
/// `forward` tells whether the motion goes along `u × v`.
pub(super) fn skin(
    loops: &[Loop],
    stretches: &[Stretch],
    closed: bool,
    forward: bool,
    proved: bool,
) -> Result<Generated, SkinError> {
    let seamless = closed && stretches.len() == 1;
    let mut stations: Vec<Station> = stretches.iter().map(|s| s.motion.ends()[0]).collect();
    if !closed {
        stations.extend(stretches.last().map(|s| s.motion.ends()[1]));
    }
    let planes = (stations.iter().map(plane)).collect::<Result<Vec<_>, _>>()?;
    let mut sheets = Vec::with_capacity(loops.len());
    for (loop_index, l) in loops.iter().enumerate() {
        const START: SkinError = SkinError::Geometry("start of a loop");
        let chain = Chain::new(l, loop_index, None).ok_or(START)?;
        let mut sheet = Sheet::default();
        for (index, run) in chain.runs.iter().enumerate() {
            let segment = run.segment;
            let refused = |reason| SkinError::Side {
                loop_index,
                segment,
                reason,
            };
            let section = section(run).map_err(refused)?;
            let along = (stretches.iter().enumerate())
                .map(|(k, stretch)| {
                    let net = stretch.motion.surface(&section).map_err(refused)?;
                    let (frame, place) = &planes[k];
                    let part = &l.parts[index];
                    let carrier = match stretch.exact {
                        None => None,
                        Some(Exact::Along { shift }) => carry::extruded(place, part, shift),
                        Some(Exact::About { origin, axis, .. }) => {
                            carry::turned(frame, part, origin, axis)
                        }
                    };
                    let piece = stretch.piece;
                    let source = match stretch.part {
                        None => FaceSource::Side {
                            loop_index,
                            segment,
                            piece,
                        },
                        Some(part) => FaceSource::SidePart {
                            loop_index,
                            segment,
                            piece,
                            part,
                        },
                    };
                    Ok(Side {
                        net: Shared::new(net),
                        carrier,
                        sources: vec![source],
                    })
                })
                .collect::<Result<_, SkinError>>()?;
            sheet.sides.push(along);
        }
        for corner in &chain.corners {
            let p = corner.point;
            sheet
                .points
                .push(stations.iter().map(|s| s.at(p)).collect());
            let vertex = corner.vertex.unwrap_or(0);
            let along = (stretches.iter())
                .map(|stretch| rail(stretch, p, loop_index, vertex))
                .collect::<Result<_, _>>()?;
            sheet.rails.push(along);
        }
        let rims = if seamless { 0 } else { stations.len() };
        for (j, (_, place)) in planes.iter().enumerate().take(rims) {
            let around = (chain.runs.iter())
                .map(|run| {
                    let segment = run.segment;
                    let source = match stretches.get(j) {
                        Some(_) if j == 0 && !closed => EdgeSource::Start {
                            loop_index,
                            segment,
                        },
                        None => EdgeSource::End {
                            loop_index,
                            segment,
                        },
                        Some(Stretch {
                            piece,
                            part: None | Some(0),
                            ..
                        }) => EdgeSource::Junction {
                            loop_index,
                            segment,
                            piece: *piece,
                        },
                        Some(Stretch {
                            piece,
                            part: Some(part),
                            ..
                        }) => EdgeSource::JunctionPart {
                            loop_index,
                            segment,
                            piece: *piece,
                            part: *part,
                        },
                    };
                    run.rim(place, vec![source])
                        .map_err(|reason| SkinError::Side {
                            loop_index,
                            segment,
                            reason,
                        })
                })
                .collect::<Result<Vec<Rim>, _>>()?;
            sheet.rims.push(around);
        }
        sheets.push(sheet);
    }
    let caps = if closed {
        None
    } else {
        let ahead = |(f, _): &(Frame, Transform)| {
            let z = if forward { f.z() } else { -f.z() };
            Frame::new(f.origin(), z, f.x()).map_err(|_| SkinError::Geometry("cap of a sweep"))
        };
        Some([ahead(&planes[0])?, ahead(&planes[planes.len() - 1])?])
    };
    assemble(&sheets, caps, proved)
}

fn section(run: &super::runs::Run) -> Result<Section, FreeformError> {
    let curve = run
        .pieces()?
        .curve()
        .map_err(|_| FreeformError::Invalid("swept section"))?;
    let mut points: Vec<Point2> = (curve.points().iter())
        .map(|p| Point2::new(p.x, p.y))
        .collect();
    // Neighbours and edges share the corners bit for bit.
    let last = points.len() - 1;
    [points[0], points[last]] = run.ends;
    let mut weights = curve.weights().map(<[f64]>::to_vec);
    if let Some(w) = weights.as_mut().filter(|_| run.closed()) {
        w[last] = w[0];
    }
    Ok(Section {
        degree: curve.degree(),
        knots: curve.knots().as_slice().to_vec(),
        points,
        weights,
    })
}

fn rail(stretch: &Stretch, p: Point2, loop_index: usize, vertex: usize) -> Result<Rail, SkinError> {
    const FAILED: SkinError = SkinError::Geometry("edge along a sweep");
    let piece = stretch.piece;
    let source = match stretch.part {
        None => EdgeSource::Lateral {
            loop_index,
            vertex,
            piece,
        },
        Some(part) => EdgeSource::LateralPart {
            loop_index,
            vertex,
            piece,
            part,
        },
    };
    let from = stretch.motion.ends()[0].at(p);
    let (track, range) = match stretch.exact {
        Some(Exact::Along { shift }) => {
            let line = Line::new(from, shift).map_err(|_| FAILED)?;
            (
                Track::Analytic(Box::new(BrepCurve::Line(line))),
                (0.0, shift.norm()),
            )
        }
        Some(Exact::About {
            origin,
            axis,
            angle,
        }) => {
            let circle = carry::circle_from(from, origin, axis).ok_or(FAILED)?;
            (Track::Analytic(Box::new(circle)), (0.0, angle))
        }
        None => {
            let curve = stretch.motion.rail(p).map_err(|_| FAILED)?;
            let range = curve.domain();
            (Track::Spline(Shared::new(curve)), range)
        }
    };
    Ok(Rail {
        track,
        range,
        sources: vec![source],
    })
}

/// Sweep a profile along a path.
///
/// `frame` places the profile: its origin is the start of the path and its
/// `z` the direction there. Consecutive pieces continue each other in
/// position and direction. A path that returns to its start, in the same
/// direction and with the same frame, gives a ring without caps.
///
/// `tolerance` is the deviation aimed at where the motion is fitted, between
/// `1e-12` and `1e-3`; [`Swept::deviation`] is what was certified.
///
/// Refused, always by a certified reason or as undecided: a profile that
/// reaches the centre of curvature ([`SkinError::Folds`]), a path along the
/// fixed direction, a sweep that meets itself.
pub fn sweep_curves(
    frame: &Frame,
    profile: &CurveProfile,
    path: &[PathCurve],
    rule: FrameRule,
    tolerance: f64,
) -> Result<Swept, SkinError> {
    if !(1e-12..=1e-3).contains(&tolerance) {
        return Err(SkinError::InvalidDimension("tolerance of a sweep"));
    }
    let refused = |reason| SkinError::Profile { section: 0, reason };
    placement(frame).map_err(refused)?;
    let loops = loops(profile, false).map_err(refused)?;
    if path.is_empty() {
        return Err(SkinError::EmptyPath);
    }
    let start = Station {
        o: frame.origin(),
        u: frame.x(),
        v: frame.y(),
    };
    let turning = match rule {
        FrameRule::Minimal => Turning::Minimal,
        FrameRule::Fixed { up } => {
            let direction = (up.normalized()).ok_or(SkinError::InvalidDimension("up direction"))?;
            if direction.cross(frame.z()).norm() < PARALLEL {
                return Err(SkinError::PathAlongDirection { piece: 0 });
            }
            let angle = fixed_angle(direction, frame.z(), frame.x())
                .ok_or(SkinError::PathAlongDirection { piece: 0 })?;
            Turning::Fixed { direction, angle }
        }
    };
    let extent = extent(&loops);
    let outline = outline(loops[0].parts.iter());
    let walk = Walk {
        loops: &loops,
        outline,
        extent,
        turning,
        tolerance,
        home: start.o,
    };
    let mut stretches = Vec::new();
    let mut now = start;
    // What the frames at the joints are off, carried on.
    let mut bent = 0.0;
    for (piece, curve) in path.iter().enumerate() {
        let from = stretches.len();
        bent += walk.piece(piece, curve, now, 1, &mut stretches)?;
        now = (stretches.last().map(|s: &Stretch| s.motion.ends()[1])).unwrap_or(now);
        number(&mut stretches[from..]);
    }
    let returns = (now.o - start.o).norm() <= JOINT;
    if returns {
        let off = (now.u - start.u).norm().max((now.v - start.v).norm());
        if off > JOINT {
            return Err(SkinError::ClosureMismatch);
        }
        if stretches.len() == 1 && !walk.seamless(&stretches[0]) {
            // Two parts, whose joints need no smooth parametrization.
            stretches.clear();
            walk.piece(0, &path[0], start, 2, &mut stretches)?;
            number(&mut stretches);
        }
        if let Some(last) = stretches.last_mut() {
            last.motion.end_at(start);
        }
    }
    let deviation = (stretches.iter())
        .map(|s| s.motion.deviation(extent))
        .fold(0.0, f64::max)
        + bent * (extent[0] + extent[1]);
    let solid = skin(&loops, &stretches, returns, true, false)?;
    Ok(Swept { solid, deviation })
}

/// Number the stretches of one path piece when it has several.
pub(super) fn number(stretches: &mut [Stretch]) {
    if stretches.len() > 1 {
        for (k, s) in stretches.iter_mut().enumerate() {
            s.part = Some(k);
        }
    }
}

struct Walk<'a> {
    loops: &'a [Loop],
    outline: Vec<[Iv; 2]>,
    extent: [f64; 2],
    turning: Turning,
    tolerance: f64,
    /// Fitting is done about this point, so that it has the same digits
    /// wherever the model is.
    home: Point3,
}

impl Walk<'_> {
    /// Whether every surface over a closed stretch closes smoothly.
    fn seamless(&self, stretch: &Stretch) -> bool {
        if stretch.exact.is_some() {
            return true;
        }
        let mut motion = stretch.motion.clone();
        let [start, _] = motion.ends();
        motion.end_at(start);
        (self.loops.iter().enumerate()).all(|(k, l)| {
            Chain::new(l, k, None).is_some_and(|chain| {
                let faces = chain.runs.iter().all(|run| {
                    (section(run).and_then(|s| motion.surface(&s)))
                        .is_ok_and(|net| net.period(1).is_some())
                });
                faces
                    && (chain.corners.iter())
                        .all(|c| motion.rail(c.point).is_ok_and(|r| r.period().is_some()))
            })
        })
    }

    /// Follow one piece from a station, in at least `parts` parts when it is
    /// fitted; the angle by which it leaves the station's normal.
    fn piece(
        &self,
        piece: usize,
        curve: &PathCurve,
        now: Station,
        parts: usize,
        out: &mut Vec<Stretch>,
    ) -> Result<f64, SkinError> {
        let bad = SkinError::PathPiece { piece };
        let ahead = now.u.cross(now.v);
        let corner = |t: Vec3| {
            let turn = (t - ahead).norm();
            if turn <= JOINT {
                Ok(turn)
            } else {
                Err(SkinError::PathCorner { piece })
            }
        };
        let mut push = |motion: Motion, exact: Option<Exact>| {
            out.push(Stretch {
                motion,
                exact,
                piece,
                part: None,
            });
        };
        match curve {
            PathCurve::Line { to } => {
                let shift = *to - now.o;
                let length = shift.norm();
                if !(length.is_finite() && length > EPS_OFF) {
                    return Err(bad);
                }
                let turn = corner(shift * (1.0 / length))?;
                push(Motion::along(now, shift), Some(Exact::Along { shift }));
                Ok(turn)
            }
            PathCurve::Arc {
                center,
                axis,
                angle,
            } => {
                let axis = axis.normalized().ok_or(bad)?;
                let out_of = now.o - *center;
                let radius = out_of.norm();
                let finite = radius.is_finite() && *angle > 0.0 && *angle <= TAU + 1e-12;
                if !(finite && radius > EPS_OFF && radius * angle > EPS_OFF) {
                    return Err(bad);
                }
                let angle = angle.min(TAU);
                let toward = out_of * (1.0 / radius);
                if toward.dot(axis).abs() > JOINT {
                    return Err(SkinError::PathCorner { piece });
                }
                let turn = corner(axis.cross(toward))?;
                if self.turns_rigidly(axis, axis.cross(toward), angle, piece)? {
                    self.reach(&now, -toward, radius, piece)?;
                    let motion = Motion::about(now, *center, axis, angle)
                        .map_err(|reason| SkinError::PathCurve { piece, reason })?;
                    let exact = Exact::About {
                        origin: *center,
                        axis,
                        angle,
                    };
                    push(motion, Some(exact));
                } else {
                    let arc = Arc::Conic {
                        o: *center - self.home,
                        x: out_of,
                        y: axis.cross(out_of),
                    };
                    self.follow(&arc, (0.0, angle), now, parts, piece)?
                        .into_iter()
                        .for_each(|m| push(m, None));
                }
                Ok(turn)
            }
            PathCurve::Spline(nurbs) => {
                let curve = SplineCurve::new(nurbs.clone())
                    .map_err(|reason| SkinError::PathCurve { piece, reason })?;
                let range = curve.domain();
                let d = curve.eval_derivs(range.0, 1);
                if (curve.eval(range.0) - now.o).norm() > JOINT {
                    return Err(SkinError::PathGap { piece });
                }
                let turn = corner(d.d[1].normalized().ok_or(bad)?)?;
                let near = curve
                    .image(|p| p - self.home, false)
                    .map_err(|reason| SkinError::PathCurve { piece, reason })?;
                let arc = Arc::Spline(Shared::new(near));
                self.follow(&arc, range, now, parts, piece)?
                    .into_iter()
                    .for_each(|m| push(m, None));
                Ok(turn)
            }
        }
    }

    /// Whether the frame turns about the axis of an arc like a rigid body:
    /// the minimal frame does, and a fixed direction along the axis or in
    /// the plane of the arc makes it.
    fn turns_rigidly(
        &self,
        axis: Vec3,
        tangent: Vec3,
        angle: f64,
        piece: usize,
    ) -> Result<bool, SkinError> {
        let Turning::Fixed { direction, .. } = self.turning else {
            return Ok(true);
        };
        if direction.cross(axis).norm() <= ALIGNED {
            return Ok(true);
        }
        if direction.dot(axis).abs() > ALIGNED {
            return Ok(false);
        }
        // Angle of the tangent from the direction, which may not reach a
        // multiple of a half turn.
        let from = atan2(direction.cross(tangent).dot(axis), direction.dot(tangent));
        let next = ((from + PARALLEL) / PI).floor() + 1.0;
        if from + angle > next * PI - PARALLEL
            || (from - ((from / PI).round() * PI)).abs() < PARALLEL
        {
            return Err(SkinError::PathAlongDirection { piece });
        }
        Ok(true)
    }

    /// The profile stays on its side of the axis of an arc.
    fn reach(
        &self,
        now: &Station,
        inward: Vec3,
        radius: f64,
        piece: usize,
    ) -> Result<(), SkinError> {
        let d = Point2::new(now.u.dot(inward), now.v.dot(inward));
        let reach = support(self.loops[0].parts.iter(), d);
        if reach.lo() > radius {
            Err(SkinError::Folds { piece })
        } else if reach.hi() < radius - EPS_OFF {
            Ok(())
        } else {
            Err(SkinError::FoldUndecided { piece })
        }
    }

    fn follow(
        &self,
        arc: &Arc,
        range: (f64, f64),
        now: Station,
        parts: usize,
        piece: usize,
    ) -> Result<Vec<Motion>, SkinError> {
        let mut out: Vec<Motion> = Vec::new();
        let at = |k: usize| range.0 + (range.1 - range.0) * k as f64 / parts as f64;
        for k in 0..parts {
            let from = out.last().map_or(now, |m| m.ends()[1]);
            let near = Station {
                o: from.o - self.home,
                ..from
            };
            let follow = Follow {
                arc,
                range: (at(k), if k + 1 == parts { range.1 } else { at(k + 1) }),
                turning: self.turning,
                outline: &self.outline,
                extent: self.extent,
                tolerance: self.tolerance,
            };
            let found = follow.fit(near).map_err(|e| match e {
                MotionError::Folds { .. } => SkinError::Folds { piece },
                MotionError::FoldUndecided { .. } => SkinError::FoldUndecided { piece },
                MotionError::Parallel { .. } => SkinError::PathAlongDirection { piece },
                MotionError::Carrier(reason) => SkinError::PathCurve { piece, reason },
            })?;
            for motion in found {
                let start = out.last().map_or(now, |m| m.ends()[1]);
                out.push(motion.moved(self.home, start));
            }
        }
        Ok(out)
    }
}
