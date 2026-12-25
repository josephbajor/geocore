//! Splitting, trimming, and extending curves.
//!
//! The three edits are one operation: a curve is replaced by some pieces of
//! its carrier. The first piece keeps the curve's id; every constraint on
//! the carrier (direction, radius, tangency, symmetry, distances to it)
//! stays with it. Beyond that:
//!
//! * A new end made by another curve is held on that curve's carrier. If
//!   that curve ends there itself, its end point is shared instead, and a
//!   constraint that kept it on the curve goes: the shared end says it.
//! * Further pieces are held on the same carrier: collinear, or about the
//!   same center with the same radius, or on the same ellipse.
//! * An end the curve no longer has stays if anything else uses it, held on
//!   the carrier; otherwise it becomes the new end.
//! * Constraints that measure the curve to its ends (length, midpoint,
//!   sweep, points kept within the span) move, under their ids, to a
//!   construction curve that still has the old span.
//! * A tangency at an end goes to the piece that has the end, or to that
//!   construction curve when none has.
//! * The place of a split is dimensioned ([`CurveEdit::added`]); remove the
//!   dimension to let the joint slide.
//!
//! A circle becomes arcs and an ellipse becomes elliptical arcs on it (it
//! stays as construction geometry), so those get new ids.
//!
//! The equations balance: an edit adds as many as it adds unknowns, except
//! that an end that was free to slide along its curve and is replaced loses
//! that freedom to the curve that cuts it. The new geometry satisfies them,
//! so nothing has to be solved. Edits are atomic.

use core::f64::consts::PI;

use crate::constraint::{AnyConstraint, Constraint as K, ExtendedConstraint as X};
use crate::entity::{Arc, CurveId, EllipticArc, SplineKind};
use crate::error::SketchError;
use crate::id::{ConstraintId, PointId, SplineId};
use crate::incidence::Incidence;
use crate::intersect::{Chain, CurveEnd, Hit, INTERSECTION_TOLERANCE, meetings};
use crate::profile::ProfileSource;
use crate::profile::free::{Piece, along, conic_pieces};
use crate::profile::geom::{Pt, cross, dist, dot, sub};
use crate::sketch::Sketch;
use kcore::math::atan2;

/// What [`Sketch::split`], [`Sketch::trim`], or [`Sketch::extend`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveEdit {
    /// What is left of the curve, in order along it. The first has the
    /// curve's id unless the curve was a circle or an ellipse.
    pub pieces: Vec<ProfileSource>,
    /// The new ends (for a split, the joints), in order along the curve.
    pub points: Vec<PointId>,
    /// Constraints added.
    pub added: Vec<ConstraintId>,
    /// Constraints that a shared end made superfluous.
    pub removed: Vec<ConstraintId>,
    /// The construction curve that kept the old span, if anything measured
    /// it.
    pub span: Option<ProfileSource>,
}

/// Where to split a curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SplitAt {
    /// At the point of the curve nearest to this place.
    Near([f64; 2]),
    /// At a sketch point that lies on the curve; it becomes the joint.
    Point(PointId),
}

/// An end of a piece before its point is known.
#[derive(Debug, Clone, Copy)]
enum End {
    /// An end the curve has now.
    Own(CurveEnd),
    /// The `k`-th new point.
    New(usize),
}

/// A new end of a piece.
#[derive(Debug, Clone, Copy)]
struct Fresh {
    at: Pt,
    /// A sketch point that is there already.
    point: Option<PointId>,
    /// The curve that made it, to be held on.
    on: Option<ProfileSource>,
}

const REFUSED: SketchError = SketchError::NoDerivedGeometry;

impl AnyConstraint {
    /// Every curve the constraint names, for replacement.
    fn curves_mut(&mut self, mut visit: impl FnMut(&mut ProfileSource)) {
        let mut line = |l: &mut crate::LineId| {
            let mut s = ProfileSource::Line(*l);
            visit(&mut s);
            if let ProfileSource::Line(new) = s {
                *l = new;
            }
        };
        match self {
            Self::Base(K::TangentLineCurve { line: l, .. })
            | Self::Extended(
                X::TangentLineCurveSided { line: l, .. } | X::TangentLineEllipse { line: l, .. },
            ) => line(l),
            _ => {}
        }
        let mut round = |c: &mut CurveId| {
            let mut s = match *c {
                CurveId::Circle(id) => ProfileSource::Circle(id),
                CurveId::Arc(id) => ProfileSource::Arc(id),
            };
            visit(&mut s);
            match s {
                ProfileSource::Circle(id) => *c = id.into(),
                ProfileSource::Arc(id) => *c = id.into(),
                _ => {}
            }
        };
        match self {
            Self::Base(
                K::PointOnCurve { curve, .. }
                | K::TangentLineCurve { curve, .. }
                | K::Radius { curve, .. }
                | K::Diameter { curve, .. },
            )
            | Self::Extended(X::TangentLineCurveSided { curve, .. }) => round(curve),
            Self::Base(
                K::TangentCurves { a, b, .. } | K::Concentric { a, b } | K::EqualRadius { a, b },
            )
            | Self::Extended(X::RadiusOffset { a, b, .. }) => {
                round(a);
                round(b);
            }
            Self::Extended(X::TangentAt { a, b, .. } | X::CurvatureAt { a, b, .. }) => {
                visit(a);
                visit(b);
            }
            Self::Extended(X::PointOnSpline { spline, .. }) => {
                let mut s = ProfileSource::Spline(*spline);
                visit(&mut s);
                if let ProfileSource::Spline(id) = s {
                    *spline = id;
                }
            }
            _ => {}
        }
    }

    fn renamed(mut self, from: ProfileSource, to: ProfileSource) -> Self {
        self.curves_mut(|c| {
            if *c == from {
                *c = to;
            }
        });
        self
    }

    /// For a tangency of `curve` with another one: that one, and the
    /// contact point if the constraint names it.
    fn touching(&self, curve: ProfileSource) -> Option<(ProfileSource, Option<PointId>)> {
        let (at, tangent) = match self {
            Self::Base(K::TangentLineCurve { .. } | K::TangentCurves { .. })
            | Self::Extended(X::TangentLineCurveSided { .. }) => (None, true),
            Self::Extended(X::TangentAt { point, .. } | X::CurvatureAt { point, .. }) => {
                (Some(*point), true)
            }
            _ => (None, false),
        };
        let mut named = Vec::new();
        let mut copy = *self;
        copy.curves_mut(|c| named.push(*c));
        let other = named.iter().find(|c| **c != curve);
        let here = tangent && named.contains(&curve);
        other.filter(|_| here).map(|&c| (c, at))
    }

    /// The point, if the constraint does nothing but keep it on `curve`.
    fn point_on(&self, sketch: &Sketch, curve: ProfileSource) -> Option<PointId> {
        use ProfileSource as S;
        let carrier = match curve {
            S::EllipticArc(id) => sketch.elliptic_arc(id).ok().map(|a| S::Ellipse(a.ellipse)),
            _ => None,
        };
        let (point, on) = match *self {
            Self::Base(K::PointOnLine { point, line })
            | Self::Extended(X::PointOnSegment { point, line }) => (point, S::Line(line)),
            Self::Base(K::PointOnCurve { point, curve }) => match curve {
                CurveId::Circle(id) => (point, S::Circle(id)),
                CurveId::Arc(id) => (point, S::Arc(id)),
            },
            Self::Extended(X::PointOnArc { point, arc }) => (point, S::Arc(arc)),
            Self::Extended(X::PointOnEllipse { point, ellipse }) => (point, S::Ellipse(ellipse)),
            Self::Extended(X::PointOnEllipticArc { point, arc }) => (point, S::EllipticArc(arc)),
            Self::Extended(X::PointOnSpline { point, spline }) => (point, S::Spline(spline)),
            _ => return None,
        };
        (on == curve || Some(on) == carrier).then_some(point)
    }
}

impl Sketch {
    /// The end points of an open curve.
    fn ends_of(&self, curve: ProfileSource) -> Result<Option<[PointId; 2]>, SketchError> {
        Ok(match curve {
            ProfileSource::Line(id) => self.line(id).map(|l| Some([l.start, l.end]))?,
            ProfileSource::Arc(id) => self.arc(id).map(|a| Some([a.start, a.end]))?,
            ProfileSource::EllipticArc(id) => {
                self.elliptic_arc(id).map(|a| Some([a.start, a.end]))?
            }
            ProfileSource::Spline(id) => {
                let p = &self.spline(id)?.points;
                p.first().zip(p.last()).map(|(a, b)| [*a, *b])
            }
            ProfileSource::Circle(id) => self.circle(id).map(|_| None)?,
            ProfileSource::Ellipse(id) => self.ellipse(id).map(|_| None)?,
        })
    }

    fn is_construction(&self, curve: ProfileSource) -> Result<bool, SketchError> {
        Ok(match curve {
            ProfileSource::Line(id) => self.line(id)?.construction,
            ProfileSource::Arc(id) => self.arc(id)?.construction,
            ProfileSource::Circle(id) => self.circle(id)?.construction,
            ProfileSource::Ellipse(id) => self.ellipse(id)?.construction,
            ProfileSource::EllipticArc(id) => self.elliptic_arc(id)?.construction,
            ProfileSource::Spline(id) => self.spline(id)?.construction,
        })
    }

    /// Every curve of the sketch, by kind and id.
    fn all_curves(&self) -> Vec<ProfileSource> {
        let mut out: Vec<ProfileSource> = Vec::new();
        out.extend(self.lines().map(|(id, _)| ProfileSource::Line(id)));
        out.extend(self.arcs().map(|(id, _)| ProfileSource::Arc(id)));
        out.extend(self.circles().map(|(id, _)| ProfileSource::Circle(id)));
        out.extend(self.ellipses().map(|(id, _)| ProfileSource::Ellipse(id)));
        let arcs = self.elliptic_arcs();
        out.extend(arcs.map(|(id, _)| ProfileSource::EllipticArc(id)));
        out.extend(self.splines().map(|(id, _)| ProfileSource::Spline(id)));
        out
    }

    /// The curves that may cut `curve`: those given, or else everything
    /// that is not construction geometry.
    fn cutters(
        &self,
        curve: ProfileSource,
        given: Option<&[ProfileSource]>,
    ) -> Result<Vec<ProfileSource>, SketchError> {
        let mut out = Vec::new();
        for &c in given.unwrap_or(&self.all_curves()) {
            let construction = self.is_construction(c)?;
            if c != curve && (given.is_some() || !construction) {
                out.push(c);
            }
        }
        Ok(out)
    }

    /// Where the cutters meet a chain, in order along it: parameter, the
    /// curve met, and the meeting. At one place, a curve that ends there
    /// comes first.
    fn cuts(
        &self,
        curve: ProfileSource,
        chain: &Chain,
        cutters: &[ProfileSource],
    ) -> Result<Vec<(f64, ProfileSource, Hit)>, SketchError> {
        let scale = self.size();
        let mut out = Vec::new();
        for &cutter in cutters {
            let hits = meetings(chain, &self.chain(cutter)?, scale).map_err(|near| {
                SketchError::AmbiguousIntersection {
                    first: curve,
                    second: cutter,
                    near,
                }
            })?;
            for hit in hits {
                out.push((chain.parameter(hit.places[0]), cutter, hit));
            }
        }
        out.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        Ok(out)
    }

    /// The end that the cuts nearest to `best` make.
    fn cut_end(
        &self,
        cuts: &[(f64, ProfileSource, Hit)],
        best: &(f64, ProfileSource, Hit),
    ) -> Result<Fresh, SketchError> {
        let tol = 10.0 * INTERSECTION_TOLERANCE * self.size();
        let here = cuts
            .iter()
            .filter(|c| dist(c.2.point, best.2.point) <= tol + c.2.bound + best.2.bound);
        let mut choice = *best;
        for c in here {
            if c.2.ends[1].is_some() && choice.2.ends[1].is_none() {
                choice = *c;
            }
        }
        let (_, cutter, hit) = choice;
        let end = hit.ends[1].zip(self.ends_of(cutter)?);
        Ok(match end {
            Some((end, ids)) => {
                let point = ids[usize::from(end == CurveEnd::End)];
                Fresh {
                    at: self.xy(point)?,
                    point: Some(point),
                    on: None,
                }
            }
            None => Fresh {
                at: hit.point,
                point: self.held_there(cutter, hit.point, tol),
                on: Some(cutter),
            },
        })
    }

    /// A point at `at` that a constraint already keeps on `curve`.
    fn held_there(&self, curve: ProfileSource, at: Pt, tol: f64) -> Option<PointId> {
        self.all_constraints()
            .filter_map(|(_, c)| c.point_on(self, curve))
            .find(|&p| self.xy(p).is_ok_and(|q| dist(q, at) <= tol))
    }

    /// Splits a curve at places on it into consecutive pieces of the same
    /// kind; a circle or ellipse takes at least two. Refused at the ends,
    /// and for splines anywhere but at an interior point that an
    /// interpolated one passes through: no other piece of a spline is a
    /// spline of the same kind through sketch points.
    pub fn split(
        &mut self,
        curve: ProfileSource,
        at: &[SplitAt],
    ) -> Result<CurveEdit, SketchError> {
        let chain = self.chain(curve)?;
        let tol = 10.0 * INTERSECTION_TOLERANCE * self.size();
        let mut joints: Vec<(f64, Fresh)> = Vec::new();
        for spot in at {
            let (p, point) = match *spot {
                SplitAt::Near(p) => {
                    if let Some(&value) = p.iter().find(|v| !v.is_finite()) {
                        return Err(SketchError::InvalidValue { value });
                    }
                    (p, None)
                }
                SplitAt::Point(id) => (self.xy(id)?, Some(id)),
            };
            let place = chain.nearest(p);
            let on = chain.point(place);
            if point.is_some() && dist(on, p) > tol {
                return Err(REFUSED);
            }
            let at = if point.is_some() { p } else { on };
            joints.push((
                chain.parameter(place),
                Fresh {
                    at,
                    point,
                    on: None,
                },
            ));
        }
        joints.sort_by(|p, q| p.0.total_cmp(&q.0));
        let ends = self.ends_of(curve)?;
        let own = ends.into_iter().flatten().map(|p| self.xy(p));
        let mut taken: Vec<Pt> = own.collect::<Result<_, _>>()?;
        for (_, j) in &joints {
            if taken.iter().any(|q| dist(*q, j.at) <= tol) {
                return Err(REFUSED);
            }
            taken.push(j.at);
        }
        if joints.len() < if ends.is_some() { 1 } else { 2 } {
            return Err(REFUSED);
        }
        let mut next = self.clone();
        let out = if let ProfileSource::Spline(id) = curve {
            next.split_spline(id, &joints, tol)?
        } else {
            let n = joints.len();
            let fresh: Vec<Fresh> = joints.iter().map(|j| j.1).collect();
            let keep: Vec<[End; 2]> = if ends.is_some() {
                let mut all = vec![End::Own(CurveEnd::Start)];
                all.extend((0..n).map(End::New));
                all.push(End::Own(CurveEnd::End));
                all.windows(2).map(|w| [w[0], w[1]]).collect()
            } else {
                (0..n)
                    .map(|k| [End::New(k), End::New((k + 1) % n)])
                    .collect()
            };
            let mut out = next.recut(curve, &keep, &fresh)?;
            next.pin(curve, &fresh, &mut out)?;
            out
        };
        *self = next;
        Ok(out)
    }

    /// Removes the piece of a curve around the place nearest to `pick`,
    /// back to where the nearest cutters on either side meet it. `cutters`
    /// defaults to every other curve that is not construction geometry.
    ///
    /// What is left is one piece, or two when the piece is taken out of the
    /// middle. Refused with [`SketchError::NoIntersection`] when nothing
    /// bounds the piece on either side (on both, for a circle or ellipse),
    /// and for splines.
    pub fn trim(
        &mut self,
        curve: ProfileSource,
        pick: [f64; 2],
        cutters: Option<&[ProfileSource]>,
    ) -> Result<CurveEdit, SketchError> {
        if let Some(&value) = pick.iter().find(|v| !v.is_finite()) {
            return Err(SketchError::InvalidValue { value });
        }
        let chain = self.chain(curve)?;
        if matches!(curve, ProfileSource::Spline(_)) {
            return Err(SketchError::UnsupportedEntity(curve));
        }
        let cutters = self.cutters(curve, cutters)?;
        let mut cuts = self.cuts(curve, &chain, &cutters)?;
        cuts.retain(|c| c.2.ends[0].is_none());
        let t = chain.parameter(chain.nearest(pick));
        let mut before = cuts.iter().rev().find(|c| c.0 <= t);
        let mut after = cuts.iter().find(|c| c.0 > t);
        let none = SketchError::NoIntersection(curve);
        if chain.closed {
            before = before.or(cuts.last());
            after = after.or(cuts.first());
        }
        let ends = [before, after]
            .into_iter()
            .flatten()
            .map(|c| self.cut_end(&cuts, c))
            .collect::<Result<Vec<Fresh>, _>>()?;
        let (start, end) = (End::Own(CurveEnd::Start), End::Own(CurveEnd::End));
        let keep: Vec<[End; 2]> = match (chain.closed, before, after) {
            (true, Some(a), Some(b)) if a.0 != b.0 => vec![[End::New(1), End::New(0)]],
            (false, Some(_), Some(_)) => vec![[start, End::New(0)], [End::New(1), end]],
            (false, Some(_), None) => vec![[start, End::New(0)]],
            (false, None, Some(_)) => vec![[End::New(0), end]],
            _ => return Err(none),
        };
        let mut next = self.clone();
        let out = next.recut(curve, &keep, &ends)?;
        *self = next;
        Ok(out)
    }

    /// Lengthens a line, arc, or elliptical arc along its carrier from one
    /// end to where it first meets one of `targets` (by default, any other
    /// curve that is not construction geometry) within their spans. An arc
    /// is not extended past its own other end. Refused with
    /// [`SketchError::NoIntersection`] when it meets none.
    pub fn extend(
        &mut self,
        curve: ProfileSource,
        end: CurveEnd,
        targets: Option<&[ProfileSource]>,
    ) -> Result<CurveEdit, SketchError> {
        let targets = self.cutters(curve, targets)?;
        let ray = self.beyond(curve, end, &targets)?;
        let cuts = self.cuts(curve, &ray, &targets)?;
        let start = ray.point((0, 0.0));
        let tol = 10.0 * INTERSECTION_TOLERANCE * self.size();
        let best = cuts
            .iter()
            .find(|c| c.2.ends[0].is_none() && dist(c.2.point, start) > tol)
            .ok_or(SketchError::NoIntersection(curve))?;
        let fresh = self.cut_end(&cuts, best)?;
        let keep = match end {
            CurveEnd::Start => [End::New(0), End::Own(CurveEnd::End)],
            CurveEnd::End => [End::Own(CurveEnd::Start), End::New(0)],
        };
        let mut next = self.clone();
        let out = next.recut(curve, &[keep], &[fresh])?;
        *self = next;
        Ok(out)
    }

    /// The rest of a curve's carrier from one of its ends, outward.
    fn beyond(
        &self,
        curve: ProfileSource,
        end: CurveEnd,
        targets: &[ProfileSource],
    ) -> Result<Chain, SketchError> {
        let chain = self.chain(curve)?;
        let (first, last) = chain
            .pieces
            .first()
            .zip(chain.pieces.last())
            .ok_or(REFUSED)?;
        match (first, last) {
            (Piece::Line(a, b), _) => {
                let (from, dir) = match end {
                    CurveEnd::Start => (*a, sub(*a, *b)),
                    CurveEnd::End => (*b, sub(*b, *a)),
                };
                let mut reach = 0.0_f64;
                for &t in targets {
                    for piece in self.chain(t)?.pieces {
                        // A cubic's hull and a conic's box hold them.
                        let [p, q] = piece.corners();
                        let far = [p, q, [p[0], q[1]], [q[0], p[1]]];
                        reach = far.iter().fold(reach, |m, c| m.max(dist(*c, from)));
                    }
                }
                let k = 1.01 * reach / dist(*a, *b);
                if k.is_nan() || k <= 0.0 {
                    return Err(SketchError::NoIntersection(curve));
                }
                Ok(Chain::new(
                    vec![Piece::Line(from, along(from, k, dir))],
                    false,
                ))
            }
            (
                Piece::Conic {
                    center,
                    a,
                    b,
                    from,
                    turn,
                },
                Piece::Conic {
                    from: last_from, ..
                },
            ) if !chain.closed => {
                let rest = 2.0 * PI - turn * chain.pieces.len() as f64;
                if rest <= 1e-9 {
                    return Err(SketchError::NoIntersection(curve));
                }
                let (from, sweep) = match end {
                    CurveEnd::Start => (*from, -rest),
                    CurveEnd::End => (last_from + turn, rest),
                };
                Ok(Chain::new(
                    conic_pieces(*center, *a, *b, from, sweep),
                    false,
                ))
            }
            _ => Err(SketchError::UnsupportedEntity(curve)),
        }
    }

    /// Whether anything but `curve` uses a point.
    fn used_elsewhere(&self, p: PointId, curve: ProfileSource) -> bool {
        let others = self.all_curves().into_iter().filter(|c| *c != curve);
        let mut ends = others.filter_map(|c| self.ends_of(c).ok().flatten());
        ends.any(|e| e.contains(&p))
            || self.circles().any(|(_, c)| c.center == p)
            || self.arcs().any(|(_, a)| a.center == p)
            || self.ellipses().any(|(_, e)| e.center == p || e.vertex == p)
            || self.splines().any(|(_, s)| {
                s.points.contains(&p) || s.start_handle == Some(p) || s.end_handle == Some(p)
            })
            || self
                .all_constraints()
                .any(|(_, c)| c.references().points.contains(&p))
            || self
                .driven
                .iter()
                .any(|(_, c): (crate::DrivenId, &AnyConstraint)| c.references().points.contains(&p))
    }

    /// Keeps a point on the carrier of a curve.
    fn hold(&mut self, point: PointId, curve: ProfileSource) -> Result<ConstraintId, SketchError> {
        let c: AnyConstraint = match curve {
            ProfileSource::Line(line) => K::PointOnLine { point, line }.into(),
            ProfileSource::Circle(id) => K::PointOnCurve {
                point,
                curve: id.into(),
            }
            .into(),
            ProfileSource::Arc(id) => K::PointOnCurve {
                point,
                curve: id.into(),
            }
            .into(),
            ProfileSource::Ellipse(ellipse) => X::PointOnEllipse { point, ellipse }.into(),
            ProfileSource::EllipticArc(id) => X::PointOnEllipse {
                point,
                ellipse: self.elliptic_arc(id)?.ellipse,
            }
            .into(),
            ProfileSource::Spline(spline) => X::PointOnSpline { point, spline }.into(),
        };
        self.add_any_constraint(c)
    }

    /// Replaces a curve by the pieces `keep` of its carrier.
    fn recut(
        &mut self,
        curve: ProfileSource,
        keep: &[[End; 2]],
        fresh: &[Fresh],
    ) -> Result<CurveEdit, SketchError> {
        let own = self.ends_of(curve)?;
        let mut out = CurveEdit {
            pieces: Vec::new(),
            points: Vec::new(),
            added: Vec::new(),
            removed: Vec::new(),
            span: None,
        };
        // A shared end lies on the curve by being its end.
        let shared: Vec<PointId> = fresh.iter().filter_map(|f| f.point).collect();
        let doomed: Vec<ConstraintId> = self
            .all_constraints()
            .filter(|(_, c)| {
                let p = c.point_on(self, curve);
                p.is_some_and(|p| shared.contains(&p))
            })
            .map(|(id, _)| id)
            .collect();
        for &id in &doomed {
            self.remove_any_constraint(id)?;
        }
        out.removed = doomed;
        // The ends given up, and whether they can serve as new ones.
        let kept = |end: CurveEnd| {
            let is = |e: &End| matches!(e, End::Own(k) if *k == end);
            keep.iter().flatten().any(is)
        };
        let mut given_up = Vec::new();
        for (end, p) in [CurveEnd::Start, CurveEnd::End]
            .into_iter()
            .zip(own.into_iter().flatten())
        {
            if !kept(end) {
                given_up.push(p);
            }
        }
        // A tangency is formulated at the end the two curves share; it
        // needs a curve that still has that end.
        let smooth =
            matches!(curve, ProfileSource::Line(_)) && self.tangent_at(curve, &given_up)?;
        let measured = smooth || self.measures_span(curve);
        let mut spare = Vec::new();
        let mut left = Vec::new();
        for p in given_up {
            if measured || self.used_elsewhere(p, curve) {
                left.push(p);
            } else {
                spare.push(p);
            }
        }
        for f in fresh {
            let id = match f.point {
                Some(id) => id,
                None => match spare.pop() {
                    Some(id) => {
                        self.move_point(id, f.at[0], f.at[1])?;
                        id
                    }
                    None => self.add_point(f.at[0], f.at[1])?,
                },
            };
            let held = |c: ProfileSource| {
                self.all_constraints()
                    .any(|(_, k)| k.point_on(self, c) == Some(id))
            };
            if let Some(on) = f.on.filter(|&c| !held(c)) {
                let id = self.hold(id, on)?;
                out.added.push(id);
            }
            out.points.push(id);
        }
        if measured {
            out.span = Some(self.stand_in(curve)?);
        }
        let mut spans = Vec::new();
        for piece in keep {
            let mut ids = [PointId::from_raw(0); 2];
            for (slot, end) in ids.iter_mut().zip(piece) {
                *slot = match *end {
                    End::Own(CurveEnd::Start) => own.ok_or(REFUSED)?[0],
                    End::Own(CurveEnd::End) => own.ok_or(REFUSED)?[1],
                    End::New(k) => *out.points.get(k).ok_or(REFUSED)?,
                };
            }
            if ids[0] == ids[1] {
                return Err(REFUSED);
            }
            spans.push(ids);
        }
        self.place_pieces(curve, &spans, &mut out)?;
        for p in left {
            // A construction arc over the old span holds its ends.
            let line = matches!(curve, ProfileSource::Line(_));
            if line || out.span.is_none() {
                let id = self.hold(p, *out.pieces.first().ok_or(REFUSED)?)?;
                out.added.push(id);
            }
        }
        for p in spare {
            self.remove_point(p)?;
        }
        let mut homes = out.pieces.clone();
        homes.extend(out.span);
        self.rehome(&homes)?;
        Ok(out)
    }

    /// Whether a tangency of the curve touches it at one of these points.
    fn tangent_at(&self, curve: ProfileSource, at: &[PointId]) -> Result<bool, SketchError> {
        let incidence = Incidence::build(self);
        for (_, c) in self.all_constraints() {
            let Some((other, point)) = c.touching(curve) else {
                continue;
            };
            let contacts = self.contacts(other, point)?;
            let here = |p: &PointId| at.iter().any(|&q| incidence.same(*p, q));
            if contacts.iter().any(here) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Where a curve may touch another: the point a tangency names, else
    /// its ends.
    fn contacts(
        &self,
        other: ProfileSource,
        point: Option<PointId>,
    ) -> Result<Vec<PointId>, SketchError> {
        Ok(match point {
            Some(p) => vec![p],
            None => self.ends_of(other)?.into_iter().flatten().collect(),
        })
    }

    /// Whether anything measures the curve to its ends.
    pub(crate) fn measures_span(&self, curve: ProfileSource) -> bool {
        let hit = |c: &AnyConstraint| c.on_extent_of(curve, curve).is_some();
        self.all_constraints().any(|(_, c)| hit(&c))
            || self
                .driven
                .iter()
                .any(|(_, c): (crate::DrivenId, &AnyConstraint)| hit(c))
    }

    /// Gives the first piece the curve's id and adds the others on the same
    /// carrier.
    fn place_pieces(
        &mut self,
        curve: ProfileSource,
        spans: &[[PointId; 2]],
        out: &mut CurveEdit,
    ) -> Result<(), SketchError> {
        let (&[start, end], rest) = spans.split_first().ok_or(REFUSED)?;
        match curve {
            ProfileSource::Line(id) => {
                let construction = self.line(id)?.construction;
                let line = self.lines.get_mut(id).ok_or(REFUSED)?;
                (line.start, line.end) = (start, end);
                out.pieces.push(curve);
                let mut held = vec![start, end];
                for &[a, b] in rest {
                    let piece = self.add_line(a, b, construction)?;
                    out.pieces.push(ProfileSource::Line(piece));
                    for p in [a, b] {
                        if !held.contains(&p) {
                            held.push(p);
                            out.added.push(self.hold(p, curve)?);
                        }
                    }
                }
            }
            ProfileSource::Arc(_) | ProfileSource::Circle(_) => {
                let (center, construction) = match curve {
                    ProfileSource::Circle(id) => {
                        let c = self.circle(id)?;
                        (c.center, c.construction)
                    }
                    ProfileSource::Arc(id) => {
                        let a = self.arc(id)?;
                        (a.center, a.construction)
                    }
                    _ => return Err(REFUSED),
                };
                let first = match curve {
                    ProfileSource::Arc(id) => {
                        let arc = self.arcs.get_mut(id).ok_or(REFUSED)?;
                        (arc.start, arc.end) = (start, end);
                        id
                    }
                    _ => self.add_arc(center, start, end, construction)?,
                };
                out.pieces.push(ProfileSource::Arc(first));
                let mut joined = vec![start, end];
                for &[a, b] in rest {
                    let piece = self.add_arc(center, a, b, construction)?;
                    out.pieces.push(ProfileSource::Arc(piece));
                    if !joined.contains(&a) && !joined.contains(&b) && out.span.is_none() {
                        out.added.push(self.add_constraint(K::EqualRadius {
                            a: first.into(),
                            b: piece.into(),
                        })?);
                    }
                    joined.extend([a, b]);
                }
                if let ProfileSource::Circle(id) = curve {
                    let to = ProfileSource::Arc(first);
                    for arena in [&mut self.constraints, &mut self.driven] {
                        for c in arena.values_mut() {
                            *c = c.renamed(curve, to);
                        }
                    }
                    self.remove_circle(id)?;
                }
            }
            ProfileSource::Ellipse(ellipse) => {
                let construction = self.ellipse(ellipse)?.construction;
                for &[a, b] in spans {
                    let id = self.add_elliptic_arc(ellipse, a, b, construction)?;
                    out.pieces.push(ProfileSource::EllipticArc(id));
                }
                if let Some(e) = self.ellipses.get_mut(ellipse) {
                    e.construction = true;
                }
            }
            ProfileSource::EllipticArc(id) => {
                let EllipticArc {
                    ellipse,
                    construction,
                    ..
                } = self.elliptic_arc(id)?;
                let arc = self.elliptic_arcs.get_mut(id).ok_or(REFUSED)?;
                (arc.start, arc.end) = (start, end);
                out.pieces.push(curve);
                for &[a, b] in rest {
                    let id = self.add_elliptic_arc(ellipse, a, b, construction)?;
                    out.pieces.push(ProfileSource::EllipticArc(id));
                }
            }
            ProfileSource::Spline(_) => return Err(SketchError::UnsupportedEntity(curve)),
        }
        Ok(())
    }

    /// Moves what measures the curve's span to a construction curve with
    /// that span.
    pub(crate) fn stand_in(&mut self, curve: ProfileSource) -> Result<ProfileSource, SketchError> {
        let to = match curve {
            ProfileSource::Line(id) => {
                let l = self.line(id)?;
                ProfileSource::Line(self.add_line(l.start, l.end, true)?)
            }
            ProfileSource::Arc(id) => {
                let Arc {
                    center, start, end, ..
                } = self.arc(id)?;
                ProfileSource::Arc(self.add_arc(center, start, end, true)?)
            }
            ProfileSource::EllipticArc(id) => {
                let a = self.elliptic_arc(id)?;
                ProfileSource::EllipticArc(self.add_elliptic_arc(a.ellipse, a.start, a.end, true)?)
            }
            other => return Err(SketchError::UnsupportedEntity(other)),
        };
        for arena in [&mut self.constraints, &mut self.driven] {
            for c in arena.values_mut() {
                if let Some(moved) = c.on_extent_of(curve, to) {
                    *c = moved;
                }
            }
        }
        Ok(to)
    }

    /// Gives tangencies of the first piece to the piece whose end is the
    /// contact.
    fn rehome(&mut self, pieces: &[ProfileSource]) -> Result<(), SketchError> {
        let Some((&first, rest)) = pieces.split_first() else {
            return Ok(());
        };
        let incidence = Incidence::build(self);
        let mut moves = Vec::new();
        for (id, c) in self.all_constraints() {
            let Some((other, at)) = c.touching(first) else {
                continue;
            };
            let contacts = self.contacts(other, at)?;
            let meets = |piece: ProfileSource| -> Result<bool, SketchError> {
                let ends = self.ends_of(piece)?.into_iter().flatten();
                let same = |e: PointId| contacts.iter().any(|&p| incidence.same(p, e));
                Ok(ends.into_iter().any(same))
            };
            if meets(first)? {
                continue;
            }
            for &piece in rest {
                if meets(piece)? {
                    moves.push((id, c.renamed(first, piece)));
                    break;
                }
            }
        }
        for (id, c) in moves {
            if let Some(slot) = self.constraints.get_mut(id) {
                *slot = c;
            }
        }
        Ok(())
    }

    /// Dimensions the joints a split has made new points for.
    fn pin(
        &mut self,
        curve: ProfileSource,
        fresh: &[Fresh],
        out: &mut CurveEdit,
    ) -> Result<(), SketchError> {
        let joints: Vec<PointId> = out.points.clone();
        let first = *out.pieces.first().ok_or(REFUSED)?;
        let [start, _] = self.ends_of(first)?.ok_or(REFUSED)?;
        for (k, (&joint, f)) in joints.iter().zip(fresh).enumerate() {
            if f.point.is_some() {
                continue;
            }
            let p = self.xy(joint)?;
            let c: AnyConstraint = match curve {
                ProfileSource::Line(_) => K::Distance {
                    a: start,
                    b: joint,
                    value: dist(self.xy(start)?, p),
                }
                .into(),
                ProfileSource::Arc(_) | ProfileSource::Circle(_) if start != joint => {
                    // The sweep of the piece that ends here.
                    let closed = matches!(curve, ProfileSource::Circle(_));
                    let piece = out.pieces.get(if closed { k - 1 } else { k });
                    let Some(&ProfileSource::Arc(arc)) = piece else {
                        return Err(REFUSED);
                    };
                    let ends = self.arc(arc)?;
                    let c = self.xy(ends.center)?;
                    let (u, v) = (sub(self.xy(ends.start)?, c), sub(p, c));
                    let sweep = atan2(cross(u, v), dot(u, v));
                    let value = if sweep <= 0.0 {
                        sweep + 2.0 * PI
                    } else {
                        sweep
                    };
                    X::ArcSweep { arc, value }.into()
                }
                ProfileSource::Arc(arc) => {
                    return Err(SketchError::UnsupportedEntity(ProfileSource::Arc(arc)));
                }
                ProfileSource::Circle(_) => {
                    // The first joint: the direction of its radius.
                    let ProfileSource::Arc(arc) = first else {
                        return Err(REFUSED);
                    };
                    let center = self.arc(arc)?.center;
                    let d = sub(p, self.xy(center)?);
                    let line = self.add_line(center, joint, true)?;
                    X::Direction {
                        line,
                        value: atan2(d[1], d[0]),
                    }
                    .into()
                }
                ProfileSource::Ellipse(_) | ProfileSource::EllipticArc(_) => {
                    let ProfileSource::EllipticArc(arc) = first else {
                        return Err(REFUSED);
                    };
                    let e = self.ellipse(self.elliptic_arc(arc)?.ellipse)?;
                    let c = self.xy(e.center)?;
                    let (u, v) = (sub(self.xy(e.vertex)?, c), sub(p, c));
                    let (center, vertex) = (e.center, e.vertex);
                    if joint == vertex {
                        return Err(REFUSED);
                    }
                    let a = self.add_line(center, vertex, true)?;
                    let b = self.add_line(center, joint, true)?;
                    K::Angle {
                        a,
                        b,
                        value: atan2(cross(u, v), dot(u, v)),
                    }
                    .into()
                }
                ProfileSource::Spline(_) => return Err(SketchError::UnsupportedEntity(curve)),
            };
            out.added.push(self.add_any_constraint(c)?);
        }
        Ok(())
    }

    /// Splits an interpolated spline at one of its interior points. Handles
    /// at the joint give both parts the tangent they had there, which makes
    /// them the curve they were; tangency, equal curvature, and the lengths
    /// of the handles hold them.
    fn split_spline(
        &mut self,
        id: SplineId,
        joints: &[(f64, Fresh)],
        tol: f64,
    ) -> Result<CurveEdit, SketchError> {
        let source = ProfileSource::Spline(id);
        let unsupported = SketchError::UnsupportedEntity(source);
        let spline = self.spline(id)?.clone();
        let curve = self.spline_curve(id)?;
        let [(_, joint)] = joints else {
            return Err(unsupported);
        };
        let n = spline.points.len();
        let mut found = None;
        for (k, &p) in spline.points.iter().enumerate().take(n - 1).skip(1) {
            if dist(self.xy(p)?, joint.at) <= tol {
                found = Some((k, p));
            }
        }
        let Some((k, p)) = found.filter(|_| spline.kind == SplineKind::Interpolated) else {
            return Err(unsupported);
        };
        if joint.point.is_some_and(|j| j != p) {
            return Err(unsupported);
        }
        let ends = [spline.points.first(), spline.points.last()];
        let at_joint = |q: PointId| -> Result<bool, SketchError> {
            let t = self.nearest_parameter(source, self.xy(q)?)?;
            let total = curve.breaks.last().copied().unwrap_or(1.0);
            Ok(t * total <= curve.breaks.get(k).copied().unwrap_or(0.0))
        };
        // Points held on the spline go with the part they are on.
        let mut moved = Vec::new();
        for (c, k) in self.all_constraints() {
            let on_first = match k {
                AnyConstraint::Extended(X::PointOnSpline { point, spline }) if spline == id => {
                    at_joint(point)?
                }
                AnyConstraint::Extended(
                    X::TangentAt { point, .. } | X::CurvatureAt { point, .. },
                ) if k.touching(source).is_some() => {
                    let incidence = Incidence::build(self);
                    ends[0].is_some_and(|&e| incidence.same(e, point))
                }
                _ => true,
            };
            if !on_first {
                moved.push(c);
            }
        }
        let handles = {
            let b0 = curve.pieces.get(k - 1).ok_or(REFUSED)?[2];
            let b1 = curve.pieces.get(k).ok_or(REFUSED)?[1];
            [self.add_point(b0[0], b0[1])?, self.add_point(b1[0], b1[1])?]
        };
        let second = self.add_spline(
            spline.kind,
            spline.points.get(k..).ok_or(REFUSED)?,
            spline.construction,
        )?;
        self.set_spline_handles(second, Some(handles[1]), spline.end_handle)?;
        let first = self.splines.get_mut(id).ok_or(REFUSED)?;
        first.points.truncate(k + 1);
        first.end_handle = Some(handles[0]);
        let to = ProfileSource::Spline(second);
        for c in moved {
            if let Some(slot) = self.constraints.get_mut(c) {
                *slot = slot.renamed(source, to);
            }
        }
        let mut added = Vec::new();
        added.push(self.add_extended_constraint(X::TangentAt {
            point: p,
            a: source,
            b: to,
        })?);
        added.push(self.add_extended_constraint(X::CurvatureAt {
            point: p,
            a: source,
            b: to,
        })?);
        for h in handles {
            let value = dist(self.xy(p)?, self.xy(h)?);
            added.push(self.add_constraint(K::Distance { a: p, b: h, value })?);
        }
        Ok(CurveEdit {
            pieces: vec![source, to],
            points: vec![p],
            added,
            removed: Vec::new(),
            span: None,
        })
    }
}
