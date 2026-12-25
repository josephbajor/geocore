//! The exact curve of a matched edge, from the surfaces of its two faces.

use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

use kgeom::vec::Point3;

use super::curve::{Curves, inside, wrap};
use super::input::{Table, full_turn};
use super::pair::Piece;
use super::{SewEdge, SewError, UseAt};
use crate::brep::{BrepCurve, BrepSurface};
use crate::check::edge_on_surface;
use crate::freeform::arc::Arc;
use crate::freeform::form::Form;
use crate::freeform::trace::trace;
use crate::ssi::fiber::Quad;
use crate::ssi::query::{nearest, refine};
use crate::ssi::recover::{Ends, RecoverError, Recovered, recover};
use crate::ssi::{Component, Section, Singular, SsiError, components};

/// Sine of the angle between two surfaces above which they fix the curve in
/// which they meet: a curve within the tolerance of both is then within
/// about ten tolerances of their intersection, and one that is not within
/// the tolerance of it is an error in the input rather than a consequence of
/// near tangency.
const CROSSING: f64 = 0.1;

/// The curve of an edge and how its two pieces run on it.
#[derive(Debug, Clone)]
pub(super) struct Derived {
    pub curve: BrepCurve,
    /// Increasing range; one period for a ring or a closed edge.
    pub range: (f64, f64),
    /// Vertex clusters at the ends of the range.
    pub ends: Option<[usize; 2]>,
    /// Whether each piece runs along the curve.
    pub along: [bool; 2],
    /// Certified bound on the distance of the given curves from this one.
    pub deviation: f64,
}

pub(super) struct Carriers<'a> {
    table: &'a Table<'a>,
    sections: HashMap<[usize; 2], Rc<Result<Section, SsiError>>>,
    recovered: BTreeMap<[usize; 2], Derived>,
}

/// Where a piece lies on a carrier.
struct Place {
    range: (f64, f64),
    ends: Option<[usize; 2]>,
    along: bool,
}

impl<'a> Carriers<'a> {
    pub fn new(table: &'a Table<'a>) -> Carriers<'a> {
        Carriers {
            table,
            sections: HashMap::new(),
            recovered: BTreeMap::new(),
        }
    }

    fn surfaces(&self, pieces: &[Piece], pair: [usize; 2]) -> [&'a BrepSurface; 2] {
        pair.map(|i| &self.table.faces[self.table.face_of(&pieces[i])].surface)
    }

    fn uses(&self, pieces: &[Piece], pair: [usize; 2]) -> [UseAt; 2] {
        pair.map(|i| self.table.uses[pieces[i].of].at)
    }

    fn section(&mut self, pieces: &[Piece], pair: [usize; 2]) -> Rc<Result<Section, SsiError>> {
        let faces = pair.map(|i| self.table.face_of(&pieces[i]));
        let classes = faces.map(|f| self.table.surface[f]);
        // In the order of the numbers, so the curve does not depend on which
        // of the faces comes first.
        let (key, order) = if classes[0] <= classes[1] {
            (classes, faces)
        } else {
            ([classes[1], classes[0]], [faces[1], faces[0]])
        };
        let table = self.table;
        self.sections
            .entry(key)
            .or_insert_with(|| {
                Rc::new(if key[0] == key[1] {
                    Err(SsiError::Coincident)
                } else {
                    let [a, b] = order.map(|f| &table.faces[f].surface);
                    components(a, b)
                })
            })
            .clone()
    }

    /// The curve of the edge that the two pieces are.
    pub fn derive(&mut self, pieces: &[Piece], pair: [usize; 2]) -> Result<Derived, SewError> {
        if let Some(d) = self.recovered.get(&pair) {
            return Ok(d.clone());
        }
        let [p, q] = pair.map(|i| &pieces[i]);
        let (Some(cp), Some(cq)) = (self.table.exact(p), self.table.exact(q)) else {
            return self.recover(pieces, pair);
        };
        let tolerance = self.table.tolerance;
        let section = self.section(pieces, pair);
        let surfaces = self.surfaces(pieces, pair);
        let mut best: Option<(BrepCurve, f64)> = None;
        let mut crossing = false;
        if let Ok(section) = section.as_ref()
            && confirmed(section, surfaces, tolerance)
        {
            for (k, component) in section.components.iter().enumerate() {
                let touch = |s: &Singular| *s == Singular::Touch { component: k };
                if section.singular.iter().any(touch) {
                    continue;
                }
                crossing = true;
                let curve = carrier(component);
                let off = |c, p: &Piece| self.table.curves.deviation(c, p.range, &curve, tolerance);
                let (Some(a), Some(b)) = (off(cp, p), off(cq, q)) else {
                    continue;
                };
                let off = a.max(b);
                if off <= tolerance && best.as_ref().is_none_or(|(_, d)| off < *d) {
                    best = Some((curve, off));
                }
            }
        }
        if let Some((curve, off)) = best {
            return self.placed(pieces, pair, curve, off);
        }
        if crossing
            && [0.25, 0.5, 0.75]
                .iter()
                .all(|s| angle(surfaces, self.table.along(p, *s)) > CROSSING)
            && let Ok(section) = section.as_ref()
        {
            return Err(SewError::OffIntersection {
                uses: self.uses(pieces, pair),
                distance: self.measured(section, [p, q]),
            });
        }
        // The surfaces do not fix the curve: keep the first of the given
        // ones that is on both.
        let missed = |c: &BrepCurve, piece: &Piece| {
            let on = |s: &&BrepSurface| self.on_surface(c, piece, s);
            surfaces.iter().position(|s| !on(s))
        };
        let Some(first) = missed(cp, p) else {
            let curves = self.table.curves;
            let off = curves.deviation(cq, q.range, cp, tolerance);
            return self.placed(pieces, pair, *cp, off.unwrap_or(tolerance));
        };
        if missed(cq, q).is_none() {
            let curves = self.table.curves;
            let off = curves.deviation(cp, p.range, cq, tolerance);
            return self.placed(pieces, pair, *cq, off.unwrap_or(tolerance));
        }
        Err(SewError::OffSurface {
            at: self.table.uses[p.of].at,
            face: self.table.face_of(&pieces[pair[first]]),
        })
    }

    /// Whether a piece is certified to lie within the tolerance of a surface.
    fn on_surface(&self, curve: &BrepCurve, piece: &Piece, surface: &BrepSurface) -> bool {
        let (splines, tolerance) = (self.table.splines, self.table.tolerance);
        let aim = 1e-2 * tolerance;
        let analytic = |s: &BrepSurface| !matches!(s, BrepSurface::Spline(_));
        if !matches!(curve, BrepCurve::Spline(_)) && analytic(surface) {
            let range = piece.ends.map(|_| piece.range);
            return edge_on_surface(curve, range, surface, tolerance);
        }
        let distance = Arc::of(curve, splines).and_then(|arc| match surface {
            BrepSurface::Spline(handle) => {
                let surface = splines.surface(*handle)?;
                let path = trace(surface, &arc, piece.range, tolerance, aim).ok()?;
                Some(path.deviation)
            }
            surface => Form::of(surface)?.deviation(&arc, piece.range, aim),
        });
        distance.is_some_and(|d| d <= tolerance)
    }

    fn placed(
        &self,
        pieces: &[Piece],
        pair: [usize; 2],
        curve: BrepCurve,
        deviation: f64,
    ) -> Result<Derived, SewError> {
        let lost = |i: usize| SewError::InvalidUse {
            at: self.table.uses[pieces[i].of].at,
            reason: "the edge was not located on the curve in which its faces meet",
        };
        let [i, j] = pair;
        let a = self.place(&curve, &pieces[i]).ok_or_else(|| lost(i))?;
        let b = self.place(&curve, &pieces[j]).ok_or_else(|| lost(j))?;
        let whole = a.ends.is_none_or(|e| e[0] == e[1]);
        if !whole && a.ends != b.ends {
            return Err(lost(j));
        }
        Ok(Derived {
            curve,
            range: a.range,
            ends: a.ends,
            along: [a.along, b.along],
            deviation,
        })
    }

    /// Locate an exact piece on a carrier that it is certified to follow.
    fn place(&self, curve: &BrepCurve, piece: &Piece) -> Option<Place> {
        let own = self.table.exact(piece)?;
        let curves = self.table.curves;
        let (lo, hi) = piece.range;
        let mid = 0.5 * (lo + hi);
        let (start, end) = if own == curve {
            (lo, hi)
        } else if let (BrepCurve::Intersection(k), Some(_)) = (curve, piece.ends) {
            // The curve may pass a point twice: follow the piece from its
            // middle, each step starting where the last one ended.
            const STEPS: u32 = 24;
            let prep = k.prepare();
            let from = nearest(&prep, curves.eval(own, mid))?.0;
            let follow = |to: f64| {
                let (mut t, mut last) = (from, from);
                for i in 1..=STEPS {
                    let s = mid + (to - mid) * f64::from(i) / f64::from(STEPS);
                    (t, last) = (refine(&prep, curves.eval(own, s), 2.0 * t - last), t);
                }
                t
            };
            (follow(lo), follow(hi))
        } else {
            let at = curves.foot(curve, curves.eval(own, mid))?.0;
            let along = curves.tangent(own, mid).dot(curves.tangent(curve, at)) > 0.0;
            let to = |s: f64, after: bool| {
                let t = curves.foot(curve, curves.eval(own, s))?.0;
                Some(match curve.period() {
                    None => t,
                    Some(p) if after => wrap(t, at, p),
                    Some(p) => wrap(t, at - p, p),
                })
            };
            (to(lo, !along)?, to(hi, along)?)
        };
        let along = start < end;
        let mut range = if along { (start, end) } else { (end, start) };
        if let Some(period) = curve.period()
            && (piece.ends.is_none() || full_turn(piece.range, own.period()?))
        {
            range.1 = range.0 + period;
        }
        let ends = piece.ends.map(|[a, b]| if along { [a, b] } else { [b, a] });
        (range.0 < range.1).then_some(Place { range, ends, along })
    }

    /// The exact edge behind two pieces of which one or both are given by an
    /// approximation.
    pub fn recover(&mut self, pieces: &[Piece], pair: [usize; 2]) -> Result<Derived, SewError> {
        let uses = self.uses(pieces, pair);
        let fail = |error| SewError::EdgeCurve { uses, error };
        let curves = self.table.curves;
        let tolerance = self.table.tolerance;
        let faces = pair.map(|i| self.table.face_of(&pieces[i]));
        let [a, b] = self.surfaces(pieces, pair);
        if self.table.surface[faces[0]] == self.table.surface[faces[1]] {
            return Err(fail(RecoverError::Section(SsiError::Coincident)));
        }
        let mut found: [Option<Recovered>; 2] = [None, None];
        for (slot, i) in found.iter_mut().zip(pair) {
            let of = pieces[i].of;
            if let SewEdge::Approximate { curve, ends } = self.table.uses[of].edge {
                let closed = self.table.uses[of].ends.is_some_and(|e| e[0] == e[1]);
                let ends = if closed {
                    Ends::Loop(ends[0])
                } else {
                    Ends::Arc(ends[0], ends[1])
                };
                *slot = Some(recover(a, b, curve, &ends, tolerance).map_err(fail)?);
            }
        }
        let apart = |distance| fail(RecoverError::OffIntersection { distance });
        let (curve, range) = match found {
            [Some(x), Some(y)] if x.carrier != y.carrier => {
                let middle = curves.eval(&y.carrier, 0.5 * (y.range.0 + y.range.1));
                let far = curves.foot(&x.carrier, middle);
                return Err(apart(far.map_or(f64::INFINITY, |f| f.1)));
            }
            [Some(x), _] | [_, Some(x)] => (x.carrier, x.range),
            [None, None] => return Err(apart(f64::INFINITY)),
        };
        let mut off = 0.0_f64;
        let mut places = Vec::with_capacity(2);
        for (slot, i) in found.iter().zip(pair) {
            let piece = &pieces[i];
            let place = match slot {
                Some(r) => {
                    off = off.max(r.deviation);
                    let ends = piece.ends;
                    Place {
                        range: r.range,
                        ends: ends.map(|[a, b]| if r.reversed { [b, a] } else { [a, b] }),
                        along: !r.reversed,
                    }
                }
                None => {
                    let own = self
                        .table
                        .exact(piece)
                        .ok_or_else(|| apart(f64::INFINITY))?;
                    let d = curves.deviation(own, piece.range, &curve, tolerance);
                    let d = d.unwrap_or(f64::INFINITY);
                    if d > tolerance {
                        let middle = 0.5 * (piece.range.0 + piece.range.1);
                        let d = curves.foot(&curve, curves.eval(own, middle));
                        return Err(apart(d.map_or(f64::INFINITY, |f| f.1)));
                    }
                    off = off.max(d);
                    self.place(&curve, piece)
                        .ok_or_else(|| fail(RecoverError::Extent("edge not located")))?
                }
            };
            // Between the same vertices, so one arc or its complement.
            let middle = 0.5 * (place.range.0 + place.range.1);
            let whole = curve.period().is_some_and(|p| full_turn(range, p));
            if !whole && !inside(&curve, middle, range) {
                return Err(fail(RecoverError::Extent("different arcs of one curve")));
            }
            places.push(place);
        }
        let derived = Derived {
            curve,
            range,
            ends: places[0].ends,
            along: [places[0].along, places[1].along],
            deviation: off,
        };
        self.recovered.insert(pair, derived.clone());
        Ok(derived)
    }

    /// Largest measured distance from two pieces to the component nearest
    /// them.
    fn measured(&self, section: &Section, pieces: [&Piece; 2]) -> f64 {
        let points: Vec<Point3> = pieces
            .iter()
            .flat_map(|p| [0.0, 0.25, 0.5, 0.75, 1.0].map(|s| self.table.along(p, s)))
            .collect();
        let far = |c: &Component| {
            let curve = carrier(c);
            points
                .iter()
                .map(|p| {
                    self.table
                        .curves
                        .foot(&curve, *p)
                        .map_or(f64::INFINITY, |f| f.1)
                })
                .fold(0.0, f64::max)
        };
        section
            .components
            .iter()
            .map(far)
            .fold(f64::INFINITY, f64::min)
    }
}

/// Whether every circle and ellipse of a section lies on both surfaces: a
/// section is only used once this independent bound agrees with it.
fn confirmed(section: &Section, surfaces: [&BrepSurface; 2], tolerance: f64) -> bool {
    section.components.iter().all(|c| match c {
        Component::Circle(_) | Component::Ellipse(_) => surfaces
            .iter()
            .all(|s| edge_on_surface(&carrier(c), None, s, tolerance)),
        _ => true,
    })
}

fn carrier(c: &Component) -> BrepCurve {
    match *c {
        Component::Line(l) => BrepCurve::Line(l),
        Component::Circle(k) => BrepCurve::Circle(k),
        Component::Ellipse(e) => BrepCurve::Ellipse(e),
        Component::Curve(k) => BrepCurve::Intersection(k),
    }
}

/// Sine of the angle between two surfaces at a point near both.
fn angle(surfaces: [&BrepSurface; 2], p: Point3) -> f64 {
    match surfaces.map(|s| Quad::of(s).normal(p.to_array())) {
        [Some(a), Some(b)] => a.cross(b).norm(),
        _ => 0.0,
    }
}

/// Parameter of an edge's end on its carrier, near a known value.
pub(super) fn settle(curves: Curves<'_>, curve: &BrepCurve, p: Point3, near: f64) -> Option<f64> {
    curves.foot_near(curve, p, near)
}
