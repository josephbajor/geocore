//! Closing the gap that deleted faces leave.
//!
//! The faces around a gap, in cyclic order, are its *sides*; where one side
//! ends and the next begins an edge of the solid runs into the gap, a
//! *stub*. Extending the sides' carriers closes the gap when the stubs can
//! be continued until they meet. The closed gap is then a plane tree: its
//! leaves are the stubs, its nodes the points where three sides meet, its
//! inner branches new edges between two sides.
//!
//! [`Filler::close`] searches these trees. One step closes one side: the two
//! stubs beside it are continued to a common point of its carrier and those
//! of its two neighbours, and a stub between the neighbours starts there.
//! Two sides left are joined along their common edge, three in a point. The
//! nearest points are tried first; every tree is met at most once.
//!
//! A gap may have several outlines (a fillet chain around a whole face has
//! two). They are joined like a polygon to its holes: a stub of one is
//! continued to a side of another, and both are one outline from there. A
//! face alone in an outline is an *island*, without stubs of its own. Where
//! all are islands (every edge of a solid blended) the search starts from an
//! edge between two that border the same deleted face, open at both ends.
//!
//! Points and curves come from the certified primitives of the substitution
//! ([`meet`], [`continuation`]). A tree is only a proposal: what is made of
//! it is solved again and has to pass every gate (see [`super::heal`]).

use core::cell::{Cell, RefCell};
use std::collections::BTreeMap;

use kgeom::vec::Vec3;

use super::carrier::{curve_distance, curve_eval, decide, distance, project};
use super::roots::continuation;
use super::vanish::layer;
use super::vertex::plane_through;
use super::{FaceChange, meet};
use crate::brep::{BrepCurve, BrepSurface, EdgeIx, FaceIx};
use crate::numeric::Side as Sign;

/// Search steps spent on one gap. Gaps of up to seven sides are searched
/// completely.
const STEPS: usize = 400;

/// What a deletion may still spend, in crossings, meeting curves and
/// proposals solved. Shared by all its regions, so that no order of trying
/// them multiplies it.
#[derive(Debug)]
pub(super) struct Work(Cell<usize>);

impl Work {
    pub(super) fn new(units: usize) -> Work {
        Work(Cell::new(units))
    }

    /// Spend one unit; `false` when none is left.
    pub(super) fn spend(&self) -> bool {
        let left = self.0.get();
        self.0.set(left.saturating_sub(1));
        left > 0
    }

    pub(super) fn exhausted(&self) -> bool {
        self.0.get() == 0
    }
}

type Place = [u64; 3];

fn place(p: Vec3) -> Place {
    p.to_array().map(f64::to_bits)
}

/// Crossings with the stubs they were solved for.
type Crossings = Vec<(Vec<Stub>, Vec<(f64, Vec3)>)>;

/// The meeting curves of two faces near a place.
type Meetings = BTreeMap<([FaceIx; 2], Place), Vec<Option<BrepCurve>>>;

/// What was solved for a form's carriers. Closing one side of a gap leaves
/// the choices at all others as they were.
#[derive(Debug, Default)]
pub(super) struct Memo {
    points: RefCell<BTreeMap<([FaceIx; 3], Place), Crossings>>,
    curves: RefCell<Meetings>,
}

/// The end of an edge at a gap.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum End {
    /// End `1` (`0`: start) of an edge of the solid.
    Old(EdgeIx, usize),
    /// End `1` or `0` of a new edge.
    New(usize, usize),
}

/// An edge running into the gap between two sides.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Stub {
    pub(super) faces: [FaceIx; 2],
    pub(super) end: End,
    /// `None` between two sides on one carrier.
    pub(super) curve: Option<BrepCurve>,
    pub(super) from: Vec3,
    /// A point it is expected to pass, on a new edge.
    pub(super) toward: Option<Vec3>,
    /// The third face at the node a new edge starts from.
    pub(super) beside: Option<FaceIx>,
}

/// A new edge, from one of the points to another; the face on its left uses
/// it forward.
#[derive(Debug, Clone, Copy)]
pub(super) struct NewEdge {
    faces: [FaceIx; 2],
    pub(super) curve: Option<BrepCurve>,
    pub(super) ends: [usize; 2],
    /// A point near which it passes.
    pub(super) guide: Option<Vec3>,
}

/// A face along the gap.
#[derive(Debug, Clone)]
pub(super) struct Side {
    pub(super) face: FaceIx,
    /// The middles of its old edges along the gap; none when it only touches
    /// the gap in a vertex.
    pub(super) places: Vec<Vec3>,
    /// The new edges of its boundary, from its end to its start: those added
    /// at its end, then those added at its start.
    head: Vec<(usize, bool)>,
    tail: Vec<(usize, bool)>,
    /// The rest of the side, where another outline was joined to it.
    more: Option<usize>,
}

impl Side {
    pub(super) fn new(face: FaceIx, places: Vec<Vec3>) -> Side {
        Side {
            face,
            places,
            head: Vec::new(),
            tail: Vec::new(),
            more: None,
        }
    }
}

/// A closed or partly closed gap.
#[derive(Debug, Clone)]
pub(super) struct Closing {
    pub(super) sides: Vec<Side>,
    pub(super) stubs: Vec<Stub>,
    pub(super) edges: Vec<NewEdge>,
    pub(super) points: Vec<Vec3>,
    /// Where each edge of the solid now ends.
    pub(super) ends: Vec<(EdgeIx, usize, usize)>,
}

impl Closing {
    fn attach(&mut self, stub: usize, point: usize) {
        match self.stubs[stub].end {
            End::Old(edge, end) => self.ends.push((edge, end, point)),
            End::New(edge, end) => self.edges[edge].ends[end] = point,
        }
    }

    /// The new edges of a side in the order its face uses them, and whether
    /// forward.
    pub(super) fn path(&self, side: usize) -> Vec<(usize, bool)> {
        let mut path = Vec::new();
        let mut at = Some(side);
        while let Some(side) = at.map(|s| &self.sides[s]) {
            path.extend(side.head.iter().chain(side.tail.iter().rev()));
            at = side.more;
        }
        path
    }

    /// Whether two closings are one drawing: edges end in the same places,
    /// and the new edges of some length are the same. Where more than three
    /// sides meet, trees differ in edges without length.
    pub(super) fn alike(&self, other: &Closing, slack: f64) -> bool {
        let near = |p: Vec3, q: Vec3| p.dist(q) <= slack;
        let place = |c: &Closing, edge: EdgeIx, end: usize| {
            let at = c.ends.iter().find(|e| (e.0, e.1) == (edge, end));
            at.map(|e| c.points[e.2])
        };
        let ends = self.ends.iter().all(|&(edge, end, point)| {
            place(other, edge, end).is_some_and(|q| near(self.points[point], q))
        });
        let long = |c: &Closing| -> Vec<([FaceIx; 2], [Vec3; 2])> {
            let of = |e: &NewEdge| (e.faces, e.ends.map(|p| c.points[p]));
            let all = c.edges.iter().map(of);
            all.filter(|(_, [p, q])| !near(*p, *q)).collect()
        };
        let (own, others) = (long(self), long(other));
        ends && own.len() == others.len()
            && own.iter().all(|(f, [p, q])| {
                others.iter().any(|(g, [r, s])| {
                    (f == g && near(*p, *r) && near(*q, *s))
                        || ([f[1], f[0]] == *g && near(*p, *s) && near(*q, *r))
                })
            })
    }

    fn point(&mut self, p: Vec3) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    /// A new edge from a point between the sides `left` and `right`, and the
    /// stub it is.
    fn branch(
        &mut self,
        from: usize,
        [left, right]: [usize; 2],
        curve: Option<BrepCurve>,
        beside: Option<FaceIx>,
    ) -> usize {
        let edge = self.edges.len();
        let faces = [self.sides[left].face, self.sides[right].face];
        let off = |p: &Vec3| curve.map_or(0.0, |c| curve_distance(&c, *p));
        let places = [left, right].map(|s| &self.sides[s].places);
        let places = places.into_iter().flatten().copied();
        let guide = places.min_by(|p, q| off(p).total_cmp(&off(q)));
        self.edges.push(NewEdge {
            faces,
            curve,
            ends: [from, from],
            guide,
        });
        self.sides[left].head.push((edge, true));
        self.sides[right].tail.push((edge, false));
        self.stubs.push(Stub {
            faces,
            end: End::New(edge, 1),
            curve,
            from: self.points[from],
            toward: curve
                .zip(guide)
                .map(|(c, p)| curve_eval(&c, project(&c, p)).0),
            beside,
        });
        self.stubs.len() - 1
    }
}

/// An outline of a gap: its sides, and as many stubs, the `i`th after side
/// `i`, or none for an island.
pub(super) type Rim = (Vec<Side>, Vec<Stub>);

/// One outline of what is still open: stub `i` lies between side `i` and the
/// next. An island has a side and no stub.
#[derive(Debug, Clone)]
pub(super) struct Front {
    sides: Vec<usize>,
    stubs: Vec<usize>,
}

/// One node of the tree: a side closed, or another outline joined.
struct Step {
    reach: f64,
    at: usize,
    point: Vec3,
    make: Make,
}

enum Make {
    /// Close side `at`; its neighbours meet in the curve.
    Close(Box<Option<BrepCurve>>),
    /// Continue the stub after side `at` to a side of another outline; the
    /// two sides of the stub meet that one in the curves.
    Join {
        front: usize,
        side: usize,
        curves: Box<[Option<BrepCurve>; 2]>,
    },
}

/// The sides that met at a point; not to be tried again.
type Ban = ([usize; 3], Vec3);

pub(super) struct Filler<'a> {
    pub(super) changes: &'a [FaceChange],
    pub(super) scale: f64,
    /// An edge of the gap, to name in refusals.
    pub(super) edge: EdgeIx,
    pub(super) found: Vec<Closing>,
    steps: usize,
    work: &'a Work,
    memo: &'a Memo,
}

impl<'a> Filler<'a> {
    pub(super) fn new(
        changes: &'a [FaceChange],
        scale: f64,
        edge: EdgeIx,
        (work, memo): (&'a Work, &'a Memo),
    ) -> Filler<'a> {
        Filler {
            changes,
            scale,
            edge,
            found: Vec::new(),
            steps: STEPS,
            work,
            memo,
        }
    }

    fn carrier(&self, face: FaceIx) -> &BrepSurface {
        &self.changes[face.0].new
    }

    /// Whether two faces lie on one carrier, facing the same way.
    pub(super) fn coincide(&self, a: FaceIx, b: FaceIx, at: Vec3) -> bool {
        let layers = layer(self.carrier(a), self.carrier(b), self.scale, at);
        layers.ok().flatten().is_some_and(|l| {
            l.agree * self.changes[a.0].sign * self.changes[b.0].sign > 0.0
                && decide(l.distance, self.scale) == Sign::On
        })
    }

    /// Close the gap with the given outlines, the first of which has stubs
    /// if any does: per outline its sides, and as many stubs, the `i`th
    /// after side `i`, or none for an island. `seeds` lists pairs of islands
    /// that may meet, by their numbers, and where.
    pub(super) fn run(&mut self, outlines: Vec<Rim>, seeds: &[([usize; 2], Vec3)]) {
        let mut plan = Closing {
            sides: Vec::new(),
            stubs: Vec::new(),
            edges: Vec::new(),
            points: Vec::new(),
            ends: Vec::new(),
        };
        let mut fronts = Vec::new();
        for (sides, stubs) in outlines {
            let (from, first) = (plan.sides.len(), plan.stubs.len());
            fronts.push(Front {
                sides: (from..from + sides.len()).collect(),
                stubs: (first..first + stubs.len()).collect(),
            });
            plan.sides.extend(sides);
            plan.stubs.extend(stubs);
        }
        if fronts.iter().any(|f| !f.stubs.is_empty()) {
            self.close(&plan, &fronts, &[]);
            return;
        }
        for &([a, b], at) in seeds {
            let ids = [fronts[a].sides[0], fronts[b].sides[0]];
            let faces = ids.map(|s| (plan.sides[s].face, &self.changes[plan.sides[s].face.0]));
            let found = meet::on_faces(self.edge, faces, self.scale, at);
            let chosen = found.and_then(|c| meet::choose(self.edge, c, self.scale, at));
            let Some(curve) = chosen.ok().and_then(|c| c.curve.ok()) else {
                continue;
            };
            let mut next = plan.clone();
            next.points.push(curve_eval(&curve, project(&curve, at)).0);
            let end = next.branch(0, ids, Some(curve), None);
            let mut start = next.stubs[end];
            start.end = End::New(0, 0);
            start.faces.reverse();
            next.stubs.push(start);
            let mut rest = vec![Front {
                sides: ids.to_vec(),
                stubs: vec![end, end + 1],
            }];
            let others = fronts.iter().enumerate();
            rest.extend(
                others
                    .filter(|(i, _)| *i != a && *i != b)
                    .map(|(_, f)| f.clone()),
            );
            self.close(&next, &rest, &[]);
            if !self.found.is_empty() {
                return;
            }
        }
    }

    /// [`Filler::crossings`], solved once.
    fn meets(&self, stubs: &[Stub], faces: [FaceIx; 3]) -> Vec<(f64, Vec3)> {
        let key = (faces, place(stubs[0].from));
        if let Some(known) = self.memo.points.borrow().get(&key)
            && let Some((_, found)) = known.iter().find(|(of, _)| of == stubs)
        {
            return found.clone();
        }
        if !self.work.spend() {
            return Vec::new();
        }
        let found = self.crossings(stubs, faces);
        let mut points = self.memo.points.borrow_mut();
        let known = points.entry(key).or_default();
        known.push((stubs.to_vec(), found.clone()));
        found
    }

    /// Points common to three carriers on the given stubs' curves, with
    /// their total distance from where the stubs end now, by which they are
    /// tried. Where two of the
    /// faces lie on one carrier the point is free.
    fn crossings(&self, stubs: &[Stub], faces: [FaceIx; 3]) -> Vec<(f64, Vec3)> {
        let at = stubs[0].from;
        let pairs = [[0, 1], [1, 2], [0, 2]];
        if pairs
            .iter()
            .any(|&[i, j]| self.coincide(faces[i], faces[j], at))
        {
            return vec![(0.0, at)];
        }
        let mut found: Vec<Vec3> = Vec::new();
        let mut offer = |p: Vec3| {
            let on = |d: f64| decide(d, self.scale) == Sign::On;
            let carried = faces
                .iter()
                .all(|f| distance(self.carrier(*f), p).is_some_and(|(d, _)| on(d)));
            let joined = stubs
                .iter()
                .all(|s| s.curve.is_none_or(|c| on(curve_distance(&c, p))));
            let new = found.iter().all(|q| !on(q.dist(p)));
            // The node a stub comes from is no end for it.
            let back =
                |s: &Stub| on(s.from.dist(p)) && s.beside.is_some_and(|f| faces.contains(&f));
            let joined = joined && !stubs.iter().any(back);
            if carried && joined && new {
                found.push(p);
            }
        };
        let ways = [Some(1.0), Some(-1.0)];
        for stub in stubs {
            let Some(curve) = &stub.curve else { continue };
            let third = faces.iter().find(|f| !stub.faces.contains(f));
            let Some(&third) = third else { continue };
            for way in ways {
                let p = continuation(curve, self.carrier(third), stub.from, way, self.scale);
                if let Ok(Some(p)) = p {
                    offer(p);
                }
            }
            // Where the third face only touches the curve, another stub's
            // curve crosses it.
            for other in stubs {
                let Some(across) = &other.curve else { continue };
                let tangent = |c: &BrepCurve| curve_eval(c, project(c, stub.from)).1.normalized();
                let (Some(t), Some(u)) = (tangent(curve), tangent(across)) else {
                    continue;
                };
                if other.end == stub.end || t.cross(u).norm() < 1e-6 {
                    continue;
                }
                if let Some((_, plane)) = plane_through(across, across, curve, (t, u), stub.from) {
                    let plane = BrepSurface::Plane(plane);
                    let p = continuation(curve, &plane, stub.from, None, self.scale);
                    if let Ok(Some(p)) = p {
                        offer(p);
                    }
                }
            }
        }
        // The faces of a new edge lie where it is expected; the other way it
        // is followed only if all else fails.
        let ahead = |s: &Stub, p: Vec3| {
            let along = s.toward.map_or(0.0, |q| (q - s.from).dot(p - s.from));
            s.from.dist(p) * if along < 0.0 { 16.0 } else { 1.0 }
        };
        let reach = |p: Vec3| stubs.iter().map(|s| ahead(s, p)).sum::<f64>();
        found.into_iter().map(|p| (reach(p), p)).collect()
    }

    /// The meeting curves of two sides through a point; `[None]` when they
    /// lie on one carrier.
    fn through(&self, [a, b]: [FaceIx; 2], p: Vec3) -> Vec<Option<BrepCurve>> {
        if a == b {
            return Vec::new();
        }
        if self.coincide(a, b, p) {
            return vec![None];
        }
        let key = ([a, b], place(p));
        if let Some(known) = self.memo.curves.borrow().get(&key) {
            return known.clone();
        }
        if !self.work.spend() {
            return Vec::new();
        }
        let faces = [a, b].map(|f| (f, &self.changes[f.0]));
        let found = meet::on_faces(self.edge, faces, self.scale, p).unwrap_or_default();
        let curves = found.into_iter().filter_map(|c| c.curve.ok());
        let curves: Vec<_> = curves
            .filter(|c| decide(curve_distance(c, p), self.scale) == Sign::On)
            .map(Some)
            .collect();
        self.memo.curves.borrow_mut().insert(key, curves.clone());
        curves
    }

    fn close(&mut self, plan: &Closing, fronts: &[Front], banned: &[Ban]) {
        let Some((front, others)) = fronts.split_first() else {
            return;
        };
        if self.steps == 0 || self.work.exhausted() {
            return;
        }
        self.steps -= 1;
        let n = front.sides.len();
        let face = |i: usize| plan.sides[front.sides[i % n]].face;
        if n <= 3 && others.is_empty() {
            let stubs: Vec<Stub> = front.stubs.iter().map(|&s| plan.stubs[s]).collect();
            let points = if n == 3 {
                self.meets(&stubs, [face(0), face(1), face(2)])
            } else {
                vec![(0.0, stubs[0].from)]
            };
            for (_, p) in points {
                let mut done = plan.clone();
                let point = done.point(p);
                for &stub in &front.stubs {
                    done.attach(stub, point);
                }
                self.found.push(done);
            }
            return;
        }
        let mut steps = Vec::new();
        for at in 0..n {
            let before = (at + n - 1) % n;
            let faces = [face(before), face(at), face(at + 1)];
            if faces[0] != faces[2] {
                let stubs = [before, at].map(|i| plan.stubs[front.stubs[i]]);
                for (reach, point) in self.meets(&stubs, faces) {
                    for curve in self.through([faces[0], faces[2]], point) {
                        let make = Make::Close(Box::new(curve));
                        steps.push(Step {
                            reach,
                            at,
                            point,
                            make,
                        });
                    }
                }
            }
            let stub = plan.stubs[front.stubs[at]];
            for (index, other) in others.iter().enumerate() {
                for (side, &id) in other.sides.iter().enumerate() {
                    let third = plan.sides[id].face;
                    if stub.faces.contains(&third) {
                        continue;
                    }
                    let [left, right] = [face(at), face(at + 1)];
                    for (reach, point) in self.meets(&[stub], [left, right, third]) {
                        for one in self.through([left, third], point) {
                            for two in self.through([third, right], point) {
                                let make = Make::Join {
                                    front: index,
                                    side,
                                    curves: Box::new([one, two]),
                                };
                                steps.push(Step {
                                    reach,
                                    at,
                                    point,
                                    make,
                                });
                            }
                        }
                    }
                }
            }
        }
        steps.sort_by(|a, b| a.reach.total_cmp(&b.reach));
        let mut banned = banned.to_vec();
        for step in steps {
            let at = step.at;
            let (before, after) = ((at + n - 1) % n, (at + 1) % n);
            let third = match step.make {
                Make::Close(_) => front.sides[before],
                Make::Join { front, side, .. } => others[front].sides[side],
            };
            let mut corner = [front.sides[at], front.sides[after], third];
            corner.sort_unstable();
            let known = |b: &Ban| b.0 == corner && b.1.dist(step.point) <= 1e-9 * self.scale;
            if banned.iter().any(known) {
                continue;
            }
            // Every tree with this node is found from here.
            banned.push((corner, step.point));
            let mut next = plan.clone();
            let point = next.point(step.point);
            next.attach(front.stubs[at], point);
            let mut open = front.clone();
            let mut rest = others.to_vec();
            match step.make {
                Make::Close(curve) => {
                    next.attach(front.stubs[before], point);
                    let ends = [front.sides[before], front.sides[after]];
                    open.stubs[before] = next.branch(point, ends, *curve, Some(face(at)));
                    open.stubs.remove(at);
                    open.sides.remove(at);
                }
                Make::Join {
                    front: index,
                    side,
                    curves,
                } => {
                    let [one, two] = *curves;
                    let other = rest.remove(index);
                    let id = other.sides[side];
                    let mut sides = vec![id];
                    let mut stubs = Vec::new();
                    let last = if other.stubs.is_empty() {
                        id
                    } else {
                        // Once around the other outline, back to the side,
                        // which has two parts now.
                        let m = other.sides.len();
                        sides.extend((1..m).map(|k| other.sides[(side + k) % m]));
                        stubs.extend((0..m).map(|k| other.stubs[(side + k) % m]));
                        let part = next.sides.len();
                        let old = &next.sides[id];
                        let mut more = Side::new(old.face, old.places.clone());
                        more.more = old.more;
                        next.sides.push(more);
                        next.sides[id].more = Some(part);
                        sides.push(part);
                        part
                    };
                    let first = next.branch(point, [front.sides[at], id], one, Some(face(at + 1)));
                    let second =
                        next.branch(point, [last, front.sides[after]], two, Some(face(at)));
                    stubs.insert(0, first);
                    stubs.push(second);
                    open.sides.splice(at + 1..at + 1, sides);
                    open.stubs.splice(at..=at, stubs);
                }
            }
            rest.insert(0, open);
            self.close(&next, &rest, &banned);
        }
    }
}
