//! Points and loops of a face, located by walks on its carrier.
//!
//! Used for the faces whose edges the engine's chart model does not read. A
//! walk is a path of plane sections of the carrier (segments of a plane,
//! rulings and parallels of a cylinder or cone, great circles of a sphere,
//! meridians and parallels of a torus), so each of its crossings with an edge
//! is a certified crossing of the edge with a plane. Between consecutive
//! crossings a walk stays in one of the regions into which the loops cut the
//! carrier, and every crossing tells on which side of the loop, by the
//! direction in which the face uses the edge, it lies before and after.
//!
//! *Points.* A point off all edges is in the face exactly when the first
//! crossing of a walk from it comes from the left of the boundary.
//!
//! *Layout.* The loops, already known to be disjoint and simple, bound one
//! region on their left exactly when
//!
//! * no stretch of a walk leaves one loop on its left and arrives at another
//!   from its right: one region would lie on both sides of the boundary;
//! * all loops are joined by stretches with their left sides at both ends:
//!   the region left of one is the region left of all;
//! * on a plane, cylinder or cone nappe, a line across the loops comes from
//!   the carrier's open ends to their right sides: the region is bounded;
//! * on a torus the loops together turn neither about the axis nor around
//!   the tube: no loop has the region on both sides.
//!
//! On all carriers but the torus a simple closed curve separates. A stretch
//! with the right sides of two different loops at its ends then proves that
//! no region has both on its boundary, so every layout is decided there.
//!
//! A walk that runs along an edge, touches one, or passes a vertex or a
//! second crossing within the guard band is given up for the next one.

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::Unsure;
use super::scene::{Bx, Face, Scene, clip, extent};
use super::track::Track;
use crate::boolean::locate::Loc;
use crate::boolean::model::{boxes_overlap, curve_box};
use crate::geom::{Curve, Fr, Surface, TAU, norm_angle, torus_uv};
use crate::geom_meet::{CurveMeet, Rel, curve_in_surface, curve_meet};
use crate::numeric::{EPS_OFF, Mag, mag, same_point};
use crate::ssi::metric::{Angle, turning};

/// Places along an edge walked from and to, as fractions of its range.
const PLACES: [f64; 5] = [0.5, 0.27, 0.71, 0.12, 0.89];
/// Heights between two points at which a walk turns.
const SHARES: [f64; 4] = [0.0, 1.0, 0.45, 0.8];
/// Walks tried for one question.
const MAX_WALKS: usize = 64;
/// Least sine of the angle between a walk and an edge it crosses.
const CROSSING: f64 = 1e-6;

/// One plane section of the carrier, walked along its parameter.
struct Leg {
    curve: Curve,
    t0: f64,
    t1: f64,
    /// A plane that holds the leg.
    plane: Fr,
    bx: Bx,
}

impl Leg {
    fn new(curve: Curve, t0: f64, t1: f64, plane: Fr) -> Leg {
        Leg {
            curve,
            t0,
            t1,
            plane,
            bx: curve_box(&curve, t0, t1, false),
        }
    }

    /// From `a` to `b` in the plane through them with direction `up`.
    fn segment(a: Vec3, b: Vec3, up: Vec3) -> Option<Leg> {
        let d = (b - a).normalized()?;
        let z = d.cross(up).normalized()?;
        let plane = Fr {
            o: a,
            x: d,
            y: z.cross(d),
            z,
        };
        Some(Leg::new(
            Curve::Line { o: a, d },
            0.0,
            (b - a).norm(),
            plane,
        ))
    }

    /// Counterclockwise in the frame, from its x axis through `sweep`.
    fn arc(frame: Fr, r: f64, sweep: f64) -> Leg {
        Leg::new(Curve::Circle(frame, r), 0.0, sweep, frame)
    }

    /// The box lies on one side of the leg's plane.
    fn misses(&self, b: Bx) -> bool {
        let n = self.plane.z;
        let (c, h) = ((b.0 + b.1) * 0.5, (b.1 - b.0) * 0.5);
        let spread = n.x.abs() * h.x + n.y.abs() * h.y + n.z.abs() * h.z;
        (c - self.plane.o).dot(n).abs() > spread + 2.0 * EPS_OFF
            || !boxes_overlap(b, self.bx, 2.0 * EPS_OFF)
    }

    fn direction(&self, t: f64) -> Vec3 {
        match self.curve {
            Curve::Line { d, .. } => d,
            Curve::Circle(f, _) | Curve::Ellipse(f, ..) => {
                let (s, c) = kcore::math::sincos(t);
                f.y * c - f.x * s
            }
        }
    }

    /// Place of a point of the leg along it.
    fn place(&self, p: Vec3) -> f64 {
        let t = self.curve.param(p);
        if !self.curve.is_closed() {
            return t;
        }
        // Points at the start may come out a turn later.
        let past = norm_angle(t - self.t0);
        if past > self.t1 - self.t0 && past - (self.t1 - self.t0) > TAU - past {
            self.t0
        } else {
            self.t0 + past
        }
    }
}

/// A route without the legs whose ends coincide to rounding, which come out
/// with no length or as whole turns; `None` when nothing is left, or when a
/// leg is too close to either to be told.
fn proper(legs: Vec<Leg>) -> Option<Vec<Leg>> {
    let mut out = Vec::with_capacity(legs.len());
    for leg in legs {
        let size = leg.curve.radius_scale();
        let length = (leg.t1 - leg.t0) * size;
        let rest = if leg.curve.is_closed() {
            (TAU - (leg.t1 - leg.t0)) * size
        } else {
            f64::INFINITY
        };
        let scale = 1.0 + leg.bx.0.norm().max(leg.bx.1.norm());
        if length.min(rest) > 1e-6 * size.max(1.0) {
            out.push(leg);
        } else if length.min(rest) > 1e-12 * scale {
            return None;
        }
    }
    (!out.is_empty()).then_some(out)
}

/// A crossing of a walk with a use of an edge.
#[derive(Clone, Copy)]
struct Crossing {
    /// Index among the face's uses.
    pass: usize,
    at: Vec3,
    /// Leg, and place along it.
    place: (usize, f64),
    /// The walk comes from the left of the boundary (and leaves to the
    /// right) or the other way round.
    from_left: bool,
}

/// One use of an edge by the face.
struct Pass {
    edge: usize,
    forward: bool,
    lp: usize,
}

/// A place on a loop: a use, a parameter and the point.
#[derive(Clone, Copy)]
struct Anchor {
    pass: usize,
    t: f64,
    p: Vec3,
}

struct Walker<'a> {
    scene: &'a Scene<'a>,
    face: &'a Face,
    surf: &'a Surface,
    passes: Vec<Pass>,
}

impl<'a> Walker<'a> {
    fn new(scene: &'a Scene<'a>, f: usize) -> Result<Walker<'a>, Unsure> {
        let loops = scene.brep.faces[f].loops.iter().enumerate();
        let passes = loops
            .flat_map(|(lp, l)| {
                l.uses.iter().map(move |u| Pass {
                    edge: u.edge.0,
                    forward: u.sense == Sense::Forward,
                    lp,
                })
            })
            .collect();
        let face = &scene.faces[f];
        Ok(Walker {
            scene,
            face,
            surf: face.surf()?,
            passes,
        })
    }

    fn anchor(&self, pass: usize, place: usize) -> Anchor {
        let edge = &self.scene.edges[self.passes[pass].edge];
        let t = edge.t0 + (edge.t1 - edge.t0) * PLACES[place];
        Anchor {
            pass,
            t,
            p: edge.eval(t),
        }
    }

    /// The uses below `end`, the one with its middle nearest to `p` first:
    /// a walk to it passes the fewest others.
    fn nearest_first(&self, p: Vec3, end: usize) -> Vec<usize> {
        let away = |pass: &usize| (self.anchor(*pass, 0).p - p).norm_sq();
        let first = (0..end).min_by(|a, b| away(a).total_cmp(&away(b)));
        let rest = (0..end).filter(|&pass| Some(pass) != first);
        first.into_iter().chain(rest).collect()
    }

    /// The crossing at parameter `t` of a use with the direction `d`; `None`
    /// when it is too shallow to tell the sides.
    fn cross(
        &self,
        pass: usize,
        t: f64,
        at: Vec3,
        d: Vec3,
        place: (usize, f64),
    ) -> Option<Crossing> {
        let Pass { edge, forward, .. } = self.passes[pass];
        let along = self.scene.edges[edge].heading(t)?;
        let left = self.surf.normal_at(at).cross(along).normalized()?;
        let turned = forward == self.face.forward;
        let rise = left.dot(d) * if turned { 1.0 } else { -1.0 };
        (rise.abs() >= CROSSING).then_some(Crossing {
            pass,
            at,
            place,
            from_left: rise < 0.0,
        })
    }

    /// All crossings of a walk in order, starting and ending with those at
    /// the anchors it runs between; `None` when some cannot be told.
    fn crossings(&self, legs: &[Leg], ends: [Option<Anchor>; 2]) -> Option<Vec<Crossing>> {
        let last = legs.len().checked_sub(1)?;
        let mut out: Vec<Crossing> = Vec::new();
        for (anchor, k, s) in [(ends[0], 0, legs[0].t0), (ends[1], last, legs[last].t1)] {
            if let Some(a) = anchor {
                out.push(self.cross(a.pass, a.t, a.p, legs[k].direction(s), (k, s))?);
            }
        }
        for (k, leg) in legs.iter().enumerate() {
            let joint = (k > 0).then(|| leg.curve.eval(leg.t0));
            for (pass, Pass { edge: e, .. }) in self.passes.iter().enumerate() {
                let edge = &self.scene.edges[*e];
                if leg.misses(edge.bx) {
                    continue;
                }
                for (t, p) in self.meets(*e, leg)? {
                    match mag(leg.curve.dist_span(p, leg.t0, leg.t1, false)) {
                        Mag::Off => continue,
                        Mag::On => {}
                        Mag::Ambiguous => return None,
                    }
                    let own = |a: &&Anchor| self.passes[a.pass].edge == *e;
                    let mut known = false;
                    for a in ends.iter().flatten().filter(own) {
                        match same_point(a.p, p) {
                            Mag::On => known = true,
                            Mag::Off => {}
                            Mag::Ambiguous => return None,
                        }
                    }
                    if known {
                        continue;
                    }
                    let mut vertices = edge.verts.into_iter().flatten();
                    let near = |q: Vec3| same_point(q, p) != Mag::Off;
                    if vertices.any(|v| near(self.scene.points[v])) || joint.is_some_and(near) {
                        return None;
                    }
                    let s = leg.place(p);
                    out.push(self.cross(pass, t, p, leg.direction(s), (k, s))?);
                }
            }
        }
        out.sort_by(|a, b| {
            let (x, y) = (a.place, b.place);
            x.0.cmp(&y.0).then(x.1.total_cmp(&y.1))
        });
        let apart = |w: &[Crossing]| same_point(w[0].at, w[1].at) == Mag::Off;
        out.windows(2).all(apart).then_some(out)
    }

    /// Where an edge passes the plane of a leg, as far as it may matter to
    /// the leg; `None` when it runs along the plane or touches it.
    fn meets(&self, e: usize, leg: &Leg) -> Option<Vec<(f64, Vec3)>> {
        let edge = &self.scene.edges[e];
        let plane = Surface::Plane(leg.plane);
        match &edge.curve {
            Track::Plain(c) => {
                let ext = extent(edge.bx);
                if curve_in_surface(c, &plane, &ext) != Rel::No {
                    return None;
                }
                let CurveMeet::Points(points) = curve_meet(c, &plane, &ext) else {
                    return None;
                };
                let mut out = Vec::new();
                for (p, _) in points {
                    match edge.near(p) {
                        Mag::On => out.push((edge.foot(p), p)),
                        Mag::Off => {}
                        Mag::Ambiguous => return None,
                    }
                }
                Some(out)
            }
            Track::Section(m) => {
                let matters = |p: Vec3| clip((p, p), leg.bx, 1e-3 + 2.0 * EPS_OFF).is_some();
                let ts = m.plane_roots(leg.plane.o, leg.plane.z, EPS_OFF, &matters)?;
                Some(ts.into_iter().map(|t| (t, m.eval(t))).collect())
            }
        }
    }

    /// Walks from one point of the carrier to another.
    fn routes(&self, a: Vec3, b: Vec3) -> Vec<Vec<Leg>> {
        let mut out: Vec<Vec<Leg>> = Vec::new();
        match *self.surf {
            Surface::Plane(fr) => out.extend(Leg::segment(a, b, fr.z).map(|l| vec![l])),
            Surface::Cyl(..) | Surface::Cone(_) => {
                // Climb, turn at one height, climb again: at the height of
                // either end, or between where the ends lie on parallels
                // that are edges.
                for share in SHARES {
                    let level = a + (b - a) * share;
                    let (p, q) = (self.corner(level, a), self.corner(level, b));
                    for way in [1.0, -1.0] {
                        let legs = [
                            self.ruling(a, p),
                            self.parallel(p, q, way),
                            self.ruling(q, b),
                        ];
                        out.push(legs.into_iter().flatten().collect());
                    }
                }
            }
            Surface::Sphere(fr, r) => {
                let (p, q) = (a - fr.o, b - fr.o);
                if let (Some(x), Some(z)) = (p.normalized(), p.cross(q).normalized())
                    && p.cross(q).norm() > 1e-6 * r * r
                {
                    for z in [z, -z] {
                        let frame = Fr {
                            o: fr.o,
                            x,
                            y: z.cross(x),
                            z,
                        };
                        out.push(vec![Leg::arc(frame, r, frame.angle_of(b))]);
                    }
                }
            }
            Surface::Torus(fr, big, _) => {
                let ((ua, va), (ub, vb)) = (torus_uv(&fr, big, a), torus_uv(&fr, big, b));
                for (share, way, tube) in SHARES.into_iter().flat_map(|s| {
                    [
                        (s, 1.0, 1.0),
                        (s, -1.0, 1.0),
                        (s, 1.0, -1.0),
                        (s, -1.0, -1.0),
                    ]
                }) {
                    let u = ua + way * norm_angle(way * (ub - ua)) * share;
                    let v = va + tube * norm_angle(tube * (vb - va)) * share;
                    out.extend(self.torus_parallel(v, ua, ub, way).map(|round| {
                        let (p, q) = (
                            self.meridian(ua, va, v, tube),
                            self.meridian(ub, v, vb, tube),
                        );
                        vec![p, round, q]
                    }));
                    let ends = (
                        self.torus_parallel(va, ua, u, way),
                        self.torus_parallel(vb, u, ub, way),
                    );
                    if let (Some(p), Some(q)) = ends {
                        out.push(vec![p, self.meridian(u, va, vb, tube), q]);
                    }
                }
            }
        }
        out.into_iter().filter_map(proper).collect()
    }

    /// The point at the height of `h` on the ruling of `u`.
    fn corner(&self, h: Vec3, u: Vec3) -> Vec3 {
        let (fr, along, r) = self.ruling_of(u);
        let up = fr.z.dot(along);
        let base = fr.o + r;
        base + along * ((h - base).dot(fr.z) / up)
    }

    /// The ruling through a point of a cylinder or cone: the frame, its unit
    /// direction and its point at height zero, from the frame's origin.
    fn ruling_of(&self, p: Vec3) -> (Fr, Vec3, Vec3) {
        let fr = *self.surf.frame();
        let l = fr.local(p);
        let radial = (fr.x * l.x + fr.y * l.y).normalized().unwrap_or(fr.x);
        match *self.surf {
            Surface::Cone(c) => {
                let sign = if c.srad(l.z) < 0.0 { -1.0 } else { 1.0 };
                let along = radial * (sign * c.sa) + fr.z * c.ca;
                (fr, along, radial * (sign * c.r))
            }
            Surface::Cyl(_, r) => (fr, fr.z, radial * r),
            _ => (fr, fr.z, radial),
        }
    }

    /// The part of a ruling between two of its points.
    fn ruling(&self, a: Vec3, b: Vec3) -> Option<Leg> {
        let normal = self.surf.normal_at(a);
        Leg::segment(a, b, normal)
    }

    /// The arc of a parallel between two points of one height, turning in
    /// the sense `way`.
    fn parallel(&self, a: Vec3, b: Vec3, way: f64) -> Option<Leg> {
        let fr = self.surf.frame();
        let o = fr.o + fr.z * (a - fr.o).dot(fr.z);
        let x = (a - o).normalized()?;
        let z = fr.z * way;
        let frame = Fr {
            o,
            x,
            y: z.cross(x),
            z,
        };
        Some(Leg::arc(frame, (a - o).norm(), frame.angle_of(b)))
    }

    /// A parallel of the torus at tube angle `v`, between two longitudes;
    /// none where its plane touches the torus.
    fn torus_parallel(&self, v: f64, from: f64, to: f64, way: f64) -> Option<Leg> {
        let Surface::Torus(fr, big, small) = *self.surf else {
            return None;
        };
        let (s, c) = kcore::math::sincos(v);
        let x = fr.radial(from);
        let z = fr.z * way;
        let frame = Fr {
            o: fr.o + fr.z * (small * s),
            x,
            y: z.cross(x),
            z,
        };
        let sweep = norm_angle(way * (to - from));
        (c.abs() >= 1e-3).then(|| Leg::arc(frame, big + small * c, sweep))
    }

    /// The meridian of the torus at longitude `u`, between two tube angles.
    fn meridian(&self, u: f64, from: f64, to: f64, way: f64) -> Leg {
        let (fr, big, small) = match *self.surf {
            Surface::Torus(fr, big, small) => (fr, big, small),
            ref other => (*other.frame(), 0.0, 1.0),
        };
        let (s, c) = kcore::math::sincos(from);
        let out = fr.radial(u);
        let x = out * c + fr.z * s;
        let y = (fr.z * c - out * s) * way;
        let frame = Fr {
            o: fr.o + out * big,
            x,
            y,
            z: x.cross(y),
        };
        Leg::arc(frame, small, norm_angle(way * (to - from)))
    }

    /// A line of the carrier through a point, from one open end of the
    /// carrier to the other, past everything the face reaches; none on a
    /// closed carrier.
    fn line_through(&self, a: Anchor) -> Option<Leg> {
        let past = 1.0 + 2.0 * (self.face.bx.1 - self.face.bx.0).norm();
        match *self.surf {
            Surface::Plane(fr) => {
                let along = self.scene.edges[self.passes[a.pass].edge].heading(a.t)?;
                let d = fr.z.cross(along).normalized()?;
                Leg::segment(a.p - d * past, a.p + d * past, fr.z)
            }
            Surface::Cyl(..) => {
                let (_, d, _) = self.ruling_of(a.p);
                self.ruling(a.p - d * past, a.p + d * past)
            }
            Surface::Cone(c) => {
                // The nappe's other end is the apex, which the form check
                // keeps away from the face.
                let apex = c.apex();
                let d = (a.p - apex).normalized()?;
                let normal = self.surf.normal_at(a.p);
                Leg::segment(apex, a.p + d * past, normal)
            }
            _ => None,
        }
    }
}

/// Certified location of a point on or near the carrier of face `f`.
pub(super) fn locate(scene: &Scene<'_>, f: usize, p: Vec3) -> Result<Loc, Unsure> {
    let face = &scene.faces[f];
    if face.edges.is_empty() {
        return Ok(Loc::Interior);
    }
    for &e in &face.edges {
        let edge = &scene.edges[e];
        if clip((p, p), edge.bx, EPS_OFF).is_none() {
            continue;
        }
        match edge.near(p) {
            Mag::Off => {}
            Mag::On => return Ok(Loc::Boundary),
            Mag::Ambiguous => return Err(Unsure::at("point near a face boundary", p)),
        }
    }
    let walker = Walker::new(scene, f)?;
    let surf = *walker.surf;
    let p = surf.project(p);
    if let Surface::Cone(c) = surf {
        let height = |q: Vec3| c.srad(c.f.local(q).z);
        if height(p) * height(walker.anchor(0, 0).p) <= 0.0 {
            return Ok(Loc::Outside);
        }
    }
    let mut tried = 0;
    let order = walker.nearest_first(p, walker.passes.len());
    for place in 0..PLACES.len() {
        for &pass in &order {
            let to = walker.anchor(pass, place);
            for legs in walker.routes(p, to.p) {
                tried += 1;
                if let Some([first, ..]) = walker.crossings(&legs, [None, Some(to)]).as_deref() {
                    return Ok(if first.from_left {
                        Loc::Interior
                    } else {
                        Loc::Outside
                    });
                }
            }
            if tried >= MAX_WALKS {
                return Err(Unsure::at("point in face: every walk degenerate", p));
            }
        }
    }
    Err(Unsure::at("point in face: every walk degenerate", p))
}

/// Classes of uses whose left sides are known to lie in one region.
struct Joined(Vec<usize>);

impl Joined {
    fn root(&self, mut x: usize) -> usize {
        while self.0[x] != x {
            x = self.0[x];
        }
        x
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        self.0[a.max(b)] = a.min(b);
    }
}

/// A loop that keeps the loops of face `f` from bounding one region, with a
/// point of it. The loops are certified disjoint and simple but for vertices
/// they pass twice.
pub(super) fn misplaced_loop(scene: &Scene<'_>, f: usize) -> Result<Option<(usize, Vec3)>, Unsure> {
    let walker = Walker::new(scene, f)?;
    let surf = *walker.surf;
    let face = &scene.faces[f];
    let passes = &walker.passes;
    let blame = |c: &Crossing| Ok(Some((passes[c.pass].lp, c.at)));
    // The left side of a loop is one region past every vertex it passes
    // once.
    let mut joined = Joined((0..passes.len()).collect());
    let mut visits: Vec<usize> = Vec::new();
    let mut corners: Vec<(usize, [usize; 2])> = Vec::new();
    let mut first = 0;
    for (l, edges) in face.loops.iter().enumerate() {
        for k in 0..edges.len() {
            if let Some(v) = scene.exit(f, l, k) {
                visits.push(v);
                corners.push((v, [first + k, first + (k + 1) % edges.len()]));
            }
        }
        first += edges.len();
    }
    visits.sort_unstable();
    let twice = |v: usize| {
        let at = visits.partition_point(|&x| x < v);
        visits.get(at + 1) == Some(&v)
    };
    let mut simple = true;
    for &(v, [a, b]) in &corners {
        if twice(v) {
            simple = false;
        } else {
            joined.join(a, b);
        }
    }
    let torus = matches!(surf, Surface::Torus(..));
    for pass in 1..passes.len() {
        // All uses before this one are joined.
        let near = walker.nearest_first(walker.anchor(pass, 0).p, pass)[0];
        let mut tried = 0;
        'walks: for places in 0..PLACES.len() * PLACES.len() {
            if joined.root(pass) == joined.root(0) {
                break;
            }
            let from = walker.anchor(pass, places % PLACES.len());
            let to = walker.anchor(near, places / PLACES.len());
            for legs in walker.routes(from.p, to.p) {
                if tried >= MAX_WALKS || joined.root(pass) == joined.root(0) {
                    break 'walks;
                }
                tried += 1;
                let Some(met) = walker.crossings(&legs, [Some(from), Some(to)]) else {
                    continue;
                };
                for w in met.windows(2) {
                    match (w[0].from_left, w[1].from_left) {
                        // Left behind on the left, reached from the left.
                        (false, true) => joined.join(w[0].pass, w[1].pass),
                        (true, false) => {
                            let two = passes[w[0].pass].lp != passes[w[1].pass].lp;
                            if two && simple && !torus {
                                return blame(&w[1]);
                            }
                        }
                        _ => return blame(&w[1]),
                    }
                }
            }
        }
        if joined.root(pass) != joined.root(0) {
            return Err(Unsure::at(
                "loops of one face not joined",
                walker.anchor(pass, 0).p,
            ));
        }
    }
    if let Surface::Torus(fr, big, _) = surf {
        return turns(&walker, &fr, big);
    }
    if surf.is_closed() {
        return Ok(None);
    }
    for place in 0..PLACES.len() {
        for pass in 0..passes.len().min(MAX_WALKS) {
            let Some(leg) = walker.line_through(walker.anchor(pass, place)) else {
                continue;
            };
            let met = walker.crossings(&[leg], [None, None]);
            if let Some([first, .., last]) = met.as_deref() {
                return if first.from_left {
                    blame(first)
                } else if !last.from_left {
                    blame(last)
                } else {
                    Ok(None)
                };
            }
        }
    }
    Err(Unsure::at("open end of a face", face.bx.0))
}

/// On a torus: whether the loops together turn about the axis or around the
/// tube.
fn turns(walker: &Walker<'_>, fr: &Fr, big: f64) -> Result<Option<(usize, Vec3)>, Unsure> {
    let at = walker.anchor(0, 0).p;
    let angles = [
        Angle::Longitude {
            o: fr.o,
            x: fr.x,
            y: fr.y,
        },
        Angle::Tube {
            o: fr.o,
            z: fr.z,
            major: big,
        },
    ];
    for angle in angles {
        let mut sum = 0.0;
        for pass in &walker.passes {
            let edge = &walker.scene.edges[pass.edge];
            let (turn, _) = turning(edge, (edge.t0, edge.t1), angle)
                .ok_or(Unsure::at("turns of an edge about a torus", edge.mid()))?;
            sum += if pass.forward { turn } else { -turn };
        }
        if sum.abs() > 0.5 * TAU {
            return Ok(Some((0, at)));
        }
    }
    Ok(None)
}
