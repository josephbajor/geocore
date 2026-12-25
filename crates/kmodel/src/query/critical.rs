//! Every pair of points at which the distance between two carriers can have
//! a local minimum.
//!
//! At a minimum of `|x − y|` with `x` and `y` inside their faces or edges
//! and `x ≠ y`, the line `xy` is normal to both carriers. A cylinder, sphere
//! or torus is the set of points at its radius from a *skeleton* (axis,
//! center, spine circle) and each of its normals meets the skeleton at a
//! right angle; an edge is its own skeleton with radius zero. So a common
//! normal of two such carriers joins a critical pair of their skeletons, and
//! the surface points lie at `± radius` along it. Planes and cones enter by
//! their normals: a cone's normals along one ruling are parallel, so its
//! common normals with lines and other cones follow from directions alone.
//!
//! That leaves equations in one angle for circles, ellipses and tori
//! (trigonometric, of degree at most six once squared), whose zeros are
//! covered by [`super::cover`]; everything else is closed form. An edge on an
//! intersection curve against a point, line, plane, circle or cone is one
//! equation along the curve ([`super::along`]), against another such edge or
//! an ellipse a search in two parameters ([`super::arcs`]).
//!
//! *Continua.* When a whole curve of pairs is critical (parallel axes,
//! coaxial circles), the distance is constant along it. A continuum that
//! crosses the boundary of a face or edge attains its value there, where
//! the lower-dimensional pair finds it; one that does not lies inside or
//! outside as a whole, so one sample decides it. Continua along straight
//! lines always leave a bounded face and are omitted.

use super::along::section_pairs;
use super::cover::{Angles, Cover, Trig, along, cover};
use super::index::{EdgeData, FaceData};
use super::track::{Strand, Track};
use crate::geom::{ConeG, Curve, Fr, Surface, TAU};
use crate::numeric::{ipt, ispan, isqrt};
use kcore::interval::Interval;
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;

/// Half-width, in length along the curve, at which critical parameters are
/// taken as located.
pub(super) const FLOOR: f64 = 1e-10;
/// Initial cells per range.
const START: usize = 12;

/// `o + a cos t + b sin t` over `range`, `a ⟂ b`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Conic {
    /// Center.
    pub o: Vec3,
    /// Vector at `t = 0`.
    pub a: Vec3,
    /// Vector at `t = π/2`.
    pub b: Vec3,
    /// Parameter range.
    pub range: (f64, f64),
    /// Equal radii.
    pub circle: bool,
}

impl Conic {
    pub(super) fn at(&self, t: f64) -> Vec3 {
        let (s, c) = sincos(t);
        self.o + self.a * c + self.b * s
    }

    pub(super) fn tangent(&self, t: f64) -> Vec3 {
        let (s, c) = sincos(t);
        self.b * c - self.a * s
    }

    pub(super) fn speed(&self) -> f64 {
        self.a.norm().max(self.b.norm())
    }
}

/// One nappe of a cone: points `apex + s (sa·m + ca·w)`, `s > 0`, `m ⟂ w`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Nappe {
    pub apex: Vec3,
    pub x: Vec3,
    pub y: Vec3,
    pub w: Vec3,
    pub sa: f64,
    pub ca: f64,
}

impl Nappe {
    fn of(c: &ConeG, nappe: f64) -> Nappe {
        Nappe {
            apex: c.apex(),
            x: c.f.x,
            y: c.f.y,
            w: c.f.z * nappe,
            sa: c.sa,
            ca: c.ca,
        }
    }

    /// Ruling direction and outward normal for the unit radial `m`.
    fn ruling(&self, m: Vec3) -> (Vec3, Vec3) {
        (
            m * self.sa + self.w * self.ca,
            m * self.ca - self.w * self.sa,
        )
    }

    fn radial(&self, p: Vec3) -> Vec3 {
        let r = p - self.apex;
        self.x * r.dot(self.x) + self.y * r.dot(self.y)
    }

    /// Unit radials whose normal is perpendicular to `d` (at most two).
    fn normal_to(&self, d: Vec3) -> Vec<Vec3> {
        let (dx, dy) = (d.dot(self.x), d.dot(self.y));
        let amplitude = self.ca * (dx * dx + dy * dy).sqrt();
        let k = self.sa * d.dot(self.w);
        if amplitude <= 1e-14 || k.abs() > amplitude * (1.0 + 1e-12) {
            return Vec::new();
        }
        let ratio = (k / amplitude).clamp(-1.0, 1.0);
        let half = atan2((1.0 - ratio * ratio).max(0.0).sqrt(), ratio);
        let phase = atan2(dy, dx);
        [phase - half, phase + half]
            .map(|u| {
                let (s, c) = sincos(u);
                self.x * c + self.y * s
            })
            .to_vec()
    }
}

/// Skeleton of a carrier.
#[derive(Debug, Clone)]
pub(super) enum Skeleton {
    Point(Vec3),
    Line {
        o: Vec3,
        d: Vec3,
    },
    Conic(Conic),
    Plane {
        o: Vec3,
        n: Vec3,
    },
    Cone(Nappe),
    /// An arc of an intersection curve or a spline.
    Section(Strand),
}

/// A carrier as the points at distance `r` from its skeleton.
#[derive(Debug, Clone)]
pub(super) struct Carrier {
    pub skeleton: Skeleton,
    pub r: f64,
}

impl Carrier {
    pub(super) fn point(p: Vec3) -> Carrier {
        Carrier {
            skeleton: Skeleton::Point(p),
            r: 0.0,
        }
    }

    pub(super) fn edge(e: &EdgeData) -> Carrier {
        let conic = |f: &Fr, a: f64, b: f64| {
            Skeleton::Conic(Conic {
                o: f.o,
                a: f.x * a,
                b: f.y * b,
                range: e.range,
                circle: a == b,
            })
        };
        Carrier {
            skeleton: match e.curve {
                Track::Plain(Curve::Line { o, d }) => Skeleton::Line { o, d },
                Track::Plain(Curve::Circle(f, r)) => conic(&f, r, r),
                Track::Plain(Curve::Ellipse(f, a, b)) => conic(&f, a, b),
                Track::Section(ref m) => Skeleton::Section(m.clone()),
            },
            r: 0.0,
        }
    }

    /// `None` for a spline, which has no skeleton.
    pub(super) fn face(f: &FaceData) -> Option<Carrier> {
        let (skeleton, r) = match *f.surf.plain()? {
            Surface::Plane(fr) => (Skeleton::Plane { o: fr.o, n: fr.z }, 0.0),
            Surface::Cyl(fr, r) => (Skeleton::Line { o: fr.o, d: fr.z }, r),
            Surface::Sphere(fr, r) => (Skeleton::Point(fr.o), r),
            Surface::Cone(c) => (Skeleton::Cone(Nappe::of(&c, f.nappe)), 0.0),
            Surface::Torus(fr, big, small) => (
                Skeleton::Conic(Conic {
                    o: fr.o,
                    a: fr.x * big,
                    b: fr.y * big,
                    range: (0.0, TAU),
                    circle: true,
                }),
                small,
            ),
        };
        Some(Carrier { skeleton, r })
    }
}

/// A candidate pair on the two carriers. The distance of the critical pair
/// it stands for differs from `|a − b|` by at most `slack`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Pair {
    pub a: Vec3,
    pub b: Vec3,
    pub slack: f64,
}

/// Candidates of one pair of carriers.
pub(super) struct Out<'a> {
    pairs: &'a mut Vec<Pair>,
    ra: f64,
    pub(super) rb: f64,
    swap: bool,
    pub(super) resolved: bool,
}

/// A unit vector perpendicular to `t` (to anything for a zero vector).
fn perpendicular(t: Vec3) -> Vec3 {
    let c = t.to_array().map(f64::abs);
    let pick = if c[0] <= c[1] && c[0] <= c[2] {
        Vec3::new(1.0, 0.0, 0.0)
    } else if c[1] <= c[2] {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    t.cross(pick).normalized().unwrap_or(pick)
}

impl Out<'_> {
    /// The surface points along the common normal `e` through the skeleton
    /// points `ca`, `cb`.
    pub(super) fn emit(&mut self, ca: Vec3, cb: Vec3, e: Vec3, slack: f64) {
        let signs = |r: f64| {
            if r > 0.0 {
                &[1.0, -1.0][..]
            } else {
                &[0.0][..]
            }
        };
        for &i in signs(self.ra) {
            for &j in signs(self.rb) {
                let (x, y) = (ca + e * (i * self.ra), cb + e * (j * self.rb));
                let (a, b) = if self.swap { (y, x) } else { (x, y) };
                self.pairs.push(Pair { a, b, slack });
            }
        }
    }

    /// Emit along the common normal of two skeleton curves with tangents
    /// `ta`, `tb` (zero for a point) at `ca`, `cb`, located to `blur`.
    pub(super) fn join(&mut self, ca: Vec3, cb: Vec3, ta: Vec3, tb: Vec3, blur: f64) {
        let slack = 2.0 * blur;
        if self.ra == 0.0 && self.rb == 0.0 {
            return self.emit(ca, cb, Vec3::new(0.0, 0.0, 0.0), slack);
        }
        let (ta, tb) = (
            ta.normalized().unwrap_or(ta * 0.0),
            tb.normalized().unwrap_or(tb * 0.0),
        );
        let cross = ta.cross(tb);
        if cross.norm() > 1e-3
            && let Some(e) = cross.normalized()
        {
            return self.emit(ca, cb, e, slack);
        }
        let mut diff = cb - ca;
        for t in [ta, tb] {
            diff = diff - t * diff.dot(t);
        }
        let gap = diff.norm();
        let r = self.ra.max(self.rb);
        // The direction is off by `blur / gap`, the value by its square.
        if gap > 1e-12 * (1.0 + r)
            && r * (blur / gap) * (blur / gap) <= 0.1 * FLOOR
            && let Some(e) = diff.normalized()
        {
            return self.emit(ca, cb, e, slack);
        }
        if blur > 0.0 {
            self.resolved = false;
        }
        let t = if ta.norm() > 0.5 { ta } else { tb };
        self.emit(ca, cb, perpendicular(t), slack);
    }
}

/// Collect every critical pair of two carriers; `false` when the critical
/// parameters could not all be enclosed. Pairs at least `within` apart may
/// be left out.
pub(super) fn critical_pairs(a: &Carrier, b: &Carrier, within: f64, pairs: &mut Vec<Pair>) -> bool {
    let rank = |s: &Skeleton| match s {
        Skeleton::Point(_) => 0,
        Skeleton::Line { .. } => 1,
        Skeleton::Conic(_) => 2,
        Skeleton::Plane { .. } => 3,
        Skeleton::Cone(_) => 4,
        // First, so that its partner's radius is the second one.
        Skeleton::Section(_) => -1,
    };
    let swap = rank(&a.skeleton) > rank(&b.skeleton);
    let (a, b) = if swap { (b, a) } else { (a, b) };
    let mut out = Out {
        pairs,
        ra: a.r,
        rb: b.r,
        swap,
        resolved: true,
    };
    let zero = Vec3::new(0.0, 0.0, 0.0);
    match (&a.skeleton, &b.skeleton) {
        (Skeleton::Section(m), other) => section_pairs(&mut out, m, other, within),
        (&Skeleton::Point(p), &Skeleton::Point(q)) => out.join(p, q, zero, zero, 0.0),
        (&Skeleton::Point(p), &Skeleton::Line { o, d }) => {
            out.join(p, o + d * (p - o).dot(d), zero, d, 0.0);
        }
        (&Skeleton::Point(p), &Skeleton::Plane { o, n }) => {
            out.emit(p, p - n * (p - o).dot(n), n, 0.0);
        }
        (&Skeleton::Point(p), Skeleton::Conic(c)) => point_conic(&mut out, p, c),
        (&Skeleton::Point(p), Skeleton::Cone(k)) => {
            let m = k.radial(p).normalized().unwrap_or(k.x);
            for m in [m, -m] {
                cone_foot(&mut out, p, k, m, 0.0);
            }
        }
        (&Skeleton::Line { o, d }, &Skeleton::Line { o: q, d: e }) => {
            if let Some((x, y, n)) = skew(o, d, q, e) {
                out.emit(x, y, n, 0.0);
            }
        }
        (&Skeleton::Line { o, d }, Skeleton::Conic(c)) => line_conic(&mut out, o, d, c),
        (&Skeleton::Line { o, d }, Skeleton::Cone(k)) => {
            for m in k.normal_to(d) {
                let (g, n) = k.ruling(m);
                if let Some((x, y, _)) = skew(o, d, k.apex, g)
                    && (y - k.apex).dot(g) > 0.0
                {
                    out.emit(x, y, n, 0.0);
                }
            }
        }
        (Skeleton::Conic(c), Skeleton::Conic(k)) => {
            if k.circle {
                conic_circle(&mut out, c, k);
            } else if c.circle {
                out.swap = !out.swap;
                (out.ra, out.rb) = (out.rb, out.ra);
                conic_circle(&mut out, k, c);
            } else {
                // Two ellipses: see `super::clearance`.
                out.resolved = false;
            }
        }
        (Skeleton::Conic(c), &Skeleton::Plane { o, n }) => {
            let (p, q) = (n.dot(c.a), n.dot(c.b));
            let base = if (p * p + q * q).sqrt() <= 1e-15 * c.speed() {
                0.3
            } else {
                atan2(q, p)
            };
            for t in [base, base + 0.5 * TAU] {
                let x = c.at(t);
                // The foot of the tube point, which shares the normal.
                out.emit(x, x - n * (x - o).dot(n), n, 0.0);
            }
        }
        (Skeleton::Conic(c), Skeleton::Cone(k)) => conic_cone(&mut out, c, k),
        (Skeleton::Cone(j), Skeleton::Cone(k)) => cones(&mut out, j, k),
        // The common normals of a plane with a line, a plane or a cone, if
        // any, form continua along straight lines.
        _ => {}
    }
    out.resolved
}

/// Feet of the common perpendicular of two lines and its unit direction;
/// `None` for parallel lines.
fn skew(o: Vec3, d: Vec3, q: Vec3, e: Vec3) -> Option<(Vec3, Vec3, Vec3)> {
    let n = d.cross(e);
    let s2 = n.dot(n);
    if s2 <= 1e-22 {
        return None;
    }
    let w = q - o;
    let x = o + d * (w.cross(e).dot(n) / s2);
    let y = q + e * (w.cross(d).dot(n) / s2);
    Some((x, y, n.normalized()?))
}

/// The foot of `p` on the ruling with radial `m`.
fn cone_foot(out: &mut Out<'_>, p: Vec3, k: &Nappe, m: Vec3, slack: f64) {
    let (g, n) = k.ruling(m);
    let s = (p - k.apex).dot(g);
    if s > 0.0 {
        out.emit(p, k.apex + g * s, n, slack);
    }
}

/// Rounding of a length of magnitude `size` computed between two positions:
/// slopes below it are taken as zero.
fn noise(size: f64, a: Vec3, b: Vec3) -> f64 {
    1e-14 * (size + a.norm() + b.norm())
}

fn floor(c: &Conic) -> f64 {
    FLOOR / c.speed().max(1e-300)
}

/// Emit through `join` for every cell of a cover; `flat` is the bound on
/// the derivative of the squared distance that the cover took as zero.
pub(super) fn each_cell(
    out: &mut Out<'_>,
    range: (f64, f64),
    speed: f64,
    found: Cover,
    flat: f64,
    mut visit: impl FnMut(&mut Out<'_>, f64, f64) -> Option<f64>,
) {
    match found {
        Cover::Unresolved => out.resolved = false,
        Cover::Cells(cells) => {
            for (t, h) in cells {
                visit(out, t, h * speed);
            }
        }
        Cover::All => {
            let first = out.pairs.len();
            let t = range.0 + 0.3 * (range.1 - range.0);
            let Some(d) = visit(out, t, 0.0) else { return };
            let vary = flat * (range.1 - range.0);
            let slack = if d > 0.0 {
                (vary / d).min(vary.sqrt())
            } else {
                vary.sqrt()
            };
            for p in &mut out.pairs[first..] {
                p.slack = p.slack.max(slack);
            }
        }
    }
}

fn point_conic(out: &mut Out<'_>, p: Vec3, c: &Conic) {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    if c.circle {
        let r = c.a.norm();
        let (x, y) = (c.a * (1.0 / r), c.b * (1.0 / r));
        let w = p - c.o;
        let radial = (x * w.dot(x) + y * w.dot(y)).normalized().unwrap_or(x);
        let n = x.cross(y);
        for m in [radial, -radial] {
            out.join(p, c.o + m * r, zero, n.cross(m), 0.0);
        }
        return;
    }
    from_point(out, p, c, &mut |out, t, blur| {
        out.join(p, c.at(t), zero, c.tangent(t), blur);
    });
}

/// Visit the critical points of the distance of a conic from a point.
fn from_point(
    out: &mut Out<'_>,
    p: Vec3,
    c: &Conic,
    visit: &mut dyn FnMut(&mut Out<'_>, f64, f64),
) {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let d2 = Trig::square_norm(&axes.map(|d| along(c.o, c.a, c.b, p, d)));
    let size = c.speed() + (p - c.o).norm();
    let flat = size * noise(size, c.o, p);
    let found = cover(&derivative(d2), c.range, START, flat, floor(c));
    each_cell(out, c.range, c.speed(), found, flat, |out, t, blur| {
        visit(out, t, blur);
        Some((c.at(t) - p).norm())
    });
}

/// Derivative of a trigonometric polynomial and its own derivative.
fn derivative(p: Trig) -> impl Fn(Interval) -> (Interval, Interval) {
    let (d, dd) = (p.deriv(), p.deriv().deriv());
    move |t| {
        let a = Angles::of(t);
        (d.at(&a), dd.at(&a))
    }
}

fn line_conic(out: &mut Out<'_>, o: Vec3, d: Vec3, c: &Conic) {
    let u = perpendicular(d);
    let v = d.cross(u);
    let d2 = Trig::square_norm(&[along(c.o, c.a, c.b, o, u), along(c.o, c.a, c.b, o, v)]);
    let w = c.o - o;
    let size = c.speed() + (w - d * w.dot(d)).norm();
    let flat = size * noise(size, c.o, o);
    let found = cover(&derivative(d2), c.range, START, flat, floor(c));
    each_cell(out, c.range, c.speed(), found, flat, |out, t, blur| {
        let q = c.at(t);
        let x = o + d * (q - o).dot(d);
        out.join(x, q, d, c.tangent(t), blur);
        Some((q - x).norm())
    });
}

/// `ρ(t)`, `ρ'`, `ρ''` enclosures for `ρ² = q(t)`, with `|ρ'| ≤ speed`
/// where `ρ` may vanish.
struct Radius {
    q: Trig,
    dq: Trig,
    ddq: Trig,
    x: Trig,
    y: Trig,
    speed: f64,
}

impl Radius {
    fn new(x: [Interval; 3], y: [Interval; 3], speed: f64) -> Radius {
        let q = Trig::square_norm(&[x, y]);
        Radius {
            q,
            dq: q.deriv(),
            ddq: q.deriv().deriv(),
            x: Trig::first(x[0], x[1], x[2]),
            y: Trig::first(y[0], y[1], y[2]),
            speed: speed * (1.0 + 1e-12),
        }
    }

    fn at(&self, a: &Angles) -> (Interval, Interval, Interval) {
        let (q, direct) = (self.q.at(a), self.x.at(a).square() + self.y.at(a).square());
        let q = ispan(
            q.lo().max(direct.lo()).min(q.hi()),
            q.hi().min(direct.hi()).max(q.lo()),
        );
        let rho = isqrt(q);
        let half = ipt(0.5);
        let dq = self.dq.at(a);
        let whole = ispan(f64::NEG_INFINITY, f64::INFINITY);
        let bound = ispan(-self.speed, self.speed);
        let d1 = (dq * half).checked_div(rho).map_or(bound, |d| {
            let (lo, hi) = (d.lo().max(-self.speed), d.hi().min(self.speed));
            if lo <= hi { ispan(lo, hi) } else { bound }
        });
        // ρρ'' = q''/2 − ρ'².
        let d2 = (self.ddq.at(a) * half - d1.square())
            .checked_div(rho)
            .unwrap_or(whole);
        (rho, d1, d2)
    }
}

/// `a·b`, the whole line when a factor is unbounded.
fn times(a: Interval, b: Interval) -> Interval {
    let finite = |i: Interval| i.lo().is_finite() && i.hi().is_finite();
    if finite(a) && finite(b) {
        a * b
    } else {
        ispan(f64::NEG_INFINITY, f64::INFINITY)
    }
}

/// A conic against a circle: the squared distance from a point of the conic
/// to the nearest and to the farthest point of the circle is
/// `|Q − o|² + R² ∓ 2Rρ`.
fn conic_circle(out: &mut Out<'_>, c: &Conic, k: &Conic) {
    let big = k.a.norm();
    let (x, y) = (k.a * (1.0 / big), k.b * (1.0 / big));
    let n = x.cross(y);
    let part = |d: Vec3| along(c.o, c.a, c.b, k.o, d);
    if let Some((m, off)) = upright(c, k, x, y) {
        return for_feet(out, c, k, m, off);
    }
    let radius = Radius::new(part(x), part(y), c.speed());
    let w2 = Trig::square_norm(&[part(x), part(y), part(n)]);
    let (dw, ddw) = (w2.deriv(), w2.deriv().deriv());
    let size = c.speed() + big + (c.o - k.o).norm();
    let flat = size * noise(size, c.o, k.o);
    for side in [1.0, -1.0] {
        let factor = ipt(-2.0 * side) * ipt(big);
        let f = |t: Interval| {
            let a = Angles::of(t);
            let (_, d1, d2) = radius.at(&a);
            (dw.at(&a) + d1 * factor, ddw.at(&a) + times(d2, factor))
        };
        let found = cover(&f, c.range, START, flat, floor(c));
        each_cell(out, c.range, c.speed(), found, flat, |out, t, blur| {
            circle_feet(out, c.at(t), c.tangent(t), k, side, blur)
        });
    }
}

/// The radial direction of the plane through the axis of `k` that holds the
/// conic, when there is one, and how far the conic leaves it.
fn upright(c: &Conic, k: &Conic, x: Vec3, y: Vec3) -> Option<(Vec3, f64)> {
    let flat = |v: Vec3| x * v.dot(x) + y * v.dot(y);
    let parts = [flat(c.o - k.o), flat(c.a), flat(c.b)];
    let longest = parts
        .into_iter()
        .fold(parts[0], |m, v| if v.norm() > m.norm() { v } else { m });
    let m = longest.normalized()?;
    let off: f64 = parts.iter().map(|v| (*v - m * v.dot(m)).norm()).sum();
    let size = c.speed() + (c.o - k.o).norm();
    (off <= noise(size, c.o, k.o)).then_some((m, off))
}

/// A conic in a plane through the axis of the circle `k`, as the spines of
/// two linked rings: the nearest and the farthest point of the circle are
/// the two fixed ones in that plane, so the distances are those of the conic
/// from two points. Where the conic crosses the axis the whole circle is
/// equally far, at least by its own radius; the distance has a saddle there
/// and no tube reaches that far, so no minimum is lost.
fn for_feet(out: &mut Out<'_>, c: &Conic, k: &Conic, m: Vec3, off: f64) {
    let big = k.a.norm();
    let n = k.a.cross(k.b).normalized().unwrap_or(k.a);
    for side in [1.0, -1.0] {
        let foot = k.o + m * (side * big);
        let slack = off + noise(big, k.o, c.o);
        let first = out.pairs.len();
        from_point(out, foot, c, &mut |out, t, blur| {
            out.join(c.at(t), foot, c.tangent(t), n.cross(m), blur);
        });
        for p in &mut out.pairs[first..] {
            p.slack += slack;
        }
    }
}

/// The points of the circle `k` nearest to (`side` 1) or farthest from (−1)
/// the point `q` of a curve with this tangent.
pub(super) fn circle_feet(
    out: &mut Out<'_>,
    q: Vec3,
    tangent: Vec3,
    k: &Conic,
    side: f64,
    blur: f64,
) -> Option<f64> {
    let big = k.a.norm();
    let (x, y) = (k.a * (1.0 / big), k.b * (1.0 / big));
    let n = x.cross(y);
    let size = (q - k.o).norm() + big;
    let w = q - k.o;
    let flat = x * w.dot(x) + y * w.dot(y);
    if flat.norm() > 1e-7 * big {
        let m = flat.normalized()? * side;
        let foot = k.o + m * big;
        out.join(q, foot, tangent, n.cross(m), blur);
        return Some((q - foot).norm());
    }
    // On the circle's axis every point of the circle is equally far:
    // the critical ones see the conic's tangent at a right angle.
    let (tx, ty) = (tangent.dot(x), tangent.dot(y));
    let amplitude = big * (tx * tx + ty * ty).sqrt();
    let k0 = w.dot(tangent);
    if amplitude > 1e-12 * size * size && k0.abs() <= amplitude * (1.0 + 1e-9) {
        let ratio = (k0 / amplitude).clamp(-1.0, 1.0);
        let half = atan2((1.0 - ratio * ratio).max(0.0).sqrt(), ratio);
        let phase = atan2(ty, tx);
        for u in [phase - half, phase + half] {
            let (s, cs) = sincos(u);
            let m = x * cs + y * s;
            out.join(q, k.o + m * big, tangent, n.cross(m), blur);
        }
    } else if amplitude <= 1e-12 * size * size {
        out.join(q, k.o + x * big, tangent, y, blur);
    }
    Some((w.dot(w) + big * big).sqrt())
}

/// A conic against a cone nappe: the signed distance along the near and the
/// far ruling is `± ca·ρ − sa·h`.
fn conic_cone(out: &mut Out<'_>, c: &Conic, k: &Nappe) {
    let part = |d: Vec3| along(c.o, c.a, c.b, k.apex, d);
    let radius = Radius::new(part(k.x), part(k.y), c.speed());
    let h = part(k.w);
    let dh = Trig::first(h[0], h[1], h[2]).deriv();
    let ddh = dh.deriv();
    let (ca, sa) = (ipt(k.ca), ipt(k.sa));
    let size = c.speed() + (c.o - k.apex).norm();
    let flat = noise(size, c.o, k.apex);
    for side in [1.0, -1.0] {
        let along = ca * ipt(side);
        let f = |t: Interval| {
            let a = Angles::of(t);
            let (_, d1, d2) = radius.at(&a);
            (
                d1 * along - dh.at(&a) * sa,
                times(d2, along) - ddh.at(&a) * sa,
            )
        };
        let found = cover(&f, c.range, START, flat, floor(c));
        each_cell(out, c.range, c.speed(), found, flat, |out, t, blur| {
            cone_feet(out, c.at(t), c.tangent(t), k, side, blur)
        });
    }
}

/// The foot of the point `q` of a curve with this tangent on the near
/// (`side` 1) or far (−1) ruling.
pub(super) fn cone_feet(
    out: &mut Out<'_>,
    q: Vec3,
    tangent: Vec3,
    k: &Nappe,
    side: f64,
    blur: f64,
) -> Option<f64> {
    let size = (q - k.apex).norm().max(f64::MIN_POSITIVE);
    let radial = k.radial(q);
    if radial.norm() > 1e-7 * size {
        cone_foot(out, q, k, radial.normalized()? * side, 2.0 * blur);
    } else {
        for m in k.normal_to(tangent) {
            cone_foot(out, q, k, m, 2.0 * blur);
        }
    }
    Some(1.0)
}

/// Two cone nappes: rulings with parallel normals.
fn cones(out: &mut Out<'_>, j: &Nappe, k: &Nappe) {
    let c = j.w.dot(k.w);
    let axis = j.w.cross(k.w);
    let s2 = axis.dot(axis);
    if s2 <= 1e-22 {
        // Parallel axes: the normals agree along whole rulings or nowhere.
        return;
    }
    for sign in [1.0, -1.0] {
        // e·w₁ = −sa₁ and e·w₂ = −sign·sa₂ with |e| = 1.
        let (p, q) = (-j.sa, -sign * k.sa);
        let (alpha, beta) = ((p - c * q) / s2, (q - c * p) / s2);
        let flat = j.w * alpha + k.w * beta;
        let rest = 1.0 - flat.dot(flat);
        if rest < -1e-12 {
            continue;
        }
        let gamma = (rest.max(0.0) / s2).sqrt();
        for g in [gamma, -gamma] {
            let e = flat + axis * g;
            let ma = (e + j.w * j.sa).normalized();
            let mb = (e * sign + k.w * k.sa).normalized();
            let (Some(ma), Some(mb)) = (ma, mb) else {
                continue;
            };
            let (ga, gb) = (j.ruling(ma).0, k.ruling(mb).0);
            if let Some((x, y, _)) = skew(j.apex, ga, k.apex, gb)
                && (x - j.apex).dot(ga) > 0.0
                && (y - k.apex).dot(gb) > 0.0
            {
                out.emit(x, y, e, 0.0);
            }
        }
    }
}
