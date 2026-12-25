//! The curves an arrangement runs on: lines, circles and ellipses
//! ([`Curve`]) and general intersection curves ([`SectionCurve`]), behind
//! one parametric interface.
//!
//! What a certified predicate needs of a curve is small — enclosures of
//! position and velocity over a parameter interval, the period, and the
//! curve in another frame ([`Path`]) — and everything else here is written
//! once on top of it: boxes and distances ([`arc_distance`]) by branch and
//! bound over parameter cells.
//!
//! A [`SectionCurve`] keeps the derived coefficients of its
//! [`SsiCurve`], so repeated evaluation costs no preparation, and the
//! parameter window that matters: a component that runs to infinity is only
//! followed as far as it can come near the extent it was made for.

use crate::brep::{BrepCurve, BrepSurface};
use crate::geom::{Curve, Fr, Surface, TAU, norm_angle};
use crate::geom_meet::{Extent, Rel, curve_in_surface, same_curve, same_surface};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Mag, iabs, ihull, ipt, ispan, mag};
use crate::ssi::{Prepared, Similarity, SsiCurve, metric, num::Iv, query};
use kcore::interval::Interval;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

/// A parametrized curve with certified enclosures.
pub trait Path: Clone {
    /// Point at parameter `t`.
    fn eval(&self, t: f64) -> Vec3;
    /// Enclosure of the curve over a parameter interval.
    fn ieval(&self, t: Interval) -> IVec3;
    /// Enclosure of the first derivative over a parameter interval.
    fn ideriv(&self, t: Interval) -> IVec3;
    /// Enclosures over `[a, b]` and at its middle, computed together.
    fn jet(&self, a: f64, b: f64) -> Jet {
        let t = ispan(a, b);
        Jet {
            span: self.ieval(t),
            rate: self.ideriv(t),
            mid: self.ieval(ipt(0.5 * (a + b))),
        }
    }
    /// The curve in the local coordinates of `g`, same parameter.
    fn in_frame(&self, g: &Fr) -> Self;
    /// Period of a closed curve.
    fn period(&self) -> Option<f64>;
    /// Parameter interval that matters inside `ext`: one period of a closed
    /// curve, the part of an open one within reach.
    fn window(&self, ext: &Extent) -> (f64, f64);
    /// Parameter of the point nearest `p`, for `p` on or near the curve.
    fn param(&self, p: Vec3) -> f64;
    /// The line, circle or ellipse, for closed forms.
    fn plain(&self) -> Option<Curve>;
    /// Whether the curve is closed.
    fn closed(&self) -> bool {
        self.period().is_some()
    }
}

impl Path for Curve {
    fn eval(&self, t: f64) -> Vec3 {
        Curve::eval(self, t)
    }
    fn ieval(&self, t: Interval) -> IVec3 {
        Curve::ieval(self, t)
    }
    fn ideriv(&self, t: Interval) -> IVec3 {
        Curve::ideriv(self, t)
    }
    fn in_frame(&self, g: &Fr) -> Self {
        Curve::in_frame(self, g)
    }
    fn period(&self) -> Option<f64> {
        self.is_closed().then_some(TAU)
    }
    fn window(&self, ext: &Extent) -> (f64, f64) {
        if self.is_closed() {
            return (0.0, TAU);
        }
        let tc = Curve::param(self, ext.center);
        (tc - 2.0 * ext.len, tc + 2.0 * ext.len)
    }
    fn param(&self, p: Vec3) -> f64 {
        Curve::param(self, p)
    }
    fn plain(&self) -> Option<Curve> {
        Some(*self)
    }
}

/// `t` moved into `[0, period)`.
pub fn wrap(t: f64, period: f64) -> f64 {
    if period == TAU {
        return norm_angle(t);
    }
    if !t.is_finite() {
        return 0.0;
    }
    let r = t - period * (t / period).floor();
    if r >= period || r < 0.0 { 0.0 } else { r }
}

fn meet(a: Interval, b: Interval) -> Interval {
    let (lo, hi) = (a.lo().max(b.lo()), a.hi().min(b.hi()));
    if lo <= hi { ispan(lo, hi) } else { a }
}

/// Box of the curve over `[a, b]`: the direct enclosure met with the
/// mean-value form about the middle, whose excess is quadratic in the
/// interval's length.
fn cell(c: &impl Path, a: f64, b: f64) -> IVec3 {
    let Jet { span, rate, mid } = c.jet(a, b);
    let m = 0.5 * (a + b);
    let h = (b - m).max(m - a).next_up();
    let form = mid.add(rate.scale(ispan(-h, h)));
    IVec3 {
        x: meet(span.x, form.x),
        y: meet(span.y, form.y),
        z: meet(span.z, form.z),
    }
}

/// Enclosures of a curve over a parameter piece.
#[derive(Debug, Clone, Copy)]
pub struct Jet {
    /// Points over the piece.
    pub span: IVec3,
    /// Derivative over the piece.
    pub rate: IVec3,
    /// The point at the middle `(a + b) / 2`.
    pub mid: IVec3,
}

/// Starting cells of a branch and bound.
const CELLS: usize = 16;
/// Work cap of a branch and bound; the enclosure reached then stands.
const WORK: usize = 1_000;

/// Least value over `[t0, t1]` of a function given by its enclosures over
/// parameter cells, as an enclosure: `value(a, b)` encloses the function on
/// `[a, b]`. `close(lower, best)` accepts a cell bound. `seed` is a known
/// upper bound.
fn least(
    (t0, t1): (f64, f64),
    seed: f64,
    value: &dyn Fn(f64, f64) -> Interval,
    close: &dyn Fn(f64, f64) -> bool,
) -> (f64, f64) {
    let at = |k: usize| {
        if k == CELLS {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64) / (CELLS as f64)
        }
    };
    // A bound that is not a number bounds nothing; it must not vanish in a
    // minimum.
    let lower = |a: f64, b: f64| {
        let lo = value(a, b).lo();
        if lo.is_nan() { f64::NEG_INFINITY } else { lo }
    };
    let mut best = seed;
    for k in 0..=CELLS {
        best = best.min(value(at(k), at(k)).hi());
    }
    let mut stack: Vec<(f64, f64, f64)> = (0..CELLS)
        .rev()
        .map(|k| (at(k), at(k + 1), lower(at(k), at(k + 1))))
        .collect();
    let mut low = f64::INFINITY;
    let mut work = 0;
    while let Some((a, b, below)) = stack.pop() {
        if below >= best {
            continue;
        }
        work += 1;
        let m = 0.5 * (a + b);
        if close(below, best) || work > WORK || m <= a || m >= b {
            low = low.min(below);
            continue;
        }
        best = best.min(value(m, m).hi());
        let (l, r) = (lower(a, m), lower(m, b));
        // The more promising half first.
        if l <= r {
            stack.push((m, b, r));
            stack.push((a, m, l));
        } else {
            stack.push((a, m, l));
            stack.push((m, b, r));
        }
    }
    (low.min(best), best)
}

/// Enclosure of the distance from `p` to the arc `[t0, t1]`: within a
/// hundredth of the distance, or `1e-10`, whichever is larger. `hint` is a
/// parameter near the nearest point, if known.
pub fn arc_distance(c: &impl Path, p: Vec3, t0: f64, t1: f64, hint: Option<f64>) -> Interval {
    let q = IVec3::of(p);
    let value = |a: f64, b: f64| {
        if a == b {
            return c.ieval(ipt(a)).sub(q).norm();
        }
        cell(c, a, b).sub(q).norm()
    };
    let seed = match hint {
        Some(t) if t >= t0 && t <= t1 => value(t, t).hi(),
        _ => f64::INFINITY,
    };
    let (lo, hi) = least((t0, t1), seed, &value, &|lower, best| {
        best - lower <= (0.01 * lower).max(1e-10)
    });
    ispan(lo.max(0.0), hi)
}

/// A general intersection curve prepared for repeated certified evaluation.
#[derive(Debug, Clone)]
pub struct SectionCurve {
    prep: Prepared,
    /// The two surfaces it is the intersection of.
    surfs: [Surface; 2],
    /// Parameter interval followed: one period, or the part of an open
    /// component near the extent.
    window: (f64, f64),
    /// A few points spread over the window.
    probes: [Vec3; 5],
    /// Union of enclosures over short pieces of the window.
    rough: (Vec3, Vec3),
    /// Boxes of the spans asked for so far: the arrangement asks for the
    /// same few again and again.
    boxes: Arc<Mutex<Vec<Span>>>,
    /// Enclosures over the pieces asked for so far, by the bits of their
    /// ends. Every search halves the same window, so roots against other
    /// surfaces and boxes in other frames meet the same pieces again.
    jets: Arc<Mutex<BTreeMap<(u64, u64), Jet>>>,
}

/// Pieces remembered per curve.
const JETS: usize = 1 << 14;

/// A parameter span and its box.
type Span = ((f64, f64), (Vec3, Vec3));

/// Positions of the probes in the window, irrational-looking so that they
/// avoid the special points of designed configurations.
const PROBES: [f64; 5] = [0.473_2, 0.137_9, 0.816_4, 0.291_7, 0.658_3];

impl SectionCurve {
    /// Prepare `c` for work inside `ext`; `None` for non-finite data or an
    /// open curve whose ends cannot be certified to leave the extent.
    pub fn new(c: &SsiCurve, ext: &Extent) -> Option<SectionCurve> {
        if !c.is_finite() {
            return None;
        }
        let window = c.prepare().window(ext.center, 2.0 * ext.len)?;
        let mut out = SectionCurve::over(c, window)?;
        let at = |k: u32| window.0 + (window.1 - window.0) * f64::from(k) / 64.0;
        out.rough = (0..64)
            .map(|k| {
                let b = out.ieval(ispan(at(k), at(k + 1)));
                (
                    Vec3::new(b.x.lo(), b.y.lo(), b.z.lo()),
                    Vec3::new(b.x.hi(), b.y.hi(), b.z.hi()),
                )
            })
            .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))?;
        Some(out)
    }

    fn over(c: &SsiCurve, window: (f64, f64)) -> Option<SectionCurve> {
        let prep = c.prepare();
        let surfs = [Surface::of(&c.host())?, Surface::of(&c.cutter())?];
        let probes = PROBES.map(|x| prep.eval(window.0 + (window.1 - window.0) * x));
        let whole = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        Some(SectionCurve {
            prep,
            surfs,
            window,
            probes,
            rough: (-whole, whole),
            boxes: Arc::default(),
            jets: Arc::default(),
        })
    }

    /// A box of points of the curve cut down by the plane it lies in, if it
    /// is a plane section: the coordinate along the normal follows from the
    /// other two. Without this a coordinate that is constant, or nearly so,
    /// is only enclosed to the square of the piece's length.
    fn in_plane(&self, mut b: IVec3) -> IVec3 {
        for s in &self.surfs {
            let Surface::Plane(f) = s else { continue };
            let n = f.z.to_array();
            let level = f.o.dot(f.z);
            let size = 1.0 + f.o.norm() + b.norm().hi();
            if !size.is_finite() {
                continue;
            }
            // Rounding of the plane's data and of evaluated points.
            let slack = 64.0 * f64::EPSILON * size;
            for i in 0..3 {
                if n[i].abs() < 0.5 {
                    continue;
                }
                let x = [b.x, b.y, b.z];
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                let rest =
                    ispan(level - slack, level + slack) - x[j] * ipt(n[j]) - x[k] * ipt(n[k]);
                let Some(v) = rest.checked_div(ipt(n[i])) else {
                    continue;
                };
                let v = meet(x[i], v);
                match i {
                    0 => b.x = v,
                    1 => b.y = v,
                    _ => b.z = v,
                }
            }
        }
        b
    }

    fn bounds(&self, t0: f64, t1: f64) -> (Vec3, Vec3) {
        // A poisoned memo only means recomputing.
        if let Ok(known) = self.boxes.lock()
            && let Some(x) = known.iter().find(|x| x.0 == (t0, t1))
        {
            return x.1;
        }
        let out = self.bounds_in(&Fr::of(&Frame::world()), t0, t1);
        if let Ok(mut known) = self.boxes.lock() {
            known.push(((t0, t1), out));
        }
        out
    }

    /// Box of the arc `[t0, t1]` in the local coordinates of `g`, exact up
    /// to `1e-9` of its size: extremes of three linear functions of the
    /// point over pieces enclosed once for all frames.
    fn bounds_in(&self, g: &Fr, t0: f64, t1: f64) -> (Vec3, Vec3) {
        let start = self.eval(t0);
        let size = (0..=8)
            .map(|k| (self.eval(t0 + (t1 - t0) * f64::from(k) / 8.0) - start).norm())
            .fold(0.0, f64::max);
        let reach = 1.0 + start.norm() + size + g.o.norm();
        let tol = 1e-9 * size + 1e-13 * reach;
        let plane = self.surfs.iter().find_map(|s| match s {
            Surface::Plane(f) => Some((f.z, f.o.dot(f.z))),
            _ => None,
        });
        let extreme = |axis: Vec3, sg: f64| {
            let axis = axis * sg;
            // Along the normal of the curve's own plane the point does not
            // move; only the rest of the axis has to be followed.
            let (along, still) = match plane {
                Some((n, level)) => (axis - n * axis.dot(n), axis.dot(n) * level),
                None => (axis, 0.0),
            };
            let slack = 64.0 * f64::EPSILON * reach;
            let still = ipt(still) - ipt(g.o.dot(axis)) + ispan(-slack, slack);
            let along = IVec3::of(along);
            let at = |t: f64| self.jet(t, t).span.dot(along);
            let value = |a: f64, b: f64| {
                let Jet { span, rate, mid } = self.jet(a, b);
                let slope = rate.dot(along);
                if a < b && (slope.lo() > 0.0 || slope.hi() < 0.0) {
                    return ihull(at(a), at(b)) + still;
                }
                let m = 0.5 * (a + b);
                let h = (b - m).max(m - a).next_up();
                meet(span.dot(along), mid.dot(along) + slope * ispan(-h, h)) + still
            };
            sg * least((t0, t1), f64::INFINITY, &value, &|lower, best| {
                best - lower <= tol
            })
            .0
        };
        (
            Vec3::new(extreme(g.x, 1.0), extreme(g.y, 1.0), extreme(g.z, 1.0)),
            Vec3::new(extreme(g.x, -1.0), extreme(g.y, -1.0), extreme(g.z, -1.0)),
        )
    }

    /// Certainly farther than `EPS_OFF` from `p`: `p` is off one of the two
    /// surfaces.
    fn off(&self, p: Vec3) -> bool {
        self.surfs
            .iter()
            .any(|s| iabs(s.signed_dist(p)).lo() > EPS_OFF)
    }

    fn dist_full(&self, p: Vec3) -> Interval {
        arc_distance(self, p, self.window.0, self.window.1, Some(self.param(p)))
    }

    fn dist_span(&self, p: Vec3, t0: f64, t1: f64) -> Interval {
        let t = self.param(p);
        let t = match self.period() {
            Some(period) => t0 + wrap(t - t0, period),
            None => t,
        };
        arc_distance(self, p, t0, t1, Some(t))
    }

    /// Whether the curve runs within `EPS_ON` of a surface everywhere.
    fn in_surface(&self, s: &Surface, neutral: &BrepSurface, ext: &Extent) -> Rel {
        // Its own surfaces hold it by definition.
        if self
            .surfs
            .iter()
            .any(|own| same_surface(own, s, ext) == Rel::Yes)
        {
            return Rel::Yes;
        }
        if self
            .probes
            .iter()
            .any(|&p| iabs(s.signed_dist(p)).lo() > EPS_OFF)
        {
            return Rel::No;
        }
        match metric::surface_distance(&self.prep, self.window, neutral) {
            Some(d) if d <= EPS_ON => Rel::Yes,
            _ => {
                let (a, b) = self.window;
                let far = (1..64).any(|k| {
                    let p = self.prep.eval(a + (b - a) * f64::from(k) / 64.0);
                    iabs(s.signed_dist(p)).lo() > EPS_OFF
                });
                if far {
                    Rel::No
                } else {
                    Rel::Ambiguous("intersection curve on surface")
                }
            }
        }
    }

    /// Whether two intersection curves are one point set, and whether they
    /// then run in opposite directions.
    fn same(&self, o: &SectionCurve, ext: &Extent) -> (Rel, bool) {
        if self.prep.curve() == o.prep.curve() {
            return (Rel::Yes, false);
        }
        if self.probes.iter().any(|&p| o.off(p)) || o.probes.iter().any(|&p| self.off(p)) {
            return (Rel::No, false);
        }
        let unsure = (Rel::Ambiguous("intersection curve coincidence"), false);
        // Different components of one intersection, or curves crossing at a
        // probe.
        for (a, b) in [(self, o), (o, self)] {
            for &p in &a.probes {
                match mag(b.dist_full(p)) {
                    Mag::Off => return (Rel::No, false),
                    Mag::On => {}
                    Mag::Ambiguous => return unsure,
                }
            }
        }
        let c = o.prep.curve();
        for (s, neutral) in o.surfs.iter().zip([c.host(), c.cutter()]) {
            match self.in_surface(s, &neutral, ext) {
                Rel::Yes => {}
                Rel::No => return (Rel::No, false),
                Rel::Ambiguous(_) => return unsure,
            }
        }
        let p = self.probes[0];
        let d = self
            .prep
            .tangent(self.param(p))
            .dot(o.prep.tangent(o.param(p)));
        if d.is_nan() || d.abs() < 0.5 {
            return unsure;
        }
        (Rel::Yes, d < 0.0)
    }

    fn framed(&self, g: &Fr) -> Option<SectionCurve> {
        let frame = |f: &Frame| -> Result<Frame, ()> {
            Frame::new(g.local(f.origin()), g.local_dir(f.z()), g.local_dir(f.x())).map_err(|_| ())
        };
        let surface = |s: &BrepSurface| -> Result<BrepSurface, ()> {
            use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
            Ok(match s {
                BrepSurface::Plane(p) => BrepSurface::Plane(Plane::new(frame(p.frame())?)),
                BrepSurface::Cylinder(c) => BrepSurface::Cylinder(
                    Cylinder::new(frame(c.frame())?, c.radius()).map_err(|_| ())?,
                ),
                BrepSurface::Cone(c) => BrepSurface::Cone(
                    Cone::new(frame(c.frame())?, c.radius(), c.half_angle()).map_err(|_| ())?,
                ),
                BrepSurface::Sphere(c) => {
                    BrepSurface::Sphere(Sphere::new(frame(c.frame())?, c.radius()).map_err(|_| ())?)
                }
                BrepSurface::Torus(t) => BrepSurface::Torus(
                    Torus::new(frame(t.frame())?, t.major_radius(), t.minor_radius())
                        .map_err(|_| ())?,
                ),
                BrepSurface::Spline(_) => return Err(()),
            })
        };
        let image = self
            .prep
            .curve()
            .image(&Similarity {
                surface: &surface,
                frame: &frame,
                length: &|x| Ok(x),
                reverses: false,
            })
            .ok()?;
        SectionCurve::over(&image, self.window)
    }
}

impl Path for SectionCurve {
    fn eval(&self, t: f64) -> Vec3 {
        self.prep.eval(t)
    }
    fn ieval(&self, t: Interval) -> IVec3 {
        let b = if t.lo() == t.hi() {
            self.prep.enclose::<1>(Iv::of(t)).map(|x| x.c[0])
        } else {
            self.prep.cell_box(Iv::of(t))
        };
        self.in_plane(ivec(b))
    }
    fn ideriv(&self, t: Interval) -> IVec3 {
        ivec(self.prep.enclose::<2>(Iv::of(t)).map(|x| x.c[1]))
    }
    fn jet(&self, a: f64, b: f64) -> Jet {
        let key = (a.to_bits(), b.to_bits());
        if let Ok(known) = self.jets.lock()
            && let Some(x) = known.get(&key)
        {
            return *x;
        }
        let over = self.prep.enclose::<2>(Iv::of(ispan(a, b)));
        let m = 0.5 * (a + b);
        let mid = ivec(self.prep.enclose::<1>(Iv::pt(m)).map(|x| x.c[0]));
        let (span, rate) = (ivec(over.map(|x| x.c[0])), ivec(over.map(|x| x.c[1])));
        // Slightly more than half the piece, for the rounded middle.
        let h = (b - m).max(m - a).next_up();
        let form = mid.add(rate.scale(ispan(-h, h)));
        let span = IVec3 {
            x: meet(span.x, form.x),
            y: meet(span.y, form.y),
            z: meet(span.z, form.z),
        };
        let (span, mid) = (self.in_plane(span), self.in_plane(mid));
        let out = Jet { span, rate, mid };
        if let Ok(mut known) = self.jets.lock()
            && known.len() < JETS
        {
            known.insert(key, out);
        }
        out
    }
    fn in_frame(&self, g: &Fr) -> Self {
        // An orthonormal frame always has an image; the curve itself is a
        // harmless answer for one that is not.
        self.framed(g).unwrap_or_else(|| self.clone())
    }
    fn period(&self) -> Option<f64> {
        self.prep.curve().period()
    }
    fn window(&self, _: &Extent) -> (f64, f64) {
        self.window
    }
    fn param(&self, p: Vec3) -> f64 {
        query::nearest(&self.prep, p).map_or(0.5 * (self.window.0 + self.window.1), |(t, _)| t)
    }
    fn plain(&self) -> Option<Curve> {
        None
    }
}

fn ivec(b: [Iv; 3]) -> IVec3 {
    let [x, y, z] = b.map(Iv::to_interval);
    IVec3 { x, y, z }
}

/// A curve of the arrangement.
#[derive(Debug, Clone)]
pub enum Track {
    /// A line, circle or ellipse.
    Plain(Curve),
    /// A general intersection curve.
    Section(Arc<SectionCurve>),
}

impl From<Curve> for Track {
    fn from(c: Curve) -> Track {
        Track::Plain(c)
    }
}

impl Track {
    /// Convert a neutral-form curve for work inside `ext`; `None` when it
    /// cannot be used (non-finite data, or see [`SectionCurve::new`]).
    pub fn of(c: &BrepCurve, ext: &Extent) -> Option<Track> {
        match c {
            BrepCurve::Intersection(s) => {
                Some(Track::Section(Arc::new(SectionCurve::new(s, ext)?)))
            }
            _ => Curve::of(c).map(Track::Plain),
        }
    }

    /// The general intersection curve.
    pub fn section(&self) -> Option<&SectionCurve> {
        match self {
            Track::Plain(_) => None,
            Track::Section(s) => Some(s),
        }
    }

    /// Two points of the curve in general position, for culling.
    pub fn witnesses(&self) -> Option<(Vec3, Vec3)> {
        self.section().map(|s| (s.probes[0], s.probes[1]))
    }

    /// Some point of the curve.
    pub fn any_point(&self) -> Vec3 {
        match self {
            Track::Plain(c) => c.eval(0.0),
            Track::Section(s) => s.probes[0],
        }
    }

    /// Enclosure of the distance from `p` to the complete curve (for an
    /// open intersection curve: to the part within reach).
    pub fn dist_full(&self, p: Vec3) -> Interval {
        match self {
            Track::Plain(c) => c.dist_full(p),
            Track::Section(s) => s.dist_full(p),
        }
    }

    /// Whether `p` lies on the complete curve.
    pub fn at(&self, p: Vec3) -> Mag {
        match self {
            Track::Section(s) if s.off(p) => Mag::Off,
            _ => mag(self.dist_full(p)),
        }
    }

    /// Enclosure of the distance from `p` to the span `[t0, t1]`, or to the
    /// complete curve when `ring` is set.
    pub fn dist_span(&self, p: Vec3, t0: f64, t1: f64, ring: bool) -> Interval {
        match self {
            Track::Plain(c) => c.dist_span(p, t0, t1, ring),
            Track::Section(s) => s.dist_span(p, t0, t1),
        }
    }

    /// Bounding box of the span `[t0, t1]` (the complete closed curve when
    /// `ring` is set).
    pub fn bounds(&self, t0: f64, t1: f64, ring: bool) -> (Vec3, Vec3) {
        match self {
            Track::Plain(c) => crate::boolean::model::curve_box(c, t0, t1, ring),
            Track::Section(s) if ring => s.bounds(s.window.0, s.window.1),
            Track::Section(s) => s.bounds(t0, t1),
        }
    }

    /// [`bounds`](Track::bounds) in the local coordinates of a frame.
    pub fn bounds_in(&self, g: &Fr, t0: f64, t1: f64, ring: bool) -> (Vec3, Vec3) {
        match self {
            Track::Plain(_) => self.in_frame(g).bounds(t0, t1, ring),
            Track::Section(s) if ring => s.bounds_in(g, s.window.0, s.window.1),
            Track::Section(s) => s.bounds_in(g, t0, t1),
        }
    }

    /// A box around the complete curve (the part of an open one within
    /// reach) for culling: exact for closed conics, a few percent too large
    /// for general curves.
    pub fn rough_box(&self, ext: &Extent) -> (Vec3, Vec3) {
        match self {
            Track::Plain(_) => {
                let (t0, t1) = self.window(ext);
                self.bounds(t0, t1, true)
            }
            Track::Section(s) => s.rough,
        }
    }

    /// Whether two curves are the same carrier, and whether they then run
    /// in opposite directions.
    pub fn same(&self, o: &Track, ext: &Extent) -> (Rel, bool) {
        match (self, o) {
            (Track::Plain(a), Track::Plain(b)) => {
                let reversed = match (a, b) {
                    (Curve::Line { d, .. }, Curve::Line { d: e, .. }) => d.dot(*e) < 0.0,
                    (Curve::Circle(f, _), Curve::Circle(g, _))
                    | (Curve::Ellipse(f, ..), Curve::Ellipse(g, ..)) => f.z.dot(g.z) < 0.0,
                    _ => false,
                };
                (same_curve(a, b, ext), reversed)
            }
            (Track::Section(a), Track::Section(b)) => a.same(b, ext),
            (Track::Section(s), Track::Plain(c)) | (Track::Plain(c), Track::Section(s)) => {
                let apart = s.probes.iter().any(|&p| c.dist_full(p).lo() > EPS_OFF);
                if apart {
                    (Rel::No, false)
                } else {
                    (Rel::Ambiguous("intersection curve near a conic"), false)
                }
            }
        }
    }

    /// Whether the curve lies in a surface, given in both forms.
    pub fn in_surface(&self, s: &Surface, neutral: &BrepSurface, ext: &Extent) -> Rel {
        match self {
            Track::Plain(c) => curve_in_surface(c, s, ext),
            Track::Section(c) => c.in_surface(s, neutral, ext),
        }
    }
}

impl Path for Track {
    fn eval(&self, t: f64) -> Vec3 {
        match self {
            Track::Plain(c) => c.eval(t),
            Track::Section(s) => s.eval(t),
        }
    }
    fn ieval(&self, t: Interval) -> IVec3 {
        match self {
            Track::Plain(c) => c.ieval(t),
            Track::Section(s) => s.ieval(t),
        }
    }
    fn ideriv(&self, t: Interval) -> IVec3 {
        match self {
            Track::Plain(c) => c.ideriv(t),
            Track::Section(s) => s.ideriv(t),
        }
    }
    fn jet(&self, a: f64, b: f64) -> Jet {
        match self {
            Track::Plain(c) => c.jet(a, b),
            Track::Section(s) => s.jet(a, b),
        }
    }
    fn in_frame(&self, g: &Fr) -> Self {
        match self {
            Track::Plain(c) => Track::Plain(c.in_frame(g)),
            Track::Section(s) => Track::Section(Arc::new(s.in_frame(g))),
        }
    }
    fn period(&self) -> Option<f64> {
        match self {
            Track::Plain(c) => Path::period(c),
            Track::Section(s) => s.period(),
        }
    }
    fn window(&self, ext: &Extent) -> (f64, f64) {
        match self {
            Track::Plain(c) => c.window(ext),
            Track::Section(s) => s.window,
        }
    }
    fn param(&self, p: Vec3) -> f64 {
        match self {
            Track::Plain(c) => c.param(p),
            Track::Section(s) => s.param(p),
        }
    }
    fn plain(&self) -> Option<Curve> {
        match self {
            Track::Plain(c) => Some(*c),
            Track::Section(_) => None,
        }
    }
}
