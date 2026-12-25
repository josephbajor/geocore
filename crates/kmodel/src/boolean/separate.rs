//! Certified emptiness of the meeting of two supports inside two faces.
//!
//! Two carriers may cross in a curve no face of the pair comes near: the
//! wall of a pocket and the flank of the cone it is cut into, a fillet and
//! a hole a wall away. [`apart`] settles this without knowing the curve: a
//! common point of the faces lies on both supports and in every box known
//! to hold one of the faces, and a subdivision of that region into boxes on
//! each of which one support is certified absent leaves nothing for it.

use super::model::Model;
use crate::geom::{Fr, Surface};
use crate::numeric::{EPS_OFF, IVec3, ipt, ispan};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Work cap in boxes.
const BOXES: usize = 6_000;
/// A box this small against the region that still may hold a common point
/// ends the attempt: the supports most likely do meet there.
const FLOOR: f64 = 2e-3;

/// Whether faces `f` and `g` (on different supports) are certified to have
/// no common point, and none closer than `EPS_OFF`, from the implicit
/// equations of their supports and their exact boxes in the frames of both.
pub fn apart(m: &Model, f: usize, g: usize) -> bool {
    let (s, t) = (m.faces[f].support, m.faces[g].support);
    let frames = [*m.supports[s].surf.frame(), *m.supports[t].surf.frame()];
    let both = |k: usize| {
        let (a, b) = (m.local_box(k, f), m.local_box(k, g));
        let pad = Vec3::new(EPS_OFF, EPS_OFF, EPS_OFF);
        (a.0.max(b.0) - pad, a.1.min(b.1) + pad)
    };
    let world = {
        let (a, b) = (m.faces[f].bbox, m.faces[g].bbox);
        let pad = Vec3::new(EPS_OFF, EPS_OFF, EPS_OFF);
        (a.0.max(b.0) - pad, a.1.min(b.1) + pad)
    };
    let regions = [both(s), both(t)];
    let surfs = [&m.supports[s].surf, &m.supports[t].surf];
    // Subdivide in the frame whose region is smaller.
    let size = |b: &(Vec3, Vec3)| {
        let d = b.1 - b.0;
        d.x.max(0.0) * d.y.max(0.0) * d.z.max(0.0)
    };
    let k = usize::from(size(&regions[1]) < size(&regions[0]));
    let start = regions[k];
    let diag = (start.1 - start.0).norm();
    if !diag.is_finite() {
        return false;
    }
    let outside = |b: &IVec3, r: &(Vec3, Vec3)| {
        b.x.hi() < r.0.x
            || b.x.lo() > r.1.x
            || b.y.hi() < r.0.y
            || b.y.lo() > r.1.y
            || b.z.hi() < r.0.z
            || b.z.lo() > r.1.z
    };
    let mut stack = vec![start];
    let mut work = 0;
    while let Some((lo, hi)) = stack.pop() {
        if !(lo.x <= hi.x && lo.y <= hi.y && lo.z <= hi.z) {
            continue;
        }
        work += 1;
        if work > BOXES {
            return false;
        }
        let local = IVec3 {
            x: ispan(lo.x, hi.x),
            y: ispan(lo.y, hi.y),
            z: ispan(lo.z, hi.z),
        };
        let x = placed(&frames[k], local);
        if outside(&frames[1 - k].ilocal(x), &regions[1 - k])
            || outside(&x, &world)
            || absent(surfs[0], &frames[k], local)
            || absent(surfs[1], &frames[k], local)
        {
            continue;
        }
        let d = hi - lo;
        if d.norm() <= FLOOR * diag {
            return false;
        }
        let mid = (lo + hi) * 0.5;
        let (mut left, mut right) = ((lo, hi), (lo, hi));
        if d.x >= d.y && d.x >= d.z {
            (left.1.x, right.0.x) = (mid.x, mid.x);
        } else if d.y >= d.z {
            (left.1.y, right.0.y) = (mid.y, mid.y);
        } else {
            (left.1.z, right.0.z) = (mid.z, mid.z);
        }
        stack.push(left);
        stack.push(right);
    }
    true
}

/// Model box of a box given in frame `f`.
fn placed(f: &Fr, b: IVec3) -> IVec3 {
    IVec3::of(f.o)
        .add(IVec3::of(f.x).scale(b.x))
        .add(IVec3::of(f.y).scale(b.y))
        .add(IVec3::of(f.z).scale(b.z))
}

/// Whether no point of the surface lies within `EPS_OFF` of a box given in
/// frame `f`: its implicit function, enclosed over the box grown by that
/// much, directly or in the mean-value form about the middle, has a sign.
fn absent(s: &Surface, f: &Fr, b: IVec3) -> bool {
    let grow = |i: Interval| ispan(i.lo() - EPS_OFF, i.hi() + EPS_OFF);
    let wide = IVec3 {
        x: grow(b.x),
        y: grow(b.y),
        z: grow(b.z),
    };
    let x = placed(f, wide);
    let (value, slope) = s.implicit(x);
    if value.lo() > 0.0 || value.hi() < 0.0 {
        return true;
    }
    let mid = |i: Interval| i.lo().midpoint(i.hi());
    let c = IVec3::of(Vec3::new(mid(wide.x), mid(wide.y), mid(wide.z)));
    let at = s.implicit(placed(f, c)).0;
    let axis = |a: Vec3, w: Interval, c: Interval| slope.dot(IVec3::of(a)) * (w - c);
    let form = at + axis(f.x, wide.x, c.x) + axis(f.y, wide.y, c.y) + axis(f.z, wide.z, c.z);
    let zero = ipt(0.0);
    form.lo() > zero.hi() || form.hi() < zero.lo()
}
