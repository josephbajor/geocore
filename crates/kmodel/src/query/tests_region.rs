//! What the solids of [`crate::build::curved_solids`] are, apart from the
//! kernel's splines: the extruded or revolved region of a profile, given by
//! its defining curves. Distances reduce to the plane of the profile, where
//! they are found by dense evaluation and bisection.

use core::f64::consts::TAU;

use kcore::math::sincos;
use kgeom::vec::{Point2, Vec2, Vec3};

use crate::build::curved_solids::{Path, blob, conic, dome, line, p, vase};

/// Samples between two breaks of a path.
const FINE: usize = 200;

/// How the region sweeps out the solid.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Sweep {
    /// Along `z` from 0 to this height.
    Up(f64),
    /// Around `y` by this angle, from `x` towards `−z`; `None` for a whole
    /// turn.
    Around(Option<f64>),
}

/// A sampled defining curve.
struct Curve {
    path: Path,
    t: Vec<f64>,
    at: Vec<Vec2>,
    /// It lies on the axis of revolution and bounds nothing.
    axis: bool,
}

/// A fixture's solid in the coordinates of its frame.
pub(crate) struct Shape {
    loops: Vec<Vec<Curve>>,
    pub sweep: Sweep,
}

impl Curve {
    fn new(path: Path, around: bool) -> Curve {
        let mut t = Vec::new();
        for w in path.breaks.windows(2) {
            let at = |k: usize| w[0] + (w[1] - w[0]) * k as f64 / FINE as f64;
            t.extend((0..FINE).map(at));
        }
        t.extend(path.breaks.last());
        let at: Vec<Vec2> = t.iter().map(|t| (path.at)(*t).0).collect();
        let axis = around && at.iter().all(|q| q.x == 0.0);
        Curve { path, t, at, axis }
    }

    /// Distance of `q`: at every sample nearer than its neighbours, the zero
    /// of the derivative between them.
    fn distance(&self, q: Vec2) -> f64 {
        let last = self.at.len() - 1;
        let far: Vec<f64> = self.at.iter().map(|x| (*x - q).norm()).collect();
        let near = far.iter().copied().fold(f64::INFINITY, f64::min);
        let step = self.at.windows(2).map(|w| (w[1] - w[0]).norm());
        let step = step.fold(0.0, f64::max);
        let mut best = near;
        for k in 0..=last {
            let (a, b) = (k.saturating_sub(1), (k + 1).min(last));
            if far[k] > near + step || far[k] > far[a] || far[k] > far[b] {
                continue;
            }
            let slope = |t: f64| {
                let (x, d) = (self.path.at)(t);
                (x - q).dot(d)
            };
            let (mut lo, mut hi) = (self.t[a], self.t[b]);
            if slope(lo) >= 0.0 || slope(hi) <= 0.0 {
                continue;
            }
            for _ in 0..52 {
                let m = 0.5 * (lo + hi);
                if slope(m) > 0.0 { hi = m } else { lo = m }
            }
            best = best.min(((self.path.at)(0.5 * (lo + hi)).0 - q).norm());
        }
        best
    }

    /// Largest `d · q + c · max(q.x, 0)`-like height, by ternary search about
    /// the best sample.
    fn greatest(&self, height: &dyn Fn(Vec2) -> f64) -> f64 {
        let value = |t: f64| height((self.path.at)(t).0);
        let k = (0..self.at.len())
            .max_by(|&i, &j| height(self.at[i]).total_cmp(&height(self.at[j])))
            .unwrap();
        let last = self.t.len() - 1;
        let (mut lo, mut hi) = (self.t[k.saturating_sub(1)], self.t[(k + 1).min(last)]);
        for _ in 0..90 {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if value(a) < value(b) { lo = a } else { hi = b }
        }
        value(0.5 * (lo + hi)).max(height(self.at[k]))
    }
}

impl Shape {
    fn curves(&self) -> impl Iterator<Item = &Curve> {
        self.loops.iter().flatten().filter(|c| !c.axis)
    }

    /// The region's boundary off the axis: distance of a point of its plane.
    pub fn border(&self, q: Vec2) -> f64 {
        let each = self.curves().map(|c| c.distance(q));
        each.fold(f64::INFINITY, f64::min)
    }

    /// Signed distance from the region, negative inside; the sign is that of
    /// the polygons through the samples.
    pub fn planar(&self, q: Vec2) -> f64 {
        let mut inside = false;
        for chain in &self.loops {
            for w in chain.iter().flat_map(|c| c.at.windows(2)) {
                let (a, b) = (w[0], w[1]);
                if (a.y > q.y) != (b.y > q.y) && q.x < a.x + (b.x - a.x) * (q.y - a.y) / (b.y - a.y)
                {
                    inside = !inside;
                }
            }
        }
        let d = self.border(q);
        if inside { -d } else { d }
    }

    /// Profile coordinates of a point.
    pub fn flat(&self, x: Vec3) -> Vec2 {
        match self.sweep {
            Sweep::Up(_) => Vec2::new(x.x, x.y),
            Sweep::Around(_) => Vec2::new((x.x * x.x + x.z * x.z).sqrt(), x.y),
        }
    }

    /// Distance from the surface the profile's border sweeps out when it is
    /// not cut off.
    pub fn wall(&self, x: Vec3) -> f64 {
        self.border(self.flat(x))
    }

    /// Distance from the copies of the profile's border that bound the wall.
    pub fn rim(&self, x: Vec3) -> f64 {
        let off = |q: Vec2, h: f64| {
            let d = self.border(q);
            (d * d + h * h).sqrt()
        };
        match self.sweep {
            Sweep::Up(h) => off(self.flat(x), x.z.abs().min((x.z - h).abs())),
            Sweep::Around(turn) => [0.0, turn.unwrap_or(0.0)]
                .map(|a| {
                    let (s, c) = sincos(a);
                    off(Vec2::new(x.x * c - x.z * s, x.y), x.x * s + x.z * c)
                })
                .into_iter()
                .fold(f64::INFINITY, f64::min),
        }
    }

    /// Signed distance from the solid; not for a part of a turn.
    pub fn signed(&self, x: Vec3) -> f64 {
        let d = self.planar(self.flat(x));
        match self.sweep {
            Sweep::Up(h) => {
                let z = (-x.z).max(x.z - h);
                let (a, b) = (d.max(0.0), z.max(0.0));
                if d.max(z) > 0.0 {
                    (a * a + b * b).sqrt()
                } else {
                    d.max(z)
                }
            }
            Sweep::Around(None) => d,
            Sweep::Around(Some(_)) => panic!("a part of a turn"),
        }
    }

    /// Whether the solid holds a point, away from its boundary.
    pub fn holds(&self, x: Vec3) -> bool {
        let inside = self.planar(self.flat(x)) < 0.0;
        inside
            && match self.sweep {
                Sweep::Up(h) => x.z > 0.0 && x.z < h,
                Sweep::Around(None) => true,
                Sweep::Around(Some(turn)) => {
                    let at = kcore::math::atan2(-x.z, x.x).rem_euclid(TAU);
                    let at = if turn < 0.0 { TAU - at } else { at };
                    at < turn.abs()
                }
            }
    }

    /// Largest `d · x` over the solid.
    pub fn support(&self, d: Vec3) -> f64 {
        // Height of the point a profile point sweeps farthest along `d`.
        let out = match self.sweep {
            Sweep::Up(_) => d.x,
            Sweep::Around(turn) => {
                let peak = kcore::math::atan2(-d.z, d.x).rem_euclid(TAU);
                let at = |a: f64| {
                    let (s, c) = sincos(a);
                    c * d.x - s * d.z
                };
                match turn {
                    Some(t) if (if t < 0.0 { TAU - peak } else { peak }) > t.abs() => {
                        at(0.0).max(at(t))
                    }
                    _ => (d.x * d.x + d.z * d.z).sqrt(),
                }
            }
        };
        let height = |q: Vec2| q.x * out + q.y * d.y;
        let all = self.loops.iter().flatten();
        let best = all.map(|c| c.greatest(&height)).fold(f64::MIN, f64::max);
        match self.sweep {
            Sweep::Up(h) => best + (h * d.z).max(0.0),
            Sweep::Around(_) => best,
        }
    }
}

fn shape(loops: Vec<Vec<Path>>, sweep: Sweep) -> Shape {
    let around = matches!(sweep, Sweep::Around(_));
    let sampled = |paths: Vec<Path>| paths.into_iter().map(|c| Curve::new(c, around)).collect();
    Shape {
        loops: loops.into_iter().map(sampled).collect(),
        sweep,
    }
}

fn moved(path: Path, by: Point2) -> Path {
    Path {
        breaks: path.breaks.clone(),
        at: Box::new(move |t| {
            let (q, d) = (path.at)(t);
            (q + by, d)
        }),
    }
}

/// Shape of the fixture with this index.
pub(crate) fn known(index: usize) -> Shape {
    let oval = |c: Point2, x: Vec2, y: Vec2| conic(c, x, y, 0.0, TAU);
    match index {
        0 => shape(
            vec![
                vec![blob().1],
                vec![oval(p(1.2, 0.3), p(0.6, 0.0), p(0.0, 0.6))],
                vec![oval(p(-1.4, 0.2), p(0.6, 0.45), p(-0.225, 0.3))],
            ],
            Sweep::Up(1.5),
        ),
        1 => shape(
            vec![vec![oval(p(1.0, 2.0), p(3.0, 0.0), p(0.0, 1.2))]],
            Sweep::Up(2.0),
        ),
        2 => shape(
            vec![vec![
                conic(p(0.0, 0.0), p(2.0, 0.0), p(0.0, 1.0), 0.0, 0.5 * TAU),
                line(p(-2.0, 0.0), p(2.0, 0.0)),
            ]],
            Sweep::Up(0.7),
        ),
        3 => shape(vec![vase().1], Sweep::Around(None)),
        4 => shape(vec![vase().1], Sweep::Around(Some(-2.0))),
        5 => shape(vec![dome().1], Sweep::Around(None)),
        6 => shape(vec![dome().1], Sweep::Around(Some(1.2))),
        _ => shape(
            vec![
                vec![moved(blob().1, p(5.0, 0.0))],
                vec![oval(p(5.6, 0.2), p(0.0, 0.7), p(-0.42, 0.0))],
            ],
            Sweep::Around(None),
        ),
    }
}

/// The ellipsoid of revolution with semi-axes 1, 2, 1.
pub(crate) fn known_spheroid() -> Shape {
    let half = conic(p(0.0, 0.0), p(0.0, 2.0), p(-1.0, 0.0), -0.5 * TAU, 0.0);
    shape(
        vec![vec![half, line(p(0.0, 2.0), p(0.0, -2.0))]],
        Sweep::Around(None),
    )
}
