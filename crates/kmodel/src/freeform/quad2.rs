//! Area, volume and moments of a face on a spline surface.
//!
//! With the boundary traced in the parameter plane ([`super::trace`]), a
//! face integral `∬_D f du dv` becomes, by Green's theorem, a sum over the
//! boundary panels of `∫ (∫_{v0}^{v(s)} f(u(s), w) dw) u'(s) ds`: smooth
//! double integrals over rectangles, one for each patch the inner path
//! crosses. Each is taken by a product Gauss rule in interval arithmetic.
//! The truncation error follows from a bound of the integrand on Bernstein
//! ellipses in the complex plane; rectangles where it is too large are
//! halved. The result encloses the integral over the region bounded by the
//! traced boundary, widened by what the trace may deviate from the edges.
//!
//! Loops that run around a closed direction, regions that contain a pole,
//! edges that pass through a pole, and complements on closed surfaces are
//! resolved from the turns of the loops and from the whole area.

use super::arc::Arc;
use super::bern::{H, ORDER, powers};
use super::expand::Expansion;
use super::ring::{Civ, Field, norm};
use super::trace::{DEGREE, Panel, trace_as};
use super::{FreeformError, SplineSurface};
use crate::measure::quad::{NODES, WEIGHTS};
use crate::ssi::num::{Iv, Num};
use kgeom::vec::Vec3;

/// Integrals taken together: area, volume `⅓∫x·n`, first moments
/// `½∫x_i² n_i`, second moments `⅓∫x_i³ n_i` and `½∫x_i² x_j n_i` for the
/// pairs `xy, yz, zx`; all with the natural normal.
pub const TERMS: usize = 11;

/// Points of the Gauss rule.
const POINTS: usize = 16;

/// Rectangles one face may take.
const CELLS: usize = 200_000;

/// The integrals of a face, enclosed.
pub type Terms = [Iv; TERMS];

/// One boundary edge in the direction of travel.
#[derive(Debug, Clone)]
pub struct Step {
    /// Its carrier.
    pub arc: Arc,
    /// Its parameter range, increasing.
    pub range: (f64, f64),
    /// Whether the loop runs along increasing parameters.
    pub forward: bool,
}

/// A coordinate path in Bernstein form of the panel degree.
type Row = [f64; DEGREE + 1];

/// One panel of a loop in the direction of travel.
#[derive(Debug, Clone)]
struct Piece {
    cell: [usize; 2],
    q: [Row; 2],
    /// Whole periods between `q` and the continuous path.
    turns: [f64; 2],
}

/// A traced loop.
#[derive(Debug, Clone)]
pub struct Loop {
    pieces: Vec<Piece>,
    /// Whole turns in each direction, links at poles included.
    pub turns: [i64; 2],
    /// Area that the distance between trace and edges, and between
    /// consecutive edges, may account for.
    slack: f64,
}

/// Positive nodes and weights of the 16-point Gauss–Legendre rule, computed
/// to 60 digits and rounded to nearest.
const RULE: [(f64, f64); POINTS / 2] = [
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
];

/// The rule with each constant enclosed by its neighbouring floats.
fn rule() -> [(Iv, Iv); POINTS] {
    let near = |x: f64| Iv::new(x.next_down(), x.next_up());
    core::array::from_fn(|i| {
        let (x, w) = RULE[i / 2];
        let x = if i % 2 == 0 { x } else { -x };
        (near(x), near(w))
    })
}

/// Which way the inner integral runs: the direction with poles, else one
/// that does not close, else the one no loop runs around.
fn inner_axis(surface: &SplineSurface, turns: [i64; 2]) -> Result<usize, FreeformError> {
    for k in [1, 0] {
        if surface.poles(k).iter().any(Option::is_some) {
            return Ok(k);
        }
    }
    for k in [1, 0] {
        if surface.period(k).is_none() {
            return Ok(k);
        }
    }
    match turns {
        [_, 0] => Ok(1),
        [0, _] => Ok(0),
        _ => Err(FreeformError::NotSupported(
            "loops around both directions of a surface",
        )),
    }
}

/// Trace the loops of a face. Each lists its edges in the direction that has
/// the region on its left as seen against the natural normal. Unless
/// `certified`, the distance between edges and paths is sampled.
pub fn trace_loops(
    surface: &SplineSurface,
    loops: &[Vec<Step>],
    tol: f64,
    aim: f64,
    certified: bool,
) -> Result<Vec<Loop>, FreeformError> {
    loops
        .iter()
        .map(|steps| trace_loop(surface, steps, (tol, aim), certified))
        .collect()
}

fn trace_loop(
    surface: &SplineSurface,
    steps: &[Step],
    (tol, aim): (f64, f64),
    certified: bool,
) -> Result<Loop, FreeformError> {
    let speed = speeds(surface);
    let width = surface.domain().map(|d| d.1 - d.0);
    let period = |k: usize| surface.period(k).unwrap_or(0.0);
    let pole_axis = (0..2).find(|&k| surface.poles(k).iter().any(Option::is_some));
    let mut panels: Vec<Panel> = Vec::new();
    let mut slack = 0.0;
    for step in steps {
        let traced = trace_as(surface, &step.arc, step.range, (tol, aim), certified)?;
        let speed = step.arc.speed(step.range);
        for p in &traced.panels {
            slack += 2.0 * p.deviation * speed * (p.b - p.a);
        }
        if step.forward {
            panels.extend(traced.panels);
        } else {
            panels.extend(traced.panels.into_iter().rev().map(reversed));
        }
    }
    if panels.is_empty() {
        return Err(FreeformError::Invalid("empty loop"));
    }
    // Lift: whole periods to add so that each panel continues the last.
    let mut pieces = Vec::with_capacity(panels.len());
    let mut offset = [0.0; 2];
    let mut turns = [0_i64; 2];
    for i in 0..panels.len() {
        let here = &panels[i];
        let last = i + 1 == panels.len();
        pieces.push(Piece {
            cell: here.cell,
            q: here.q,
            turns: offset,
        });
        let next = if last { &panels[0] } else { &panels[i + 1] };
        let (a, b) = (here.end(true), next.end(false));
        if let (Some(pole), Some(_), Some(axis)) = (here.poles[1], next.poles[0], pole_axis) {
            let link = pole_link(surface, pole, a, b);
            turns[1 - axis] += link.1;
            pieces.extend(link.0);
            continue;
        }
        for k in 0..2 {
            let gap = b[k] - a[k];
            let whole = if period(k) > 0.0 {
                (gap / period(k)).round()
            } else {
                0.0
            };
            let rest = (gap - whole * period(k)).abs();
            if rest > 0.0 {
                // The missing piece of boundary, as an area.
                slack += 2.0 * rest * speed[k] * speed[1 - k] * width[1 - k];
            }
            let length = rest * speed[k];
            if length > 4.0 * tol.max(1e-300) {
                return Err(FreeformError::Apart { distance: length });
            }
            offset[k] -= whole;
            turns[k] -= whole as i64;
        }
    }
    Ok(Loop {
        pieces,
        turns,
        slack,
    })
}

fn reversed(mut p: Panel) -> Panel {
    for q in &mut p.q {
        q.reverse();
    }
    p.poles.reverse();
    p
}

/// The way along a pole side from where a loop arrives to where it leaves,
/// with the region on the left; and its whole turns.
fn pole_link(
    surface: &SplineSurface,
    (axis, high): (usize, bool),
    from: [f64; 2],
    to: [f64; 2],
) -> (Vec<Piece>, i64) {
    let around = 1 - axis;
    let (lo, hi) = surface.domain()[around];
    // Counter-clockwise along the side: +u at the low end of v, −u at the
    // high end; the other way round for the ends of u.
    let up = (axis == 1) != high;
    let (mut a, b) = (from[around], to[around]);
    let mut turns = 0;
    let mut pieces = Vec::new();
    let side = surface.domain()[axis];
    let value = if high { side.1 } else { side.0 };
    let row = if high {
        surface.cuts()[axis].len() - 2
    } else {
        0
    };
    let cuts = &surface.cuts()[around];
    let mut push = |x: f64, y: f64| {
        if x == y {
            return;
        }
        let mut cell = [row; 2];
        cell[around] = surface.cell_at(around, 0.5 * (x + y));
        let mut q = [[value; DEGREE + 1]; 2];
        q[around] = core::array::from_fn(|i| x + (y - x) * i as f64 / DEGREE as f64);
        q[around][DEGREE] = y;
        pieces.push(Piece {
            cell,
            q,
            turns: [0.0; 2],
        });
    };
    if surface.period(around).is_some() {
        // To the end of the domain first when the target is behind.
        let behind = if up { b <= a } else { b >= a };
        if behind {
            let (end, start) = if up { (hi, lo) } else { (lo, hi) };
            run(cuts, a, end, &mut push);
            a = start;
            turns = if up { 1 } else { -1 };
        }
    }
    run(cuts, a, b, &mut push);
    (pieces, turns)
}

/// Split a straight run at the patch borders.
fn run(cuts: &[f64], a: f64, b: f64, push: &mut impl FnMut(f64, f64)) {
    let mut stops: Vec<f64> = cuts
        .iter()
        .copied()
        .filter(|c| (a.min(b)..a.max(b)).contains(c) && *c != a && *c != b)
        .collect();
    if a > b {
        stops.reverse();
    }
    let mut at = a;
    for stop in stops {
        push(at, stop);
        at = stop;
    }
    push(at, b);
}

/// Bounds of `|S_u|` and `|S_v|` over the surface.
fn speeds(surface: &SplineSurface) -> [f64; 2] {
    surface.patches().iter().fold([0.0; 2], |top, patch| {
        let d = patch.over(patch.domain(), false).d;
        [
            f64::max(top[0], norm(&d[0]).hi()),
            f64::max(top[1], norm(&d[1]).hi()),
        ]
    })
}

/// Enclosures of the integrals over the region that `loops` bound; the
/// whole surface when there are none. Errors are resolved to about `1e-13`
/// of the surface's extent to the power of each integral's dimension.
///
/// Unless `certified`, the quadrature runs in plain arithmetic and its error
/// is estimated, at a tenth of the cost, from the difference of two rules;
/// the intervals then hold only the effect of the boundary's deviation.
pub fn region(
    surface: &SplineSurface,
    loops: &[Loop],
    certified: bool,
) -> Result<Terms, FreeformError> {
    region_about(surface, loops, certified, Vec3::default())
}

/// [`region`] with every position taken relative to `about`: a face far
/// from the world origin for its size keeps its digits when measured from
/// nearby.
pub fn region_about(
    surface: &SplineSurface,
    loops: &[Loop],
    certified: bool,
    about: Vec3,
) -> Result<Terms, FreeformError> {
    let mut integral = Integral::new(surface, certified, about);
    if loops.is_empty() {
        if !surface.is_closed() {
            return Err(FreeformError::Invalid("open surface without a boundary"));
        }
        return integral.whole();
    }
    let turns = loops.iter().fold([0; 2], |sum: [i64; 2], l| {
        [sum[0] + l.turns[0], sum[1] + l.turns[1]]
    });
    let any = [0, 1].map(|k| i64::from(loops.iter().any(|l| l.turns[k] != 0)));
    let inner = inner_axis(surface, any)?;
    integral.inner = inner;
    let outer = 1 - inner;
    let mut sum = [Iv::ZERO; TERMS];
    let mut slack = 0.0;
    for l in loops {
        add(&mut sum, integral.along(l)?);
        slack += l.slack;
    }
    // Close the region along a pole it contains.
    let poles = surface.poles(inner);
    let high_turn = if inner == 1 { 1 } else { -1 };
    match turns[outer] {
        0 => {}
        t if t == high_turn && poles[1].is_some() => {
            add(&mut sum, integral.side(outer)?);
        }
        t if t == -high_turn && poles[0].is_some() => {}
        _ => {
            return Err(FreeformError::Invalid(
                "loops do not bound a region of the surface",
            ));
        }
    }
    if turns[inner] != 0 {
        return Err(FreeformError::Invalid(
            "loops do not bound a region of the surface",
        ));
    }
    if surface.is_closed() {
        let whole = integral.whole()?;
        let turns = (sum[0].mid() / whole[0].mid()).floor();
        if turns != 0.0 {
            for (s, w) in sum.iter_mut().zip(whole) {
                *s = *s - w * Iv::pt(turns);
            }
        }
        if !(sum[0].lo() > 0.0 && sum[0].hi() < whole[0].lo()) {
            return Err(FreeformError::Ambiguous {
                what: "face that covers none or all of a closed surface",
                near: None,
            });
        }
    }
    Ok(widen(sum, slack, integral.reach))
}

/// Signed area of one loop taken alone, for its role in the face.
pub fn loop_area(surface: &SplineSurface, l: &Loop) -> Result<Iv, FreeformError> {
    let mut integral = Integral::new(surface, false, Vec3::default());
    integral.inner = inner_axis(surface, l.turns.map(|t| i64::from(t != 0)))?;
    let sum = integral.along(l)?;
    Ok(widen(sum, l.slack, surface.reach())[0])
}

/// Every integral changes by at most the lost area times its density.
pub(crate) fn widen(mut sum: Terms, area: f64, reach: f64) -> Terms {
    // The region may leave the control polygon's box by the slack only.
    let r = 1.8 * reach;
    for (k, s) in sum.iter_mut().enumerate() {
        let density = match k {
            0 => 1.0,
            1 => r,
            2..=4 => r * r,
            _ => r * r * r,
        };
        *s = s.inflate(area * density);
    }
    sum
}

fn add(sum: &mut Terms, more: Terms) {
    for (s, m) in sum.iter_mut().zip(more) {
        *s = *s + m;
    }
}

/// The straight path between two parameters.
fn straight(a: f64, b: f64) -> Row {
    let mut q: Row = core::array::from_fn(|i| a + (b - a) * i as f64 / DEGREE as f64);
    q[DEGREE] = b;
    q
}

/// Upper end of an inner path.
#[derive(Clone, Copy)]
enum Top {
    /// The path of the panel in this inner strip.
    At(usize, Row),
    /// The far side of the domain.
    Side,
}

struct Integral<'a> {
    surface: &'a SplineSurface,
    inner: usize,
    scale: [f64; TERMS],
    cells: usize,
    certified: bool,
    about: Vec3,
    /// Largest coordinate relative to `about`.
    reach: f64,
}

impl<'a> Integral<'a> {
    fn new(surface: &'a SplineSurface, certified: bool, about: Vec3) -> Self {
        let reach = if about == Vec3::default() {
            surface.reach()
        } else {
            let far = |p: &Vec3| (*p - about).to_array().map(f64::abs);
            let points = surface.nurbs().points().iter();
            points.flat_map(far).fold(0.0_f64, f64::max).next_up()
        };
        let r = reach.max(f64::MIN_POSITIVE);
        // Size of the surface itself, not its distance from the origin.
        let size = {
            let points = surface.nurbs().points();
            let extent = |k: usize| {
                points
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                        let x = p.to_array()[k];
                        (lo.min(x), hi.max(x))
                    })
            };
            (0..3)
                .map(extent)
                .fold(0.0_f64, |s, (lo, hi)| s.max(hi - lo))
        };
        let area = size * size;
        let scale = core::array::from_fn(|k| match k {
            0 => area,
            1 => area * r,
            2..=4 => area * r * r,
            _ => area * r * r * r,
        });
        Self {
            surface,
            inner: inner_axis(surface, [0, 0]).unwrap_or(1),
            scale,
            cells: 0,
            certified,
            about,
            reach,
        }
    }

    /// Boundary integral along one loop. Below a fixed inner height the
    /// inner integral depends on the outer parameter alone, so a run of
    /// pieces in one patch shares one rectangle between its ends; each piece
    /// adds the strip between that height and its path.
    fn along(&mut self, l: &Loop) -> Result<Terms, FreeformError> {
        let (inner, outer) = (self.inner, 1 - self.inner);
        let mut sum = [Iv::ZERO; TERMS];
        let same = |a: &Piece, b: &Piece| a.cell == b.cell && a.turns[inner] == b.turns[inner];
        for run in l.pieces.chunk_by(same) {
            let (Some(first), Some(last)) = (run.first(), run.last()) else {
                continue;
            };
            let q = straight(first.q[outer][0], last.q[outer][DEGREE]);
            let level = first.q[inner][0];
            let (across, turns) = (first.cell[outer], first.turns[inner]);
            let top = Top::At(first.cell[inner], [level; DEGREE + 1]);
            add(&mut sum, self.column(across, q, top)?);
            if turns != 0.0 {
                let full = self.column(across, q, Top::Side)?;
                add(&mut sum, full.map(|x| x * Iv::pt(turns)));
            }
            for piece in run {
                let path = piece.q[inner];
                let still = |row: &Row, at: f64| row.iter().all(|x| *x == at);
                if still(&piece.q[outer], piece.q[outer][0]) || still(&path, level) {
                    continue;
                }
                let strip = self.rectangle(piece.cell, &piece.q[outer], level, &path)?;
                add(&mut sum, self.signed(strip));
            }
        }
        Ok(sum)
    }

    /// Green's theorem: `−∮ G du` for an inner `v`, `+∮ H dv` for an inner
    /// `u`.
    fn signed(&self, terms: Terms) -> Terms {
        if self.inner == 1 {
            terms.map(|x| -x)
        } else {
            terms
        }
    }

    /// The far side once around, in the direction that has the domain on
    /// its left.
    fn side(&mut self, outer: usize) -> Result<Terms, FreeformError> {
        let cuts = self.surface.cuts()[outer].clone();
        let mut sum = [Iv::ZERO; TERMS];
        for (j, pair) in cuts.windows(2).enumerate() {
            let (a, b) = if self.inner == 1 {
                (pair[1], pair[0])
            } else {
                (pair[0], pair[1])
            };
            add(&mut sum, self.column(j, straight(a, b), Top::Side)?);
        }
        Ok(sum)
    }

    fn whole(&mut self) -> Result<Terms, FreeformError> {
        self.side(1 - self.inner)
    }

    /// `∓∫ (∫ f d inner) d outer` over a panel, from the low side of the
    /// domain up to `top`.
    fn column(&mut self, across: usize, q: Row, top: Top) -> Result<Terms, FreeformError> {
        let mut sum = [Iv::ZERO; TERMS];
        if q.iter().all(|x| *x == q[0]) {
            return Ok(sum);
        }
        let cuts = self.surface.cuts()[self.inner].clone();
        let count = match top {
            Top::At(j, _) => j + 1,
            Top::Side => cuts.len() - 1,
        };
        for j in 0..count {
            let high = match top {
                Top::At(last, path) if last == j => path,
                _ => [cuts[j + 1]; DEGREE + 1],
            };
            if high.iter().all(|x| *x == cuts[j]) {
                continue;
            }
            let mut cell = [across; 2];
            cell[self.inner] = j;
            add(&mut sum, self.rectangle(cell, &q, cuts[j], &high)?);
        }
        Ok(self.signed(sum))
    }

    /// One patch strip under a panel, over local rectangles `(s, τ)`.
    fn rectangle(
        &mut self,
        cell: [usize; 2],
        q: &Row,
        low: f64,
        high: &Row,
    ) -> Result<Terms, FreeformError> {
        let mut sum = [Iv::ZERO; TERMS];
        let mut stack = vec![[(0.0, 1.0), (0.0, 1.0)]];
        while let Some(part) = stack.pop() {
            self.cells += 1;
            if self.cells > CELLS {
                return Err(FreeformError::Limit("face integral"));
            }
            let f = Integrand::new(
                self.surface,
                self.inner,
                cell,
                (q, low, high),
                part,
                self.about,
            );
            let found = if let Some(small) = f.negligible(&self.scale) {
                Ok(small)
            } else if self.certified {
                f.integral(&self.scale)
            } else {
                f.estimate(&self.scale)
            };
            match found {
                Ok(terms) => add(&mut sum, terms),
                Err(axis) => {
                    // Keep rectangles from getting thin.
                    let width = part.map(|(a, b)| b - a);
                    let axis = if width[1 - axis] > 2.0 * width[axis] {
                        1 - axis
                    } else {
                        axis
                    };
                    let (a, b) = part[axis];
                    if b - a < 1e-6 {
                        return Err(FreeformError::Limit("face integral"));
                    }
                    let m = 0.5 * (a + b);
                    let (mut one, mut two) = (part, part);
                    one[axis] = (a, m);
                    two[axis] = (m, b);
                    stack.push(two);
                    stack.push(one);
                }
            }
        }
        Ok(sum)
    }
}

/// The integrand over `x, y ∈ [−1, 1]`.
struct Integrand {
    expansion: Expansion,
    inner: usize,
    outer_path: [Iv; DEGREE + 1],
    low: Iv,
    /// Coefficients of `top − low`.
    rise: [Iv; DEGREE + 1],
    /// `τ = tau.0 + tau.1 y`.
    tau: [Iv; 2],
    /// What positions are shifted by.
    about: Option<[Iv; 3]>,
}

impl Integrand {
    fn new(
        surface: &SplineSurface,
        inner: usize,
        cell: [usize; 2],
        (q, low, high): (&Row, f64, &Row),
        part: [(f64, f64); 2],
        about: Vec3,
    ) -> Integrand {
        let (s, t) = (part[0], part[1]);
        let m = |(a, b): (f64, f64)| 0.5 * (a + b);
        let c: [H; ORDER] = core::array::from_fn(|i| {
            let get = |r: &Row| r.get(i).map_or(Iv::ZERO, |&x| Iv::pt(x));
            let rise = high.get(i).map_or(Iv::ZERO, |&x| Iv::pt(x) - Iv::pt(low));
            [get(q), rise, Iv::ZERO, Iv::ZERO]
        });
        let p = powers(&c, DEGREE, Iv::pt(m(s)), Iv::pt(s.1));
        let outer_path: [Iv; DEGREE + 1] = core::array::from_fn(|i| p[i][0]);
        let rise: [Iv; DEGREE + 1] = core::array::from_fn(|i| p[i][1]);
        let range = |c: &[Iv; DEGREE + 1]| {
            let spread: f64 = c[1..].iter().map(|c| c.mag()).sum();
            (c[0].mid() - spread, c[0].mid() + spread)
        };
        let up = range(&rise);
        let ends = [t.0 * up.0, t.0 * up.1, t.1 * up.0, t.1 * up.1];
        let mut uv = [range(&outer_path); 2];
        uv[inner] = (
            low + ends.iter().fold(f64::INFINITY, |a, &b| a.min(b)),
            low + ends.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b)),
        );
        let patch = &surface.patches()[surface.patch_index(cell)];
        Integrand {
            expansion: Expansion::new(patch, uv),
            inner,
            outer_path,
            low: Iv::pt(low),
            rise,
            tau: [Iv::pt(m(t)), Iv::pt(t.1) - Iv::pt(m(t))],
            about: (about != Vec3::default()).then(|| about.to_array().map(|x| Iv::pt(-x))),
        }
    }

    fn at<T: Field>(&self, x: T, y: T) -> [T; TERMS] {
        let zero = T::of(Iv::ZERO);
        let (mut o, mut rate, mut rise) = (zero, zero, zero);
        for i in (0..=DEGREE).rev() {
            rate = rate * x + o;
            o = o * x + T::of(self.outer_path[i]);
            rise = rise * x + T::of(self.rise[i]);
        }
        let w = T::of(self.low) + rise * (T::of(self.tau[0]) + y.times(self.tau[1]));
        let mut uv = [zero; 2];
        uv[self.inner] = self.expansion.variable(self.inner, w);
        uv[1 - self.inner] = self.expansion.variable(1 - self.inner, o);
        let l = self.expansion.local(uv);
        let jacobian = rate * rise.times(self.tau[1]);
        let area = (l.m[0] * l.m[0] + l.m[1] * l.m[1] + l.m[2] * l.m[2]).root();
        let k = jacobian * l.lambda;
        let n = l.m.map(|m| m * k);
        let p = match self.about {
            Some(shift) => core::array::from_fn(|i| l.p[i] + T::of(shift[i])),
            None => l.p,
        };
        let third = Iv::pt(1.0).div(Iv::pt(3.0));
        let half = Iv::pt(0.5);
        let square: [T; 3] = core::array::from_fn(|i| p[i] * p[i] * n[i]);
        [
            area * k,
            (p[0] * n[0] + p[1] * n[1] + p[2] * n[2]).times(third),
            square[0].times(half),
            square[1].times(half),
            square[2].times(half),
            (square[0] * p[0]).times(third),
            (square[1] * p[1]).times(third),
            (square[2] * p[2]).times(third),
            (square[0] * p[1]).times(half),
            (square[1] * p[2]).times(half),
            (square[2] * p[0]).times(half),
        ]
    }

    /// Four times the integrand's enclosure, when that is narrow enough:
    /// strips along an edge that follows a parameter line.
    fn negligible(&self, scale: &[f64; TERMS]) -> Option<Terms> {
        const WIDTH: f64 = 1e-13;
        // The size of the area element is known before any series is taken.
        let size: f64 = self.rise.iter().map(|c| c.mag()).sum();
        if size > 1e-6 {
            return None;
        }
        let all = Iv::new(-1.0, 1.0);
        let f = self.at(all, all).map(|x| x.scale(4.0));
        f.iter()
            .zip(scale)
            .all(|(f, scale)| f.width() <= WIDTH * scale)
            .then_some(f)
    }

    /// The product rule with its truncation error, or the direction to
    /// halve when that is above the target.
    fn integral(&self, scale: &[f64; TERMS]) -> Result<Terms, usize> {
        let error = [
            self.truncation(0, scale).ok_or(0_usize)?,
            self.truncation(1, scale).ok_or(1_usize)?,
        ];
        let mut sum = [Iv::ZERO; TERMS];
        for (x, wx) in rule() {
            for (y, wy) in rule() {
                let f = self.at(x, y);
                for (s, f) in sum.iter_mut().zip(f) {
                    *s = *s + f * wx * wy;
                }
            }
        }
        for (k, s) in sum.iter_mut().enumerate() {
            *s = s.inflate(error[0][k] + error[1][k]);
        }
        Ok(sum)
    }

    /// The 8-point product rule in plain arithmetic, when the 4-point rule
    /// agrees with it. For an analytic integrand the error of the former is
    /// about the square of that of the latter, relative to its size.
    fn estimate(&self, scale: &[f64; TERMS]) -> Result<Terms, usize> {
        const AGREE: f64 = 2e-8;
        const COARSE: [(f64, f64); 2] = [
            (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
            (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        ];
        let mut sums = [[0.0; TERMS]; 3];
        let signed = |rule: &[(f64, f64)]| -> Vec<(f64, f64)> {
            rule.iter().flat_map(|&(x, w)| [(x, w), (-x, w)]).collect()
        };
        let fine: [(f64, f64); 4] = core::array::from_fn(|i| (NODES[i], WEIGHTS[i]));
        let (fine, coarse) = (signed(&fine), signed(&COARSE));
        // The full rule, and coarse in one direction each.
        for (sum, (xs, ys)) in
            sums.iter_mut()
                .zip([(&fine, &fine), (&coarse, &fine), (&fine, &coarse)])
        {
            for &(x, wx) in xs {
                for &(y, wy) in ys {
                    for (s, f) in sum.iter_mut().zip(self.at(x, y)) {
                        *s += f * wx * wy;
                    }
                }
            }
        }
        let gap = |k: usize| {
            (0..TERMS).fold(0.0_f64, |m, i| {
                let gap = (sums[k][i] - sums[0][i]).abs() / scale[i];
                if gap.is_nan() {
                    f64::INFINITY
                } else {
                    m.max(gap)
                }
            })
        };
        let (x, y) = (gap(1), gap(2));
        if x > AGREE || y > AGREE {
            return Err(usize::from(y > x));
        }
        Ok(sums[0].map(Iv::pt))
    }

    /// Bound of the rule's error in one direction, when it is below the
    /// target: for a function bounded by `M` in the ellipse with foci `±1`
    /// and half axes summing to `ρ`, the `n`-point rule errs by at most
    /// `64/15 · M ρ^{−2n} / (1 − ρ^{−2})`. `M` is taken over tiles of the
    /// ellipse times the other direction's interval.
    fn truncation(&self, axis: usize, scale: &[f64; TERMS]) -> Option<[f64; TERMS]> {
        const TARGET: f64 = 1e-13;
        const TILES: usize = 40;
        const RHO: f64 = 3.0;
        let (a, b) = (0.5 * (RHO + 1.0 / RHO), 0.5 * (RHO - 1.0 / RHO));
        // Twice the one-dimensional bound: the other direction has length
        // two. The 1.01 covers the rounding of these constants.
        let decay = (0..2 * POINTS).fold(1.0, |d, _| d / RHO);
        let factor = 1.01 * 2.0 * 64.0 / 15.0 * decay / (1.0 - 1.0 / (RHO * RHO));
        let mut worst = [0.0_f64; TERMS];
        let mut tiles = 0;
        // The integrand is real on the real axis: half the ellipse will do.
        let mut stack = vec![[(-a, a), (0.0, b), (-1.0, 1.0)]];
        while let Some(tile) = stack.pop() {
            let [re, im, line] = tile.map(|(lo, hi)| Iv::new(lo, hi));
            let (x, y) = (re.mig() / a, im.mig() / b);
            if x * x + y * y > 1.0 + 1e-9 {
                continue;
            }
            tiles += 1;
            let (wide, line) = (
                Civ { re, im },
                Civ {
                    re: line,
                    im: Iv::ZERO,
                },
            );
            let f = if axis == 0 {
                self.at(wide, line)
            } else {
                self.at(line, wide)
            };
            let bound = f.map(|f| factor * f.mag());
            if bound.iter().zip(scale).all(|(e, s)| *e <= TARGET * s) {
                for (w, e) in worst.iter_mut().zip(bound) {
                    *w = w.max(e);
                }
                continue;
            }
            if tiles + stack.len() >= TILES {
                return None;
            }
            let size = [
                (tile[0].1 - tile[0].0) / a,
                (tile[1].1 - tile[1].0) / b,
                tile[2].1 - tile[2].0,
            ];
            let k = (0..3).fold(0, |m, k| if size[k] > size[m] { k } else { m });
            let m = 0.5 * (tile[k].0 + tile[k].1);
            let (mut one, mut two) = (tile, tile);
            one[k].1 = m;
            two[k].0 = m;
            stack.push(two);
            stack.push(one);
        }
        Some(worst)
    }
}
