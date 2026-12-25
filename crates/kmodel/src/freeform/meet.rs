//! The complete meeting of two spline surfaces.
//!
//! **Search.** Pairs of pieces of the two surfaces are subdivided until each
//! is certified apart or lies in a certified chart (`meet_chart`). Nothing
//! is dropped undecided, so what the charts do not show does not exist:
//! small loops included, since a loop has pieces that never come apart.
//!
//! **Charts.** A pair that does not separate offers a starting point for a
//! Newton step to a common point, or to a pair of points with parallel
//! normals. From a common point the component is followed by overlapping
//! tubes, each certified to hold exactly one arc, to a border, to a contact
//! or back to its start. Two points with parallel normals nearer than
//! [`EPS_ON`] are a contact; between that and [`EPS_OFF`] the answer is
//! [`MeetError::Ambiguous`]. While normals may be parallel, pieces count as
//! apart only beyond [`EPS_OFF`], so every contact is found.
//!
//! **Curves.** Each component is carried by a quintic spline with traces on
//! both surfaces (`meet_fit`), certified to run inside the component's own
//! charts. All interval work is done about a centre near the meeting; a pair
//! far from the origin is first moved near it by an exact translation.

use kgeom::nurbs::{NurbsCurve, NurbsSurface};
use kgeom::surface::Dir;
use kgeom::vec::{Point3, Vec3};

use super::meet_chart::{
    Axes, Chart, Core, Gap, Pair, Shape, Spot, Tube, bend, core, gap, outward, tube,
};
use super::meet_fit;
use super::meet_sheet::{Sheet, Tree, across};
use super::trace::Trace;
use super::{FreeformError, SplineCurve, SplineSurface};
use crate::numeric::{EPS_OFF, EPS_ON};
use crate::ssi::num::Iv;

/// Parameters nearer to a border than this share of the domain are not told
/// from it.
const AT_BORDER: f64 = 1e-10;

/// What to spend and how closely to fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeetOptions {
    /// Certified distance of each curve from both surfaces.
    pub tolerance: f64,
    /// Pairs of pieces the search may visit.
    pub pairs: usize,
    /// Certified tubes it may build.
    pub tubes: usize,
}

impl Default for MeetOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-9,
            pairs: 1_000_000,
            tubes: 20_000,
        }
    }
}

/// Typed refusal of a meeting.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MeetError {
    /// The surfaces stay within the guard band of each other over an area
    /// about this point.
    Overlap {
        /// A point of the area.
        near: Point3,
    },
    /// A decision fell inside the guard band.
    Ambiguous {
        /// The undecided predicate.
        what: &'static str,
        /// A point near it.
        near: Point3,
    },
    /// The work budget is spent.
    Limit(&'static str),
    /// A curve could not be carried by the spline class.
    Carrier(FreeformError),
    /// Input outside the contract.
    Invalid(&'static str),
}

impl core::fmt::Display for MeetError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for MeetError {}

/// Where an open curve ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeetEnd {
    /// On a border of surface `surface` (0 or 1): the low or high side of
    /// parameter `axis`.
    Border {
        /// First or second surface.
        surface: usize,
        /// Parameter direction.
        axis: usize,
        /// High side of the domain.
        high: bool,
    },
    /// At the contact with this index in [`Meeting::contacts`].
    Contact(usize),
}

/// How the surfaces meet at an isolated contact.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactKind {
    /// They touch and do not meet otherwise nearby.
    Isolated,
    /// Two branches of the meeting cross.
    Node,
}

/// An isolated point where the surfaces are tangent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Contact {
    /// Midway between the two surface points with parallel normals.
    pub point: Point3,
    /// Their parameters.
    pub uv: [[f64; 2]; 2],
    /// Enclosure of their signed distance along the first normal, within
    /// [`EPS_ON`] of zero.
    pub gap: Iv,
    /// Structure of the meeting there.
    pub kind: ContactKind,
    /// Radius of the region treated as this contact, in which the surfaces
    /// are within [`EPS_OFF`] of each other.
    pub radius: f64,
}

/// One component of the meeting, or an arc of it between contacts.
#[derive(Debug, Clone, PartialEq)]
pub struct MeetCurve {
    /// The carrier, along `n_a × n_b` for a transversal component; closed
    /// when the component is.
    pub curve: SplineCurve,
    /// Its paths on the two surfaces with certified deviations.
    pub traces: [Trace; 2],
    /// Start and end of an open curve.
    pub ends: Option<[MeetEnd; 2]>,
    /// The surfaces are tangent along the whole curve.
    pub touch: bool,
    /// Certified bound of the distance of every point of the curve to the
    /// exact component, outside the regions of contacts at its ends. For a
    /// touch: half the width of the band that holds all common points.
    pub offset: f64,
}

/// The complete meeting of two surfaces.
#[derive(Debug, Clone, PartialEq)]
pub struct Meeting {
    /// Components, arcs between contacts, and touching curves.
    pub curves: Vec<MeetCurve>,
    /// Isolated contacts.
    pub contacts: Vec<Contact>,
    /// Pairs of pieces visited.
    pub pairs: usize,
    /// Certified tubes built.
    pub tubes: usize,
}

/// A component as a chain of tubes.
pub(super) struct Chain {
    pub(super) tubes: Vec<Tube>,
    /// End spots of an open chain.
    pub(super) ends: Option<[(MeetEnd, Spot); 2]>,
    pub(super) touch: bool,
}

/// Every component of the meeting of two surfaces.
///
/// Transversal components come as closed curves or as curves between
/// borders; where the surfaces are tangent at a point the curves end there
/// and [`Meeting::contacts`] says so; a tangency along a curve is a curve
/// with [`MeetCurve::touch`]. A decision within the guard band, a component
/// that runs along a border, a contact on a border and surfaces that overlap
/// are refused.
pub fn meet(
    a: &SplineSurface,
    b: &SplineSurface,
    options: &MeetOptions,
) -> Result<Meeting, MeetError> {
    if !(options.tolerance > 0.0 && options.tolerance <= EPS_ON) {
        return Err(MeetError::Invalid("tolerance"));
    }
    let Some(c) = far_centre(a, b) else {
        return meet_near(a, b, options);
    };
    let near = |s: &SplineSurface| moved_near(s, c).map_err(MeetError::Carrier);
    match meet_near(&near(a)?, &near(b)?, options) {
        Ok(found) => found.moved(c),
        Err(MeetError::Overlap { near }) => Err(MeetError::Overlap { near: near + c }),
        Err(MeetError::Ambiguous { what, near }) => Err(MeetError::Ambiguous {
            what,
            near: near + c,
        }),
        Err(e) => Err(e),
    }
}

/// A translation that brings a pair far from the origin near it exactly:
/// the difference of every control coordinate and `c` is a double.
fn far_centre(a: &SplineSurface, b: &SplineSurface) -> Option<Vec3> {
    let points = || {
        let nets = [a, b].map(|s| s.nurbs().points());
        nets[0].iter().chain(nets[1])
    };
    let (centre, _) = common(a, b)?;
    let size = points().fold(0.0_f64, |m, p| m.max((*p - centre).norm()));
    let c = centre.to_array().map(|x| {
        if x.abs() <= 4.0 * size {
            return 0.0;
        }
        // Few bits: a multiple of the last place of every coordinate, which
        // are all of the size of `x`.
        let (big, mut step) = (x.abs(), 1.0_f64);
        while step > big * 1e-6 {
            step *= 0.5;
        }
        while step < big * 1e-7 {
            step *= 2.0;
        }
        (x / step).round() * step
    });
    // The rounding error of a difference is itself a double.
    let error = |p: f64, c: f64| {
        let d = p - c;
        let t = d - p;
        (p - (d - t)) - (c + t)
    };
    let exact = points().all(|p| {
        let p = p.to_array();
        (0..3).all(|k| error(p[k], c[k]) == 0.0)
    });
    (c != [0.0; 3] && exact).then(|| Vec3::from_array(c))
}

fn moved_near(s: &SplineSurface, c: Vec3) -> Result<SplineSurface, FreeformError> {
    let n = s.nurbs();
    NurbsSurface::new(
        n.degree_u(),
        n.degree_v(),
        n.knots(Dir::U).as_slice().to_vec(),
        n.knots(Dir::V).as_slice().to_vec(),
        n.points().iter().map(|p| *p - c).collect(),
        n.weights().map(<[f64]>::to_vec),
    )
    .map_err(|_| FreeformError::Invalid("surface moved to the origin"))
    .and_then(SplineSurface::new)
}

impl Meeting {
    /// The same meeting moved back, with the rounding in the bounds.
    fn moved(mut self, c: Vec3) -> Result<Self, MeetError> {
        for curve in &mut self.curves {
            let n = curve.curve.nurbs();
            let points: Vec<Point3> = n.points().iter().map(|p| *p + c).collect();
            let off = points.iter().fold(0.0_f64, |m, p| m.max(p.norm())) * 4e-16;
            let back = NurbsCurve::new(n.degree(), n.knots().as_slice().to_vec(), points, None)
                .map_err(|_| FreeformError::Invalid("carrier of a meeting"))
                .and_then(SplineCurve::new)
                .map_err(MeetError::Carrier)?;
            if back.period().is_none() && curve.ends.is_none() {
                // The seam is lost in the rounding of the far place.
                return Err(MeetError::Carrier(FreeformError::Crease { at: 0.0 }));
            }
            curve.curve = back;
            curve.offset += off;
            for trace in &mut curve.traces {
                trace.deviation += off;
                for panel in &mut trace.panels {
                    panel.deviation += off;
                }
            }
        }
        for contact in &mut self.contacts {
            contact.point += c;
        }
        Ok(self)
    }
}

fn meet_near(
    a: &SplineSurface,
    b: &SplineSurface,
    options: &MeetOptions,
) -> Result<Meeting, MeetError> {
    let Some((centre, scale)) = common(a, b) else {
        return Ok(Meeting {
            curves: Vec::new(),
            contacts: Vec::new(),
            pairs: 0,
            tubes: 0,
        });
    };
    let sheets = [Sheet::new(a, centre), Sheet::new(b, centre)];
    let mut search = Search {
        pair: &sheets,
        scale,
        options,
        charts: Vec::new(),
        cores: Vec::new(),
        chains: Vec::new(),
        tubes: 0,
        pairs: 0,
    };
    search.run()?;
    let contacts = search.contacts()?;
    let mut curves = Vec::with_capacity(search.chains.len());
    for chain in &search.chains {
        curves.push(meet_fit::carry(
            &sheets,
            chain,
            &search.cores,
            scale,
            options.tolerance,
        )?);
    }
    Ok(Meeting {
        curves,
        contacts,
        pairs: search.pairs,
        tubes: search.tubes,
    })
}

/// Middle and diagonal of the common part of the control boxes.
fn common(a: &SplineSurface, b: &SplineSurface) -> Option<(Vec3, f64)> {
    let bounds = |s: &SplineSurface| {
        let p = s.nurbs().points();
        p.iter()
            .fold((p[0], p[0]), |(lo, hi), &x| (lo.min(x), hi.max(x)))
    };
    let (p, q) = (bounds(a), bounds(b));
    let (lo, hi) = (p.0.max(q.0), p.1.min(q.1));
    let slack = 2.0 * EPS_OFF;
    let gap = hi - lo;
    if gap.x < -slack || gap.y < -slack || gap.z < -slack {
        return None;
    }
    let size = (p.1 - p.0).norm().min((q.1 - q.0).norm());
    Some(((lo + hi) * 0.5, gap.norm().clamp(0.05 * size, size)))
}

struct Search<'a, 'b> {
    pair: Pair<'a, 'b>,
    scale: f64,
    options: &'b MeetOptions,
    charts: Vec<Chart>,
    cores: Vec<Core>,
    chains: Vec<Chain>,
    tubes: usize,
    pairs: usize,
}

/// A pair of points with parallel normals.
struct Critical {
    spot: Spot,
    g: f64,
    /// Principal second differences: along `spot.t` (weaker) and across.
    bend: [f64; 2],
}

impl Search<'_, '_> {
    fn near(&self, p: Vec3) -> Point3 {
        outward(p, self.pair[0].centre)
    }

    fn unsure<T>(&self, what: &'static str, p: Vec3) -> Result<T, MeetError> {
        Err(MeetError::Ambiguous {
            what,
            near: self.near(p),
        })
    }

    fn run(&mut self) -> Result<(), MeetError> {
        let mut trees = [Tree::new(&self.pair[0]), Tree::new(&self.pair[1])];
        let mut stack = first_pairs(&trees);
        while let Some((i, j, depth)) = stack.pop() {
            self.pairs += 1;
            if self.pairs > self.options.pairs {
                return Err(MeetError::Limit("pairs of surface pieces"));
            }
            let (a, b) = (&trees[0].pieces[i], &trees[1].pieces[j]);
            let parallel = a.may_be_parallel(b);
            if a.apart(b, if parallel { EPS_OFF } else { 0.0 }) {
                continue;
            }
            if self.settled(&trees, i, j) {
                continue;
            }
            let near = (a.c + b.c) * 0.5;
            let size = a.size + b.size;
            if depth % 4 == 0 && a.spread < 0.7 && b.spread < 0.7 {
                let start = [a.mid(), b.mid()];
                let mut news = false;
                if parallel && let Some(found) = self.critical(near, start, 2.0 * size) {
                    news |= self.contact(&found)?;
                }
                if !news && let Some(spot) = self.common_point(near, start, 1.5 * size) {
                    news |= self.component(spot)?;
                }
                if news && self.settled(&trees, i, j) {
                    continue;
                }
            }
            let (a, b) = (&trees[0].pieces[i], &trees[1].pieces[j]);
            if a.size.max(b.size) < 1e-9 * self.scale {
                return self.unsure("meeting that no chart holds", near);
            }
            if a.size >= b.size {
                for k in trees[0].kids(&self.pair[0], i).into_iter().rev() {
                    stack.push((k, j, depth + 1));
                }
            } else {
                for k in trees[1].kids(&self.pair[1], j).into_iter().rev() {
                    stack.push((i, k, depth + 1));
                }
            }
        }
        Ok(())
    }

    /// Whether a chart holds every common point of two pieces.
    fn settled(&self, trees: &[Tree; 2], i: usize, j: usize) -> bool {
        let (a, b) = (&trees[0].pieces[i], &trees[1].pieces[j]);
        self.charts.iter().any(|chart| {
            let reach = chart.half[0] + chart.half[1];
            if (a.c - chart.axes.o).norm() > reach + a.size {
                return false;
            }
            let over = [chart.axes.t, chart.axes.e].map(|d| {
                let (p, q) = (a.range(chart.axes.o, d), b.range(chart.axes.o, d));
                // Contacts count up to the outer guard bound.
                (p.0.max(q.0) - EPS_OFF, p.1.min(q.1) + EPS_OFF)
            });
            chart.holds(self.pair, [a.rect, b.rect], over)
        })
    }

    /// A common point near a place, from the line in which the tangent
    /// planes meet.
    fn common_point(&self, near: Vec3, start: [[f64; 2]; 2], reach: f64) -> Option<Spot> {
        let n: [Vec3; 2] = core::array::from_fn(|k| self.pair[k].normal(start[k]));
        let t = n[0].cross(n[1]);
        if t.norm() < 1e-7 {
            return None;
        }
        let side = if n[0].dot(n[1]) < 0.0 { -1.0 } else { 1.0 };
        let axes = Axes::new(near, t, n[0] + n[1] * side)?;
        let found = level(self.pair, &axes, [0.0, 0.0], start, reach, 0.0)?;
        let spot = Spot::of(&found)?;
        ((spot.p - near).norm() <= reach && spot.sine > 1e-7).then_some(spot)
    }

    /// Newton steps to parallel normals: a zero of the gradient of the
    /// height difference. Where the Hessian is singular only its strong
    /// direction is stepped along.
    fn critical(&self, near: Vec3, start: [[f64; 2]; 2], reach: f64) -> Option<Critical> {
        let d = (1e-4 * self.scale).min(0.1 * reach);
        let n = self.pair[0].normal(start[0]);
        let mut axes = Axes::new(near, across(n), n)?;
        let mut at = gap(self.pair, &axes, [0.0, 0.0], start)?;
        for turn in 0..2 {
            for _ in 0..20 {
                let (l, v) = principal(bend(self.pair, &axes, &at, d)?);
                let mut step = [0.0; 2];
                for k in 0..2 {
                    if l[k].abs() > 1e-5 * l[1].abs() && l[k] != 0.0 {
                        let s = (at.dg[0] * v[k][0] + at.dg[1] * v[k][1]) / l[k];
                        step[0] -= s * v[k][0];
                        step[1] -= s * v[k][1];
                    }
                }
                let size = (step[0] * step[0] + step[1] * step[1]).sqrt();
                let cut = if size > 0.5 * reach {
                    0.5 * reach / size
                } else {
                    1.0
                };
                let xy = [at.xy[0] + cut * step[0], at.xy[1] + cut * step[1]];
                if xy[0].abs().max(xy[1].abs()) > reach {
                    return None;
                }
                at = gap(self.pair, &axes, xy, at.uv())?;
                if size < 1e-13 * self.scale {
                    break;
                }
            }
            if turn == 0 {
                let n = at.on[0].n;
                axes = Axes::new(at.middle(), across(n), n)?;
                at = gap(self.pair, &axes, [0.0, 0.0], at.uv())?;
            }
        }
        if at.dg[0].abs().max(at.dg[1].abs()) > 1e-9 {
            return None;
        }
        let (l, v) = principal(bend(self.pair, &axes, &at, d)?);
        let n = at.on.map(|x| x.n);
        Some(Critical {
            spot: Spot {
                p: at.middle(),
                uv: at.uv(),
                n,
                t: axes.t * v[0][0] + axes.e * v[0][1],
                sine: 0.0,
            },
            g: at.g,
            bend: l,
        })
    }

    /// How far inside its domains a spot is, as a share of them; negative
    /// outside.
    fn depth(&self, spot: &Spot) -> f64 {
        let mut least = f64::INFINITY;
        for (sheet, uv) in self.pair.iter().zip(spot.uv) {
            for (k, x) in uv.into_iter().enumerate() {
                let (lo, hi) = sheet.domain[k];
                if sheet.has_border(k, false) {
                    least = least.min((x - lo) / (hi - lo));
                }
                if sheet.has_border(k, true) {
                    least = least.min((hi - x) / (hi - lo));
                }
            }
        }
        least
    }

    /// Distance of the two surface points of a spot.
    fn split(&self, spot: &Spot) -> f64 {
        (self.pair[0].eval(spot.uv[0]).p - self.pair[1].eval(spot.uv[1]).p).norm()
    }

    fn known(&self, spot: &Spot) -> bool {
        let slack = 1e-11 * self.scale;
        self.charts.iter().any(|c| c.has(self.pair, spot, slack))
    }

    fn add_tube(&mut self, spot: &Spot, h: f64, touch: bool) -> Result<Option<Tube>, MeetError> {
        let mut h = h.min(0.25 * self.scale);
        while h > 1e-10 * self.scale {
            self.tubes += 1;
            if self.tubes > 4 * self.options.tubes {
                return Err(MeetError::Limit("tubes along a meeting"));
            }
            if let Some(found) = tube(self.pair, spot, h, touch) {
                return Ok(Some(found));
            }
            h *= 0.65;
        }
        Ok(None)
    }

    /// Certify what two points with parallel normals are. `true` when that
    /// gave new charts.
    fn contact(&mut self, found: &Critical) -> Result<bool, MeetError> {
        let spot = &found.spot;
        let depth = self.depth(spot);
        if found.g.abs() >= EPS_OFF || depth < -AT_BORDER || self.known(spot) {
            return Ok(false);
        }
        // Does the difference stay flat along the weak direction, or all
        // around?
        let far = 0.02 * self.scale;
        let flat = |bend: f64| 0.5 * bend.abs() * far * far < EPS_OFF;
        if depth <= AT_BORDER {
            // A point of a ridge may be found anywhere along it.
            if flat(found.bend[0])
                && !flat(found.bend[1])
                && let Some(axes) = spot.axes(true)
                && let Some(inner) = [far, -far].into_iter().find_map(|x| {
                    ridge(self.pair, &axes, x, spot.uv, far, 1e-4 * self.scale)
                        .filter(|s| self.depth(s) > AT_BORDER && self.split(s) < EPS_OFF)
                })
                && let Some(inner) = self.critical(inner.p, inner.uv, 0.5 * far)
                && self.depth(&inner.spot) > AT_BORDER
            {
                return self.contact(&inner);
            }
            return self.unsure("contact on a border", spot.p);
        }
        if found.g.abs() > EPS_ON {
            return self.unsure("distance of two surfaces at a contact", spot.p);
        }
        if flat(found.bend[0]) {
            let axes = spot
                .axes(true)
                .ok_or(MeetError::Invalid("contact without a frame"))?;
            let within = |x: f64, y: f64| {
                gap(self.pair, &axes, [far * x, far * y], spot.uv)
                    .is_some_and(|g| g.g.abs() < EPS_OFF)
            };
            let along = |x: f64| {
                let d = 1e-4 * self.scale;
                ridge(self.pair, &axes, x, spot.uv, far, d)
                    .is_some_and(|s| self.split(&s) < EPS_OFF)
            };
            if flat(found.bend[1]) {
                let c = core::f64::consts::FRAC_1_SQRT_2;
                let all = [(1.0, 0.0), (0.0, 1.0), (c, c), (c, -c)]
                    .into_iter()
                    .all(|(x, y)| within(x, y) && within(-x, -y));
                if all {
                    return Err(MeetError::Overlap {
                        near: self.near(spot.p),
                    });
                }
            } else if along(far) && along(-far) {
                return self.touch(spot);
            }
        }
        let Some(made) = core(self.pair, spot, found.bend, 0.02 * self.scale) else {
            return self.unsure("contact that is not isolated", spot.p);
        };
        for (sheet, side) in self.pair.iter().zip(&made.chart.sides) {
            for k in 0..2 {
                let (lo, hi) = sheet.domain[k];
                if (sheet.has_border(k, false) && side.rect[k].lo() <= lo)
                    || (sheet.has_border(k, true) && side.rect[k].hi() >= hi)
                {
                    return self.unsure("contact on a border", spot.p);
                }
            }
        }
        self.charts.push(made.chart);
        self.cores.push(made);
        Ok(true)
    }

    fn touch(&mut self, spot: &Spot) -> Result<bool, MeetError> {
        let Some(first) = self.add_tube(spot, 0.1 * self.scale, true)? else {
            return self.unsure("touch that is not certified", spot.p);
        };
        self.follow_both(first, true)?;
        Ok(true)
    }

    /// Follow the component of a common point, unless it is known. `true`
    /// when that gave new charts.
    fn component(&mut self, spot: Spot) -> Result<bool, MeetError> {
        if self.known(&spot) {
            return Ok(false);
        }
        let depth = self.depth(&spot);
        // Nearly tangent: a contact close by comes first.
        if spot.sine < 0.1
            && let Some(found) = self.critical(spot.p, spot.uv, 0.05 * self.scale)
            && self.contact(&found)?
        {
            return Ok(true);
        }
        let Some(first) = self.add_tube(&spot, 0.1 * self.scale, false)? else {
            if depth < 0.0 {
                return Ok(false);
            }
            return self.unsure("common point that is not certified transversal", spot.p);
        };
        if depth > AT_BORDER {
            self.follow_both(first, false)?;
            return Ok(true);
        }
        // The arc of the tube is inside the domains on one interval of `t`
        // at most.
        let h = first.chart.half[0];
        let (mut lo, mut hi) = (-h, h);
        for (i, k, high) in sides() {
            if !self.pair[i].has_border(k, high) {
                continue;
            }
            let inside = |s: &Spot| self.inset(s, (i, k, high)) > 0.0;
            let ends = [-h, h].map(|x| self.advance(&first, x, false));
            let [Some(l), Some(r)] = ends else {
                return self.unsure("meeting near a border", spot.p);
            };
            match (inside(&l), inside(&r)) {
                (true, true) => {}
                (false, false) => hi = -2.0 * h,
                (l_in, _) => {
                    let Some((x, _)) = self.crossing(&first, [-h, h], (i, k, high), false) else {
                        return self.unsure("meeting near a border", spot.p);
                    };
                    if l_in {
                        hi = hi.min(x);
                    } else {
                        lo = lo.max(x);
                    }
                }
            }
        }
        if hi - lo > 1e-7 * h {
            let Some(inner) = self.advance(&first, 0.5 * (lo + hi), false) else {
                return self.unsure("meeting near a border", spot.p);
            };
            if self.depth(&inner) <= AT_BORDER {
                return self.unsure("meeting along a border", spot.p);
            }
            return self.component(inner);
        }
        if hi - lo > -1e-7 * h {
            return self.unsure("meeting through a corner", spot.p);
        }
        self.charts.push(first.chart);
        Ok(true)
    }

    fn follow_both(&mut self, first: Tube, touch: bool) -> Result<(), MeetError> {
        let (ahead, end) = self.follow(&first, 1.0, touch)?;
        let mut tubes = vec![first];
        let ends = match end {
            None => {
                tubes.extend(ahead);
                None
            }
            Some(end) => {
                let (mut back, start) = self.follow(&first, -1.0, touch)?;
                let Some(start) = start else {
                    return self.unsure("component that closes one way only", first.spot.p);
                };
                back.reverse();
                back.push(first);
                back.extend(ahead);
                tubes = back;
                Some([start, end])
            }
        };
        self.charts.extend(tubes.iter().map(|t| t.chart));
        self.chains.push(Chain { tubes, ends, touch });
        Ok(())
    }

    /// Tubes from `first` in one direction until a border, a contact, or
    /// (`None`) the start again.
    #[allow(clippy::type_complexity)]
    fn follow(
        &mut self,
        first: &Tube,
        way: f64,
        touch: bool,
    ) -> Result<(Vec<Tube>, Option<(MeetEnd, Spot)>), MeetError> {
        let mut out: Vec<Tube> = Vec::new();
        let mut tried = 0.3;
        loop {
            let last = *out.last().unwrap_or(first);
            if out.len() > self.options.tubes {
                return Err(MeetError::Limit("tubes along a meeting"));
            }
            let h = last.chart.half[0];
            let next = [0.7, 0.55, 0.62, 0.45].into_iter().find_map(|x| {
                let next = self.advance(&last, way * x * h, touch)?;
                (self.depth(&next).abs() > AT_BORDER).then_some((way * x * h, next))
            });
            let Some((x, next)) = next else {
                return self.unsure("meeting that is lost or runs along a border", last.spot.p);
            };
            if self.depth(&next) < 0.0 {
                let mut least: Option<(f64, Spot, MeetEnd)> = None;
                for (i, k, high) in sides() {
                    if !self.pair[i].has_border(k, high) || self.inset(&next, (i, k, high)) > 0.0 {
                        continue;
                    }
                    let Some((x, spot)) = self.crossing(&last, [0.0, x], (i, k, high), touch)
                    else {
                        return self.unsure("meeting near a border", next.p);
                    };
                    if least.is_none_or(|l| x.abs() < l.0.abs()) {
                        let end = MeetEnd::Border {
                            surface: i,
                            axis: k,
                            high,
                        };
                        least = Some((x, spot, end));
                    }
                }
                let Some((_, spot, end)) = least else {
                    return self.unsure("meeting near a border", next.p);
                };
                return Ok((out, Some((end, spot))));
            }
            if touch {
                if self.split(&next) > EPS_ON {
                    return self.unsure("touch that parts", next.p);
                }
            } else {
                if next.sine < tried {
                    tried = 0.6 * next.sine;
                    if let Some(found) = self.critical(next.p, next.uv, 0.2 * self.scale) {
                        self.contact(&found)?;
                    }
                }
                if let Some(k) = self
                    .cores
                    .iter()
                    .position(|c| c.chart.has(self.pair, &next, 0.0))
                {
                    return Ok((out, Some((MeetEnd::Contact(k), next))));
                }
            }
            let start = last.chart.axes.plane(first.spot.p)[0] * way;
            if !out.is_empty()
                && start > first.slack
                && last.chart.has(self.pair, &first.spot, first.slack)
            {
                return Ok((out, None));
            }
            let Some(made) = self.add_tube(&next, 1.4 * h, touch)? else {
                return self.unsure("meeting that is not certified transversal", next.p);
            };
            if !last.chart.has(self.pair, &made.spot, made.slack) {
                return self.unsure("tubes that do not join", next.p);
            }
            out.push(made);
        }
    }

    /// The point of a tube's arc at `x` along it.
    fn advance(&self, tube: &Tube, x: f64, touch: bool) -> Option<Spot> {
        let axes = &tube.chart.axes;
        let reach = tube.chart.half[1] * 1.5;
        if !touch {
            let found = level(self.pair, axes, [x, 0.0], tube.spot.uv, reach, 0.0)?;
            return Spot::of(&found);
        }
        ridge(self.pair, axes, x, tube.spot.uv, reach, 1e-4 * self.scale)
    }

    /// Distance of a spot from one side of a domain, positive inside.
    fn inset(&self, spot: &Spot, (i, k, high): (usize, usize, bool)) -> f64 {
        let (lo, hi) = self.pair[i].domain[k];
        if high {
            hi - spot.uv[i][k]
        } else {
            spot.uv[i][k] - lo
        }
    }

    /// Where the arc of a tube crosses a side, with the parameter put
    /// exactly on it.
    fn crossing(
        &self,
        tube: &Tube,
        [mut a, mut b]: [f64; 2],
        side: (usize, usize, bool),
        touch: bool,
    ) -> Option<(f64, Spot)> {
        let value = |x: f64| {
            self.advance(tube, x, touch)
                .map(|s| (self.inset(&s, side), s))
        };
        let (mut fa, mut fb) = (value(a)?.0, value(b)?.0);
        let mut best = None;
        for turn in 0..80 {
            let secant = a - fa * (b - a) / (fb - fa);
            let (lo, hi) = (a.min(b), a.max(b));
            let x = if turn % 3 != 2 && secant > lo && secant < hi {
                secant
            } else {
                0.5 * (a + b)
            };
            let (f, s) = value(x)?;
            best = Some((x, s));
            let width = self.pair[side.0].domain[side.1];
            if f.abs() <= 1e-16 * (width.1 - width.0) || !(lo < x && x < hi) {
                break;
            }
            if (f > 0.0) == (fa > 0.0) {
                (a, fa) = (x, f);
            } else {
                (b, fb) = (x, f);
            }
        }
        let (x, mut spot) = best?;
        let (lo, hi) = self.pair[side.0].domain[side.1];
        spot.uv[side.0][side.1] = if side.2 { hi } else { lo };
        Some((x, spot))
    }

    fn contacts(&self) -> Result<Vec<Contact>, MeetError> {
        let mut out = Vec::with_capacity(self.cores.len());
        for (k, core) in self.cores.iter().enumerate() {
            let arms = self
                .chains
                .iter()
                .filter_map(|c| c.ends.as_ref())
                .flatten()
                .filter(|(end, _)| *end == MeetEnd::Contact(k))
                .count();
            let kind = match (core.shape, arms) {
                (Shape::Bowl | Shape::Unknown, 0) => ContactKind::Isolated,
                (Shape::Saddle | Shape::Unknown, 4) => ContactKind::Node,
                _ => return self.unsure("branches at a contact", core.spot.p),
            };
            let [h, r] = core.chart.half;
            out.push(Contact {
                point: self.near(core.spot.p),
                uv: [0, 1].map(|i| self.pair[i].home(core.spot.uv[i])),
                gap: core.gap,
                kind,
                radius: (h * h + r * r).sqrt(),
            });
        }
        Ok(out)
    }
}

/// `(surface, axis, high side)` of all borders.
fn sides() -> impl Iterator<Item = (usize, usize, bool)> {
    (0..8).map(|i| (i / 4, (i / 2) % 2, i % 2 == 1))
}

/// Eigenvalues, weaker first, and unit eigenvectors of `[a b; b c]`.
fn principal([a, b, c]: [f64; 3]) -> ([f64; 2], [[f64; 2]; 2]) {
    let (m, d) = (0.5 * (a + c), 0.5 * (a - c));
    let r = (d * d + b * b).sqrt();
    let (big, small) = if m >= 0.0 {
        (m + r, m - r)
    } else {
        (m - r, m + r)
    };
    // Of the two forms of the eigenvector take the longer.
    let (x, y) = ([b, big - a], [big - c, b]);
    let size = |v: [f64; 2]| (v[0] * v[0] + v[1] * v[1]).sqrt();
    let v = if size(x) > size(y) { x } else { y };
    let v = if size(v) > 0.0 {
        [v[0] / size(v), v[1] / size(v)]
    } else {
        [0.0, 1.0]
    };
    ([small, big], [[-v[1], v[0]], v])
}

/// The point over the line `x = xy[0]` where the height difference is
/// `aim`, by Newton steps along `e`.
pub(super) fn level(
    pair: Pair,
    axes: &Axes,
    xy: [f64; 2],
    start: [[f64; 2]; 2],
    reach: f64,
    aim: f64,
) -> Option<Gap> {
    let mut at = gap(pair, axes, xy, start)?;
    let mut last = f64::INFINITY;
    for _ in 0..30 {
        let step = (aim - at.g) / at.dg[1];
        if !step.is_finite() {
            return None;
        }
        let size = step.abs();
        let step = step.clamp(-0.4 * reach, 0.4 * reach);
        let y = at.xy[1] + step;
        if y.abs() > reach {
            return None;
        }
        at = gap(pair, axes, [xy[0], y], at.uv())?;
        if size <= 1e-16 * reach || (size < 1e-7 * reach && size >= 0.5 * last) {
            return Some(at);
        }
        last = size;
    }
    (last < 1e-9 * reach).then_some(at)
}

/// The point of a ridge (`g_e = 0`) over `x`, with the ridge's direction.
pub(super) fn ridge(
    pair: Pair,
    axes: &Axes,
    x: f64,
    start: [[f64; 2]; 2],
    reach: f64,
    d: f64,
) -> Option<Spot> {
    let mut at = gap(pair, axes, [x, 0.0], start)?;
    for _ in 0..30 {
        let h = bend(pair, axes, &at, d)?;
        let step = -at.dg[1] / h[2];
        let y = at.xy[1] + step.clamp(-0.4 * reach, 0.4 * reach);
        let within = y.abs() <= reach;
        if !within {
            return None;
        }
        at = gap(pair, axes, [x, y], at.uv())?;
        if step.abs() <= 1e-13 * reach {
            break;
        }
    }
    let (_, v) = principal(bend(pair, axes, &at, d)?);
    let n = at.on.map(|x| x.n);
    let t = axes.t * v[0][0] + axes.e * v[0][1];
    let t = t - n[0] * t.dot(n[0]);
    let t = t.normalized()?;
    Some(Spot {
        p: at.middle(),
        uv: at.uv(),
        n,
        t: if t.dot(axes.t) < 0.0 { -t } else { t },
        sine: 0.0,
    })
}

/// Pairs of whole patches whose shadows on one axis overlap.
fn first_pairs(trees: &[Tree; 2]) -> Vec<(usize, usize, usize)> {
    let o = Vec3::new(0.0, 0.0, 0.0);
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let boxes = [0, 1].map(|k| {
        trees[k]
            .pieces
            .iter()
            .map(|p| axes.map(|d| p.range(o, d)))
            .collect::<Vec<_>>()
    });
    let mut order: Vec<usize> = (0..boxes[1].len()).collect();
    order.sort_by(|&i, &j| {
        boxes[1][i][0]
            .0
            .total_cmp(&boxes[1][j][0].0)
            .then(i.cmp(&j))
    });
    let mut out = Vec::new();
    for (i, a) in boxes[0].iter().enumerate() {
        let slack = 2.0 * EPS_OFF;
        let end = order.partition_point(|&j| boxes[1][j][0].0 <= a[0].1 + slack);
        for &j in &order[..end] {
            let b = &boxes[1][j];
            if (0..3).all(|k| a[k].0 <= b[k].1 + slack && b[k].0 <= a[k].1 + slack) {
                out.push((i, j, 0));
            }
        }
    }
    out.reverse();
    out
}
