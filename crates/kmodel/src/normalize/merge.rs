//! Redundant vertex merge (step 6) and closed edges to rings (step 7).

use super::curves::{line_distance, speed, tangent, wrap_period};
use super::{NormalizeError, Work};
use ktopo::entity::Sense;

use crate::brep::{BrepCurve, BrepLoop, BrepVertex, EdgeIx, EdgeSpan, EdgeUse, VertexIx};
use crate::ssi::canon::{Relation, compare};
use crate::ssi::query::nearest;
use crate::ssi::{SsiCurve, metric};

struct MergePlan {
    range: (f64, f64),
    vertices: [VertexIx; 2],
    far: VertexIx,
    far_end: usize,
    /// Whether `eb` runs in the direction of `ea`'s carrier.
    b_agrees: bool,
}

impl Work<'_> {
    /// For each vertex, the `(edge, end)` pairs of live bounded edges touching
    /// it (`end` 0 = start, 1 = end).
    pub(super) fn incidence(&self) -> Vec<Vec<(usize, usize)>> {
        let mut inc = vec![Vec::new(); self.vertices.len()];
        for (ix, e) in self.edges.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            if let EdgeSpan::Bounded { vertices, .. } = e.span {
                inc[vertices[0].0].push((ix, 0));
                inc[vertices[1].0].push((ix, 1));
            }
        }
        inc
    }

    fn edge_faces(&self) -> Vec<Vec<usize>> {
        let mut ef = vec![Vec::new(); self.edges.len()];
        for (fx, face) in self.faces.iter().enumerate() {
            for l in &face.loops {
                for u in &l.uses {
                    let list = &mut ef[u.edge.0];
                    if !list.contains(&fx) {
                        list.push(fx);
                    }
                }
            }
        }
        ef
    }

    pub(super) fn merge_redundant_vertices(&mut self) -> Result<(), NormalizeError> {
        let mut inc = self.incidence();
        let mut edge_faces = self.edge_faces();
        for v in 0..inc.len() {
            let [(ea, enda), (eb, endb)] = inc[v][..] else {
                continue;
            };
            if ea == eb {
                continue;
            }
            let Some(plan) = self.merge_plan(ea, enda, eb, endb) else {
                continue;
            };
            let vertex = VertexIx(v);
            let far = plan.far;
            let closes = plan.vertices[0] == plan.vertices[1];
            if closes && inc[far.0].iter().any(|(e, _)| *e != ea && *e != eb) {
                continue;
            }
            self.apply_merge(vertex, ea, eb, &plan, &edge_faces)?;
            // Bookkeeping: the far vertex of `eb` now touches `ea`.
            for entry in &mut inc[far.0] {
                if entry.0 == eb {
                    *entry = (ea, plan.far_end);
                }
            }
            inc[v].clear();
            let moved = core::mem::take(&mut edge_faces[eb]);
            for f in moved {
                if !edge_faces[ea].contains(&f) {
                    edge_faces[ea].push(f);
                }
            }
        }
        Ok(())
    }

    /// Whether two carriers are one curve with parameterizations that differ
    /// at most by a shift and a sign.
    fn same_curve(&self, a: &BrepCurve, b: &BrepCurve, far: VertexIx) -> bool {
        let tol = self.tol;
        match (a, b) {
            (BrepCurve::Line(la), BrepCurve::Line(_)) => line_distance(la, self.point(far)) <= tol,
            (BrepCurve::Circle(ca), BrepCurve::Circle(cb)) => {
                let (fa, fb) = (ca.frame(), cb.frame());
                let r = ca.radius();
                fa.origin().dist(fb.origin()) <= tol
                    && (r - cb.radius()).abs() <= tol
                    && fa.z().cross(fb.z()).norm() * r <= tol
            }
            (BrepCurve::Ellipse(ea), BrepCurve::Ellipse(eb)) => {
                let (fa, fb) = (ea.frame(), eb.frame());
                let (r1, r2) = (ea.major_radius(), ea.minor_radius());
                fa.origin().dist(fb.origin()) <= tol
                    && (r1 - eb.major_radius()).abs() <= tol
                    && (r2 - eb.minor_radius()).abs() <= tol
                    && fa.z().cross(fb.z()).norm() * r1 <= tol
                    && (fa.x().cross(fb.x()).norm() * r1 <= tol || r1 - r2 <= tol)
            }
            (BrepCurve::Intersection(sa), BrepCurve::Intersection(sb)) => {
                sa == sb || matches!(compare(sa, sb), Relation::Same { .. })
            }
            (BrepCurve::Spline(_), BrepCurve::Spline(_)) => self.spline(a) == self.spline(b),
            _ => false,
        }
    }

    /// Length, in `ca`'s parameter, of the intersection arc `rb` of `cb`
    /// that leaves `ca`'s parameter `t` (upwards when `up`) for the vertex
    /// at `cb`'s parameter `far`. `None` unless the arc's middle is found
    /// inside the window, which fixes the way around and rules out the other
    /// pass of a self-crossing curve.
    fn continued(
        &self,
        ca: &SsiCurve,
        cb: &SsiCurve,
        rb: (f64, f64),
        (t, near): (f64, f64),
        far: f64,
        up: bool,
    ) -> Option<f64> {
        let slack = 4.0 * self.tol;
        if ca == cb {
            let mut gap = near - t;
            if let Some(period) = ca.period() {
                gap -= period * (gap / period).round();
            }
            let pace = metric::speed(&ca.prepare(), rb)?;
            return (gap.abs() * pace <= slack).then_some(rb.1 - rb.0);
        }
        let (pa, pb) = (ca.prepare(), cb.prepare());
        let away = |s: f64| {
            let (u, distance) = nearest(&pa, pb.eval(s))?;
            let step = if up { u - t } else { t - u };
            (distance <= self.tol).then(|| match ca.period() {
                Some(period) => wrap_period(step, period),
                None => step,
            })
        };
        let (middle, end) = (away(0.5 * (rb.0 + rb.1))?, away(far)?);
        (0.0 < middle && middle < end).then_some(end)
    }

    /// Decide whether `eb` continues `ea` across their shared vertex on one
    /// carrier; returns the merged span on `ea`'s carrier.
    fn merge_plan(&self, ea: usize, enda: usize, eb: usize, endb: usize) -> Option<MergePlan> {
        let (a, b) = (&self.edges[ea], &self.edges[eb]);
        let (
            EdgeSpan::Bounded {
                range: ra,
                vertices: va,
            },
            EdgeSpan::Bounded {
                range: rb,
                vertices: vb,
            },
        ) = (a.span, b.span)
        else {
            return None;
        };
        let at = |r: (f64, f64), end: usize| if end == 1 { r.1 } else { r.0 };
        let (ca, cb) = (self.curve(a.curve), self.curve(b.curve));
        let far = vb[1 - endb];
        if !self.same_curve(ca, cb, far) {
            return None;
        }
        let (sa, sb) = (at(ra, enda), at(rb, endb));
        if self.spline(ca).is_some() && !self.continues_on_spline(ca, cb, (sa, sb)) {
            return None;
        }
        let along = |c: &BrepCurve, t: f64| {
            self.spline(c)
                .map_or_else(|| tangent(c, t), |s| s.eval_derivs(t, 1).d[1])
        };
        let (ta, tb) = (along(ca, sa), along(cb, sb));
        let out_a = if enda == 1 { ta } else { -ta };
        let into_b = if endb == 0 { tb } else { -tb };
        if out_a.dot(into_b) <= 0.0 {
            return None;
        }
        let length_b = match (ca, cb) {
            (BrepCurve::Intersection(sa), BrepCurve::Intersection(sb)) => {
                let ends = (at(ra, enda), at(rb, endb));
                let far_end = at(rb, 1 - endb);
                let closing = ca.period().filter(|_| far == va[1 - enda]);
                let length = self.continued(sa, sb, rb, ends, far_end, enda == 1)?;
                match closing {
                    // The merged arc closes: it is one period, exactly.
                    Some(period) if (ra.1 - ra.0 + length - period).abs() < 1e-6 * period => {
                        period - (ra.1 - ra.0)
                    }
                    _ => length,
                }
            }
            _ => rb.1 - rb.0,
        };
        let (range, vertices, far_end) = if enda == 1 {
            ((ra.0, ra.1 + length_b), [va[0], far], 1)
        } else {
            ((ra.0 - length_b, ra.1), [far, va[1]], 0)
        };
        if let BrepCurve::Intersection(curve) = ca
            && curve.crosses_itself(range)
        {
            return None;
        }
        Some(MergePlan {
            range,
            vertices,
            far,
            far_end,
            b_agrees: ta.dot(tb) > 0.0,
        })
    }

    fn apply_merge(
        &mut self,
        vertex: VertexIx,
        ea: usize,
        eb: usize,
        plan: &MergePlan,
        edge_faces: &[Vec<usize>],
    ) -> Result<(), NormalizeError> {
        let mismatch = NormalizeError::MergeMismatch { vertex };
        let mut range = plan.range;
        let carrier = self.curve(self.edges[ea].curve);
        if let Some(period) = carrier.period() {
            let r = self.spline(carrier).map_or_else(
                || speed(carrier, range),
                |s| crate::freeform::arc::Arc::Spline(s.clone()).speed(s.domain()),
            );
            let sweep = range.1 - range.0;
            let closed = plan.vertices[0] == plan.vertices[1];
            let slack = 4.0 * self.tol;
            if closed && (sweep - period).abs() * r > slack {
                return Err(NormalizeError::InconsistentRange { edge: EdgeIx(ea) });
            }
            if !closed && sweep >= period {
                return Err(NormalizeError::ArcTooLong { edge: EdgeIx(ea) });
            }
            let start = wrap_period(range.0, period);
            range = (start, start + if closed { period } else { sweep });
        }
        let mut faces = edge_faces[ea].clone();
        for &f in &edge_faces[eb] {
            if !faces.contains(&f) {
                faces.push(f);
            }
        }
        for f in faces {
            for l in &mut self.faces[f].loops {
                merge_in_loop(l, ea, eb, plan.b_agrees).ok_or(mismatch.clone())?;
            }
        }
        let sources = core::mem::take(&mut self.edges[eb].sources);
        let target = &mut self.edges[ea];
        for s in sources {
            if !target.sources.contains(&s) {
                target.sources.push(s);
            }
        }
        target.span = EdgeSpan::Bounded {
            range,
            vertices: plan.vertices,
        };
        self.alive[eb] = false;
        Ok(())
    }

    pub(super) fn close_rings(&mut self) -> Result<(), NormalizeError> {
        let inc = self.incidence();
        for ix in 0..self.edges.len() {
            if !self.alive[ix] {
                continue;
            }
            let EdgeSpan::Bounded { vertices, .. } = self.edges[ix].span else {
                continue;
            };
            if vertices[0] != vertices[1] {
                continue;
            }
            let edge = EdgeIx(ix);
            if self.curve(self.edges[ix].curve).period().is_none() {
                return Err(NormalizeError::ClosedLine { edge });
            }
            if inc[vertices[0].0].len() != 2 {
                self.cut_closed(ix, vertices[0]);
            } else {
                self.edges[ix].span = EdgeSpan::Ring;
            }
        }
        Ok(())
    }

    /// Cut the closed edge `ix` on `vertex` at the middle of its range.
    fn cut_closed(&mut self, ix: usize, vertex: VertexIx) {
        let EdgeSpan::Bounded { range, .. } = self.edges[ix].span else {
            return;
        };
        let middle = 0.5 * (range.0 + range.1);
        let cut = VertexIx(self.vertices.len());
        self.vertices.push(BrepVertex {
            point: self.brep.curve_point(self.edges[ix].curve, middle),
            source: None,
        });
        let half = |range, vertices| EdgeSpan::Bounded { range, vertices };
        let mut second = self.edges[ix].clone();
        second.span = half((middle, range.1), [cut, vertex]);
        self.edges[ix].span = half((range.0, middle), [vertex, cut]);
        let new = EdgeIx(self.edges.len());
        self.edges.push(second);
        self.alive.push(true);
        self.point.push(false);
        for l in self.faces.iter_mut().flat_map(|f| &mut f.loops) {
            let mut at = 0;
            while at < l.uses.len() {
                let sense = l.uses[at].sense;
                if l.uses[at].edge.0 == ix {
                    let after = usize::from(sense == Sense::Forward);
                    l.uses.insert(at + after, EdgeUse { edge: new, sense });
                    at += 1;
                }
                at += 1;
            }
        }
    }
}

/// Replace the adjacent uses of `ea` and `eb` in `l` by one use of `ea`.
/// Returns `None` when the uses are present but not adjacent and consistent.
fn merge_in_loop(l: &mut BrepLoop, ea: usize, eb: usize, b_agrees: bool) -> Option<()> {
    let n = l.uses.len();
    let ia = l.uses.iter().position(|u| u.edge.0 == ea);
    let ib = l.uses.iter().position(|u| u.edge.0 == eb);
    let (ia, ib) = match (ia, ib) {
        (None, None) => return Some(()),
        (Some(ia), Some(ib)) => (ia, ib),
        _ => return None,
    };
    let a_sense = l.uses[ia].sense;
    let b_sense = if b_agrees {
        l.uses[ib].sense
    } else {
        l.uses[ib].sense.flipped()
    };
    if a_sense != b_sense || n < 2 {
        return None;
    }
    // Walking forward along `ea`, the loop meets `ea` then `eb` exactly when
    // the merged use is Forward and `ea` precedes `eb` in the loop.
    let (first, second) = if (ib + 1) % n == ia {
        (ib, ia)
    } else if (ia + 1) % n == ib {
        (ia, ib)
    } else {
        return None;
    };
    l.uses[first] = EdgeUse {
        edge: EdgeIx(ea),
        sense: a_sense,
    };
    l.uses.remove(second);
    Some(())
}
