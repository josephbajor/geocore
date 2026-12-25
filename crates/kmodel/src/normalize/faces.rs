//! Face-level passes: apex refusal, point-edge removal, joining split
//! periodic faces, use counts, seam removal, and the cone winding check.

use std::f64::consts::{PI, TAU};

use kcore::math;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::curves::eval;
use super::{NormalizeError, Work};
use crate::brep::{BrepLoop, BrepSurface, EdgeIx, EdgeSpan, EdgeUse, FaceIx};

/// Whether `a` and `b` are the same point set with the same natural normal
/// (within `tol`). Planes are never joined.
fn same_carrier(a: &BrepSurface, b: &BrepSurface, tol: f64) -> bool {
    let parallel = |x: Vec3, y: Vec3, scale: f64| x.cross(y).norm() * scale.max(tol) <= tol;
    let on_axis = |f: &Frame, p: Vec3| {
        let d = p - f.origin();
        (d - f.z() * d.dot(f.z())).norm() <= tol
    };
    match (a, b) {
        (BrepSurface::Cylinder(x), BrepSurface::Cylinder(y)) => {
            let r = x.radius();
            (r - y.radius()).abs() <= tol
                && parallel(x.frame().z(), y.frame().z(), r)
                && on_axis(x.frame(), y.frame().origin())
        }
        (BrepSurface::Cone(x), BrepSurface::Cone(y)) => {
            let r = x.radius();
            x.apex().dist(y.apex()) <= tol
                && parallel(x.frame().z(), y.frame().z(), r)
                && (x.half_angle() - y.half_angle()).abs() * r <= tol
        }
        (BrepSurface::Sphere(x), BrepSurface::Sphere(y)) => {
            x.frame().origin().dist(y.frame().origin()) <= tol
                && (x.radius() - y.radius()).abs() <= tol
        }
        (BrepSurface::Torus(x), BrepSurface::Torus(y)) => {
            let r = x.major_radius();
            x.frame().origin().dist(y.frame().origin()) <= tol
                && parallel(x.frame().z(), y.frame().z(), r)
                && (r - y.major_radius()).abs() <= tol
                && (x.minor_radius() - y.minor_radius()).abs() <= tol
        }
        _ => false,
    }
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

impl Work<'_> {
    /// Refuse a cone face with a vertex at the apex (point edges included).
    pub(super) fn check_apex(&self) -> Result<(), NormalizeError> {
        for (fx, face) in self.faces.iter().enumerate() {
            let BrepSurface::Cone(cone) = self.brep.surfaces[face.surface.0] else {
                continue;
            };
            let apex = cone.apex();
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                if let EdgeSpan::Bounded { vertices, .. } = self.edges[u.edge.0].span
                    && vertices
                        .iter()
                        .any(|&v| self.point(v).dist(apex) <= self.tol)
                {
                    return Err(NormalizeError::ConeApex {
                        face: FaceIx(fx),
                        apex,
                    });
                }
            }
        }
        Ok(())
    }

    /// Delete uses of point edges; drop loops left empty.
    pub(super) fn drop_point_edges(&mut self) -> Result<(), NormalizeError> {
        if !self.point.iter().any(|&p| p) {
            return Ok(());
        }
        for fx in 0..self.faces.len() {
            let closed = self.is_closed_surface(&self.brep.surfaces[self.faces[fx].surface.0]);
            let face = &mut self.faces[fx];
            let had_loops = !face.loops.is_empty();
            for l in &mut face.loops {
                l.uses.retain(|u| !self.point[u.edge.0]);
            }
            face.loops.retain(|l| !l.uses.is_empty());
            if had_loops && face.loops.is_empty() && !closed {
                return Err(NormalizeError::EmptyFace { face: FaceIx(fx) });
            }
        }
        Ok(())
    }

    /// Join faces on equal periodic carriers with equal sense that share an
    /// edge into their lowest-index member.
    pub(super) fn merge_split_faces(&mut self) {
        let n = self.faces.len();
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); self.edges.len()];
        for (fx, face) in self.faces.iter().enumerate() {
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                let list = &mut users[u.edge.0];
                if !list.contains(&fx) {
                    list.push(fx);
                }
            }
        }
        let mut shell_of = vec![usize::MAX; n];
        let shells = self
            .brep
            .solids
            .iter()
            .flat_map(|s| core::iter::once(&s.outer).chain(&s.cavities));
        for (sx, shell) in shells.enumerate() {
            for f in &shell.faces {
                shell_of[f.0] = sx;
            }
        }
        let mut parent: Vec<usize> = (0..n).collect();
        for list in &users {
            let [a, b] = list[..] else {
                continue;
            };
            if shell_of[a] != shell_of[b] {
                continue;
            }
            let (fa, fb) = (&self.faces[a], &self.faces[b]);
            if fa.sense != fb.sense {
                continue;
            }
            let (sa, sb) = (
                &self.brep.surfaces[fa.surface.0],
                &self.brep.surfaces[fb.surface.0],
            );
            if fa.surface != fb.surface
                && !same_carrier(sa, sb, self.tol)
                && !self.same_spline_surface(sa, sb)
            {
                continue;
            }
            if matches!(sa, BrepSurface::Plane(_)) {
                continue;
            }
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            if ra != rb {
                let (lo, hi) = (ra.min(rb), ra.max(rb));
                parent[hi] = lo;
            }
        }
        for fx in 0..n {
            let root = find(&mut parent, fx);
            if root == fx {
                continue;
            }
            let moved = core::mem::take(&mut self.faces[fx].loops);
            let sources = core::mem::take(&mut self.faces[fx].sources);
            let target = &mut self.faces[root];
            target.loops.extend(moved);
            for s in sources {
                if !target.sources.contains(&s) {
                    target.sources.push(s);
                }
            }
            self.face_alive[fx] = false;
        }
    }

    pub(super) fn check_use_counts(&self) -> Result<(), NormalizeError> {
        let mut counts = vec![(0usize, 0usize); self.edges.len()];
        for face in &self.faces {
            for l in &face.loops {
                for u in &l.uses {
                    let c = &mut counts[u.edge.0];
                    match u.sense {
                        Sense::Forward => c.0 += 1,
                        Sense::Reversed => c.1 += 1,
                    }
                }
            }
        }
        for (ix, &(fwd, rev)) in counts.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            let edge = EdgeIx(ix);
            if fwd + rev != 2 {
                return Err(NormalizeError::UseCount {
                    edge,
                    uses: fwd + rev,
                });
            }
            if fwd != 1 {
                return Err(NormalizeError::SameSenseUses { edge });
            }
        }
        Ok(())
    }

    /// Delete edges used twice by face `fx` and re-link its loops.
    pub(super) fn remove_seams(&mut self, fx: usize) -> Result<(), NormalizeError> {
        let face = FaceIx(fx);
        let broken = NormalizeError::BrokenLoop { face };
        let mut nodes = Vec::new();
        let mut next = Vec::new();
        for l in &self.faces[fx].loops {
            if l.uses.is_empty() {
                return Err(broken);
            }
            let base = nodes.len();
            for (i, u) in l.uses.iter().enumerate() {
                nodes.push(*u);
                next.push(base + (i + 1) % l.uses.len());
            }
        }
        let n = nodes.len();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| (nodes[i].edge, nodes[i].sense == Sense::Reversed));
        let mut twin = vec![usize::MAX; n];
        for pair in order.windows(2) {
            if nodes[pair[0]].edge == nodes[pair[1]].edge {
                twin[pair[0]] = pair[1];
                twin[pair[1]] = pair[0];
            }
        }
        if twin.iter().all(|&t| t == usize::MAX) {
            return Ok(());
        }
        let is_seam = |i: usize| twin[i] != usize::MAX;
        let mut succ = vec![usize::MAX; n];
        for i in (0..n).filter(|&i| !is_seam(i)) {
            let mut s = next[i];
            let mut guard = 0;
            while is_seam(s) {
                s = next[twin[s]];
                guard += 1;
                if guard > n {
                    return Err(broken);
                }
            }
            succ[i] = s;
        }
        let mut visited = vec![false; n];
        let mut loops = Vec::new();
        for start in (0..n).filter(|&i| !is_seam(i)) {
            if visited[start] {
                continue;
            }
            let mut uses = Vec::new();
            let mut i = start;
            loop {
                if visited[i] {
                    return Err(broken);
                }
                visited[i] = true;
                uses.push(nodes[i]);
                i = succ[i];
                if i == start {
                    break;
                }
            }
            loops.push(BrepLoop { uses });
        }
        for i in (0..n).filter(|&i| is_seam(i)) {
            self.alive[nodes[i].edge.0] = false;
        }
        if loops.is_empty()
            && !self.is_closed_surface(&self.brep.surfaces[self.faces[fx].surface.0])
        {
            return Err(NormalizeError::EmptyFace { face });
        }
        self.faces[fx].loops = loops;
        Ok(())
    }

    /// Refuse a cone face with an odd number of loops winding around the
    /// axis: such a face encloses the apex.
    pub(super) fn check_cone_windings(&self) -> Result<(), NormalizeError> {
        for (fx, face) in self.faces.iter().enumerate() {
            if !self.face_alive[fx] {
                continue;
            }
            let BrepSurface::Cone(cone) = self.brep.surfaces[face.surface.0] else {
                continue;
            };
            let frame = cone.frame();
            let wrapping = face
                .loops
                .iter()
                .filter(|l| self.azimuth_winding(frame, &l.uses) != 0)
                .count();
            if wrapping % 2 == 1 {
                return Err(NormalizeError::ConeApex {
                    face: FaceIx(fx),
                    apex: cone.apex(),
                });
            }
        }
        Ok(())
    }

    /// Number of turns a loop makes around `frame.z`.
    fn azimuth_winding(&self, frame: &Frame, uses: &[EdgeUse]) -> i64 {
        let mut total = 0.0;
        let mut last: Option<f64> = None;
        for u in uses {
            let e = &self.edges[u.edge.0];
            let curve = self.curve(e.curve);
            let (t0, t1) = match e.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period().unwrap_or(TAU)),
            };
            let (ta, tb) = match u.sense {
                Sense::Forward => (t0, t1),
                Sense::Reversed => (t1, t0),
            };
            let steps = if matches!(curve, crate::brep::BrepCurve::Line(_)) {
                4
            } else {
                64
            };
            for k in 0..=steps {
                let t = ta + (tb - ta) * (f64::from(k) / f64::from(steps));
                let point = self
                    .spline(curve)
                    .map_or_else(|| eval(curve, t), |s| s.eval(t));
                let l = frame.to_local(point);
                let a = math::atan2(l.y, l.x);
                if let Some(prev) = last {
                    let mut d = a - prev;
                    if d > PI {
                        d -= TAU;
                    } else if d < -PI {
                        d += TAU;
                    }
                    total += d;
                }
                last = Some(a);
            }
        }
        (total / TAU).round() as i64
    }
}
