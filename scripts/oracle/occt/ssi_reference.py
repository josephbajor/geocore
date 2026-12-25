#!/usr/bin/env python3
"""Evaluate an SSI case file (see `ssi_cases.py`) with OpenCascade.

For each case the two surfaces are bounded as documented in `ssi_cases.py`
(cone: one face per nappe) and intersected with `BRepAlgoAPI_Section`. The
section edges are chained into connected components through coincident
vertices; a component is closed when every vertex joins two edge ends, open
when it ends on a face bound.

OpenCascade's section curves are approximations (walking lines fitted by
B-splines), so their lengths are only good to about 1e-5..1e-7. The reference
length is therefore measured on a refined parametrization of OpenCascade's
curve: each of 4096+1 uniformly spaced curve points per edge is moved by Newton
iteration onto the exact intersection of the two implicit surfaces, constrained
to the curve's normal plane at that point; open ends are moved onto the exact
bound plane. The chord sums at 1024, 2048 and 4096 intervals are Romberg
extrapolated. OpenCascade thus supplies topology and an initial guess only.
Every closed loop is also re-traced without OpenCascade (RK4 along the
tangent field grad f1 x grad f2 with projection back onto both surfaces).

Where an independent evaluation exists the components and lengths are also
computed without OpenCascade: as graphs over the rulings of a cylinder or cone
(the other surface solved along each ruling), over either angle of a torus, or
in closed form (plane/sphere circles, plane/cylinder lines). Rows are `ok` only
if the OpenCascade component count and closed flags match the expectation coded
in the case name, the Romberg error estimate is below 1e-10 relative, every
open end lies on a bound, and the traced loops and any independent evaluation
agree within 1e-9 relative. Otherwise the row is `suspect:<reason>`.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/ssi_reference.py CASES [--stats FILE] > reference.tsv

`--stats FILE` writes per-case diagnostics (raw OpenCascade length error, curve
deviation, Romberg and independent agreement) for the README.
"""

from __future__ import annotations

import math
import sys

import numpy as np
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.Geom import (
    Geom_ConicalSurface,
    Geom_CylindricalSurface,
    Geom_Plane,
    Geom_SphericalSurface,
    Geom_ToroidalSurface,
)
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt, gp_Vec

TWO_PI = 2.0 * math.pi
APEX_GAP = 1e-3
FINE = 4096
EXPECT = {
    "none": [],
    "one_loop": [1],
    "ellipse": [1],
    "circle": [1],
    "two_loops": [1, 1],
    "two_circles": [1, 1],
    "parabola": [0],
    "hyperbola": [0, 0],
    "two_lines": [0, 0],
}


def frame(values):
    origin = np.array(values[0:3], dtype=float)
    z = np.array(values[3:6], dtype=float)
    z /= np.linalg.norm(z)
    x = np.array(values[6:9], dtype=float)
    x -= x.dot(z) * z
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return origin, x, y, z


class Surface:
    def __init__(self, kind, values, bound):
        self.kind = kind
        self.o, self.x, self.y, self.z = frame(values)
        self.p = values[9:]
        self.h = bound
        if kind == "cone":
            r, a = self.p
            self.apex = self.o - (r / math.tan(a)) * self.z

    # ------------------------------------------------------------ OpenCascade
    def faces(self):
        ax = gp_Ax3(gp_Pnt(*self.o), gp_Dir(*self.z), gp_Dir(*self.x))
        h = self.h
        if self.kind == "plane":
            return [(Geom_Plane(ax), -h, h, -h, h)]
        if self.kind == "cylinder":
            return [(Geom_CylindricalSurface(ax, self.p[0]), 0.0, TWO_PI, -h, h)]
        if self.kind == "cone":
            r, a = self.p
            surf, va = Geom_ConicalSurface(ax, a, r), -r / math.sin(a)
            return [(surf, 0.0, TWO_PI, va - h, va - APEX_GAP * h), (surf, 0.0, TWO_PI, va + APEX_GAP * h, va + h)]
        if self.kind == "sphere":
            return [(Geom_SphericalSurface(ax, self.p[0]), 0.0, TWO_PI, -math.pi / 2, math.pi / 2)]
        return [(Geom_ToroidalSurface(ax, *self.p), 0.0, TWO_PI, 0.0, TWO_PI)]

    def shape(self):
        compound, builder = TopoDS_Compound(), BRep_Builder()
        builder.MakeCompound(compound)
        for surf, u0, u1, v0, v1 in self.faces():
            builder.Add(compound, BRepBuilderAPI_MakeFace(surf, u0, u1, v0, v1, 1e-7).Face())
        return compound

    # ------------------------------------------------------------ implicit form
    def local(self, p):
        d = p - self.o
        return d @ self.x, d @ self.y, d @ self.z

    def f(self, p):
        lx, ly, lz = self.local(p)
        if self.kind == "plane":
            return lz
        if self.kind == "cylinder":
            return lx * lx + ly * ly - self.p[0] ** 2
        if self.kind == "cone":
            r, a = self.p
            return lx * lx + ly * ly - (r + lz * math.tan(a)) ** 2
        if self.kind == "sphere":
            return lx * lx + ly * ly + lz * lz - self.p[0] ** 2
        big, small = self.p
        s = lx * lx + ly * ly + lz * lz + big * big - small * small
        return s * s - 4 * big * big * (lx * lx + ly * ly)

    def grad(self, p):
        lx, ly, lz = (c[:, None] for c in self.local(p))
        if self.kind == "plane":
            return np.broadcast_to(self.z, p.shape).copy()
        if self.kind == "cylinder":
            return 2 * lx * self.x + 2 * ly * self.y
        if self.kind == "cone":
            r, a = self.p
            t = math.tan(a)
            return 2 * lx * self.x + 2 * ly * self.y - 2 * (r + lz * t) * t * self.z
        if self.kind == "sphere":
            return 2 * (p - self.o)
        big, small = self.p
        s = lx * lx + ly * ly + lz * lz + big * big - small * small
        return 4 * s * (p - self.o) - 8 * big * big * (lx * self.x + ly * self.y)

    # ------------------------------------------------------------ bounds
    def bound_planes(self):
        """Bound planes as (unit normal, offset): normal . p = offset."""
        h, out = self.h, []
        if self.kind == "plane":
            for axis in (self.x, self.y):
                out += [(axis, axis @ self.o + h), (axis, axis @ self.o - h)]
        elif self.kind == "cylinder":
            out += [(self.z, self.z @ self.o + s * h) for s in (1, -1)]
        elif self.kind == "cone":
            r, a = self.p
            for w in (h, -h, APEX_GAP * h, -APEX_GAP * h):
                out.append((self.z, self.z @ self.o + math.cos(a) * (w - r / math.sin(a))))
        return out

    def margin(self, p):
        """>= 0 inside the bounded surface."""
        lx, ly, lz = self.local(p)
        h = self.h
        if self.kind == "plane":
            return h - np.maximum(np.abs(lx), np.abs(ly))
        if self.kind == "cylinder":
            return h - np.abs(lz)
        if self.kind == "cone":
            r, a = self.p
            w = np.abs(lz / math.cos(a) + r / math.sin(a))
            return np.minimum(h - w, w - APEX_GAP * h)
        return np.full(len(p), np.inf)


def parse(path):
    cases, current = [], None
    for raw in open(path, encoding="ascii"):
        line = raw.split("#", 1)[0].split()
        if not line:
            continue
        if line[0] == "case":
            current = {"name": line[1], "bound": 20.0, "surfaces": []}
            cases.append(current)
        elif line[0] == "bound":
            current["bound"] = float(line[1])
        else:
            current["surfaces"].append((line[0], [float(v) for v in line[1:]]))
    out = []
    for case in cases:
        surfaces = [Surface(kind, values, case["bound"]) for kind, values in case["surfaces"]]
        out.append((case["name"], case["bound"], surfaces))
    return out


# ---------------------------------------------------------------- refinement
def newton(p, eqs, scale):
    """Solve the three equations eqs(p) -> (values (n,3), jacobian (n,3,3))."""
    p = p.copy()
    for _ in range(40):
        val, jac = eqs(p)
        step = np.linalg.solve(jac, -val[:, :, None])[:, :, 0]
        p += step
        if np.max(np.abs(step)) < 1e-15 * scale:
            break
    return p


def onto_curve(a, b, p, eq3):
    def eqs(q):
        n3, c3 = eq3(q)
        val = np.stack([a.f(q), b.f(q), n3], axis=1)
        jac = np.stack([a.grad(q), b.grad(q), c3], axis=1)
        return val, jac

    return newton(p, eqs, a.h)


def normal_plane(a, b, c, t):
    return onto_curve(a, b, c, lambda q: (np.einsum("ij,ij->i", t, q - c), t))


def onto_bound(a, b, p):
    planes = a.bound_planes() + b.bound_planes()
    best = min(planes, key=lambda pl: abs(pl[0] @ p - pl[1]))
    normal, offset = best
    gap = abs(normal @ p - offset)
    q = onto_curve(a, b, p[None, :], lambda q: (q @ normal - offset, np.broadcast_to(normal, q.shape)))[0]
    return q, gap


def sample_edge(edge, count):
    curve = BRepAdaptor_Curve(edge)
    t0, t1 = curve.FirstParameter(), curve.LastParameter()
    pts, tans = np.empty((count + 1, 3)), np.empty((count + 1, 3))
    pnt, vec = gp_Pnt(), gp_Vec()
    for i, t in enumerate(np.linspace(t0, t1, count + 1)):
        curve.D1(float(t), pnt, vec)
        pts[i] = (pnt.X(), pnt.Y(), pnt.Z())
        tans[i] = (vec.X(), vec.Y(), vec.Z())
    raw = GCPnts_AbscissaPoint.Length_s(curve, 1e-12)
    return pts, tans, raw


def romberg(points):
    sums = [np.sum(np.linalg.norm(np.diff(points[::step], axis=0), axis=1)) for step in (4, 2, 1)]
    r1, r2 = (4 * sums[1] - sums[0]) / 3, (4 * sums[2] - sums[1]) / 3
    best = (16 * r2 - r1) / 15
    return best, abs(best - r2)


def occt_components(a, b):
    section = BRepAlgoAPI_Section(a.shape(), b.shape(), False)
    section.Approximation(True)
    section.Build()
    if not section.IsDone():
        raise RuntimeError("section failed")
    edges = []
    explorer = TopExp_Explorer(section.Shape(), TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge(explorer.Current())
        explorer.Next()
        if BRep_Tool.Degenerated_s(edge):
            continue
        ends = []
        for vertex in (TopExp.FirstVertex_s(edge), TopExp.LastVertex_s(edge)):
            pnt = BRep_Tool.Pnt_s(vertex)
            ends.append((np.array([pnt.X(), pnt.Y(), pnt.Z()]), BRep_Tool.Tolerance_s(vertex)))
        edges.append((edge, ends))
    scale = a.h
    nodes = []  # [point, tol]
    edge_nodes = []
    for _, ends in edges:
        ids = []
        for point, tol in ends:
            for k, (q, qt) in enumerate(nodes):
                if np.linalg.norm(point - q) <= max(1e-7 * scale, 2.0 * (tol + qt)):
                    ids.append(k)
                    break
            else:
                nodes.append((point, tol))
                ids.append(len(nodes) - 1)
        edge_nodes.append(ids)
    parent = list(range(len(nodes)))

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for i, j in edge_nodes:
        parent[find(i)] = find(j)
    degree = [0] * len(nodes)
    for i, j in edge_nodes:
        degree[i] += 1
        degree[j] += 1

    refined_node, gaps, problems = {}, [], []
    samples = []
    for (edge, ends), ids in zip(edges, edge_nodes):
        pts, tans, raw = sample_edge(edge, FINE)
        samples.append((pts, tans, raw))
    for (pts, tans, _), ids in zip(samples, edge_nodes):
        for end, k in ((0, ids[0]), (-1, ids[1])):
            if k in refined_node:
                continue
            if degree[k] == 1:
                q, gap = onto_bound(a, b, nodes[k][0])
                gaps.append(gap)
                if gap > 1e-4 * scale:
                    problems.append("open_end_off_bound")
                refined_node[k] = q
            else:
                refined_node[k] = normal_plane(a, b, nodes[k][0][None, :], tans[end][None, :])[0]

    comps = {}
    for (pts, tans, raw), ids in zip(samples, edge_nodes):
        refined = normal_plane(a, b, pts, tans)
        deviation = float(np.max(np.linalg.norm(refined - pts, axis=1)))
        # Match edge ends to nodes by proximity (orientation-agnostic).
        n0, n1 = ids
        if np.linalg.norm(pts[0] - nodes[n0][0]) > np.linalg.norm(pts[0] - nodes[n1][0]):
            n0, n1 = n1, n0
        refined[0], refined[-1] = refined_node[n0], refined_node[n1]
        length, err = romberg(refined)
        comp = comps.setdefault(find(ids[0]), {"length": 0.0, "err": 0.0, "raw": 0.0, "dev": 0.0, "nodes": set(), "edges": 0})
        comp["length"] += length
        comp["err"] += err
        comp["raw"] += raw
        comp["dev"] = max(comp["dev"], deviation)
        comp["nodes"].update(ids)
        comp["edges"] += 1
        comp.setdefault("seed", refined[len(refined) // 2].copy())
    out = []
    for comp in comps.values():
        degs = sorted(degree[k] for k in comp["nodes"])
        if all(d == 2 for d in degs):
            comp["closed"] = 1
        elif degs.count(1) == 2 and all(d in (1, 2) for d in degs):
            comp["closed"] = 0
        else:
            comp["closed"] = 0
            problems.append("branching")
        out.append(comp)
    out.sort(key=lambda c: -c["length"])
    return out, problems


# ---------------------------------------------------------------- independent
def gauss_length(speed, lo, hi, panels):
    nodes, weights = np.polynomial.legendre.leggauss(16)
    edges = np.linspace(lo, hi, panels + 1)
    mid, half = 0.5 * (edges[1:] + edges[:-1]), 0.5 * (edges[1:] - edges[:-1])
    u = (mid[:, None] + half[:, None] * nodes[None, :]).ravel()
    return float(np.sum((half[:, None] * weights[None, :]).ravel() * speed(u)))


def graph_components(point_fn, speed_fn, valid_fn, exists_fn, branches):
    """Components of curves given as graphs over a periodic parameter.

    point/speed/valid/exists take (branch, t-array). Returns a list of
    (closed, length, error) or None when a branch ends without a bound clip.
    """
    grid = np.linspace(0.0, TWO_PI, 20000, endpoint=False)
    out = []
    for k in range(branches):
        ok = valid_fn(k, grid)
        if ok.all():
            lengths = [TWO_PI / m * float(np.sum(speed_fn(k, np.linspace(0, TWO_PI, m, endpoint=False)))) for m in (4096, 8192)]
            out.append((1, lengths[1], abs(lengths[1] - lengths[0])))
            continue
        if not ok.any():
            continue  # no part of this branch lies inside the bounds
        start = int(np.argmin(ok))  # an invalid sample
        order = np.roll(np.arange(len(grid)), -start)
        t = grid[order]
        t = np.where(t < grid[start], t + TWO_PI, t)
        flags = ok[order]
        i = 0
        while i < len(flags):
            if not flags[i]:
                i += 1
                continue
            j = i
            while j + 1 < len(flags) and flags[j + 1]:
                j += 1
            ends = []
            for inside, outside in ((t[i], t[i - 1]), (t[j], t[j + 1] if j + 1 < len(t) else t[0] + TWO_PI)):
                for _ in range(80):
                    mid = 0.5 * (inside + outside)
                    if valid_fn(k, np.array([mid]))[0]:
                        inside = mid
                    else:
                        outside = mid
                if not exists_fn(k, np.array([outside]))[0]:
                    return None  # branch ends by joining another branch
                ends.append(inside)
            lengths = [gauss_length(lambda u: speed_fn(k, u), ends[0], ends[1], m) for m in (64, 128)]
            out.append((0, lengths[1], abs(lengths[1] - lengths[0])))
            i = j + 1
    return out


def ruled_check(base, other, a, b):
    """Graph over the rulings of a cylinder/cone `base` against `other`."""
    if base.kind == "cylinder":
        r = base.p[0]

        def line(u):
            e = np.cos(u)[:, None] * base.x + np.sin(u)[:, None] * base.y
            de = -np.sin(u)[:, None] * base.x + np.cos(u)[:, None] * base.y
            return base.o + r * e, r * de, np.broadcast_to(base.z, e.shape), np.zeros_like(e)
    else:
        al = base.p[1]

        def line(u):
            e = np.cos(u)[:, None] * base.x + np.sin(u)[:, None] * base.y
            de = -np.sin(u)[:, None] * base.x + np.cos(u)[:, None] * base.y
            return np.broadcast_to(base.apex, e.shape), np.zeros_like(e), math.sin(al) * e + math.cos(al) * base.z, math.sin(al) * de

    linear = other.kind == "plane"

    def roots(u):
        p0, _, d, _ = line(u)
        g0, gp, gm = other.f(p0), other.f(p0 + d), other.f(p0 - d)
        qa, qb, qc = 0.5 * (gp + gm) - g0, 0.5 * (gp - gm), g0
        with np.errstate(all="ignore"):
            if linear:
                s = (-qc / qb)[:, None]
            else:
                disc = qb * qb - 4 * qa * qc
                q = -0.5 * (qb + np.copysign(np.sqrt(disc), qb))
                s = np.sort(np.stack([q / qa, qc / q], axis=1), axis=1)
            for _ in range(3):  # polish against the implicit form
                for k in range(s.shape[1]):
                    pts = p0 + s[:, k : k + 1] * d
                    s[:, k] -= other.f(pts) / np.einsum("ij,ij->i", other.grad(pts), d)
        return s

    def point(k, u):
        p0, _, d, _ = line(u)
        return p0 + roots(u)[:, k : k + 1] * d

    def exists(k, u):
        s = roots(u)[:, k]
        return np.isfinite(s) & (np.abs(s) < 1e6)

    def valid(k, u):
        ex = exists(k, u)
        p = point(k, u)
        p = np.where(ex[:, None], p, 0.0)
        return ex & (a.margin(p) >= 0) & (b.margin(p) >= 0)

    def speed(k, u):
        p0, dp0, d, dd = line(u)
        s = roots(u)[:, k : k + 1]
        p = p0 + s * d
        g = other.grad(p)
        ds = -np.einsum("ij,ij->i", g, dp0 + s * dd) / np.einsum("ij,ij->i", g, d)
        return np.linalg.norm(dp0 + ds[:, None] * d + s * dd, axis=1)

    return graph_components(point, speed, valid, exists, 1 if linear else 2)


def torus_check(tor, other, a, b, over_phi):
    big, small = tor.p

    def pos(phi, theta):
        with np.errstate(all="ignore"):
            return _pos(phi, theta)

    def _pos(phi, theta):
        rho = big + small * np.cos(theta)
        e = np.cos(phi)[:, None] * tor.x + np.sin(phi)[:, None] * tor.y
        de = -np.sin(phi)[:, None] * tor.x + np.cos(phi)[:, None] * tor.y
        p = tor.o + rho[:, None] * e + (small * np.sin(theta))[:, None] * tor.z
        p_phi = rho[:, None] * de
        p_theta = -(small * np.sin(theta))[:, None] * e + (small * np.cos(theta))[:, None] * tor.z
        return p, p_phi, p_theta

    def at(t, x):
        return pos(t, x) if over_phi else pos(x, t)

    def coeffs(t):
        g = [other.f(at(t, np.full_like(t, x))[0]) for x in (0.0, math.pi, math.pi / 2)]
        alpha = 0.5 * (g[0] + g[1])
        return alpha, g[0] - alpha, g[2] - alpha

    def solve(k, t):
        al, be, ga = coeffs(t)
        amp = np.hypot(be, ga)
        with np.errstate(all="ignore"):
            x = np.arctan2(ga, be) + (1 if k == 0 else -1) * np.arccos(-al / amp)
            for _ in range(3):
                p, pp, pq = at(t, x)
                gr = other.grad(p)
                x = x - other.f(p) / np.einsum("ij,ij->i", gr, pq if over_phi else pp)
        return x

    def exists(k, t):
        al, be, ga = coeffs(t)
        return np.abs(al) < np.hypot(be, ga)

    def point(k, t):
        return at(t, solve(k, t))[0]

    def valid(k, t):
        ex = exists(k, t)
        p = np.where(ex[:, None], point(k, t), 0.0)
        return ex & (a.margin(p) >= 0) & (b.margin(p) >= 0)

    def speed(k, t):
        p, p_phi, p_theta = at(t, solve(k, t))
        gr = other.grad(p)
        dt, dx = (p_phi, p_theta) if over_phi else (p_theta, p_phi)
        dxdt = -np.einsum("ij,ij->i", gr, dt) / np.einsum("ij,ij->i", gr, dx)
        return np.linalg.norm(dt + dxdt[:, None] * dx, axis=1)

    comps = graph_components(point, speed, valid, exists, 2)
    if comps is not None and any(c[0] == 0 for c in comps):
        return None
    return comps


def lines_check(pl, cyl):
    r = cyl.p[0]
    n = pl.z
    amp_a, amp_b, rhs = r * (n @ cyl.x), r * (n @ cyl.y), n @ (pl.o - cyl.o)
    amp = math.hypot(amp_a, amp_b)
    if abs(rhs) >= amp:
        return []
    base = math.atan2(amp_b, amp_a)
    out = []
    for sgn in (1, -1):
        u = base + sgn * math.acos(rhs / amp)
        q = cyl.o + r * (math.cos(u) * cyl.x + math.sin(u) * cyl.y)
        lo, hi = -cyl.h, cyl.h
        for axis in (pl.x, pl.y):
            c0, c1 = axis @ (q - pl.o), axis @ cyl.z
            if abs(c1) < 1e-14:
                if abs(c0) > pl.h:
                    lo, hi = 1.0, 0.0
                continue
            e0, e1 = sorted(((-pl.h - c0) / c1, (pl.h - c0) / c1))
            lo, hi = max(lo, e0), min(hi, e1)
        if hi > lo:
            out.append((0, hi - lo, 0.0))
    return out


def plane_sphere_check(pl, sph):
    rs = sph.p[0]
    d = pl.z @ (sph.o - pl.o)
    if abs(d) >= rs:
        return []
    return [(1, TWO_PI * math.sqrt(rs * rs - d * d), 0.0)]


def trace_loop(a, b, seed, estimate, steps):
    """Arc length of the closed intersection loop through `seed`, traced
    without OpenCascade: RK4 on the unit tangent field grad a x grad b with a
    Gauss-Newton return to both surfaces after every step; the return to the
    seed is located by cubic Hermite interpolation."""

    def tangent(q):
        t = np.cross(a.grad(q[None, :])[0], b.grad(q[None, :])[0])
        return t / np.linalg.norm(t)

    def project(q):
        for _ in range(6):
            jac = np.stack([a.grad(q[None, :])[0], b.grad(q[None, :])[0]])
            val = np.array([a.f(q[None, :])[0], b.f(q[None, :])[0]])
            step = jac.T @ np.linalg.solve(jac @ jac.T, val)
            q = q - step
            if np.linalg.norm(step) < 1e-16 * a.h:
                break
        return q

    h = estimate / steps
    p, t0 = seed.copy(), tangent(seed)
    t = t0
    for k in range(int(steps * 1.2)):
        k1 = t
        k2 = tangent(p + 0.5 * h * k1)
        k3 = tangent(p + 0.5 * h * k2)
        k4 = tangent(p + h * k3)
        q = project(p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        tq = tangent(q)
        if k > steps // 2 and (p - seed) @ t0 < 0 <= (q - seed) @ t0:
            lo, hi = 0.0, 1.0
            for _ in range(60):  # root of the Hermite cubic's along-tangent offset
                m = 0.5 * (lo + hi)
                h00, h10, h01, h11 = 2 * m**3 - 3 * m**2 + 1, m**3 - 2 * m**2 + m, -2 * m**3 + 3 * m**2, m**3 - m**2
                x = h00 * p + h10 * h * t + h01 * q + h11 * h * tq
                if (x - seed) @ t0 < 0:
                    lo = m
                else:
                    hi = m
            return k * h + 0.5 * (lo + hi) * h
        p, t = q, tq
    return float("nan")


def trace_check(a, b, comps):
    """Worst relative difference between traced and reference loop lengths."""
    worst = None
    for comp in comps:
        if not comp["closed"]:
            continue
        coarse, fine = (trace_loop(a, b, comp["seed"], comp["length"], n) for n in (500, 1000))
        traced = fine + (fine - coarse) / 15.0
        rel = abs(traced - comp["length"]) / comp["length"]
        worst = rel if worst is None or not rel <= worst else worst
    return worst


def independent(a, b):
    pair = {a.kind: a, b.kind: b}
    kinds = {a.kind, b.kind}
    if kinds == {"plane", "sphere"}:
        return plane_sphere_check(pair["plane"], pair["sphere"]), "closed_form"
    if kinds == {"plane", "cylinder"} and abs(pair["plane"].z @ pair["cylinder"].z) < 1e-9:
        return lines_check(pair["plane"], pair["cylinder"]), "lines"
    if "torus" in kinds:
        tor = a if a.kind == "torus" else b
        other = b if tor is a else a
        if other.kind in ("plane", "sphere"):
            # A graph over one angle that finds nothing proves nothing when
            # the curve is a graph over the other angle: prefer a non-empty one.
            results = [torus_check(tor, other, a, b, over_phi) for over_phi in (True, False)]
            for comps in results:
                if comps:
                    return comps, "torus_graph"
            if all(comps == [] for comps in results):
                return [], "torus_graph"
        return None, None
    for base, other in ((a, b), (b, a)):
        if base.kind in ("cylinder", "cone") and other.kind in ("plane", "cylinder", "cone", "sphere"):
            comps = ruled_check(base, other, a, b)
            if comps is not None:
                return comps, "ruled_graph"
    return None, None


def ellipse_perimeter(a, b):
    """AGM (Gauss-Kummer) perimeter of an ellipse with semi-axes a, b."""
    x, y = a, b
    total, power = 0.5 * (a * a - b * b), 0.5
    for _ in range(40):
        c = 0.5 * (x - y)
        x, y = 0.5 * (x + y), math.sqrt(x * y)
        power *= 2.0
        total += power * c * c
    return TWO_PI * (a * a - total) / x


def closed_form(a, b):
    """Textbook lengths, sorted decreasing, for configurations that have them."""
    pair = {a.kind: a, b.kind: b}
    kinds = {a.kind, b.kind}
    if kinds == {"plane", "cylinder"}:
        cos = abs(pair["plane"].z @ pair["cylinder"].z)
        if cos > 1e-9:
            r = pair["cylinder"].p[0]
            return [ellipse_perimeter(r / cos, r)]
    if kinds == {"plane", "sphere"}:
        return [c[1] for c in plane_sphere_check(pair["plane"], pair["sphere"])]
    if a.kind == b.kind == "cylinder":
        big, small = sorted((a, b), key=lambda c: -c.p[0])
        gap = big.o - small.o
        skew = np.cross(big.z, small.z)
        if abs(big.z @ small.z) < 1e-12 and abs(gap @ skew) < 1e-12:
            rr, r = big.p[0], small.p[0]
            u = np.linspace(0.0, TWO_PI, 8192, endpoint=False)
            c2 = np.cos(u) ** 2
            loop = r * TWO_PI * float(np.mean(np.sqrt((rr * rr - r * r * c2 * c2) / (rr * rr - r * r * c2))))
            return [loop, loop]
    if kinds == {"plane", "torus"}:
        pl, tor = pair["plane"], pair["torus"]
        big, small = tor.p
        if np.linalg.norm(np.cross(pl.z, tor.z)) < 1e-12:
            h = pl.z @ (tor.o - pl.o)
            w = math.sqrt(small * small - h * h)
            return [TWO_PI * (big + w), TWO_PI * (big - w)]
        if abs(pl.z @ tor.z) < 1e-12 and abs(pl.z @ (tor.o - pl.o)) < 1e-12:
            return [TWO_PI * small] * 2
    if kinds == {"cylinder", "sphere"} or kinds == {"cylinder", "cone"}:
        cyl = pair["cylinder"]
        other = pair.get("sphere") or pair["cone"]
        centre = other.o
        if np.linalg.norm(np.cross(cyl.z, other.z)) < 1e-12 and np.linalg.norm(np.cross(centre - cyl.o, cyl.z)) < 1e-12:
            return [TWO_PI * cyl.p[0]] * 2
    if kinds == {"cone", "sphere"}:
        cone, sph = pair["cone"], pair["sphere"]
        offset = sph.o - cone.apex
        if np.linalg.norm(np.cross(offset, cone.z)) < 1e-12:
            h, rs, al = offset @ cone.z, sph.p[0], cone.p[1]
            # |s d - offset|^2 = rs^2 along a ruling: s^2 - 2 s h cos(al) + h^2 - rs^2 = 0
            disc = (h * math.cos(al)) ** 2 - (h * h - rs * rs)
            roots = [h * math.cos(al) + sg * math.sqrt(disc) for sg in (1, -1)]
            return sorted((TWO_PI * abs(s) * math.sin(al) for s in roots), reverse=True)
    if kinds == {"torus", "sphere"}:
        tor, sph = pair["torus"], pair["sphere"]
        offset = sph.o - tor.o
        if np.linalg.norm(np.cross(offset, tor.z)) < 1e-12:
            big, small = tor.p
            h, rho = offset @ tor.z, sph.p[0]
            ca, cb, cc = 2 * big * small, -2 * h * small, rho * rho - big * big - small * small - h * h
            base, amp = math.atan2(cb, ca), math.hypot(ca, cb)
            return sorted((TWO_PI * (big + small * math.cos(base + sg * math.acos(cc / amp))) for sg in (1, -1)), reverse=True)
    return None


# ---------------------------------------------------------------- main
def expectation(name):
    for token, closed in EXPECT.items():
        if f"_{token}_" in name:
            return sorted(closed)
    return None


def fmt_list(values):
    return ",".join(values) if values else "-"


def main(argv):
    stats_path = None
    if "--stats" in argv:
        index = argv.index("--stats")
        stats_path = argv[index + 1]
        del argv[index : index + 2]
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    stats = []
    print("name\tcount\tclosed\tlengths\tstatus")
    for name, _, (a, b) in parse(argv[1]):
        reasons = []
        try:
            comps, problems = occt_components(a, b)
        except Exception as error:  # noqa: BLE001 - report any OpenCascade failure per case
            print(f"{name}\t0\t-\t-\tsuspect:occt_failed_{type(error).__name__}", flush=True)
            continue
        reasons += sorted(set(problems))
        closed = [c["closed"] for c in comps]
        lengths = [c["length"] for c in comps]
        expected = expectation(name)
        if expected is None or sorted(closed) != expected:
            reasons.append(f"count_expected_{len(expected or [])}_got_{len(comps)}" + ("" if expected is None or len(expected) != len(comps) else "_closedness"))
        romberg_rel = max([c["err"] / c["length"] for c in comps], default=0.0)
        if romberg_rel > 1e-10:
            reasons.append(f"romberg_{romberg_rel:.1e}")
        raw_rel = max([abs(c["raw"] - c["length"]) / c["length"] for c in comps], default=0.0)
        deviation = max([c["dev"] for c in comps], default=0.0)
        traced_rel = trace_check(a, b, comps)
        if traced_rel is not None and not traced_rel <= 1e-9:
            reasons.append(f"traced_{traced_rel:.1e}")
        indep, method = independent(a, b)
        indep_rel = None
        if indep is not None:
            indep = sorted(indep, key=lambda c: -c[1])
            if [c[0] for c in indep] != closed:
                reasons.append(f"independent_topology_{len(indep)}")
            else:
                indep_rel = max([abs(x - c[1]) / c[1] for x, c in zip(lengths, indep)], default=0.0)
                if indep_rel > 1e-9:
                    reasons.append(f"independent_{indep_rel:.1e}")
        exact = closed_form(a, b)
        exact_rel = None
        if exact is not None and len(exact) == len(lengths):
            exact_rel = max((abs(x - e) / e for x, e in zip(lengths, exact)), default=0.0)
            if exact_rel > 1e-9:
                reasons.append(f"closed_form_{exact_rel:.1e}")
        elif exact is not None:
            reasons.append("closed_form_topology")
        status = "ok" if not reasons else "suspect:" + "+".join(reasons)
        print(
            f"{name}\t{len(comps)}\t{fmt_list([str(c) for c in closed])}\t"
            f"{fmt_list([f'{x:.15g}' for x in lengths])}\t{status}",
            flush=True,
        )
        stats.append((name, len(comps), raw_rel, deviation, romberg_rel, traced_rel, method, indep_rel, exact_rel, status))
    if stats_path:
        with open(stats_path, "w", encoding="ascii") as handle:
            handle.write("name\tcount\traw_rel\tdeviation\tromberg_rel\ttraced_rel\tindependent\tindependent_rel\tclosed_form_rel\tstatus\n")
            for row in stats:
                handle.write("\t".join("-" if v is None else (f"{v:.3e}" if isinstance(v, float) else str(v)) for v in row) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
