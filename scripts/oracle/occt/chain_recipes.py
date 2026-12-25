#!/usr/bin/env python3
"""Generate operation-chain recipes: plausible parts, one line per step.

Each recipe starts from a base solid (block, extruded or revolved profile,
swept bar or pipe, primitive) and grows by features placed on its current
faces: holes, pockets, bosses, blends, shells, offsets, drafts, moves,
mirrors, patterns. The current solid is kept with OpenCascade
(`chain_reference.py`), so that a hole lands inside a face, a fillet on real
edges, and only steps that OpenCascade completes with a valid solid are
kept. About a quarter of the placements are deliberately awkward: walls
touching, tangent, overlapping an edge, coaxial, or off by 1e-9 to 1e-5.

Parts are built in the world frame, in an offset one, and in tilted ones,
about 100 units (millimetre numbers) or 0.1 units (metre numbers) across.
The generator is a linear congruential one with fixed seeds: the same seed
range and OpenCascade version give the same file.

    occt-python scripts/oracle/occt/chain_recipes.py FIRST COUNT > recipes.txt
"""

from __future__ import annotations

import math
import multiprocessing
import sys

from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepTools import BRepTools
from OCP.GeomAbs import GeomAbs_Circle, GeomAbs_Cylinder, GeomAbs_Line
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_REVERSED
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Dir, gp_Lin, gp_Pnt

import chain_reference as occt
from chain_reference import add, cross, dot, norm, unit, xyz

PI = math.pi
# Seconds allowed for one recipe (typically one to three are needed).
TIMEOUT = 60.0


class Lcg:
    """Small deterministic generator, as in `csg_cases.py`."""

    def __init__(self, seed: int) -> None:
        self.state = (seed * 0x9E3779B97F4A7C15 + 0x5EEDC4A1) & 0xFFFFFFFFFFFFFFFF
        for _ in range(4):
            self.next()

    def next(self) -> int:
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.state >> 33

    def below(self, bound: int) -> int:
        return self.next() % bound

    def pick(self, items):
        return items[self.below(len(items))]

    def unit(self) -> float:
        return self.next() / float(1 << 31)

    def between(self, low: float, high: float) -> float:
        return low + (high - low) * self.unit()

    def chance(self, p: float) -> bool:
        return self.unit() < p

    def weighted(self, table):
        total = sum(w for w, _ in table)
        at = self.unit() * total
        for w, item in table:
            at -= w
            if at < 0.0:
                return item
        return table[-1][1]


def fmt(values) -> str:
    return " ".join(repr(float(v) + 0.0) for v in values)


class NoPlace(Exception):
    """The current solid has no place for the chosen feature."""


class Builder:
    """One recipe under construction."""

    def __init__(self, seed: int) -> None:
        self.rng = Lcg(seed)
        rng = self.rng
        self.s = rng.pick([1.0, 1.0, 1.0e-3])
        kind = rng.weighted([(4, "world"), (2, "offset"), (2, "rational"), (3, "tilted")])
        self.axes = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
        self.o = (0.0, 0.0, 0.0)
        if kind != "world":
            self.o = tuple(round(rng.between(-80, 80), 1) * self.s for _ in range(3))
        if kind == "rational":
            self.axes = [(2 / 3, 1 / 3, -2 / 3), (-2 / 3, 2 / 3, -1 / 3), (1 / 3, 2 / 3, 2 / 3)]
        if kind == "tilted":
            z = unit(tuple(rng.between(-1, 1) for _ in range(3)))
            x = tuple(rng.between(-1, 1) for _ in range(3))
            x = unit(add(x, z, -dot(x, z)))
            self.axes = [x, cross(z, x), z]
        self.evaluator = occt.Evaluator(magnify=False)
        self.lines: list[str] = []
        self.placement = kind

    # Coordinates ----------------------------------------------------------

    def vec(self, v):
        """World components of a part-frame direction."""
        out = (0.0, 0.0, 0.0)
        for axis, c in zip(self.axes, v):
            out = add(out, axis, c)
        return out

    def world(self, p):
        return add(self.o, self.vec(p))

    def snap(self, d):
        """A direction, replaced by a part axis it equals to rounding."""
        d = unit(d)
        for axis in self.axes:
            for sign in (1.0, -1.0):
                a = tuple(sign * c for c in axis)
                if norm(add(d, a, -1.0)) < 1.0e-9:
                    return a
        return d

    def grid(self, value, step=0.25):
        """A length on a coarse grid, as a designer would type it."""
        step *= self.s
        return round(max(1.0, round(value / step)) * step, 9)

    def on_grid(self, p, normal):
        """Snap a point's part coordinates to a grid, within the plane."""
        local = [dot(add(p, self.o, -1.0), axis) for axis in self.axes]
        flat = [abs(dot(normal, axis)) for axis in self.axes]
        if max(flat) < 1.0 - 1.0e-12:
            return p
        k = flat.index(max(flat))
        step = 0.05 * self.s
        local = [c if i == k else round(round(c / step) * step, 9) for i, c in enumerate(local)]
        local[k] = round(local[k], 12) if abs(local[k] - round(local[k], 9)) < 1.0e-13 else local[k]
        return self.world(local)

    def fr(self, origin, z=(0.0, 0.0, 1.0), x=(1.0, 0.0, 0.0)) -> str:
        """`FR` from part-frame data."""
        return fmt((*self.world(origin), *self.vec(z), *self.vec(x)))

    def frame_at(self, p, z):
        """`FR` from a world point and direction."""
        hint = next(a for a in self.axes if abs(dot(a, z)) < 0.8)
        return fmt((*p, *z, *unit(add(hint, z, -dot(hint, z)))))

    # The current solid ----------------------------------------------------

    @property
    def shape(self):
        return self.evaluator.current

    def size(self):
        return math.dist(*occt.size_of(self.shape))

    def planes(self):
        out = []
        for face in occt.subshapes(self.shape, TopAbs_FACE):
            n = occt.outward_normal(face)
            if n is not None:
                out.append((face, self.snap(n)))
        return out

    def place(self, tries=40, want=0.03):
        """(face, normal, interior point, clearance to the face's edges)."""
        planes = self.planes()
        if not planes:
            raise NoPlace
        size = self.size()
        for _ in range(tries):
            face, n = self.rng.pick(planes)
            surface = BRepAdaptor_Surface(TopoDS.Face(face))
            u0, u1, v0, v1 = surface_bounds(face)
            best = None
            for _ in range(4):
                u, v = self.rng.between(u0, u1), self.rng.between(v0, v1)
                p = self.on_grid(xyz(surface.Value(u, v)), n)
                if not in_face(face, p):
                    continue
                clear = min(occt.distance(p, e) for e in occt.subshapes(face, TopAbs_EDGE))
                if best is None or clear > best[1]:
                    best = (p, clear)
            if best and best[1] > want * size:
                return face, n, *best
        raise NoPlace

    def wall(self, p, direction):
        """Distance from a surface point through the material."""
        caster = IntCurvesFace_ShapeIntersector()
        caster.Load(self.shape, 1.0e-9 * self.s)
        caster.Perform(gp_Lin(gp_Pnt(*p), gp_Dir(*direction)), 1.0e-6 * self.s, 1.0e4 * self.s)
        hits = sorted(caster.WParameter(i) for i in range(1, caster.NbPnt() + 1))
        if not hits:
            raise NoPlace
        return hits[0]

    def bands(self):
        """Cylinder faces as (face, axis point, axis, radius, is hole)."""
        out = []
        for face in occt.subshapes(self.shape, TopAbs_FACE):
            surface = BRepAdaptor_Surface(TopoDS.Face(face))
            if surface.GetType() != GeomAbs_Cylinder:
                continue
            cylinder = surface.Cylinder()
            hole = cylinder.Position().Direct() == (face.Orientation() == TopAbs_REVERSED)
            axis = self.snap(xyz(cylinder.Position().Direction()))
            base = add(xyz(cylinder.Location()), axis, surface.FirstVParameter())
            out.append((face, base, axis, cylinder.Radius(), hole))
        return out

    def nudge(self):
        """A deliberate near-coincidence, or exactly zero."""
        if self.rng.chance(0.4):
            return 0.0
        return self.rng.pick([-1.0, 1.0]) * self.rng.pick([1, 2, 5]) * 10.0 ** -self.rng.pick([5, 6, 7, 8, 9])

    # Base solids ----------------------------------------------------------

    def region(self, w, h):
        """A profile about `w` by `h` centred near the origin."""
        g, rng = self.grid, self.rng
        a, b = g(w / 2), g(h / 2)
        t = g(min(w, h) * rng.between(0.2, 0.35))
        kind = rng.pick(["L", "U", "T", "round", "slot", "hex", "D", "plate", "wedge"])
        if kind == "L":
            return polygon([(-a, -b), (a, -b), (a, t - b), (t - a, t - b), (t - a, b), (-a, b)])
        if kind == "U":
            return polygon([(-a, -b), (a, -b), (a, b), (a - t, b), (a - t, t - b), (t - a, t - b), (t - a, b), (-a, b)])
        if kind == "T":
            c = t / 2
            return polygon([(-c, -b), (c, -b), (c, b - t), (a, b - t), (a, b), (-a, b), (-a, b - t), (-c, b - t)])
        if kind == "hex":
            r = min(a, b)
            return polygon([(r * math.cos(i * PI / 3), r * math.sin(i * PI / 3)) for i in range(6)])
        if kind == "wedge":
            return polygon([(-a, -b), (a, -b), (g(a * 0.4), b), (-a, b)])
        if kind == "round":
            return rounded(a, b, g(min(a, b) * rng.between(0.15, 0.6)))
        if kind == "slot":
            b = min(b, g(a * 0.6))
            return f"L {fmt((a, -b))} A {fmt((a, b, a, 0.0))} 1 L {fmt((-a, b))} A {fmt((-a, -b, -a, 0.0))} 1"
        if kind == "D":
            return f"L {fmt((0.0, -b))} A {fmt((0.0, b, 0.0, 0.0))} 1 L {fmt((-a, b))} L {fmt((-a, -b))}"
        r = g(min(a, b) * rng.between(0.1, 0.3))
        x = g(a * rng.between(0.35, 0.6))
        return f"{polygon([(-a, -b), (a, -b), (a, b), (-a, b)])} | C {fmt((-x, 0.0, r))} | C {fmt((x, 0.0, r))}"

    def base(self) -> str:
        g, rng, s = self.grid, self.rng, self.s
        w, d, h = (rng.between(25, 90) * s for _ in range(3))
        kind = rng.weighted(
            [
                (5, "block"), (7, "extrude"), (3, "cylinder"), (4, "shaft"), (2, "tube"),
                (1, "cone"), (1, "sphere"), (3, "sweep"), (2, "sector"), (1, "ring"),
            ]
        )  # fmt: skip
        if kind == "block":
            h = g(h * rng.pick([0.25, 0.6, 1.0]))
            return f"block {self.fr((0, 0, h / 2))} {fmt((g(w), g(d), h))}"
        if kind == "extrude":
            return f"extrude {self.fr((0, 0, 0))} {fmt([g(h * rng.pick([0.3, 0.8]))])} {self.region(w, d)}"
        if kind == "cylinder":
            return f"cylinder {self.fr((0, 0, 0))} {fmt((g(w / 2), g(h)))}"
        if kind == "cone":
            return f"cone {self.fr((0, 0, 0))} {fmt((g(w / 2), g(w / 2 * rng.between(0.3, 0.8)), g(h)))}"
        if kind == "sphere":
            return f"sphere {self.fr((0, 0, 0))} {fmt([g(w / 2)])}"
        if kind == "ring":
            return f"torus {self.fr((0, 0, 0))} {fmt((g(w / 2), g(w / 2 * rng.between(0.15, 0.4))))}"
        if kind == "tube":
            r = g(w / 2)
            return f"extrude {self.fr((0, 0, 0))} {fmt([g(h)])} C {fmt((0, 0, r))} | C {fmt((0, 0, g(r * rng.between(0.4, 0.85))))}"
        if kind == "shaft":
            # A stepped half profile; region x is the radius, y the axis.
            points, z, r = [(0.0, 0.0)], 0.0, g(rng.between(10, 30) * s)
            for _ in range(2 + rng.below(3)):
                points.append((r, z))
                z = round(z + g(rng.between(8, 30) * s), 9)
                points.append((r, z))
                step = g(rng.between(3, 9) * s)
                r = round(r - step if r - step > 4 * s else r + step, 9)
            points.append((0.0, z))
            return f"revolve {self.fr((0, 0, 0), (0, -1, 0), (1, 0, 0))} 0.0 0.0 0.0 1.0 0.0 {polygon(points)}"
        if kind == "sector":
            # A rectangle or disc turned part of the way about an axis.
            r, a, b = g(rng.between(25, 60) * s), g(rng.between(5, 12) * s), g(rng.between(5, 20) * s)
            angle = rng.pick([PI / 2, PI, 2 * PI / 3, 1.0, 4.5])
            section = polygon([(r - a, 0.0), (r + a, 0.0), (r + a, b), (r - a, b)])
            if rng.chance(0.3):
                section = f"C {fmt((r, 0.0, a))}"
            return f"revolve {self.fr((0, 0, 0), (0, -1, 0), (1, 0, 0))} 0.0 0.0 0.0 1.0 {fmt([angle])} {section}"
        r = g(rng.between(4, 10) * s)
        section = rng.pick(
            [
                f"C {fmt((0, 0, r))}",
                f"C {fmt((0, 0, r))} | C {fmt((0, 0, g(r * 0.6)))}",
                rounded(r, g(r * 0.7), g(r * 0.3)),
                polygon([(-r, -r), (r, -r), (r, r), (-r, r)]),
            ]
        )
        pieces = [f"l {fmt([g(rng.between(15, 50) * s)])}"]
        for _ in range(1 + rng.below(2)):
            toward = rng.pick([(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)])
            angle = rng.pick([PI / 2, PI / 2, PI / 4, PI / 3])
            pieces.append(f"a {fmt((g(r * rng.between(1.6, 4)), angle, *toward))}")
            pieces.append(f"l {fmt([g(rng.between(15, 50) * s)])}")
        return f"sweep {self.fr((0, 0, 0))} {len(pieces)} {' '.join(pieces)} {section}"

    # Features -------------------------------------------------------------

    def tool(self, p, n, clear, wall, add_material):
        """A tool standing on a face, dug `into` it or raised from it."""
        g, rng, size = self.grid, self.rng, self.size()
        r = min(clear * rng.between(0.3, 0.85), 0.15 * size)
        r = max(g(r, 0.1), 0.1 * self.s)
        into = tuple(-c for c in n)
        if add_material:
            depth, z, over = g(size * rng.between(0.05, 0.3)), n, rng.pick([0.0, 0.0, 0.02 * size])
        elif rng.chance(0.45):
            depth, z, over = 1.2 * size, into, 0.1 * size
        else:
            depth, z, over = g(wall * rng.between(0.2, 0.8), 0.1), into, rng.pick([0.0, 0.0, 0.05 * size])
        start = add(p, z, -over)
        frame, reach = self.frame_at(start, z), depth + over
        kind = rng.weighted([(6, "cylinder"), (3, "block"), (2, "round"), (1, "hex"), (2, "cone"), (1, "sphere"), (1, "torus")])
        a, b = g(r * 0.8, 0.1), g(r * rng.between(0.3, 0.55), 0.1)
        if kind == "cylinder":
            return f"cylinder {frame} {fmt((r, reach))}"
        if kind == "block":
            return f"block {self.frame_at(add(start, z, reach / 2), z)} {fmt((2 * a, 2 * b, reach))}"
        if kind == "round":
            return f"extrude {frame} {fmt([reach])} {rounded(a, b, g(b * 0.4, 0.1))}"
        if kind == "hex":
            ring = [(r * math.cos(i * PI / 3), r * math.sin(i * PI / 3)) for i in range(6)]
            return f"extrude {frame} {fmt([reach])} {polygon(ring)}"
        if kind == "cone":
            return f"cone {frame} {fmt((r, r * rng.between(0.4, 0.8), min(reach, 4 * r)))}"
        if kind == "sphere":
            return f"sphere {self.frame_at(p, z)} {fmt([r])}"
        minor = g(r * 0.15, 0.05)
        return f"torus {self.frame_at(p, z)} {fmt((r - minor, minor))}"

    def feature(self):
        """A hole, pocket, boss or pad inside a face."""
        _, n, p, clear = self.place()
        grow = self.rng.chance(0.35)
        wall = self.wall(p, tuple(-c for c in n))
        return f"{'unite' if grow else 'subtract'} {self.tool(p, n, clear, wall, grow)}"

    def coaxial(self):
        """A counterbore, countersink, liner or collar on a cylinder face."""
        bands = self.bands()
        if not bands:
            raise NoPlace
        rng, size = self.rng, self.size()
        _, base, axis, r, hole = rng.pick(bands)
        r2 = r + self.nudge() if rng.chance(0.25) else self.grid(r * rng.between(0.5, 1.7), 0.1)
        z = rng.pick([axis, tuple(-c for c in axis)])
        height = self.grid(size * rng.between(0.05, 0.4))
        start = add(base, z, -rng.pick([0.0, 0.0, height / 2]))
        how = "subtract" if (r2 > r) == hole else rng.pick(["unite", "subtract"])
        if rng.chance(0.25):
            return f"{how} cone {self.frame_at(start, z)} {fmt((r2, r2 * 0.6, height))}"
        return f"{how} cylinder {self.frame_at(start, z)} {fmt((r2, height))}"

    def awkward(self):
        """A tool touching, tangent to, or barely off existing geometry."""
        rng, size = self.rng, self.size()
        face, n, p, clear = self.place(want=0.015)
        into = tuple(-c for c in n)
        wall = self.wall(p, into)
        r = self.grid(min(clear * 0.8, 0.12 * size), 0.1)
        grow = rng.chance(0.4)
        how, z = ("unite", n) if grow else ("subtract", into)
        depth = self.grid(size * rng.between(0.05, 0.3)) if grow else wall + self.nudge()
        kind = rng.pick(["depth", "wall", "wall", "wall", "beside", "beside"])
        if kind == "wall":
            edges = [
                e
                for e in occt.subshapes(face, TopAbs_EDGE)
                if BRepAdaptor_Curve(TopoDS.Edge(e)).GetType() == GeomAbs_Line
            ]
            if not edges:
                raise NoPlace
            curve = BRepAdaptor_Curve(TopoDS.Edge(rng.pick(edges)))
            q, d = xyz(curve.Line().Location()), unit(xyz(curve.Line().Direction()))
            foot = add(q, d, dot(add(p, q, -1.0), d))
            inward = self.snap(add(p, foot, -1.0))
            gap = rng.pick([0.0, 0.0, self.nudge(), -0.5 * r, -r, 0.05 * r, -2 * r])
            p = add(foot, inward, r + gap)
        if kind == "beside":
            holes = [b for b in self.bands() if abs(dot(b[2], n)) > 1.0 - 1.0e-9]
            if not holes:
                raise NoPlace
            _, base, _, r1, _ = rng.pick(holes)
            centre = add(base, n, dot(add(p, base, -1.0), n))
            away = add(p, centre, -1.0)
            if norm(away) < 1.0e-6 * self.s:
                raise NoPlace
            gap = rng.pick([0.0, self.nudge(), -0.5 * min(r, r1), 0.1 * r])
            p = add(centre, unit(away), r + r1 + gap)
        if rng.chance(0.6):
            return f"{how} cylinder {self.frame_at(p, z)} {fmt((r, depth))}"
        return f"{how} block {self.frame_at(add(p, z, depth / 2), z)} {fmt((2 * r, 2 * r, depth))}"

    def shaft_cut(self):
        """A keyway, flat, ring groove or cross hole on a cylinder face."""
        bands = [b for b in self.bands() if not b[4]]
        if not bands:
            raise NoPlace
        rng, size = self.rng, self.size()
        face, base, axis, r, _ = rng.pick(bands)
        surface = BRepAdaptor_Surface(TopoDS.Face(face))
        length = surface.LastVParameter() - surface.FirstVParameter()
        side = next(self.snap(add(a, axis, -dot(a, axis))) for a in self.axes if abs(dot(a, axis)) < 0.8)
        middle = add(base, axis, self.grid(length * rng.between(0.3, 0.7), 0.1))
        kind = rng.pick(["key", "key", "flat", "groove", "groove", "cross"])
        if kind == "key":
            w, deep = self.grid(r * 0.4, 0.1), self.grid(r * 0.3, 0.1)
            centre = add(middle, side, r)
            return f"subtract block {fmt((*centre, *side, *axis))} {fmt((self.grid(length * 0.5), w, 2 * deep))}"
        if kind == "flat":
            centre = add(middle, side, self.grid(r * 0.8, 0.1) + r)
            return f"subtract block {fmt((*centre, *side, *axis))} {fmt((rng.pick([0.4 * length, 3 * size]), 4 * r, 2 * r))}"
        if kind == "groove":
            deep, w = self.grid(r * 0.2, 0.05), self.grid(length * 0.15, 0.05)
            if rng.chance(0.3):
                return f"subtract torus {self.frame_at(middle, axis)} {fmt((r, min(deep, w)))}"
            ring = f"C {fmt((0, 0, 1.5 * r))} | C {fmt((0, 0, r - deep))}"
            return f"subtract extrude {self.frame_at(middle, axis)} {fmt([w])} {ring}"
        start = add(middle, side, -2 * r)
        return f"subtract cylinder {self.frame_at(start, side)} {fmt((self.grid(r * 0.3, 0.1), 4 * r))}"

    def blend(self):
        rng, size = self.rng, self.size()
        kind = rng.weighted([(6, "fillet"), (5, "chamfer")])
        edges = occt.real_edges(self.shape)
        straight, round_ = [], []
        for e in edges:
            t = BRepAdaptor_Curve(TopoDS.Edge(e)).GetType()
            (straight if t == GeomAbs_Line else round_ if t == GeomAbs_Circle else []).append(e)
        amount = self.grid(size * rng.between(0.008, 0.05), 0.1)
        how = rng.weighted([(4, "dir"), (3, "one"), (4, "rim"), (3, "face")])
        if how == "dir" and straight:
            line = BRepAdaptor_Curve(TopoDS.Edge(rng.pick(straight))).Line()
            return f"{kind} {fmt([amount])} dir {fmt(self.snap(xyz(line.Direction())))}"
        if how == "face":
            planes = self.planes()
            if not planes:
                raise NoPlace
            chosen = occt.subshapes(rng.pick(planes)[0], TopAbs_EDGE)
        else:
            pool = round_ if how == "rim" and round_ else straight or round_
            if not pool:
                raise NoPlace
            chosen = [rng.pick(pool)]
        chosen = self.chains(chosen)
        points = " ".join(f"at {fmt(edge_point(e))}" for e in chosen)
        return f"{kind} {fmt([amount])} {points}"

    def chains(self, edges):
        """The edges with everything OpenCascade joins to them smoothly."""
        maker = BRepFilletAPI_MakeFillet(self.shape)
        try:
            for edge in edges:
                maker.Add(TopoDS.Edge(edge))
        except Exception as error:  # noqa: BLE001 - a smooth or free edge
            raise NoPlace from error
        out = []
        for i in range(1, maker.NbContours() + 1):
            for j in range(1, maker.NbEdges(i) + 1):
                if not any(maker.Edge(i, j).IsSame(e) for e in out):
                    out.append(maker.Edge(i, j))
        if not out or len(out) > 24:
            raise NoPlace
        return out

    def shell(self):
        rng, size = self.rng, self.size()
        t = self.grid(size * rng.between(0.01, 0.04), 0.1)
        side = "out" if rng.chance(0.2) else "in"
        if rng.chance(0.15):
            return f"shell {side} {fmt([t])}"
        planes = self.planes()
        if not planes:
            raise NoPlace
        up = [f for f in planes if dot(f[1], self.axes[2]) > 0.9]
        face, n = rng.pick(up) if up and rng.chance(0.7) else rng.pick(planes)
        return f"shell {side} {fmt([t])} at {fmt(self.inside(face, n))}"

    def inside(self, face, n):
        """A point of a planar face, clear of its edges."""
        surface = BRepAdaptor_Surface(TopoDS.Face(face))
        u0, u1, v0, v1 = surface_bounds(face)
        best = None
        for _ in range(60):
            p = xyz(surface.Value(self.rng.between(u0, u1), self.rng.between(v0, v1)))
            if in_face(face, p):
                clear = min(occt.distance(p, e) for e in occt.subshapes(face, TopAbs_EDGE))
                if best is None or clear > best[0]:
                    best = (clear, p)
        if best is None:
            raise NoPlace
        return best[1]

    def band_point(self, face):
        surface = BRepAdaptor_Surface(TopoDS.Face(face))
        for _ in range(40):
            u = self.rng.between(surface.FirstUParameter(), surface.LastUParameter())
            v = self.rng.between(surface.FirstVParameter(), surface.LastVParameter())
            p = xyz(surface.Value(u, v))
            if occt.distance(p, face) < 1.0e-9 * self.s:
                if min(occt.distance(p, e) for e in occt.subshapes(face, TopAbs_EDGE)) > 1.0e-3 * self.s:
                    return p
        raise NoPlace

    def offset(self):
        rng, size = self.rng, self.size()
        amount = self.grid(size * rng.between(0.01, 0.08), 0.1) * rng.pick([1.0, -1.0])
        bands = self.bands()
        if bands and rng.chance(0.35):
            face, _, _, r, hole = rng.pick(bands)
            amount = math.copysign(min(abs(amount), 0.3 * r), amount)
            return f"offset {fmt([amount])} at {fmt(self.band_point(face))}"
        face, n = rng.pick(self.planes() or [(None, None)])
        if face is None:
            raise NoPlace
        return f"offset {fmt([amount])} at {fmt(self.inside(face, n))}"

    def draft(self):
        rng = self.rng
        planes = self.planes()
        if not planes:
            raise NoPlace
        face, pull = rng.pick(planes)
        walls = []
        for _, n in planes:
            if abs(dot(n, pull)) < 1.0e-9 and not any(norm(add(n, m, -1.0)) < 1.0e-6 for m in walls):
                walls.append(n)
        if not walls:
            raise NoPlace
        if rng.chance(0.4):
            walls = [rng.pick(walls)]
        angle = round(rng.between(1, 8)) * PI / 180.0 * rng.pick([1.0, 1.0, -1.0])
        pull = tuple(-c for c in pull)
        faces = " ".join(f"plane {fmt(n)}" for n in walls)
        origin = xyz(BRepAdaptor_Surface(TopoDS.Face(face)).Plane().Location())
        return f"draft {fmt((angle, *pull, *origin))} {faces}"

    def move(self):
        rng, size = self.rng, self.size()
        whole = [b for b in self.bands() if occt.band(b[0]) is not None]
        if not whole:
            raise NoPlace
        face, _, axis, r, _ = rng.pick(whole)
        side = next(self.snap(add(a, axis, -dot(a, axis))) for a in self.axes if abs(dot(a, axis)) < 0.8)
        step = self.grid(size * rng.between(0.005, 0.05), 0.1)
        return f"move {fmt(tuple(step * c for c in side))} at {fmt(self.band_point(face))}"

    def mirror(self):
        rng = self.rng
        planes = self.planes()
        if planes and rng.chance(0.75):
            face, n = rng.pick(planes)
            p = xyz(BRepAdaptor_Surface(TopoDS.Face(face)).Plane().Location())
            return f"mirror {fmt((*p, *n))} unite"
        n = self.vec(unit(tuple(rng.between(-1, 1) for _ in range(3))))
        return f"mirror {fmt((*self.o, *n))} keep"

    def transform(self):
        rng = self.rng
        if rng.chance(0.4):
            return f"scale {fmt((*self.o, rng.pick([0.5, 2.0, 0.1, 1.05, 1.0 / 25.4])))}"
        axis = self.vec(unit(tuple(rng.between(-1, 1) for _ in range(3))))
        if rng.chance(0.4):
            axis = rng.pick(self.axes)
        angle = rng.pick([PI / 2, PI, PI / 6, rng.between(0.1, 3.0)])
        shift = tuple(round(rng.between(-30, 30), 1) * self.s for _ in range(3))
        return f"copy {fmt((*shift, *self.o, *axis, angle))}"

    def pattern(self):
        rng = self.rng
        face, n, p, clear = self.place(want=0.02)
        grow = rng.chance(0.3)
        how = "unite" if grow else "subtract"
        solid = self.tool(p, n, clear * 0.5, self.wall(p, tuple(-c for c in n)), grow)
        side = next(self.snap(add(a, n, -dot(a, n))) for a in self.axes if abs(dot(a, n)) < 0.8)
        if rng.chance(0.5):
            if rng.chance(0.5):
                side = cross(n, side)
            spacing = self.grid(clear * rng.between(0.8, 1.6), 0.1)
            return f"linear {how} {fmt((*side, spacing))} {2 + rng.below(4)} {solid}"
        low, high = occt.size_of(self.shape)
        centre = self.o if rng.chance(0.6) else tuple(0.5 * (a + b) for a, b in zip(low, high))
        count = rng.pick([2, 3, 4, 6])
        return f"circular {how} {fmt((*centre, *n, 2 * PI / count))} {count} {solid}"

    def trim(self):
        """An oblique cut, or an intersection with an envelope."""
        rng, size = self.rng, self.size()
        low, high = occt.size_of(self.shape)
        centre = tuple(0.5 * (a + b) for a, b in zip(low, high))
        if rng.chance(0.35):
            axis = rng.pick(self.axes)
            r = self.grid(size * rng.between(0.3, 0.48))
            if rng.chance(0.3):
                return f"intersect sphere {self.frame_at(centre, axis)} {fmt([r])}"
            return f"intersect cylinder {self.frame_at(add(centre, axis, -size), axis)} {fmt((r, 2 * size))}"
        n = rng.pick(self.axes) if rng.chance(0.4) else self.vec(unit((rng.between(-1, 1), rng.between(-1, 1), 0.5)))
        middle = add(centre, n, self.grid(size * rng.between(0.15, 0.4)) + 0.6 * size)
        return f"subtract block {self.frame_at(middle, n)} {fmt((2.4 * size, 2.4 * size, 1.2 * size))}"

    def hopeless(self):
        """A request no kernel can honour: refused by both."""
        size = self.size()
        planes = self.planes()
        if planes and self.rng.chance(0.5):
            face, n = self.rng.pick(planes)
            return f"refuse shell in {fmt([size])} at {fmt(self.inside(face, n))}"
        edges = occt.real_edges(self.shape)
        if not edges:
            raise NoPlace
        chosen = self.chains([self.rng.pick(edges)])
        points = " ".join(f"at {fmt(edge_point(e))}" for e in chosen)
        return f"refuse fillet {fmt([3 * size])} {points}"

    # Assembly -------------------------------------------------------------

    def accept(self, line) -> bool:
        """Try a step; keep it when OpenCascade completes and it matters."""
        before = self.evaluator.states[-1] if self.evaluator.states else None
        old = occt.measure(before) if before is not None else None
        verdict, _, new = self.evaluator.step(line)
        if verdict != "ok":
            return False
        solids, faces, _, _, free = self.evaluator.counts()
        low, high = occt.size_of(self.shape)
        reach = max(abs(c) for c in (*low, *high))
        changed = old is None or abs(new[0] - old[0]) > 1.0e-9 * old[0] or norm(add(new[2], old[2], -1.0)) > 1.0e-9
        if not changed or solids > 3 or faces > 110 or free > 0 or reach > 400.0:
            self.evaluator.undo()
            return False
        self.lines.append(line)
        return True

    def run(self) -> list[str]:
        rng = self.rng
        while not self.accept(f"base {self.base()}"):
            pass
        for index in range(3 + rng.below(5)):
            late = index >= 2
            table = [
                (7, self.feature),
                (3, self.coaxial),
                (4, self.awkward),
                (2, self.shaft_cut),
                (9 if late else 5, self.blend),
                (4 if late else 2, self.shell),
                (3, self.offset),
                (2, self.draft),
                (2, self.move),
                (1.5, self.mirror),
                (1.5, self.transform),
                (2.5, self.pattern),
                (1.5, self.trim),
                (0.3, self.hopeless),
            ]
            for _ in range(6):
                try:
                    line = rng.weighted(table)()
                except NoPlace:
                    continue
                if line.startswith("refuse"):
                    self.lines.append(line)
                    break
                if self.accept(line):
                    break
        return self.lines


def polygon(points) -> str:
    return " ".join(f"L {fmt(p)}" for p in (*points[1:], points[0]))


def rounded(a, b, r) -> str:
    """A rectangle of half sides `a`, `b` with corner radius `r`."""
    if r >= min(a, b):
        r = 0.5 * min(a, b)
    return (
        f"L {fmt((a - r, -b))} A {fmt((a, r - b, a - r, r - b))} 1 L {fmt((a, b - r))} "
        f"A {fmt((a - r, b, a - r, b - r))} 1 L {fmt((r - a, b))} A {fmt((-a, b - r, r - a, b - r))} 1 "
        f"L {fmt((-a, r - b))} A {fmt((r - a, -b, r - a, r - b))} 1"
    )


def surface_bounds(face):
    bounds = BRepTools.UVBounds_s(TopoDS.Face(face))
    return tuple(bounds)


def in_face(face, p) -> bool:
    return BRepClass_FaceClassifier(TopoDS.Face(face), gp_Pnt(*p), 1.0e-9).State() == TopAbs_IN


def edge_point(edge):
    """A generic point of an edge."""
    curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
    a, b = curve.FirstParameter(), curve.LastParameter()
    return xyz(curve.Value(a + 0.37 * (b - a)))


def main(argv, kind=Builder) -> int:
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    first, count = int(argv[1]), int(argv[2])
    for seed in range(first, first + count):
        # One process per recipe: OpenCascade sometimes loops or crashes.
        worker = multiprocessing.Process(target=write, args=(seed, kind))
        worker.start()
        worker.join(TIMEOUT)
        if worker.exitcode != 0:
            worker.kill()
            worker.join()
            print(f"seed {seed} skipped: OpenCascade hung or crashed", file=sys.stderr, flush=True)
    return 0


def write(seed, kind) -> None:
    builder = kind(seed)
    lines = builder.run()
    name = f"s{seed}_{builder.placement}_{'mm' if builder.s == 1.0 else 'm'}"
    print("\n".join([f"recipe {name}", *lines, "end"]), flush=True)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
