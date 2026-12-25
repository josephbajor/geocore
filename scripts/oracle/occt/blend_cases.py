#!/usr/bin/env python3
"""Generate the edge-blend differential case file shared by geocore and OpenCascade.

The format is the CSG stack program of `csg_cases.py` (blocks, cylinders,
cones, Booleans) plus a polygon prism and blend stages; see
`crates/kmodel/tests/fixtures/blend/README.md`:

    case <name>
    class <family>
    block | cylinder | cone ...           (as in csg_cases.py)
    prism ox oy oz zx zy zz xx xy xz height x1 y1 ... xn yn
    sphere <frame> radius | torus <frame> major minor
    unite | subtract | intersect
    chamfer <distance> | fillet <radius>  (opens a blend stage)
    chamfer2 <first> <second>             (distances on the reference face and the other)
    chamfer_angle <distance> <radians>    (on and against the reference face)
    on px py pz nx ny nz                  (the reference: the plane face through p facing n)
    line ax ay az bx by bz                (straight edges on segment a-b)
    circle cx cy cz nx ny nz r            (every edge on this circle)
    arc cx cy cz nx ny nz r mx my mz      (the edge on the circle through m)
    end

All selector coordinates are world coordinates. The program is generated in a
local frame and placed either in the world frame or in a tilted general
position frame. Output is deterministic (fixed seeds, `repr` floats).

Usage: blend_cases.py OUTPUT
"""

from __future__ import annotations

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from csg_cases import Lcg, fmt  # noqa: E402


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


class Fr:
    """A placement: origin and orthonormal axes (z, x hint as in the grammar)."""

    def __init__(self, origin, z, x):
        self.o = tuple(float(c) for c in origin)
        self.z = _unit(z)
        d = sum(a * b for a, b in zip(x, self.z))
        self.x = _unit(tuple(a - d * b for a, b in zip(x, self.z)))
        self.y = _cross(self.z, self.x)

    def p(self, local):
        return tuple(self.o[i] + local[0] * self.x[i] + local[1] * self.y[i] + local[2] * self.z[i] for i in range(3))

    def v(self, local):
        return tuple(local[0] * self.x[i] + local[1] * self.y[i] + local[2] * self.z[i] for i in range(3))


WORLD = Fr((0, 0, 0), (0, 0, 1), (1, 0, 0))
TILTED = Fr((0.3, -1.2, 2.5), (0.36, 0.48, 0.8), (0.8, -0.6, 0.0))
FRAMES = [("", WORLD), ("_tilted", TILTED)]

Z, X, Y = (0, 0, 1), (1, 0, 0), (0, 1, 0)


def nums(*values) -> str:
    return " ".join(fmt(v) for v in values)


# Primitives, given in the local frame `fr`.
def block(fr, centre, extents, z=Z, x=X):
    return "block " + nums(*fr.p(centre), *fr.v(z), *fr.v(x), *extents)


def cylinder(fr, base, radius, height, z=Z, x=X):
    return "cylinder " + nums(*fr.p(base), *fr.v(z), *fr.v(x), radius, height)


def cone(fr, base, base_radius, top_radius, height):
    return "cone " + nums(*fr.p(base), *fr.v(Z), *fr.v(X), base_radius, top_radius, height)


def sphere(fr, centre, radius):
    return "sphere " + nums(*fr.p(centre), *fr.v(Z), *fr.v(X), radius)


def torus(fr, centre, major, minor):
    return "torus " + nums(*fr.p(centre), *fr.v(Z), *fr.v(X), major, minor)


def prism(fr, points, height, base=(0, 0, 0)):
    flat = [c for p in points for c in p]
    return "prism " + nums(*fr.p(base), *fr.v(Z), *fr.v(X), height, *flat)


# Selectors, given in the local frame `fr`.
def line(fr, a, b):
    return "line " + nums(*fr.p(a), *fr.p(b))


def circle(fr, centre, radius, axis=Z):
    return "circle " + nums(*fr.p(centre), *fr.v(axis), radius)


def arc(fr, centre, radius, mid, axis=Z):
    return "arc " + nums(*fr.p(centre), *fr.v(axis), radius, *fr.p(mid))


def on(fr, p, n):
    return "on " + nums(*fr.p(p), *fr.v(n))


def stage(kind, size, selectors):
    sizes = size if isinstance(size, tuple) else (size,)
    return [f"{kind} {nums(*sizes)}", *selectors]


def r6(value: float) -> float:
    """Round sizes so the case file stays readable."""
    return float(f"{value:.6g}")


KINDS = ["chamfer", "fillet"]


class Cases:
    def __init__(self):
        self.entries: list[list[str]] = []

    def add(self, name, family, program, *stages):
        lines = [f"case {name}", f"class {family}", *program]
        for s in stages:
            lines += s
        lines.append("end")
        self.entries.append(lines)


# Blocks ------------------------------------------------------------------

def block_edges(ext):
    """The twelve edges of a centred block: (axis, signs of the other two, a, b)."""
    h = [e / 2 for e in ext]
    out = []
    for axis in range(3):
        others = [i for i in range(3) if i != axis]
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                a, b = [0.0] * 3, [0.0] * 3
                a[axis], b[axis] = -h[axis], h[axis]
                for o, s in zip(others, (s1, s2)):
                    a[o] = b[o] = s * h[o]
                out.append((axis, {others[0]: s1, others[1]: s2}, tuple(a), tuple(b)))
    return out


def edge_width(ext, edge):
    axis, signs, _, _ = edge
    return min(ext[o] for o in signs)


def edges_at_corner(ext, corner):
    """Edges of a block meeting at the corner with signs `corner`."""
    return [e for e in block_edges(ext) if all(corner[o] == s for o, s in e[1].items())]


def block_families(c: Cases):
    rng = Lcg(0xB1E0D001)
    fractions = [0.04, 0.2, 0.45, 0.7, 0.95]
    for index in range(40):
        tag, fr = FRAMES[index % 2]
        ext = tuple(r6(1.5 + 3.5 * rng.unit()) for _ in range(3))
        edge = rng.pick(block_edges(ext))
        kind = KINDS[(index // 2) % 2]
        size = r6(fractions[index % 5] * edge_width(ext, edge))
        c.add(f"block_one_{index:02d}{tag}", "block_one", [block(fr, (0, 0, 0), ext)],
              stage(kind, size, [line(fr, edge[2], edge[3])]))
    # Too large for a neighbouring face: OpenCascade's verdict is recorded.
    for index, factor in enumerate([1.05, 1.5]):
        for kind in KINDS:
            ext = (4.0, 3.0, 2.0)
            edge = block_edges(ext)[3]
            c.add(f"block_too_large_{index}_{kind}", "block_too_large", [block(WORLD, (0, 0, 0), ext)],
                  stage(kind, r6(factor * edge_width(ext, edge)), [line(WORLD, edge[2], edge[3])]))

    # Several disjoint edges: no two share a vertex.
    rng = Lcg(0xB1E0D002)
    for index in range(20):
        tag, fr = FRAMES[index % 2]
        ext = tuple(r6(2.0 + 3.0 * rng.unit()) for _ in range(3))
        edges = block_edges(ext)
        chosen = []
        order = list(range(12))
        for k in range(11, 0, -1):
            j = rng.below(k + 1)
            order[k], order[j] = order[j], order[k]
        want = 2 + rng.below(3)
        for i in order:
            e = edges[i]
            if all(not ({e[2], e[3]} & {f[2], f[3]}) for f in chosen):
                chosen.append(e)
            if len(chosen) == want:
                break
        # Two chosen edges may bound the same face from opposite sides.
        size = r6((0.05 + 0.4 * rng.unit()) * min(ext) * 0.98)
        kind = KINDS[(index // 2) % 2]
        c.add(f"block_disjoint_{index:02d}{tag}", "block_disjoint", [block(fr, (0, 0, 0), ext)],
              stage(kind, size, [line(fr, e[2], e[3]) for e in chosen]))

    # Edges meeting at a vertex: two of the three, then all three.
    rng = Lcg(0xB1E0D003)
    for count in (2, 3):
        for index in range(12):
            tag, fr = FRAMES[index % 2]
            ext = tuple(r6(2.0 + 3.0 * rng.unit()) for _ in range(3))
            corner = {0: rng.pick([-1, 1]), 1: rng.pick([-1, 1]), 2: rng.pick([-1, 1])}
            edges = edges_at_corner(ext, corner)
            skip = rng.below(3)
            if count == 2:
                edges = [e for i, e in enumerate(edges) if i != skip]
            size = r6((0.05 + 0.4 * rng.unit()) * min(ext))
            kind = KINDS[(index // 2) % 2]
            c.add(f"block_vertex{count}_{index:02d}{tag}", f"block_vertex{count}", [block(fr, (0, 0, 0), ext)],
                  stage(kind, size, [line(fr, e[2], e[3]) for e in edges]))

    # Loops: the four top edges, the four upright edges, all twelve.
    for index, (ext, frac) in enumerate([((4.0, 3.0, 2.0), 0.1), ((3.0, 3.0, 3.0), 0.3), ((5.0, 2.5, 1.5), 0.45)]):
        for tag, fr in FRAMES:
            for kind in KINDS:
                top = [e for e in block_edges(ext) if e[1].get(2) == 1]
                upright = [e for e in block_edges(ext) if e[0] == 2]
                size = r6(frac * min(ext))
                c.add(f"block_top_loop_{index}_{kind}{tag}", "block_top_loop", [block(fr, (0, 0, 0), ext)],
                      stage(kind, size, [line(fr, e[2], e[3]) for e in top]))
                c.add(f"block_uprights_{index}_{kind}{tag}", "block_disjoint", [block(fr, (0, 0, 0), ext)],
                      stage(kind, size, [line(fr, e[2], e[3]) for e in upright]))
                c.add(f"block_all_{index}_{kind}{tag}", "block_all", [block(fr, (0, 0, 0), ext)],
                      stage(kind, size, [line(fr, e[2], e[3]) for e in block_edges(ext)]))


# Prisms ------------------------------------------------------------------

def interior_angles(points):
    n = len(points)
    out = []
    for i in range(n):
        p, q, r = points[i - 1], points[i], points[(i + 1) % n]
        a = (p[0] - q[0], p[1] - q[1])
        b = (r[0] - q[0], r[1] - q[1])
        cross = b[0] * a[1] - b[1] * a[0]
        angle = math.atan2(cross, a[0] * b[0] + a[1] * b[1])
        if angle < 0:
            angle += 2 * math.pi
        out.append(angle)
    return out


def side(points, i):
    n = len(points)
    p, q = points[i], points[(i + 1) % n]
    return math.hypot(q[0] - p[0], q[1] - p[1])


def wedge(angle):
    """Angle between the two faces measured through the blend's side."""
    return angle if angle < math.pi else 2 * math.pi - angle


def size_for(kind, reach, angle):
    """Blend size whose tangent points lie `reach` from the edge."""
    if kind == "chamfer":
        return reach
    return reach * math.tan(wedge(angle) / 2)


def regular(n, radius, phase=0.0):
    return [(radius * math.cos(phase + 2 * math.pi * k / n), radius * math.sin(phase + 2 * math.pi * k / n)) for k in range(n)]


CONVEX_PROFILES = {
    "triangle_right": [(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)],
    "triangle_acute": [(0.0, 0.0), (4.0, 0.0), (1.5, 3.2)],
    "triangle_obtuse": [(0.0, 0.0), (5.0, 0.0), (3.8, 1.6)],
    "trapezoid": [(0.0, 0.0), (5.0, 0.0), (3.8, 2.4), (1.0, 2.4)],
    "parallelogram": [(0.0, 0.0), (4.0, 0.0), (5.2, 2.5), (1.2, 2.5)],
    "pentagon": [(round(x, 6), round(y, 6)) for x, y in regular(5, 2.2, 0.3)],
    "hexagon": [(round(x, 6), round(y, 6)) for x, y in regular(6, 2.0, 0.1)],
    "kite": [(0.0, -2.0), (1.6, 0.0), (0.0, 3.0), (-1.6, 0.0)],
}

CONCAVE_PROFILES = {
    "l": [(0.0, 0.0), (4.0, 0.0), (4.0, 1.2), (1.2, 1.2), (1.2, 3.0), (0.0, 3.0)],
    "t": [(0.0, 0.0), (1.2, 0.0), (1.2, 2.0), (3.0, 2.0), (3.0, 3.2), (-1.8, 3.2), (-1.8, 2.0), (0.0, 2.0)],
    "chevron": [(0.0, 0.0), (2.0, 1.2), (4.0, 0.0), (4.0, 2.4), (2.0, 3.6), (0.0, 2.4)],
    "notch": [(0.0, 0.0), (5.0, 0.0), (5.0, 3.0), (3.2, 3.0), (2.5, 1.6), (1.8, 3.0), (0.0, 3.0)],
}


def prism_families(c: Cases):
    height = 2.0
    rng = Lcg(0xB1E0D004)
    # Upright edges of convex prisms: profile angles other than 90 degrees.
    index = 0
    for name, points in CONVEX_PROFILES.items():
        angles = interior_angles(points)
        for k in range(4):
            tag, fr = FRAMES[k % 2]
            i = rng.below(len(points))
            kind = KINDS[k % 2] if k < 2 else KINDS[(k + 1) % 2]
            limit = min(side(points, i - 1), side(points, i))
            reach = (0.05 + 0.4 * rng.unit()) * limit
            size = r6(size_for(kind, reach, angles[i]))
            p = points[i]
            c.add(f"prism_upright_{name}_{k}{tag}", "prism_upright", [prism(fr, points, height)],
                  stage(kind, size, [line(fr, (p[0], p[1], 0.0), (p[0], p[1], height))]))
            index += 1
    # Top edges: the end faces (neighbouring sides) are oblique to the edge.
    rng = Lcg(0xB1E0D005)
    for name, points in CONVEX_PROFILES.items():
        n = len(points)
        for k in range(4):
            tag, fr = FRAMES[k % 2]
            i = rng.below(n)
            kind = KINDS[k % 2] if k < 2 else KINDS[(k + 1) % 2]
            p, q = points[i], points[(i + 1) % n]
            limit = min(height, 0.4 * side(points, i), 0.4 * min(side(points, j) for j in range(n)))
            size = r6((0.05 + 0.45 * rng.unit()) * limit)
            top = k % 3 != 2
            z = height if top else 0.0
            c.add(f"prism_oblique_{name}_{k}{tag}", "prism_oblique", [prism(fr, points, height)],
                  stage(kind, size, [line(fr, (p[0], p[1], z), (q[0], q[1], z))]))
    # Concave edges, alone and with convex neighbours.
    rng = Lcg(0xB1E0D006)
    for name, points in CONCAVE_PROFILES.items():
        angles = interior_angles(points)
        reflex = [i for i, a in enumerate(angles) if a > math.pi]
        for k in range(6):
            tag, fr = FRAMES[k % 2]
            kind = KINDS[(k // 2) % 2] if k < 4 else KINDS[k % 2]
            i = reflex[k % len(reflex)]
            limit = min(side(points, i - 1), side(points, i))
            reach = (0.05 + 0.35 * rng.unit()) * limit
            p = points[i]
            selectors = [line(fr, (p[0], p[1], 0.0), (p[0], p[1], height))]
            family = "prism_concave"
            if k >= 4:
                # Every reflex upright edge at once.
                family = "prism_concave_many"
                reach = min(reach, 0.3 * min(side(points, j) for j in range(len(points))))
                selectors = [line(fr, (points[j][0], points[j][1], 0.0), (points[j][0], points[j][1], height)) for j in reflex]
            size = r6(size_for(kind, reach, angles[i]))
            c.add(f"prism_concave_{name}_{k}{tag}", family, [prism(fr, points, height)], stage(kind, size, selectors))
        # Convex top edges of a non-convex prism (one of them ends on a
        # concave upright edge).
        for tag, fr in FRAMES:
            for kind in KINDS:
                i = reflex[0]
                n = len(points)
                p, q = points[i], points[(i + 1) % n]
                size = r6(0.15 * min(side(points, j) for j in range(n)))
                c.add(f"prism_top_at_concave_{name}_{kind}{tag}", "prism_top_at_concave", [prism(fr, points, height)],
                      stage(kind, size, [line(fr, (p[0], p[1], height), (q[0], q[1], height))]))


# Faces of revolution -----------------------------------------------------

def rim_families(c: Cases):
    rng = Lcg(0xB1E0D007)
    fractions = [0.05, 0.25, 0.5, 0.85]
    for k in range(16):
        tag, fr = FRAMES[k % 2]
        radius, height = r6(1.0 + 1.5 * rng.unit()), r6(1.0 + 2.0 * rng.unit())
        kind = KINDS[(k // 2) % 2]
        which = ["top", "bottom", "both"][k % 3]
        size = r6(fractions[k % 4] * min(radius, height) * (0.5 if which == "both" else 1.0))
        rims = {"top": [circle(fr, (0, 0, height), radius)], "bottom": [circle(fr, (0, 0, 0), radius)]}
        sel = rims["top"] + rims["bottom"] if which == "both" else rims[which]
        c.add(f"cylinder_rim_{which}_{k:02d}{tag}", "cylinder_rim", [cylinder(fr, (0, 0, 0), radius, height)], stage(kind, size, sel))

    # Frusta, narrowing and widening.
    rng = Lcg(0xB1E0D008)
    for k in range(16):
        tag, fr = FRAMES[k % 2]
        base, top = r6(1.0 + 1.5 * rng.unit()), r6(0.6 + 1.5 * rng.unit())
        height = r6(1.0 + 1.5 * rng.unit())
        kind = KINDS[(k // 2) % 2]
        which = ["top", "base"][k % 2 if k < 8 else (k // 8 + k) % 2]
        slant = math.hypot(height, base - top)
        rim_radius = top if which == "top" else base
        # Wedge at the rim between the disc and the conical face, in the
        # meridian plane (distance from the axis, height).
        along_cone = (base - top, -height) if which == "top" else (top - base, height)
        disc_angle = math.atan2(abs(along_cone[1]), -along_cone[0])
        limit = min(rim_radius, slant) * fractions[k % 4]
        size = r6(size_for(kind, limit, disc_angle))
        z = height if which == "top" else 0.0
        c.add(f"cone_rim_{which}_{k:02d}{tag}", "cone_rim", [cone(fr, (0, 0, 0), base, top, height)],
              stage(kind, size, [circle(fr, (0, 0, z), rim_radius)]))

    plate = (6.0, 5.0, 1.5)
    # Drilled plates: rims of a through hole.
    rng = Lcg(0xB1E0D009)
    for k in range(12):
        tag, fr = FRAMES[k % 2]
        radius = r6(0.6 + 1.2 * rng.unit())
        kind = KINDS[(k // 2) % 2]
        which = ["top", "bottom", "both"][k % 3]
        limit = min(plate[1] / 2 - radius, plate[2] * (0.45 if which == "both" else 0.9))
        size = r6(fractions[k % 4] * limit)
        top, bottom = circle(fr, (0, 0, plate[2] / 2), radius), circle(fr, (0, 0, -plate[2] / 2), radius)
        sel = {"top": [top], "bottom": [bottom], "both": [top, bottom]}[which]
        c.add(f"hole_rim_{which}_{k:02d}{tag}", "hole_rim",
              [block(fr, (0, 0, 0), plate), cylinder(fr, (0, 0, -2.0), radius, 4.0), "subtract"], stage(kind, size, sel))

    # Bosses on plates: the boss's top rim (convex) and its foot (concave).
    rng = Lcg(0xB1E0D00A)
    for k in range(12):
        tag, fr = FRAMES[k % 2]
        radius, boss = r6(0.6 + 1.2 * rng.unit()), r6(0.8 + 1.2 * rng.unit())
        kind = KINDS[(k // 2) % 2]
        which = ["top", "foot", "both"][k % 3]
        limit = min(radius, boss * 0.45, plate[1] / 2 - radius)
        size = r6(fractions[k % 4] * limit)
        top = circle(fr, (0, 0, plate[2] / 2 + boss), radius)
        foot = circle(fr, (0, 0, plate[2] / 2), radius)
        sel = {"top": [top], "foot": [foot], "both": [top, foot]}[which]
        c.add(f"boss_{which}_{k:02d}{tag}", "boss_rim",
              [block(fr, (0, 0, 0), plate), cylinder(fr, (0, 0, plate[2] / 2 - 0.5), radius, boss + 0.5), "unite"],
              stage(kind, size, sel))

    # Stepped shafts: the step's outer rim, its foot, and the end rims.
    rng = Lcg(0xB1E0D00B)
    for k in range(16):
        tag, fr = FRAMES[k % 2]
        big, small = r6(1.6 + 0.8 * rng.unit()), r6(0.6 + 0.6 * rng.unit())
        low, high = r6(1.0 + rng.unit()), r6(1.0 + rng.unit())
        kind = KINDS[(k // 2) % 2]
        which = ["step", "foot", "end", "all"][(k // 4) % 4]
        limit = min(big - small, small, low, high) * (0.4 if which == "all" else 0.8)
        size = r6(fractions[(k + 1) % 4] * limit)
        sel = {
            "step": [circle(fr, (0, 0, low), big)],
            "foot": [circle(fr, (0, 0, low), small)],
            "end": [circle(fr, (0, 0, low + high), small)],
        }
        sel["all"] = sel["step"] + sel["foot"] + sel["end"] + [circle(fr, (0, 0, 0), big)]
        c.add(f"stepped_shaft_{which}_{k:02d}{tag}", "shaft_rim",
              [cylinder(fr, (0, 0, 0), big, low), cylinder(fr, (0, 0, low - 0.5), small, high + 0.5), "unite"],
              stage(kind, size, sel[which]))

    # Tubes and counterbores.
    for k, (kind, (tag, fr)) in enumerate((kind, frame) for kind in KINDS * 2 for frame in FRAMES):
        outer, inner, height = 2.0, 1.1, 2.5
        size = r6([0.2, 0.35][k // 4])
        sel = [circle(fr, (0, 0, height), outer), circle(fr, (0, 0, height), inner)]
        c.add(f"tube_rims_{k}{tag}", "tube_rim",
              [cylinder(fr, (0, 0, 0), outer, height), cylinder(fr, (0, 0, -1.0), inner, height + 2.0), "subtract"],
              stage(kind, size, sel))
    for k, (kind, (tag, fr)) in enumerate((kind, frame) for kind in KINDS * 2 for frame in FRAMES):
        base = [block(fr, (0, 0, 0), (6.0, 6.0, 2.0)), cylinder(fr, (0, 0, -2.0), 0.6, 4.0), "subtract",
                cylinder(fr, (0, 0, 0.2), 1.4, 2.0), "subtract"]
        sel = [circle(fr, (0, 0, 1.0), 1.4), circle(fr, (0, 0, 0.2), 1.4), circle(fr, (0, 0, 0.2), 0.6)]
        chosen = sel if k < 4 else [sel[(k // 2) % 2], sel[2]]
        c.add(f"counterbore_{k}{tag}", "counterbore_rim", base, stage(kind, r6([0.1, 0.25][k // 4]), chosen))


def arc_families(c: Cases):
    # Half and quarter cylinders: arcs ending on planes through the axis.
    rng = Lcg(0xB1E0D00C)
    for k in range(8):
        tag, fr = FRAMES[k % 2]
        radius, height = r6(1.2 + rng.unit()), r6(1.5 + rng.unit())
        kind = KINDS[(k // 2) % 2]
        size = r6((0.1 + 0.3 * rng.unit()) * min(radius, height))
        if k < 4:
            cut = block(fr, (0, radius, height / 2), (3 * radius, 2 * radius, 2 * height))
            mid = (0.0, radius, height)
        else:
            cut = block(fr, (radius, radius, height / 2), (2 * radius, 2 * radius, 2 * height))
            s = radius / math.sqrt(2)
            mid = (s, s, height)
        name = "half" if k < 4 else "quarter"
        sel = [arc(fr, (0, 0, height), radius, mid)]
        c.add(f"arc_{name}_cylinder_{k}{tag}", "arc", [cylinder(fr, (0, 0, 0), radius, height), cut, "intersect"],
              stage(kind, size, sel))
    # A flat on a shaft: the arc ends on a plane that misses the axis, the
    # flat's edges run beside the cylinder.
    for k, kind in enumerate(KINDS):
        fr = WORLD
        base = [cylinder(fr, (0, 0, 0), 2.0, 3.0), block(fr, (2.5, 0, 1.5), (2.0, 6.0, 6.0)), "subtract"]
        mid = (-2.0, 0.0, 3.0)
        c.add(f"shaft_flat_arc_{kind}", "arc_off_axis", base, stage(kind, 0.2, [arc(fr, (0, 0, 3.0), 2.0, mid)]))
        y = math.sqrt(4.0 - 1.5 * 1.5)
        c.add(f"shaft_flat_top_line_{kind}", "line_beside_cylinder", base,
              stage(kind, 0.2, [line(fr, (1.5, -y, 3.0), (1.5, y, 3.0))]))
        c.add(f"shaft_flat_upright_{kind}", "line_beside_cylinder", base,
              stage(kind, 0.2, [line(fr, (1.5, y, 0.0), (1.5, y, 3.0))]))


# Chains and staged blends ------------------------------------------------

def rounded_top_loop(fr, ext, r):
    hx, hy, hz = (e / 2 for e in ext)
    sel = [
        line(fr, (-hx + r, -hy, hz), (hx - r, -hy, hz)),
        line(fr, (-hx + r, hy, hz), (hx - r, hy, hz)),
        line(fr, (-hx, -hy + r, hz), (-hx, hy - r, hz)),
        line(fr, (hx, -hy + r, hz), (hx, hy - r, hz)),
    ]
    for sx in (-1, 1):
        for sy in (-1, 1):
            centre = (sx * (hx - r), sy * (hy - r), hz)
            s = r / math.sqrt(2)
            sel.append(arc(fr, centre, r, (centre[0] + sx * s, centre[1] + sy * s, hz)))
    return sel


def chain_families(c: Cases):
    ext = (4.0, 3.0, 2.0)
    hx, hy, hz = (e / 2 for e in ext)
    uprights = [e for e in block_edges(ext) if e[0] == 2]
    for tag, fr in FRAMES:
        for r1, r2 in [(0.6, 0.2), (0.8, 0.5), (0.4, 0.4)]:
            for kind in KINDS:
                c.add(f"rounded_top_loop_{kind}_{fmt(r1)}_{fmt(r2)}{tag}".replace(".", "p"), "chain_smooth",
                      [block(fr, (0, 0, 0), ext)],
                      stage("fillet", r1, [line(fr, e[2], e[3]) for e in uprights]),
                      stage(kind, r2, rounded_top_loop(fr, ext, r1)))
        # One straight edge of the smooth chain alone (OpenCascade blends
        # the whole tangent chain).
        for kind in KINDS:
            c.add(f"rounded_one_edge_{kind}{tag}", "chain_partial", [block(fr, (0, 0, 0), ext)],
                  stage("fillet", 0.6, [line(fr, e[2], e[3]) for e in uprights]),
                  stage(kind, 0.2, rounded_top_loop(fr, ext, 0.6)[:1]))
        # Chamfered uprights, then the octagonal top loop: a chain whose
        # joints are corners of 135 degrees.
        for d1, d2 in [(0.5, 0.2), (0.8, 0.3)]:
            for kind in KINDS:
                sel = []
                w = d1
                pts = [(-hx + w, -hy), (hx - w, -hy), (hx, -hy + w), (hx, hy - w), (hx - w, hy), (-hx + w, hy), (-hx, hy - w), (-hx, -hy + w)]
                for i in range(8):
                    a, b = pts[i], pts[(i + 1) % 8]
                    sel.append(line(fr, (a[0], a[1], hz), (b[0], b[1], hz)))
                c.add(f"chamfered_top_loop_{kind}_{fmt(d1)}{tag}".replace(".", "p"), "chain_corners",
                      [block(fr, (0, 0, 0), ext)],
                      stage("chamfer", d1, [line(fr, e[2], e[3]) for e in uprights]),
                      stage(kind, d2, sel))
        # Edges of an earlier chamfer (135 degrees).
        for kind in KINDS:
            d = 0.5
            flanks = [line(fr, (hx - d, hy, -hz), (hx - d, hy, hz)), line(fr, (hx, hy - d, -hz), (hx, hy - d, hz))]
            c.add(f"chamfer_flanks_{kind}{tag}", "staged_flanks", [block(fr, (0, 0, 0), ext)],
                  stage("chamfer", d, [line(fr, (hx, hy, -hz), (hx, hy, hz))]),
                  stage(kind, 0.1, flanks))
        # A drilled plate: its four top edges and the hole's rim together.
        for kind in KINDS:
            plate = (6.0, 5.0, 1.5)
            top = [e for e in block_edges(plate) if e[1].get(2) == 1]
            c.add(f"plate_top_and_hole_{kind}{tag}", "mixed",
                  [block(fr, (0, 0, 0), plate), cylinder(fr, (0, 0, -2.0), 1.0, 4.0), "subtract"],
                  stage(kind, 0.3, [line(fr, e[2], e[3]) for e in top] + [circle(fr, (0, 0, 0.75), 1.0)]))
        # The L prism's concave upright edge with the convex top edges that
        # meet it.
        points = CONCAVE_PROFILES["l"]
        for kind in KINDS:
            sel = [line(fr, (1.2, 1.2, 0.0), (1.2, 1.2, 2.0)), line(fr, (4.0, 1.2, 2.0), (1.2, 1.2, 2.0)), line(fr, (1.2, 1.2, 2.0), (1.2, 3.0, 2.0))]
            c.add(f"l_concave_and_top_{kind}{tag}", "mixed_convex_concave", [prism(fr, points, 2.0)], stage(kind, 0.25, sel))


# Reflex corners, curved neighbours and unequal chamfers -------------------

def loop_edges(fr, points, z, chosen=None):
    n = len(points)
    return [line(fr, (*points[i], z), (*points[(i + 1) % n], z)) for i in (chosen or range(n))]


def rectangle(hx, hy):
    return [(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)]


def reflex_families(c: Cases):
    # Blends that meet where the solid (or the space around it) turns by
    # more than half a turn, so that both run on past the vertex.
    points, height = CONCAVE_PROFILES["l"], 2.0
    foot = rectangle(1.5, 1.0)
    for tag, fr in FRAMES:
        base = [prism(fr, points, height)]
        plate = [block(fr, (0, 0, 0), (6, 5, 1)), block(fr, (0, 0, 1), (3, 2, 1)), "unite"]
        pocket = [block(fr, (0, 0, 0), (6, 5, 2)), block(fr, (0, 0, 1), (3, 2, 2)), "subtract"]
        for kind in KINDS:
            c.add(f"reflex_pair_{kind}{tag}", "reflex", base, stage(kind, 0.25, loop_edges(fr, points, height, [2, 3])))
            c.add(f"reflex_top_loop_{kind}{tag}", "reflex", base, stage(kind, 0.25, loop_edges(fr, points, height)))
            c.add(f"boss_foot_loop_{kind}{tag}", "reflex", plate, stage(kind, 0.2, loop_edges(fr, foot, 0.5)))
            c.add(f"pocket_floor_{kind}{tag}", "reflex", pocket, stage(kind, 0.2, loop_edges(fr, foot, 0.0)))
            c.add(f"pocket_rim_{kind}{tag}", "reflex", pocket, stage(kind, 0.2, loop_edges(fr, foot, 1.0)))
        up = [line(fr, (*p, 0.5), (*p, 1.5)) for p in foot]
        if fr is WORLD:  # slow; the kernel's closed form covers the tilted frame
            c.add("boss_foot_and_uprights_fillet", "mixed_convex_concave", plate,
                  stage("fillet", 0.2, loop_edges(fr, foot, 0.5) + up))
        down = [line(fr, (*p, 0.0), (*p, 1.0)) for p in foot]
        c.add(f"pocket_floor_and_uprights_fillet{tag}", "mixed_convex_concave", pocket,
              stage("fillet", 0.2, loop_edges(fr, foot, 0.0) + down))


def ruling_families(c: Cases):
    # Straight edges beside cylinders, and curved faces at an edge's end.
    y = math.sqrt(4.0 - 1.5 * 1.5)
    slot_x, slot_y = math.sqrt(4.0 - 0.25), 0.5
    waist = math.sqrt(1.5**2 - 1.0)
    pair = lambda fr, x, y: [line(fr, (x, s * y, 0.0), (x, s * y, 3.0)) for s in (-1, 1)]
    for tag, fr in FRAMES:
        shaft = cylinder(fr, (0, 0, 0), 2.0, 3.0)
        flat = [shaft, block(fr, (2.5, 0, 1.5), (2.0, 6.0, 6.0)), "subtract"]
        keyway = [shaft, block(fr, (2.0, 0, 1.5), (1.6, 1.0, 6.0)), "subtract"]
        rib = [shaft, block(fr, (2.0, 0, 1.5), (1.6, 1.0, 3.0)), "unite"]
        twins = [cylinder(fr, (-1, 0, 0), 1.5, 3.0), cylinder(fr, (1, 0, 0), 1.5, 3.0)]
        scallop = [block(fr, (0, 0, 0), (6, 4, 2)), cylinder(fr, (3.0, 2.0, -2), 1.0, 4.0), "subtract"]
        for kind in KINDS:
            c.add(f"flat_uprights_{kind}{tag}", "line_beside_cylinder", flat, stage(kind, 0.2, pair(fr, 1.5, y)))
            c.add(f"flat_top_loop_{kind}{tag}", "arc_off_axis", flat, stage(kind, 0.2, [
                line(fr, (1.5, -y, 3.0), (1.5, y, 3.0)), arc(fr, (0, 0, 3.0), 2.0, (-2.0, 0, 3.0))]))
            c.add(f"keyway_mouth_{kind}{tag}", "line_beside_cylinder", keyway, stage(kind, 0.15, pair(fr, slot_x, slot_y)))
            c.add(f"keyway_floor_{kind}{tag}", "line_beside_cylinder", keyway, stage(kind, 0.15, pair(fr, 1.2, slot_y)))
            c.add(f"rib_root_{kind}{tag}", "line_beside_cylinder", rib, stage(kind, 0.15, pair(fr, slot_x, slot_y)))
            c.add(f"twin_waist_{kind}{tag}", "line_beside_cylinder", [*twins, "unite"], stage(kind, 0.2, pair(fr, 0.0, waist)))
            c.add(f"lens_edges_{kind}{tag}", "line_beside_cylinder", [*twins, "intersect"], stage(kind, 0.2, pair(fr, 0.0, waist)))
            c.add(f"edge_on_scallop_{kind}{tag}", "curved_end", scallop, stage(kind, 0.2, [line(fr, (-3, 2, 1), (2, 2, 1))]))
            c.add(f"scallop_uprights_{kind}{tag}", "line_beside_cylinder", scallop, stage(kind, 0.2, [
                line(fr, (2, 2, -1), (2, 2, 1)), line(fr, (3, 1, -1), (3, 1, 1))]))
            s = math.sqrt(0.5)
            c.add(f"scallop_rim_{kind}{tag}", "arc", scallop, stage(kind, 0.2, [arc(fr, (3, 2, 1), 1.0, (3 - s, 2 - s, 1))]))
        post = [block(fr, (0, 0, 0), (1.4, 1.4, 6)), sphere(fr, (0, 0, 0), 2.0), "intersect"]
        c.add(f"post_under_sphere_chamfer{tag}", "curved_end", post, stage("chamfer", 0.2, [line(fr, (0.7, 0.7, -3), (0.7, 0.7, 3))]))


def round_families(c: Cases):
    # Circular edges beside spheres and tori.
    root = math.sqrt
    for tag, fr in FRAMES:
        plate = block(fr, (0, 0, 0), (5, 5, 2))
        ball = sphere(fr, (0, 0, 0), 1.5)
        ring = torus(fr, (0, 0, 0), 2.0, 0.6)
        meet = (1.5**2 - 1.2**2 + 1.5**2) / 3.0
        dimple = circle(fr, (0, 0, 1.0), root(1.2**2 - 0.16))
        bases = {
            "dome_rim": (0.2, [ball, block(fr, (0, 0, -1.5), (4, 4, 2.0)), "subtract"], [circle(fr, (0, 0, -0.5), root(2.0))]),
            "dimple_rim": (0.2, [plate, sphere(fr, (0, 0, 1.4), 1.2), "subtract"], [dimple]),
            "dome_foot": (0.2, [plate, sphere(fr, (0, 0, 1.4), 1.2), "unite"], [dimple]),
            "ball_neck": (0.2, [ball, cylinder(fr, (0, 0, 0), 0.7, 3.0), "unite"], [circle(fr, (0, 0, root(1.5**2 - 0.49)), 0.7)]),
            "two_balls": (0.15, [ball, sphere(fr, (0, 0, 1.5), 1.2), "unite"], [circle(fr, (0, 0, meet), root(1.5**2 - meet**2))]),
            "ring_half": (0.1, [ring, block(fr, (0, 0, -1), (8, 8, 2.0)), "subtract"], [circle(fr, (0, 0, 0), 2.6), circle(fr, (0, 0, 0), 1.4)]),
            "groove_rim": (0.1, [cylinder(fr, (0, 0, -1), 2.0, 2.0), torus(fr, (0, 0, 0), 2.1, 0.4), "subtract"], [circle(fr, (0, 0, root(0.15)), 2.0)]),
        }
        for name, (size, base, rims) in bases.items():
            for kind in KINDS:
                c.add(f"{name}_{kind}{tag}", "round_neighbour", base, stage(kind, size, rims))


def uneven_families(c: Cases):
    # Two distances, and distance and angle.
    ext = (4.0, 3.0, 2.0)
    points = CONCAVE_PROFILES["l"]
    for tag, fr in FRAMES:
        top = on(fr, (0, 0, 1), Z)
        edge = line(fr, (-2, 1.5, 1), (2, 1.5, 1))
        solid, rod = [block(fr, (0, 0, 0), ext)], [cylinder(fr, (0, 0, 0), 1.5, 1.0)]
        rim = circle(fr, (0, 0, 1), 1.5)
        c.add(f"uneven_edge{tag}", "uneven", solid, stage("chamfer2", (0.3, 0.6), [top, edge]))
        c.add(f"angle_edge{tag}", "uneven", solid, stage("chamfer_angle", (0.4, r6(math.pi / 6)), [top, edge]))
        c.add(f"uneven_top_loop{tag}", "uneven", solid, stage("chamfer2", (0.3, 0.6), [top, *loop_edges(fr, rectangle(2.0, 1.5), 1.0)]))
        c.add(f"uneven_rim{tag}", "uneven", rod, stage("chamfer2", (0.3, 0.6), [top, rim]))
        c.add(f"angle_rim{tag}", "uneven", rod, stage("chamfer_angle", (0.3, 1.0), [top, rim]))
        c.add(f"angle_obtuse{tag}", "uneven", [prism(fr, CONVEX_PROFILES["triangle_obtuse"], 2.0)],
              stage("chamfer_angle", (0.3, 0.5), [on(fr, (1, 0, 1), (0, -1, 0)), line(fr, (5, 0, 0), (5, 0, 2))]))
        c.add(f"uneven_reflex_loop{tag}", "uneven", [prism(fr, points, 1.0)],
              stage("chamfer2", (0.2, 0.35), [top, *loop_edges(fr, points, 1.0)]))


# Found by chained modeling steps -------------------------------------------

def campaign_families(c: Cases):
    # Pockets, slots and shoulders in millimetres: blends that meet the ends
    # of a neighbour, or that are cut by a face crossing a ring twice.
    third = 1.0 / 3.0
    oblique_z, oblique_x = (2 * third, 2 * third, third), (2 * third, -third, -2 * third)
    for tag, fr in FRAMES:
        plate = block(fr, (0, 0, 0), (40, 40, 20))
        pocket = [plate, block(fr, (0, 0, 10), (20, 20, 16)), "subtract"]
        slanted = [plate, block(fr, (148 * third, 136 * third, 80 * third), (300, 300, 100), oblique_z, oblique_x), "subtract",
                   block(fr, (16.5, 13, 10), (3, 3, 60)), "subtract"]
        shoulder = [cylinder(fr, (0, 0, 0), 15.0, 10.0), cylinder(fr, (0, 0, 0), 11.0, 40.0), "unite"]
        bracket = [prism(fr, [(0, 0), (30, 0), (30, 8), (8, 8), (8, 30), (0, 30)], 20.0)]
        drilled = [*bracket, cylinder(Fr(fr.p((12.0, 4.0, 10.0)), fr.v(Y), fr.v(X)), (0, 0, 0), 1.0, 10.0), "subtract"]
        nick = [plate, block(fr, (0, 0, 10), (6, 50, 2)), "subtract"]
        front = [line(fr, (-20, -20, 10), (-3, -20, 10)), line(fr, (3, -20, 10), (20, -20, 10))]
        rod = cylinder(fr, (0, 0, 0), 10.0, 40.0)
        notch = [rod, block(fr, (10, 0, 40), (8, 5, 20)), "subtract"]
        through = [rod, block(fr, (0, 0, 40), (30, 5, 20)), "subtract"]
        sleeve = [cylinder(fr, (0, 0, 0), 20.0, 30.0), cylinder(fr, (0, 0, -5), 10.0, 40.0), "subtract",
                  block(fr, (10, 0, 15), (6, 5, 60)), "subtract"]
        tube = [cylinder(fr, (0, 0, 0), 10.0, 20.0), cylinder(fr, (1, 0, -5), 5.0, 40.0), "subtract"]
        side = Fr(fr.p((0, 0, 0)), fr.v(X), fr.v(Y))

        def vee(half, start):
            # A groove in the shaft's end from x = start on, its walls 60
            # degrees off the axis: they cut a 45 degree chamfer in ellipses.
            slope = math.sqrt(3.0)
            deep, up = half / slope, 3.0
            return [rod, prism(side, [(0, 40 - deep), (half + up * slope, 40 + up), (-half - up * slope, 40 + up)], 30.0, (0, 0, start)), "subtract"]

        far = arc(fr, (0, 0, 40), 10.0, (-10, 0, 40))
        halves = [arc(fr, (0, 0, 40), 10.0, (0, s * 10, 40)) for s in (-1, 1)]
        slant = line(fr, (15, 13, 10), (15, 14.5, 7))
        foot = circle(fr, (0, 0, 10), 11.0)
        inner = line(fr, (8, 8, 0), (8, 8, 20))
        for kind in KINDS:
            c.add(f"pocket_rim_mm_{kind}{tag}", "campaign", pocket, stage(kind, 2.0, loop_edges(fr, rectangle(10.0, 10.0), 10.0)))
            for size in (1.3, 1.4, 2.0):
                c.add(f"slant_end_{str(size).replace('.', 'p')}_{kind}{tag}", "campaign", slanted, stage(kind, size, [slant]))
            for size in (3.0, 5.0, 30.0):
                c.add(f"shoulder_{int(size)}_{kind}{tag}", "campaign", shoulder, stage(kind, size, [foot]))
            for size in (2.0, 8.0):
                c.add(f"bracket_hole_{int(size)}_{kind}{tag}", "campaign", drilled, stage(kind, size, [inner]))
            for size in (0.5, 2.0):
                c.add(f"nicked_edge_{str(size).replace('.', 'p')}_{kind}{tag}", "campaign", nick, stage(kind, size, front))
            c.add(f"slotted_end_blind_{kind}{tag}", "slotted_rim", notch, stage(kind, 1.0, [far]))
            c.add(f"slotted_end_through_{kind}{tag}", "slotted_rim", through, stage(kind, 1.0, halves))
            c.add(f"slotted_bore_{kind}{tag}", "slotted_rim", sleeve, stage(kind, 1.0, [arc(fr, (0, 0, 30), 10.0, (-10, 0, 30))]))
            c.add(f"eccentric_tube_{kind}{tag}", "eccentric", tube, stage(kind, 1.0, [circle(fr, (0, 0, 20), 10.0)]))
        for name, half, start, chosen in [("blind", 2.5, 0.0, [far]), ("narrow", 0.3, 0.0, [far]), ("through", 2.5, -15.0, halves)]:
            c.add(f"vee_end_{name}_chamfer{tag}", "slotted_rim", vee(half, start), stage("chamfer", 0.1 if half < 1 else 0.8, chosen))


# Blends that meet earlier blends, and edges whose end walls stop short ------

def meeting_families(c: Cases):
    hx, hy, hz = 20.0, 15.0, 10.0
    s = math.sqrt(0.5)

    def add(name, *rest):
        c.add(name.replace(".", "p"), *rest)

    for tag, fr in FRAMES:
        solid = [block(fr, (0, 0, 0), (2 * hx, 2 * hy, 2 * hz))]
        upright = line(fr, (hx, hy, -hz), (hx, hy, hz))
        front = line(fr, (-hx, hy, hz), (hx, hy, hz))

        def rim(cut, rounded):
            # The top edges after the corner (hx, hy) was blended.
            sel = [line(fr, (-hx, hy, hz), (hx - cut, hy, hz)), line(fr, (hx, -hy, hz), (hx, hy - cut, hz))]
            if rounded:
                w = cut * (1 - s)
                sel.append(arc(fr, (hx - cut, hy - cut, hz), cut, (hx - w, hy - w, hz)))
            else:
                sel.append(line(fr, (hx - cut, hy, hz), (hx, hy - cut, hz)))
            return sel, [line(fr, (-hx, -hy, hz), (hx, -hy, hz)), line(fr, (-hx, -hy, hz), (-hx, hy, hz))]

        for kind in KINDS:
            # Across one earlier blend: along it on both sides, and around.
            for first, size, second in [("fillet", 5.0, 2.0), ("fillet", 3.0, 1.0), ("chamfer", 4.0, 1.0), ("chamfer", 4.0, 3.0)]:
                along, rest = rim(size, first == "fillet")
                name = f"{first}_{fmt(size)}_{kind}_{fmt(second)}"
                before = stage(first, size, [upright])
                add(f"across_{name}{tag}", "blend_across_blend", solid, before, stage(kind, second, along))
                add(f"around_{name}{tag}", "blend_beside_blend", solid, before, stage(kind, second, along + rest))
            # An edge that ends on an earlier blend.
            for first in KINDS:
                add(f"ends_on_{first}_{kind}{tag}", "blend_across_blend", solid, stage(first, 4.0, [front]),
                      stage(kind, 2.0, [line(fr, (hx, hy, -hz), (hx, hy, hz - 4.0))]))
                add(f"ends_on_equal_{first}_{kind}{tag}", "blend_across_blend", solid, stage(first, 3.0, [front]),
                      stage(kind, 3.0, [line(fr, (hx, hy, -hz), (hx, hy, hz - 3.0))]))
                add(f"beside_{first}_{kind}{tag}", "blend_beside_blend", solid, stage(first, 4.0, [upright]),
                      stage(kind, 2.0, [line(fr, (-hx, -hy, hz), (hx, -hy, hz)), line(fr, (hx, -hy, hz), (hx, hy - 4.0, hz))]))
            # Two blends of one face that leave a narrow strip between them.
            opposite = line(fr, (-hx, hy, -hz), (hx, hy, -hz))
            for size in (9.5, 9.99):
                add(f"narrow_strip_{size}_{kind}{tag}", "blend_beside_blend", solid, stage(kind, 10.0, [front]), stage(kind, size, [opposite]))

        # A boss that ends on a wall; the wall turns away (or stops) under
        # the blend, at `gap` from the boss.
        def boss(profile, at, width=6.0, height=20.0):
            return [prism(fr, profile, 40.0), block(fr, (at + width / 2, 0, 20), (width, 20, height)), "unite"]

        turned = [(0, -40), (40, -40), (40, -20), (20, 0), (0, 0)]
        step = [(0, -40), (40, -40), (40, -4), (20, -4), (20, 0), (0, 0)]
        steep = [(0, -40), (24, -40), (22, -6), (20, 0), (0, 0)]
        for kind in KINDS:
            for name, profile in [("turned", turned), ("step", step), ("steep", steep)]:
                for size in (1.0, 3.0):
                    add(f"wall_{name}_{fmt(size)}_{kind}{tag}", "wall_end", boss(profile, 18.0),
                          stage(kind, size, [line(fr, (18, 0, 10), (18, 10, 10))]))
            # The same wall as a cavity: the blend fills.
            around = [block(fr, (0, 0, 0), (200, 200, 200)), *boss(turned, 18.0), "subtract"]
            for size in (1.0, 3.0):
                add(f"wall_cavity_{fmt(size)}_{kind}{tag}", "wall_end", around, stage(kind, size, [line(fr, (18, 0, 10), (18, 10, 10))]))
            # A boss that hangs over the wall's top.
            top = [prism(fr, [(0, -40), (40, -40), (40, 0), (0, 0)], 40.0), block(fr, (20, 0, 37), (10, 20, 10)), "unite"]
            for size in (1.0, 1.5):
                add(f"overhang_{fmt(size)}_{kind}{tag}", "many_booleans", top, stage(kind, size, [
                    line(fr, (15, -10, 42), (15, 10, 42)), line(fr, (15, 10, 32), (15, 10, 42))]))

        # Bodies of several earlier Booleans.
        body = [block(fr, (0, 0, 0), (60, 40, 20)), block(fr, (-15, 0, 10), (20, 24, 16)), "subtract",
                block(fr, (18, 0, 12), (14, 20, 16)), "unite", cylinder(fr, (18, 0, -20), 4.0, 50.0), "subtract",
                block(fr, (30, -20, 0), (12, 14, 60)), "subtract"]
        floor = [(-25, -12), (-5, -12), (-5, 12), (-25, 12)]
        selections = {
            "pocket": loop_edges(fr, floor, 10.0),
            "boss_top": loop_edges(fr, [(11, -10), (25, -10), (25, 10), (11, 10)], 20.0),
            "bore": [circle(fr, (18, 0, 20), 4.0), circle(fr, (18, 0, -10), 4.0)],
            "outline": [line(fr, (-30, 20, 10), (30, 20, 10)), line(fr, (-30, -20, 10), (-30, 20, 10))],
            "foot_side": [line(fr, (11, -10, 10), (11, 10, 10))],
            "notch": [line(fr, (24, -13, -10), (24, -13, 10))],
        }
        for name, sel in selections.items():
            for kind in KINDS:
                add(f"body_{name}_{kind}{tag}", "many_booleans", body, stage(kind, 1.5, sel))
        for kind in KINDS:
            add(f"body_staged_{kind}{tag}", "many_booleans", body, stage(kind, 1.5, selections["pocket"]),
                  stage(kind, 1.0, selections["bore"]), stage(kind, 2.0, selections["outline"]))


def all_cases() -> list[list[str]]:
    c = Cases()
    block_families(c)
    prism_families(c)
    rim_families(c)
    arc_families(c)
    chain_families(c)
    reflex_families(c)
    ruling_families(c)
    round_families(c)
    uneven_families(c)
    campaign_families(c)
    meeting_families(c)
    return c.entries


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    entries = all_cases()
    names = [entry[0] for entry in entries]
    assert len(names) == len(set(names)), "duplicate case names"
    lines = ["# geocore edge-blend differential cases v1 (generated by scripts/oracle/occt/blend_cases.py)"]
    for entry in entries:
        lines.extend(entry)
    with open(argv[1], "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
