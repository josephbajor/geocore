#!/usr/bin/env python3
"""OpenCascade mass properties of lofts, sweeps along paths and springs.

Builds the solids of `crates/kmodel/src/build/tests_skin_oracle.rs` with
`BRepOffsetAPI_ThruSections`, `BRepOffsetAPI_MakePipeShell` and prints name,
volume, area and centroid, ready to be pinned there.

Faces off planes are integrated here, by Gauss quadrature on every knot span
of OpenCascade's own surface over the face's parameter rectangle, because
`BRepGProp` is loose on spline faces. Planar faces are measured by
`BRepGProp`. The generators differ, so this compares the geometry built.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/sweep_loft_solids.py
"""

import math

from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_ThruSections
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.Geom import Geom_BSplineCurve, Geom_CylindricalSurface
from OCP.Geom2d import Geom2d_Line
from OCP.GeomAbs import GeomAbs_Shape, GeomAbs_SurfaceType
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.collections import Array1_double, Array1_gp_Pnt, Array1_int
from OCP.gp import (
    gp_Ax2,
    gp_Ax3,
    gp_Circ,
    gp_Dir,
    gp_Dir2d,
    gp_Elips,
    gp_Pnt,
    gp_Pnt2d,
    gp_Vec,
)

NODES = [
    (0.1834346424956498, 0.3626837833783620),
    (0.5255324099163290, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
]
NODES = [(s * x, w) for x, w in NODES for s in (-1.0, 1.0)]


# Profiles are lists of segments `(kind, start, end, data)` in a plane given
# by origin, x and y axes.


class Plane:
    def __init__(self, o=(0, 0, 0), x=(1, 0, 0), y=(0, 1, 0)):
        self.o, self.x, self.y = o, x, y

    def at(self, p):
        return gp_Pnt(*(o + p[0] * x + p[1] * y for o, x, y in zip(self.o, self.x, self.y)))

    def axes(self, centre, major):
        a, b = self.x, self.y
        z = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        d = [major[0] * x + major[1] * y for x, y in zip(a, b)]
        return gp_Ax2(self.at(centre), gp_Dir(*z), gp_Dir(*d))


def lifted(z):
    return Plane((0, 0, z))


def wire_of(edges):
    maker = BRepBuilderAPI_MakeWire()
    for edge in edges:
        maker.Add(edge)
    return maker.Wire()


def polygon(points):
    def build(plane):
        pairs = zip(points, points[1:] + points[:1])
        return wire_of(
            BRepBuilderAPI_MakeEdge(plane.at(a), plane.at(b)).Edge() for a, b in pairs
        )

    return build


def square(h):
    return polygon([(h, -h), (h, h), (-h, h), (-h, -h)])


def circle(centre, radius):
    def build(plane):
        edge = BRepBuilderAPI_MakeEdge(gp_Circ(plane.axes(centre, (1, 0)), radius)).Edge()
        return wire_of([edge])

    return build


def ellipse(centre, a, b):
    def build(plane):
        edge = BRepBuilderAPI_MakeEdge(gp_Elips(plane.axes(centre, (1, 0)), a, b)).Edge()
        return wire_of([edge])

    return build


def rounded(x, y, r):
    def build(plane):
        edges = []
        corners = [
            ((x, -y), (r - x, -y), (x - r, -y), (x, r - y)),
            ((x, y), (x, r - y), (x, y - r), (x - r, y)),
            ((-x, y), (x - r, y), (r - x, y), (-x, y - r)),
            ((-x, -y), (-x, y - r), (-x, r - y), (r - x, -y)),
        ]
        for (cx, cy), before, start, end in corners:
            centre = (cx - math.copysign(r, cx), cy - math.copysign(r, cy))
            circ = gp_Circ(plane.axes(centre, (1, 0)), r)
            edges.append(BRepBuilderAPI_MakeEdge(plane.at(before), plane.at(start)).Edge())
            edges.append(
                BRepBuilderAPI_MakeEdge(circ, plane.at(start), plane.at(end)).Edge()
            )
        return wire_of(edges)

    return build


def loft(sections, ruled):
    maker = BRepOffsetAPI_ThruSections(True, ruled, 1e-9)
    maker.CheckCompatibility(False)
    for plane, profile in sections:
        maker.AddWire(profile(plane))
    maker.Build()
    return maker.Shape()


def spline(points, degree, knots):
    distinct = sorted(set(knots))
    poles = Array1_gp_Pnt(1, len(points))
    for i, p in enumerate(points):
        poles.SetValue(i + 1, gp_Pnt(*p))
    values, counts = Array1_double(1, len(distinct)), Array1_int(1, len(distinct))
    for i, k in enumerate(distinct):
        values.SetValue(i + 1, k)
        counts.SetValue(i + 1, knots.count(k))
    weights = Array1_double(1, len(points))
    for i in range(len(points)):
        weights.SetValue(i + 1, 1.0)
    return BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, weights, values, counts, degree)).Edge()


def segment(a, b):
    return BRepBuilderAPI_MakeEdge(gp_Pnt(*a), gp_Pnt(*b)).Edge()


def arc(centre, axis, start, end):
    out = [s - c for s, c in zip(start, centre)]
    circ = gp_Circ(gp_Ax2(gp_Pnt(*centre), gp_Dir(*axis), gp_Dir(*out)), math.hypot(*out))
    return BRepBuilderAPI_MakeEdge(circ, gp_Pnt(*start), gp_Pnt(*end)).Edge()


def whole(centre, axis, start):
    out = [s - c for s, c in zip(start, centre)]
    circ = gp_Circ(gp_Ax2(gp_Pnt(*centre), gp_Dir(*axis), gp_Dir(*out)), math.hypot(*out))
    return BRepBuilderAPI_MakeEdge(circ).Edge()


def pipe(spine, profile, plane=Plane()):
    """With the corrected Frenet trihedron, which does not turn about the
    path. (Its constant binormal mode does not keep the section normal to the
    path and is no reference for a fixed direction.)"""
    maker = BRepOffsetAPI_MakePipeShell(wire_of(spine))
    maker.SetMode(False)
    maker.SetTolerance(1e-8, 1e-8, 1e-6)
    maker.SetMaxDegree(11)
    maker.SetMaxSegments(400)
    maker.Add(profile(plane), False, False)
    maker.Build()
    maker.MakeSolid()
    return maker.Shape()


def spring(profile, radius, pitch, turns, left=False):
    """The profile in the half-plane `(x, z)`; the spine is a helix on a
    cylinder, along which OpenCascade's frame turns about the axis."""
    surface = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), radius)
    side = -1.0 if left else 1.0
    direction = gp_Dir2d(side * 2 * math.pi, pitch)
    length = turns * math.hypot(2 * math.pi, pitch)
    line = Geom2d_Line(gp_Pnt2d(0, 0), direction)
    edge = BRepBuilderAPI_MakeEdge(line, surface, 0.0, length).Edge()
    BRepLib.BuildCurves3d_s(edge, 1e-9, GeomAbs_Shape.GeomAbs_C2, 14, 2000)
    maker = BRepOffsetAPI_MakePipeShell(wire_of([edge]))
    maker.SetMode(True)
    maker.SetTolerance(1e-8, 1e-8, 1e-6)
    maker.SetMaxDegree(11)
    maker.SetMaxSegments(2000)
    maker.Add(profile(Plane(x=(1, 0, 0), y=(0, 0, 1))), False, False)
    maker.Build()
    maker.MakeSolid()
    return maker.Shape()


def spans(adaptor, face):
    bounds = BRepTools.UVBounds_s(face)
    out = []
    for name, (lo, hi) in (("U", bounds[:2]), ("V", bounds[2:])):
        count = getattr(adaptor, f"Nb{name}Intervals")(GeomAbs_Shape.GeomAbs_CN)
        cuts = Array1_double(1, count + 1)
        getattr(adaptor, f"{name}Intervals")(cuts, GeomAbs_Shape.GeomAbs_CN)
        inner = [cuts.Value(i) for i in range(1, count + 2)]
        inner = [lo] + [c for c in inner if lo + 1e-12 < c < hi - 1e-12] + [hi]
        # Conics and long spans: two cells each.
        out.append([c for a, b in zip(inner, inner[1:]) for c in (a, 0.5 * (a + b))] + [hi])
    return out


def measure(shape):
    volume, area, moment = 0.0, 0.0, [0.0] * 3
    explorer = TopExp_Explorer(shape, TopAbs_FACE)
    while explorer.More():
        face = TopoDS.Face(explorer.Current())
        adaptor = BRepAdaptor_Surface(face, True)
        side = -1.0 if face.Orientation() == TopAbs_REVERSED else 1.0
        if adaptor.GetType() == GeomAbs_SurfaceType.GeomAbs_Plane:
            props = GProp_GProps()
            BRepGProp.SurfaceProperties_s(face, props, 1e-12)
            plane = adaptor.Plane()
            n, c = plane.Axis().Direction(), props.CentreOfMass()
            direct = side if plane.Direct() else -side
            size = props.Mass()
            normal = [direct * n.X(), direct * n.Y(), direct * n.Z()]
            area += size
            level = sum(a * b for a, b in zip(normal, (c.X(), c.Y(), c.Z())))
            volume += level * size / 3.0
            inertia = props.MatrixOfInertia()
            total = 0.5 * sum(inertia.Value(i, i) for i in (1, 2, 3))
            m = (c.X(), c.Y(), c.Z())
            # `∫ x_k² n_k / 2` from the inertia about the centroid.
            for k in range(3):
                second = total - inertia.Value(k + 1, k + 1) + size * m[k] ** 2
                moment[k] += 0.5 * normal[k] * second
        else:
            us, vs = spans(adaptor, face)
            p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
            for a, b in zip(us, us[1:]):
                for c, d in zip(vs, vs[1:]):
                    for x, wx in NODES:
                        for y, wy in NODES:
                            u = 0.5 * (a + b) + 0.5 * (b - a) * x
                            v = 0.5 * (c + d) + 0.5 * (d - c) * y
                            adaptor.D1(u, v, p, du, dv)
                            n = du.Crossed(dv)
                            w = side * wx * wy * 0.25 * (b - a) * (d - c)
                            area += abs(w) * n.Magnitude()
                            q, m = (p.X(), p.Y(), p.Z()), (n.X(), n.Y(), n.Z())
                            volume += w * sum(s * t for s, t in zip(q, m)) / 3.0
                            for k in range(3):
                                moment[k] += 0.5 * w * q[k] ** 2 * m[k]
        explorer.Next()
    sign = 1.0 if volume > 0 else -1.0
    return sign * volume, area, [m / volume for m in moment]


WIRE = [(0, 0, 0), (0, 0, 1.5), (1, 0.5, 3), (3, 0, 4), (4.5, 2, 4), (5, 4, 5.5)]
WIRE = spline(WIRE, 4, [0.0] * 5 + [0.6] + [1.0] * 5)
TRIANGLE = [(0.5, -0.3), (0.1, 0.5), (-0.6, -0.2)]
BENT = [
    segment((0, 0, 0), (0, 0, 1.5)),
    arc((2, 0, 1.5), (0, 1, 0), (0, 0, 1.5), (2, 0, 3.5)),
    segment((2, 0, 3.5), (4, 0, 3.5)),
]
SLANT = arc((3, 0, 0), (0, 1, 0), (0, 0, 0), (3 - 3 * math.cos(1.2), 0, 3 * math.sin(1.2)))
ASIDE = arc((4, 2, 3.5), (0, 0, 1), (4, 0, 3.5), (6, 2, 3.5))
PLANE = [(0, 0, 0), (0, 0, 2), (1, 0, 4), (4, 0, 3), (5, 0, 5)]
PLANE = spline(PLANE, 3, [0.0] * 4 + [0.5] + [1.0] * 4)
TRACK = [
    segment((0, 0, 0), (0, 0, 2)),
    arc((1.5, 0, 2), (0, 1, 0), (0, 0, 2), (3, 0, 2)),
    segment((3, 0, 2), (3, 0, 0)),
    arc((1.5, 0, 0), (0, 1, 0), (3, 0, 0), (0, 0, 0)),
]
C, S = math.cos(0.5), math.sin(0.5)
TURNED = polygon(
    [(C * a - S * b, S * a + C * b) for a, b in [(1.5, -1), (1.5, 1), (-1.5, 1), (-1.5, -1)]]
)
TILTED = Plane((0.5, 0, 3), (math.cos(0.4), 0, -math.sin(0.4)), (0, 1, 0))

CASES = [
    ("loft frustum", lambda: loft([(lifted(0), square(2)), (lifted(3), square(1))], True)),
    ("loft twisted", lambda: loft([(lifted(0), square(2)), (lifted(3), TURNED)], True)),
    (
        "loft tilted",
        lambda: loft([(lifted(0), square(1.2)), (TILTED, square(0.8))], True),
    ),
    (
        "loft oblique cone",
        lambda: loft([(lifted(0), circle((0, 0), 2)), (lifted(3), circle((0.5, 0.2), 1))], True),
    ),
    (
        "loft ellipse to circle",
        lambda: loft([(lifted(0), ellipse((0, 0), 2, 1)), (lifted(2), circle((0, 0), 1))], True),
    ),
    (
        "loft rounded",
        lambda: loft([(lifted(0), rounded(2, 1, 0.4)), (lifted(2), rounded(1, 0.5, 0.2))], True),
    ),
    (
        "loft lantern",
        lambda: loft(
            [(lifted(0), square(1)), (lifted(1), TURNED), (lifted(2.5), square(0.7))], True
        ),
    ),
    (
        "loft smooth pair",
        lambda: loft([(lifted(0), ellipse((0, 0), 2, 1)), (TILTED, circle((0, 0), 1))], False),
    ),
    ("sweep disc on arc", lambda: pipe([SLANT], circle((0, 0), 0.8))),
    ("sweep bent bar", lambda: pipe(BENT, rounded(0.4, 0.25, 0.1))),
    ("sweep bent triangle", lambda: pipe(BENT, polygon(TRIANGLE))),
    ("sweep wire", lambda: pipe([WIRE], circle((0, 0), 0.35))),
    ("sweep ellipse on wire", lambda: pipe([WIRE], ellipse((0, 0), 0.4, 0.2))),
    ("sweep triangle on wire", lambda: pipe([WIRE], polygon(TRIANGLE))),
    ("sweep disc beside wire", lambda: pipe([WIRE], circle((0.3, 0.1), 0.25))),
    ("sweep bar on plane spline", lambda: pipe([PLANE], rounded(0.4, 0.25, 0.1))),
    ("sweep two planes", lambda: pipe(BENT + [ASIDE], polygon(TRIANGLE))),
    ("sweep ring", lambda: pipe([whole((3, 0, 0), (0, 1, 0), (0, 0, 0))], ellipse((0, 0), 0.6, 0.3))),
    ("sweep track", lambda: pipe(TRACK, rounded(0.4, 0.25, 0.1))),
    ("helix wire", lambda: spring(circle((3, 0.5), 0.4), 3, 1.0, 3)),
    ("helix left", lambda: spring(circle((3, 0.5), 0.4), 3, 1.5, 0.3, True)),
    (
        "helix thread",
        lambda: spring(polygon([(2, -0.4), (2.5, -0.2), (2.5, 0.2), (2, 0.4)]), 2, 1.0, 2.5),
    ),
    ("helix strip", lambda: spring(ellipse((2, 0), 0.5, 0.2), 2, 0.8, 1.75)),
    ("helix steep", lambda: spring(polygon([(1, 0), (1.5, 0.1), (1.2, 0.6)]), 1, 6.0, 0.6)),
]


def main():
    for name, build in CASES:
        try:
            shape = build()
            volume, area, centroid = measure(shape)
            good = BRepCheck_Analyzer(shape).IsValid()
        except Exception as error:  # OpenCascade refuses with many types.
            print(f"{name}: failed {error!r}")
            continue
        values = ", ".join(f"{x:.10f}" for x in (volume, area, *centroid))
        print(f'("{name}", [{values}]),' + ("" if good else "  # not valid"))


if __name__ == "__main__":
    main()
