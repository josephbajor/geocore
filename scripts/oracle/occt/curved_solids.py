#!/usr/bin/env python3
"""OpenCascade mass properties of the spline and ellipse profile solids.

Builds the solids of `crates/kmodel/src/build/curved_solids.rs` (world
placement) with OpenCascade's prism and revolution of exact B-spline, ellipse,
circle and line edges, and prints name, volume, area and centroid. Revolutions
are measured by `BRepGProp` with adaptive integration at relative tolerance
1e-12. For extrusions that integrator is off by up to 1 % on faces over
B-splines and ellipses, and moves with the tolerance; they are measured from
OpenCascade's area and centroid of the planar profile face and the lengths of
its edges instead. The constants pinned in `crates/kmodel/src/build/tests_curved.rs` are this output.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/curved_solids.py
"""

import math

from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeWire,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.GProp import GProp_GProps
from OCP.Geom import Geom_BSplineCurve
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.collections import Array1_double, Array1_gp_Pnt, Array1_int
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Elips, gp_Pln, gp_Pnt, gp_Vec


def point(p):
    return gp_Pnt(p[0], p[1], 0.0)


def line(a, b):
    return BRepBuilderAPI_MakeEdge(point(a), point(b)).Edge()


def spline(degree, knots, points, weights=None):
    distinct = sorted(set(knots))
    poles = Array1_gp_Pnt(1, len(points))
    rational = Array1_double(1, len(points))
    for i, p in enumerate(points):
        poles.SetValue(i + 1, point(p))
        rational.SetValue(i + 1, weights[i] if weights else 1.0)
    values = Array1_double(1, len(distinct))
    counts = Array1_int(1, len(distinct))
    for i, k in enumerate(distinct):
        values.SetValue(i + 1, k)
        counts.SetValue(i + 1, knots.count(k))
    curve = Geom_BSplineCurve(poles, rational, values, counts, degree)
    return BRepBuilderAPI_MakeEdge(curve).Edge()


def ellipse(centre, major, ratio, turn=None):
    a = math.hypot(*major)
    axes = gp_Ax2(point(centre), gp_Dir(0, 0, 1), gp_Dir(major[0], major[1], 0))
    shape = gp_Elips(axes, a, a * ratio)
    if turn is None:
        return BRepBuilderAPI_MakeEdge(shape).Edge()
    return BRepBuilderAPI_MakeEdge(shape, *turn).Edge()


def circle(centre, radius):
    axes = gp_Ax2(point(centre), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))
    return BRepBuilderAPI_MakeEdge(gp_Circ(axes, radius)).Edge()


def face(outer, *holes):
    def wire(edges):
        maker = BRepBuilderAPI_MakeWire()
        for edge in edges:
            maker.Add(edge)
        return maker.Wire()

    plane = gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))
    maker = BRepBuilderAPI_MakeFace(plane, wire(outer), True)
    for hole in holes:
        inner = wire(hole)
        inner.Reverse()
        maker.Add(inner)
    return maker.Face()


def measured(shape, integrate):
    out = GProp_GProps()
    integrate(shape, out, 1e-12)
    return out


def prism(shape, height):
    solid = BRepPrimAPI_MakePrism(shape, gp_Vec(0, 0, height)).Shape()
    base = measured(shape, BRepGProp.SurfaceProperties_s)
    length = 0.0
    edges = TopExp_Explorer(shape, TopAbs_EDGE)
    while edges.More():
        curve = BRepAdaptor_Curve(TopoDS.Edge(edges.Current()))
        length += GCPnts_AbscissaPoint.Length_s(curve, 1e-12)
        edges.Next()
    c = base.CentreOfMass()
    area = 2.0 * base.Mass() + length * height
    return solid, (base.Mass() * height, area, c.X(), c.Y(), 0.5 * height)


def turned(shape, angle=2.0 * math.pi):
    axis = gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 1 if angle > 0 else -1, 0))
    solid = BRepPrimAPI_MakeRevol(shape, axis, abs(angle)).Shape()
    volume = measured(solid, BRepGProp.VolumeProperties_s)
    area = measured(solid, BRepGProp.SurfaceProperties_s)
    c = volume.CentreOfMass()
    return solid, (abs(volume.Mass()), area.Mass(), c.X(), c.Y(), c.Z())


def blob(shift=0.0):
    points = [
        (3.0, 0.0), (3.0, 1.0), (1.5, 2.6), (-0.5, 1.6), (-2.8, 2.0),
        (-3.0, -0.5), (-1.2, -2.2), (0.8, -1.7), (3.0, -1.25), (3.0, 0.0),
    ]
    knots = [0.0] * 4 + [k / 7.0 for k in (1.0, 2.0, 3.0, 4.5, 5.0, 6.0)] + [1.0] * 4
    weights = [1.0, 1.2, 0.8, 1.0, 1.1, 0.7, 1.0, 1.3, 0.96, 1.0]
    return spline(3, knots, [(x + shift, y) for x, y in points], weights)


def vase():
    wall = [(1.5, 0.0), (3.2, 1.0), (2.8, 3.5), (0.6, 4.0), (1.4, 6.0)]
    return face(
        [
            line((0, 0), (1.5, 0)),
            spline(3, [0.0] * 4 + [0.45] + [1.0] * 4, wall),
            line((1.4, 6), (0, 6)),
            line((0, 6), (0, 0)),
        ]
    )


def dome():
    wall = [(2.0, 0.0), (2.6, 1.2), (1.1, 2.5), (0.0, 2.5)]
    return face(
        [
            line((0, 0), (2, 0)),
            spline(3, [0.0] * 4 + [1.0] * 4, wall),
            line((0, 2.5), (0, 0)),
        ]
    )


def solids():
    drilled = face(
        [blob()], [circle((1.2, 0.3), 0.6)], [ellipse((-1.4, 0.2), (0.6, 0.45), 0.5)]
    )
    yield "drilled blob", prism(drilled, 1.5)
    yield "elliptic cylinder", prism(face([ellipse((1, 2), (3, 0), 0.4)]), 2.0)
    half = face([ellipse((0, 0), (2, 0), 0.5, (0.0, math.pi)), line((-2, 0), (2, 0))])
    yield "half elliptic cylinder", prism(half, 0.7)
    yield "vase", turned(vase())
    yield "vase slice", turned(vase(), -2.0)
    yield "dome", turned(dome())
    yield "dome slice", turned(dome(), 1.2)
    ring = face([blob(5.0)], [ellipse((5.6, 0.2), (0.0, 0.7), 0.6)])
    yield "hollow ring", turned(ring)


def main():
    for name, (shape, values) in solids():
        valid = BRepCheck_Analyzer(shape).IsValid()
        print(name, *(f"{v:.12g}" for v in values), "valid" if valid else "invalid", sep="\t")


if __name__ == "__main__":
    main()
