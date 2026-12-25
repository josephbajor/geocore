#!/usr/bin/env python3
"""OpenCascade mass properties of the intersection-edge fixture solids.

Builds the solids of `crates/kmodel/src/ssi/solids.rs` (world placement) with
OpenCascade's Booleans and prints name, volume, area and centroid from
`BRepGProp` with adaptive integration at relative tolerance 1e-10. The section
edges are B-spline approximations, so the values are good to about 1e-6 only.
The constants pinned in `crates/kmodel/src/ssi/edge_tests.rs` are this output.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/section_solids.py
"""

import math

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

Z = (0.0, 0.0, 1.0)
X = (1.0, 0.0, 0.0)


def axes(origin, z=Z, x=X):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*z), gp_Dir(*x))


def bored(radius, offset, tilt):
    shaft = BRepPrimAPI_MakeCylinder(axes((0, 0, -2)), 1.0, 4.0).Shape()
    d = (math.cos(tilt), 0.0, math.sin(tilt))
    start = (-2.0 * d[0], offset, -2.0 * d[2])
    tool = BRepPrimAPI_MakeCylinder(axes(start, d, (0, 1, 0)), radius, 4.0).Shape()
    return shaft, tool


def halfspace(normal, distance):
    """A box covering `normal . p >= distance` near the solids."""
    side = 20.0
    n = gp_Dir(*normal)
    y = gp_Dir(0, 1, 0)
    x = y.Crossed(n)
    o = [
        distance * getattr(n, c)() - 0.5 * side * getattr(x, c)() - 0.5 * side * getattr(y, c)()
        for c in ("X", "Y", "Z")
    ]
    return BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(*o), n, x), side, side, side).Shape()


def cut_cone(lean, distance):
    cone = BRepPrimAPI_MakeCone(axes((0, 0, 0)), 2.0, 1.0, 2.0).Shape()
    return cone, halfspace((math.cos(lean), 0, math.sin(lean)), distance)


def ball(radius, offset):
    solid = BRepPrimAPI_MakeSphere(axes((0, 0, 0)), 1.5).Shape()
    return solid, BRepPrimAPI_MakeCylinder(axes((offset, 0, -3)), radius, 6.0).Shape()


def torus(normal, distance):
    solid = BRepPrimAPI_MakeTorus(axes((0, 0, 0)), 2.0, 0.6).Shape()
    return solid, halfspace(normal, distance)


CASES = [
    ("cross hole, centred", bored(0.5, 0.0, 0.0)),
    ("cross hole, off axis", bored(0.4, 0.35, 0.0)),
    ("cross hole, oblique and off axis", bored(0.35, -0.3, 0.5)),
    ("side groove", bored(0.5, 0.8, 0.3)),
    ("cone cut parallel to its axis", cut_cone(0.0, 0.6)),
    ("cone cut parallel to its axis below the top", cut_cone(0.0, 1.3)),
    ("cone cut at a slant (hyperbola)", cut_cone(0.2, 0.9)),
    ("cone cut leaning outward (hyperbola)", cut_cone(-0.15, 0.5)),
    ("cone cut parallel to a ruling (parabola)", cut_cone(math.atan(0.5), 1.0)),
    ("drilled ball", ball(0.4, 0.7)),
    ("notched ball", ball(0.6, 1.2)),
    ("sliced torus", torus((-math.sin(0.2), 0, math.cos(0.2)), 0.1)),
    ("parted torus", torus((math.cos(0.25), 0, math.sin(0.25)), 0.4)),
]


def main():
    for name, (solid, tool) in CASES:
        shape = BRepAlgoAPI_Cut(solid, tool).Shape()
        volume, surface = GProp_GProps(), GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, volume, 1e-10)
        BRepGProp.SurfaceProperties_s(shape, surface, 1e-10)
        c = volume.CentreOfMass()
        valid = "" if BRepCheck_Analyzer(shape).IsValid() else "  # INVALID"
        print(
            f'("{name}", {volume.Mass():.9f}, {surface.Mass():.9f}, '
            f"[{c.X():.9f}, {c.Y():.9f}, {c.Z():.9f}]),{valid}"
        )


if __name__ == "__main__":
    main()
