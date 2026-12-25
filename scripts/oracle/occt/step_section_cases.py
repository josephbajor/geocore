"""Solids whose faces meet in non-conic section curves, built by OpenCascade.

Imported by `step_import_fixtures.py`, which writes them as STEP files.
Dimensions are millimetres (`SESSION`): OpenCascade computes and stores a
section curve as a B-spline within a fixed absolute tolerance near 1e-7
session units, so the session unit sets how close the file's curves are to
the exact ones.

The rows of `SECTIONS` are `(name, schema, unit, pcurves, builder)` as in
`step_import_fixtures.FIXTURES`; those are built and stored in metres.
"""

import math

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

SESSION = "MM"
MM, INCH = "MM", "INCH"
Z, X = (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def axes(origin, z=Z, x=X):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*z), gp_Dir(*x))


def cylinder(origin, axis, x, radius, length):
    return BRepPrimAPI_MakeCylinder(axes(origin, axis, x), radius, length).Shape()


def combine(kind, a, b):
    op = kind(a, b)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def cut(a, b):
    return combine(BRepAlgoAPI_Cut, a, b)


def halfspace(normal, distance):
    """A box covering `normal . p >= distance` near the solids."""
    side = 400.0
    n = gp_Dir(*normal)
    y = gp_Dir(0, 1, 0)
    x = y.Crossed(n)
    o = [
        distance * getattr(n, c)() - 0.5 * side * getattr(x, c)() - 0.5 * side * getattr(y, c)()
        for c in ("X", "Y", "Z")
    ]
    return BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(*o), n, x), side, side, side).Shape()


def shaft(seam):
    return cylinder((0, 0, -40), Z, seam, 20, 80)


def bored(radius, offset, tilt, length=120.0, start=-60.0, seam=(0.0, 1.0, 0.0)):
    """The shaft with a bore along `(cos tilt, 0, sin tilt)` through `(0, offset, 0)`.

    `seam` is where the shaft's seam lies: clear of the holes unless given.
    """
    d = (math.cos(tilt), 0.0, math.sin(tilt))
    origin = (start * d[0], offset, start * d[2])
    return cut(shaft(seam), cylinder(origin, d, (0, 1, 0), radius, length))


def cross_centred():
    """The shaft's seam runs through one hole."""
    return bored(10, 0, 0, seam=X)


def cross_offset():
    return bored(8, 7, 0)


def cross_oblique():
    return bored(7, -6, 0.5)


def cross_blind():
    """The bore ends on a flat bottom inside the shaft."""
    return bored(6, 3, 0, 60.0, 2.0)


def pipe_tee():
    """Two tubes of unequal radii united: the branch's outside meets the run's."""
    run = cylinder((0, 0, -50), Z, X, 20, 100)
    branch = cylinder((0, 0, 0), X, (0, 1, 0), 12, 50)
    solid = combine(BRepAlgoAPI_Fuse, run, branch)
    solid = cut(solid, cylinder((0, 0, -60), Z, X, 16, 120))
    return cut(solid, cylinder((0, 0, 0), X, (0, 1, 0), 9, 60))


def frustum():
    return BRepPrimAPI_MakeCone(axes((0, 0, 0)), 40, 20, 40).Shape()


def cut_cone(lean, distance):
    return cut(frustum(), halfspace((math.cos(lean), 0, math.sin(lean)), distance))


def cone_parallel():
    return cut_cone(0.0, 12)


def cone_below_top():
    return cut_cone(0.0, 26)


def cone_oblique():
    return cut_cone(0.2, 18)


def cone_parabola():
    return cut_cone(math.atan(0.5), 20)


def ball_offset():
    ball = BRepPrimAPI_MakeSphere(axes((0, 0, 0), Z, (-1.0, 0.0, 0.0)), 30).Shape()
    return cut(ball, cylinder((14, 0, -60), Z, X, 8, 120))


def torus():
    return BRepPrimAPI_MakeTorus(axes((0, 0, 0)), 40, 12).Shape()


def torus_sliced():
    return cut(torus(), halfspace((-math.sin(0.2), 0, math.cos(0.2)), 2))


def countersunk():
    """A cross hole whose mouth is widened by a cone: cone against cylinder."""
    sink = BRepPrimAPI_MakeCone(axes((13, 0, 0), X, (0, 1, 0)), 6, 14, 8).Shape()
    return cut(bored(6, 0, 0), sink)


SECTIONS = [
    ("cross_centred", "AP214IS", MM, False, cross_centred),
    ("cross_offset", "AP203", MM, False, cross_offset),
    ("cross_oblique", "AP242DIS", INCH, False, cross_oblique),
    ("cross_blind", "AP214IS", INCH, False, cross_blind),
    ("pipe_tee", "AP214IS", MM, False, pipe_tee),
    ("cone_parallel", "AP214IS", MM, True, cone_parallel),
    ("cone_below_top", "AP203", INCH, False, cone_below_top),
    ("cone_oblique", "AP242DIS", MM, False, cone_oblique),
    ("cone_parabola", "AP214IS", MM, False, cone_parabola),
    ("ball_offset", "AP214IS", MM, False, ball_offset),
    ("torus_sliced", "AP242DIS", MM, False, torus_sliced),
    ("countersunk", "AP214IS", MM, False, countersunk),
]
