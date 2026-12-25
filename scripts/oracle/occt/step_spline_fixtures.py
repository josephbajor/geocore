#!/usr/bin/env python3
"""Generate the OpenCascade STEP fixtures with spline carriers for `crates/kstep`.

Dev-time only (not a CI or repository dependency). Run with the OCCT oracle
wrapper:

    occt-python scripts/oracle/occt/step_spline_fixtures.py [OUT_DIR]

OUT_DIR defaults to `crates/kstep/tests/fixtures/spline`. OpenCascade builds
prisms and revolutions of spline and ellipse profiles (written as
`SURFACE_OF_LINEAR_EXTRUSION` and `SURFACE_OF_REVOLUTION`), smooth and ruled
lofts, a pipe along a spline, a fillet and a Boolean on spline faces, and
solids converted with `BRepBuilderAPI_NurbsConvert` (rational B-spline
surfaces and curves throughout) or with `ShapeCustom::ConvertToRevolution`
(cylinders, cones, spheres and tori as `SURFACE_OF_REVOLUTION`).

`manifest.tsv` records volume, area and centroid in metres of the shape as
built, its verdict (`BRepCheck_Analyzer`), solids, faces and largest edge
tolerance, and in `reread_valid` the verdict on the file as read again. `BRepGProp` is off by up to 1 % on
B-spline faces and does not say so, therefore the measures are taken on the
`NurbsConvert` of the shape with every face cut into 8, 32, 128, ... pieces
until they change by less than 1e-10; the last relative change is the column
`spread`. The column `reread` is the relative difference in volume of the file
as read again. It is not small for `revolve_dome_slice`: OpenCascade 8 reads
its own `SURFACE_OF_REVOLUTION` through a point of the axis wrongly while
`BRepCheck` calls the result valid, which is why the shape as built is
the reference.
"""

import math
import os
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_NurbsConvert,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipe, BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.ShapeCustom import ShapeCustom
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curved_solids as profiles  # noqa: E402
import step_import_fixtures as parts  # noqa: E402

HEADER = "fixture\tunit\tvalid\tsolids\tvolume_m3\tarea_m2\tfaces\tcentroid_m\tedge_tolerance_m\tspread\treread\treread_valid"

# Profiles are a few units wide; one unit is 10 mm.
UNIT = 0.01


def scaled(shape, tilt=0.0):
    move = gp_Trsf()
    move.SetScale(gp_Pnt(0, 0, 0), UNIT)
    if tilt:
        turn = gp_Trsf()
        turn.SetRotation(gp_Ax1(gp_Pnt(0.01, 0.02, 0), gp_Dir(1, 2, -0.5)), tilt)
        move = turn.Multiplied(move)
    return BRepBuilderAPI_Transform(shape, move, True).Shape()


def converted(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def turned(shape):
    """`shape` with its quadrics and tori as surfaces of revolution."""
    return ShapeCustom.ConvertToRevolution_s(shape)


def drilled():
    f = profiles.face(
        [profiles.blob()],
        [profiles.circle((1.2, 0.3), 0.6)],
        [profiles.ellipse((-1.4, 0.2), (0.6, 0.45), 0.5)],
    )
    return profiles.prism(f, 1.5)[0]


def elliptic():
    f = profiles.face([profiles.ellipse((1, 2), (3, 0), 0.4)])
    return profiles.prism(f, 2.0)[0]


ARCH = [(3.0, 0.0), (3.4, 1.6), (1.0, 2.8), (-1.0, 0.9), (-2.5, 2.4), (-3.0, 0.0)]
ARCH_KNOTS = [0.0] * 4 + [0.3, 0.7] + [1.0] * 4


def arched():
    f = profiles.face(
        [
            profiles.line((-3, 0), (3, 0)),
            profiles.spline(3, ARCH_KNOTS, ARCH),
        ]
    )
    return profiles.prism(f, 2.0)[0]


def wire(*edges):
    maker = BRepBuilderAPI_MakeWire()
    for e in edges:
        maker.Add(e)
    return maker.Wire()


def ring(r, z, x=0.0):
    axes = gp_Ax2(gp_Pnt(x, 0, z), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))
    return wire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, r)).Edge())


def square(r, z, turn):
    maker = BRepBuilderAPI_MakePolygon()
    for k in range(4):
        a = turn + 0.5 * math.pi * k
        maker.Add(gp_Pnt(r * math.cos(a), r * math.sin(a), z))
    maker.Close()
    return maker.Wire()


def arch(size, z, x=0.0):
    """The profile of `arched`, `size` times as large, at a height."""
    at = [(x + size * px, size * py) for px, py in ARCH]
    bottom = profiles.line(at[-1], at[0])
    wall = profiles.spline(3, ARCH_KNOTS, at)
    move = gp_Trsf()
    move.SetTranslation(gp_Vec(0, 0, z))
    return TopoDS.Wire(BRepBuilderAPI_Transform(wire(bottom, wall), move, True).Shape())


def loft(ruled, *sections):
    maker = BRepOffsetAPI_ThruSections(True, ruled, 1e-6)
    for s in sections:
        maker.AddWire(s)
    maker.Build()
    return maker.Shape()


def pipe():
    from OCP.GeomAPI import GeomAPI_Interpolate
    from OCP.collections import HArray1_gp_Pnt

    points = [(0, 0, 0), (0.5, 0.2, 2), (2, 1, 4), (4, 1, 5)]
    held = HArray1_gp_Pnt(1, len(points))
    for i, p in enumerate(points):
        held.SetValue(i + 1, gp_Pnt(*p))
    maker = GeomAPI_Interpolate(held, False, 1e-9)
    maker.Perform()
    curve = maker.Curve()
    p, d = gp_Pnt(), gp_Vec()
    curve.D1(curve.FirstParameter(), p, d)
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace

    section = wire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(p, gp_Dir(d)), 0.5)).Edge())
    face = BRepBuilderAPI_MakeFace(section, True).Face()
    return BRepOffsetAPI_MakePipe(wire(BRepBuilderAPI_MakeEdge(curve).Edge()), face).Shape()


def cross_drilled():
    axes = gp_Ax2(gp_Pnt(0.3, -5, 0.8), gp_Dir(0, 1, 0))
    return BRepAlgoAPI_Cut(arched(), BRepPrimAPI_MakeCylinder(axes, 0.4, 10).Shape()).Shape()


def spoke(angle, height, radius, start=0.0):
    """A cylinder leaving the `y` axis at a right angle."""
    out = gp_Dir(math.cos(angle), 0, math.sin(angle))
    at = gp_Pnt(start * out.X(), height, start * out.Z())
    return BRepPrimAPI_MakeCylinder(gp_Ax2(at, out), radius, 10).Shape()


def windowed_vase():
    solid = profiles.turned(profiles.vase())[0]
    for angle, height in ((0.3, 1.5), (2.4, 3.0)):
        solid = BRepAlgoAPI_Cut(solid, spoke(angle, height, 0.5, 0.8)).Shape()
    return solid


def staggered_vase():
    """Pockets that leave no whole meridian of the wall."""
    solid = profiles.turned(profiles.vase())[0]
    for k in range(6):
        height = 1.3 if k % 2 == 0 else 3.2
        tool = spoke(math.pi / 3 * k + 0.2, height, 0.9, 1.75)
        solid = BRepAlgoAPI_Cut(solid, tool).Shape()
    return solid


def windowed_torus():
    axes = gp_Ax2(gp_Pnt(3.1, 0.2, -5), gp_Dir(0, 0, 1))
    tool = BRepPrimAPI_MakeCylinder(axes, 0.4, 10).Shape()
    return BRepAlgoAPI_Cut(converted(BRepPrimAPI_MakeTorus(3.0, 1.0).Shape()), tool).Shape()


def rounded():
    solid = arched()
    maker = BRepFilletAPI_MakeFillet(solid)
    for e in parts.pick(solid, lambda x, y, z: abs(z - 2.0) < 1e-9 and y > 0.1):
        maker.Add(0.2, e)
    return maker.Shape()


def drilled_block():
    block = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(4, 3, 2)).Shape()
    axes = gp_Ax2(gp_Pnt(1.5, 1.2, -1), gp_Dir(0, 0, 1))
    return BRepAlgoAPI_Cut(block, BRepPrimAPI_MakeCylinder(axes, 0.7, 4).Shape()).Shape()


ARCHES = [arch(1, 0), arch(0.6, 2), arch(0.8, 5, 0.5)]
RINGS = [ring(1, 0), ring(2, 2), ring(1.2, 4, 0.5)]

CASES = [
    ("prism_drilled", "MM", lambda: scaled(drilled())),
    ("prism_elliptic", "M", lambda: scaled(elliptic(), 0.6)),
    ("prism_arched", "MM", lambda: scaled(arched(), 0.8)),
    ("revolve_vase", "MM", lambda: scaled(profiles.turned(profiles.vase())[0])),
    ("revolve_slice", "MM", lambda: scaled(profiles.turned(profiles.vase(), -2.0)[0], 0.8)),
    ("revolve_dome", "MM", lambda: scaled(profiles.turned(profiles.dome())[0])),
    ("revolve_dome_slice", "M", lambda: scaled(profiles.turned(profiles.dome(), 1.2)[0])),
    ("loft_smooth", "MM", lambda: scaled(loft(False, *ARCHES))),
    ("loft_high_degree", "MM", lambda: scaled(loft(False, *RINGS))),
    ("loft_twisted", "MM", lambda: scaled(loft(True, square(2, 0, 0.0), square(1.5, 3, 0.4)))),
    ("pipe_spline", "MM", lambda: scaled(pipe())),
    ("fillet_spline", "MM", lambda: scaled(rounded())),
    ("cut_spline", "MM", lambda: scaled(cross_drilled())),
    ("windows_vase", "MM", lambda: scaled(windowed_vase())),
    ("windows_staggered", "MM", lambda: scaled(staggered_vase(), 0.8)),
    ("windows_torus", "MM", lambda: scaled(windowed_torus())),
    ("nurbs_block", "MM", lambda: scaled(converted(drilled_block()), 0.8)),
    ("nurbs_cylinder", "MM", lambda: scaled(converted(BRepPrimAPI_MakeCylinder(1.0, 3.0).Shape()))),
    ("nurbs_frustum", "M", lambda: scaled(converted(BRepPrimAPI_MakeCone(2.0, 1.0, 3.0).Shape()), 0.8)),
    ("nurbs_torus", "MM", lambda: scaled(converted(BRepPrimAPI_MakeTorus(3.0, 1.0).Shape()))),
    ("nurbs_sphere", "MM", lambda: scaled(converted(BRepPrimAPI_MakeSphere(1.5).Shape()), 0.8)),
    ("turned_knob", "MM", lambda: turned(parts.revolve_partial())),
    ("turned_rims", "M", lambda: turned(parts.cylinder_rims())),
    ("turned_elbow", "MM", lambda: turned(parts.elbow())),
    ("nurbs_vase", "MM", lambda: scaled(converted(profiles.turned(profiles.vase())[0]))),
]


# Written again as separately copied faces, to be sewn: `loose_<name>.step`.
LOOSE = ["prism_drilled", "revolve_slice", "loft_smooth", "loft_twisted", "cut_spline", "nurbs_frustum"]


def loosen(out, cases):
    from step_sew_fixtures import separate

    for name, unit, build in cases:
        if name in LOOSE:
            path = os.path.join(out, f"loose_{name}.step")
            parts.write_fixture(path, parts.compound(*separate(build())), "AP214IS", unit, False, "M")


def read(path):
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    assert reader.ReadFile(path) == IFSelect_RetDone
    reader.TransferRoots()
    return reader.OneShape()


def in_pieces(shape, parts):
    """`shape` as B-splines, every face cut into about `parts` pieces."""
    from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea

    divide = ShapeUpgrade_ShapeDivideArea(converted(shape))
    divide.NbParts = parts
    divide.SetSplittingByNumber(True)
    divide.Perform()
    return divide.Result()


def mass(shape):
    v, a = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, v, 1e-12)
    BRepGProp.SurfaceProperties_s(shape, a, 1e-12)
    c = v.CentreOfMass()
    return v.Mass(), a.Mass(), (c.X(), c.Y(), c.Z())


def converged(shape):
    """Measures on ever smaller pieces, with the last relative change."""
    last = mass(in_pieces(shape, 8))
    for parts in (32, 128, 512):
        fine = mass(in_pieces(shape, parts))
        spread = max(abs(a / b - 1.0) for a, b in zip(fine[:2], last[:2]))
        last = fine
        if spread < 1e-10:
            break
    return last, spread


def count(shape, kind):
    n, exp = 0, TopExp_Explorer(shape, kind)
    while exp.More():
        n += 1
        exp.Next()
    return n


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/spline"
    os.makedirs(out, exist_ok=True)
    rows = [HEADER]
    for name, unit, build in CASES:
        path = os.path.join(out, name + ".step")
        shape = build()
        parts.write_fixture(path, shape, "AP214IS", unit, False, "M")
        loose = max(BRep_Tool.Tolerance_s(e) for e in parts.edges_of(shape))
        again = read(path)
        valid, reads = (int(BRepCheck_Analyzer(x).IsValid()) for x in (shape, again))
        fine, spread = converged(shape)
        reread = abs(converged(again)[0][0] / fine[0] - 1.0)
        volume, area, centre = fine
        rows.append(
            "\t".join(
                [name, unit, str(valid), str(count(shape, TopAbs_SOLID)), repr(volume), repr(area)]
                + [str(len(parts.faces_of(shape))), ",".join(repr(c) for c in centre)]
                + [f"{loose:.3g}", f"{spread:.1e}", f"{reread:.1e}", str(reads)]
            )
        )
        print(rows[-1], flush=True)
    parts.write_manifest(out, rows)
    loosen(out, CASES)


if __name__ == "__main__":
    main()
