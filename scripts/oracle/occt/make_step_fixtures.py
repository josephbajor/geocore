#!/usr/bin/env python3
"""Generate the OpenCascade reference STEP fixtures for `crates/kstep`.

Dev-time only (not a CI or repository dependency). Run with the OCCT oracle
wrapper:

    occt-python scripts/oracle/occt/make_step_fixtures.py [OUT_DIR]

OUT_DIR defaults to `crates/kstep/tests/fixtures/occt`. Each fixture is
written with `STEPControl_Writer` (AP214), the `FILE_NAME` time stamp is
replaced by a fixed value so regeneration is reproducible, and the file is
re-read with `STEPControl_Reader` to record OCCT's volume, area and counts in
`manifest.tsv` (SI units: m^3, m^2). Counts are OCCT's: `seams` counts edges
closed on a face (periodic seams), `seam_vertices` counts vertices touched
only by seams and closed edges (the kernel form has neither, see
`docs/projects/step-interchange.md`).

The fixtures after `assembly_moved` cover cone, sphere, torus and ellipse
carriers (OCCT writes seams, pole seams and `VERTEX_LOOP`s for them); their
rows go to `curved_manifest.tsv` (same columns) so consumers of
`manifest.tsv` that lower every row into planes and cylinders keep working;
`cone_full` reaches its apex and is an expected reader refusal, and
`revolve_profile_mm_deg` is `revolve_profile` in millimetres whose file is
rewritten to declare the degree as plane-angle unit (cone semi-angles
converted); OCCT's reading of it must match the radian file.
"""

import math
import os
import re
import sys

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
)
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GC import GC_MakeArcOfCircle, GC_MakeSegment
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopoDS import TopoDS_Compound

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_step import check_file  # noqa: E402

FIXED_STAMP = "2026-01-01T00:00:00"


def box(x, y, z, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


def cyl(x, y, z, r, h):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, z), gp_Dir(0, 0, 1)), r, h).Shape()


def cut(a, b):
    op = BRepAlgoAPI_Cut(a, b)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def fuse(a, b):
    op = BRepAlgoAPI_Fuse(a, b)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def prism(wire, h):
    face = BRepBuilderAPI_MakeFace(wire).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, h)).Shape()


def l_prism():
    poly = BRepBuilderAPI_MakePolygon()
    for x, y in [(0, 0), (0.2, 0), (0.2, 0.05), (0.06, 0.05), (0.06, 0.15), (0, 0.15)]:
        poly.Add(gp_Pnt(x, y, 0))
    poly.Close()
    return prism(poly.Wire(), 0.04)


def slot_prism():
    r, half = 0.02, 0.05
    p = [gp_Pnt(-half, -r, 0), gp_Pnt(half, -r, 0), gp_Pnt(half, r, 0), gp_Pnt(-half, r, 0)]
    wire = BRepBuilderAPI_MakeWire()
    wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeSegment(p[0], p[1]).Value()).Edge())
    wire.Add(
        BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p[1], gp_Pnt(half + r, 0, 0), p[2]).Value()).Edge()
    )
    wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeSegment(p[2], p[3]).Value()).Edge())
    wire.Add(
        BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p[3], gp_Pnt(-half - r, 0, 0), p[0]).Value()).Edge()
    )
    return prism(wire.Wire(), 0.03)


def compound(*shapes):
    comp = TopoDS_Compound()
    builder = BRep_Builder()
    builder.MakeCompound(comp)
    for s in shapes:
        builder.Add(comp, s)
    return comp


def moved(shape, angle, axis, offset):
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*axis)), angle)
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(*offset))
    return shape.Moved(TopLoc_Location(shift.Multiplied(trsf)))


def assembly_moved():
    """One box instanced twice under different rigid placements, plus a tube."""
    part = box(0, 0, 0, 0.1, 0.2, 0.05)
    return compound(
        moved(part, 1.5707963267948966, (0, 0, 1), (0.5, 0, 0.1)),
        moved(part, 0.7, (1, 1, 0), (-0.4, 0.2, 0)),
        cut(cyl(0, 0, 0, 0.05, 0.1), cyl(0, 0, -0.01, 0.03, 0.12)),
    )


def ax(x, y, z, dx=0.0, dy=0.0, dz=1.0):
    return gp_Ax2(gp_Pnt(x, y, z), gp_Dir(dx, dy, dz))


def common(a, b):
    op = BRepAlgoAPI_Common(a, b)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def sphere(x, y, z, r):
    return BRepPrimAPI_MakeSphere(ax(x, y, z), r).Shape()


def torus(a, big, small):
    return BRepPrimAPI_MakeTorus(a, big, small).Shape()


def cylinder_oblique():
    """Cylinder r 0.03 cut by a plane through (0, 0, 0.07) tilted 30 degrees: an ellipse."""
    c, s = math.sqrt(3) / 2, 0.5
    half = BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(-c, -1, 0.07 - s), gp_Dir(-s, 0, c), gp_Dir(c, 0, s)), 2, 2, 2)
    return cut(BRepPrimAPI_MakeCylinder(ax(0, 0, 0), 0.03, 0.1).Shape(), half.Shape())


def revolve_profile():
    """Revolve a profile: cylinder r 0.04, cone, torus fillet (r 0.01), cylinder r 0.02."""
    def p(x, z):
        return gp_Pnt(x, 0, z)

    wire = BRepBuilderAPI_MakeWire()

    def seg(a, b):
        wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeSegment(p(*a), p(*b)).Value()).Edge())

    seg((0, 0), (0.04, 0))
    seg((0.04, 0), (0.04, 0.02))
    seg((0.04, 0.02), (0.03, 0.05))
    centre, r = (0.03, 0.06), 0.01
    mid = (centre[0] - r * math.cos(math.pi / 4), centre[1] - r * math.sin(math.pi / 4))
    wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(p(0.03, 0.05), p(*mid), p(0.02, 0.06)).Value()).Edge())
    seg((0.02, 0.06), (0.02, 0.1))
    seg((0.02, 0.1), (0, 0.1))
    seg((0, 0.1), (0, 0))
    face = BRepBuilderAPI_MakeFace(wire.Wire()).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))).Shape()


def fillet_block():
    """Box with every edge filleted: cylinder fillets and sphere-octant corners."""
    b = box(0, 0, 0, 0.1, 0.08, 0.06)
    fillet = BRepFilletAPI_MakeFillet(b)
    edges = TopExp_Explorer(b, TopAbs_EDGE)
    while edges.More():
        fillet.Add(0.01, TopoDS.Edge(edges.Current()))
        edges.Next()
    fillet.Build()
    assert fillet.IsDone()
    return fillet.Shape()


def capsule():
    """Cylinder r 0.03 with hemispherical ends (fuse of a cylinder and two spheres)."""
    return fuse(fuse(BRepPrimAPI_MakeCylinder(ax(0, 0, 0), 0.03, 0.08).Shape(), sphere(0, 0, 0, 0.03)), sphere(0, 0, 0.08, 0.03))


MM = 0.001
INCH = 0.0254

# (name, file length unit, shape builder in metres; scaled to the cascade unit)
FIXTURES = [
    ("box", "M", lambda: box(0, 0, 0, 0.2, 0.3, 0.1)),
    ("cylinder", "M", lambda: cyl(0.01, -0.02, 0.03, 0.05, 0.12)),
    ("box_through_hole", "M", lambda: cut(box(0, 0, 0, 0.2, 0.2, 0.05), cyl(0.1, 0.1, -0.01, 0.03, 0.07))),
    ("box_blind_hole", "M", lambda: cut(box(0, 0, 0, 0.2, 0.2, 0.05), cyl(0.1, 0.1, 0.02, 0.03, 0.05))),
    ("l_prism", "M", l_prism),
    ("plate_boss", "M", lambda: fuse(box(-0.1, -0.1, 0, 0.2, 0.2, 0.02), cyl(0, 0, 0.02, 0.04, 0.05))),
    ("tube", "M", lambda: cut(cyl(0, 0, 0, 0.05, 0.1), cyl(0, 0, -0.01, 0.03, 0.12))),
    ("slot_prism", "M", slot_prism),
    ("box_cavity", "M", lambda: cut(box(0, 0, 0, 0.2, 0.2, 0.2), box(0.05, 0.05, 0.05, 0.1, 0.1, 0.1))),
    ("box_hole_mm", "MM", lambda: cut(box(0, 0, 0, 0.04, 0.03, 0.02), cyl(0.02, 0.015, -0.005, 0.008, 0.03))),
    ("l_prism_inch", "INCH", l_prism),
    ("two_solids", "M", lambda: compound(box(0, 0, 0, 0.1, 0.1, 0.1), cyl(0.3, 0, 0, 0.04, 0.08))),
    ("assembly_moved", "M", assembly_moved),
    ("sphere", "M", lambda: sphere(0.01, 0.02, 0.03, 0.05)),
    ("torus", "M", lambda: torus(ax(0, 0, 0.01, 1, 0, 1), 0.06, 0.015)),
    ("cone_frustum", "M", lambda: BRepPrimAPI_MakeCone(ax(0.01, 0, 0, 0, 1, 1), 0.04, 0.02, 0.05).Shape()),
    ("cone_full", "M", lambda: BRepPrimAPI_MakeCone(ax(0, 0, 0), 0.04, 0.0, 0.05).Shape()),
    ("sphere_cap", "M", lambda: cut(sphere(0, 0, 0, 0.05), box(-1, -1, 0.02, 2, 2, 2))),
    ("sphere_zone", "M", lambda: common(sphere(0, 0, 0, 0.05), box(-1, -1, -0.02, 2, 2, 0.05))),
    ("sphere_hole", "M", lambda: cut(sphere(0, 0, 0, 0.05), BRepPrimAPI_MakeCylinder(ax(0, 0, -0.1), 0.015, 0.2).Shape())),
    ("capsule", "M", capsule),
    ("cylinder_oblique", "M", cylinder_oblique),
    ("plate_oblique_hole", "M", lambda: cut(box(-0.05, -0.05, 0, 0.1, 0.1, 0.02), BRepPrimAPI_MakeCylinder(ax(0, 0, -0.05, 0.4, 0, 1), 0.01, 0.2).Shape())),
    ("torus_half_axial", "M", lambda: common(torus(ax(0, 0, 0), 0.05, 0.015), box(-1, 0, -1, 2, 1, 2))),
    ("torus_half_equator", "M", lambda: common(torus(ax(0, 0, 0), 0.05, 0.015), box(-1, -1, -1, 2, 2, 1))),
    ("revolve_profile", "M", revolve_profile),
    ("fillet_block", "M", fillet_block),
    ("revolve_profile_mm_deg", "MM", revolve_profile),
]

# Fixtures whose plane-angle unit is rewritten to the degree.
IN_DEGREES = {"revolve_profile_mm_deg"}


def to_degrees(text):
    """Declare the degree as plane-angle unit and convert cone semi-angles."""
    radian = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )"
    assert text.count(radian) == 1
    top = max(int(n) for n in re.findall(r"^#(\d+) =", text, flags=re.M))
    factor, exponents, si = top + 1, top + 2, top + 3
    text = text.replace(
        radian,
        "( CONVERSION_BASED_UNIT('DEGREE',#%d) NAMED_UNIT(#%d) PLANE_ANGLE_UNIT() )" % (factor, exponents),
    )

    def degrees(m):
        return "%s%s)" % (m.group(1), repr(float(m.group(2)) * 180.0 / math.pi))

    text, n = re.subn(r"(CONICAL_SURFACE\('[^']*',#\d+,[^,]+,)([^)]+)\)", degrees, text)
    assert n > 0
    extra = (
        "#%d = PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(%r),#%d);\n"
        "#%d = DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
        "#%d = %s;\n" % (factor, math.pi / 180.0, si, exponents, si, radian)
    )
    return text.replace("ENDSEC;\nEND-ISO-10303-21;", extra + "ENDSEC;\nEND-ISO-10303-21;", 1)


# Fixtures that keep OCCT's SURFACE_CURVE/SEAM_CURVE pcurves (reader coverage);
# the others are written without pcurves to stay small.
WITH_PCURVES = {"cylinder", "tube", "box_through_hole"}


def write_fixture(path, shape, unit, pcurves, degrees=False):
    writer = STEPControl_Writer()  # constructing first initializes the statics
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    Interface_Static.SetCVal_s("write.step.unit", unit)
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    Interface_Static.SetIVal_s("write.surfacecurve.mode", 1 if pcurves else 0)
    assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
    assert writer.Write(path) == IFSelect_RetDone
    with open(path, encoding="latin-1") as f:
        text = f.read()
    text = re.sub(r"(FILE_NAME\('[^']*',)'[^']*'", r"\1'" + FIXED_STAMP + "'", text, count=1)
    if degrees:
        text = to_degrees(text)
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        f.write(text)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/occt"
    os.makedirs(out, exist_ok=True)
    results = {}
    header = "fixture\tunit\tsolids\tvolume_m3\tarea_m2\tfaces\tedges\tvertices\tseams\tseam_vertices\tcentroid_m"
    rows = [header]
    curved = [header]
    first_curved = [n for n, _, _ in FIXTURES].index("sphere")
    for i, (name, unit, build) in enumerate(FIXTURES):
        path = os.path.join(out, name + ".step")
        write_fixture(path, build(), unit, name in WITH_PCURVES, name in IN_DEGREES)
        r = check_file(path)
        assert r["transferred"] and r["valid"], (name, r)
        results[name] = r
        if name in IN_DEGREES:
            radians = results[name.replace("_mm_deg", "")]
            for key in ("volume", "area"):
                assert abs(r[key] - radians[key]) <= 1e-9 * radians[key], (name, key, r[key], radians[key])
        (curved if i >= first_curved else rows).append(
            "\t".join(
                [name, unit, str(r["solids"]), repr(r["volume"]), repr(r["area"])]
                + [str(r[k]) for k in ("faces", "edges", "vertices", "seams", "seam_vertices")]
                + [",".join(repr(c) for c in r["centroid"])]
            )
        )
        print(name, r)
    with open(os.path.join(out, "manifest.tsv"), "w", newline="\n") as f:
        f.write("\n".join(rows) + "\n")
    with open(os.path.join(out, "curved_manifest.tsv"), "w", newline="\n") as f:
        f.write("\n".join(curved) + "\n")


if __name__ == "__main__":
    main()
