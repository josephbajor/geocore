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
"""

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
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.GC import GC_MakeArcOfCircle, GC_MakeSegment
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.TopLoc import TopLoc_Location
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
]


# Fixtures that keep OCCT's SURFACE_CURVE/SEAM_CURVE pcurves (reader coverage);
# the others are written without pcurves to stay small.
WITH_PCURVES = {"cylinder", "tube", "box_through_hole"}


def write_fixture(path, shape, unit, pcurves):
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
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        f.write(text)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/occt"
    os.makedirs(out, exist_ok=True)
    rows = ["fixture\tunit\tsolids\tvolume_m3\tarea_m2\tfaces\tedges\tvertices\tseams\tseam_vertices\tcentroid_m"]
    for name, unit, build in FIXTURES:
        path = os.path.join(out, name + ".step")
        write_fixture(path, build(), unit, name in WITH_PCURVES)
        r = check_file(path)
        assert r["transferred"] and r["valid"], (name, r)
        rows.append(
            "\t".join(
                [name, unit, str(r["solids"]), repr(r["volume"]), repr(r["area"])]
                + [str(r[k]) for k in ("faces", "edges", "vertices", "seams", "seam_vertices")]
                + [",".join(repr(c) for c in r["centroid"])]
            )
        )
        print(name, r)
    with open(os.path.join(out, "manifest.tsv"), "w", newline="\n") as f:
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
