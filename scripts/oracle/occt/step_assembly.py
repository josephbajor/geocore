#!/usr/bin/env python3
"""Assemblies, names and colours in STEP files, as OpenCascade sees them.

Dev-time only (not a CI or repository dependency):

    occt-python scripts/oracle/occt/step_assembly.py make [OUT_DIR]
    occt-python scripts/oracle/occt/step_assembly.py read DIR OUT.tsv

`make` writes the fixtures `crates/kstep/tests/fixtures/assembly/*.step` with
OpenCascade's document writer (`STEPCAFControl_Writer`: names, colours, nested
and shared components) and its plain writer (a compound of located copies),
edits some of them by text (`EDITS`), and records in `manifest.tsv` what
OpenCascade reads back. `read` records the same of every `DIR/*.step`, files
written by `crates/kstep` (`tests::assembly::write_documents`).

One row per occurrence of a solid, found by walking the document tree
(`STEPCAFControl_Reader`): the file and the FNV-1a hash of its bytes, the
names of the products from the root down, the names of the occurrences
between them, `BRepCheck_Analyzer`'s verdict, volume, area, centroid, the box
(`BRepBndLib.AddOptimal`, exact geometry), the solid's colour and the colours
of its faces with the number of faces carrying each. Colours are sRGB, as
files state them. Lengths are metres.
"""

import glob
import math
import os
import re
import sys

from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
from OCP.STEPCAFControl import STEPCAFControl_Reader, STEPCAFControl_Writer
from OCP.STEPControl import STEPControl_AsIs
from OCP.TCollection import TCollection_AsciiString, TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.XCAFApp import XCAFApp_Application
from OCP.XCAFDoc import XCAFDoc_ColorGen, XCAFDoc_ColorSurf, XCAFDoc_DocumentTool, XCAFDoc_ShapeTool
from OCP.OCP.collections import Sequence_TDF_Label as TDF_LabelSequence

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step_import_fixtures as parts  # noqa: E402

COLUMNS = "file hash products occurrences valid volume area centroid box colour face_colours".split()


def document():
    app = XCAFApp_Application.GetApplication_s()
    doc = TDocStd_Document(TCollection_ExtendedString("doc"))
    app.NewDocument(TCollection_ExtendedString("MDTV-XCAF"), doc)
    XCAFDoc_DocumentTool.SetLengthUnit_s(doc, 1.0)
    return doc


def name_of(label):
    attribute = TDataStd_Name()
    if label.FindAttribute(TDataStd_Name.GetID_s(), attribute):
        return attribute.Get().ToExtString()
    return ""


def fnv(data):
    h = 0xCBF29CE484222325
    for b in data:
        h = ((h ^ b) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return "%016x" % h


def colour_of(tool, target):
    c = Quantity_Color()
    for kind in (XCAFDoc_ColorSurf, XCAFDoc_ColorGen):
        found = tool.GetColor(target, kind, c)
        if found:
            r, g, b = c.Values(Quantity_TOC_sRGB)
            return "%.4f,%.4f,%.4f" % (r, g, b)
    return "-"


def explore(shape, kind):
    exp, out = TopExp_Explorer(shape, kind), []
    while exp.More():
        out.append(exp.Current())
        exp.Next()
    return out


def read(path):
    reader = STEPCAFControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    reader.SetColorMode(True)
    reader.SetNameMode(True)
    doc = document()
    assert reader.ReadFile(path) == IFSelect_RetDone, path
    assert reader.Transfer(doc), path
    shapes = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    colours = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
    with open(path, "rb") as f:
        digest = fnv(f.read())
    stem = os.path.splitext(os.path.basename(path))[0]
    rows = []

    def leaf(label, products, occurrences, location):
        # Solids of the product itself, in its own coordinates.
        whole = XCAFDoc_ShapeTool.GetShape_s(label)
        for solid in explore(whole, TopAbs_SOLID):
            own = colour_of(colours, solid)
            if own == "-":
                own = colour_of(colours, whole)
            faces = {}
            for f in explore(solid, TopAbs_FACE):
                c = colour_of(colours, f)
                if c != "-":
                    faces[c] = faces.get(c, 0) + 1
            placed = solid.Moved(location)
            v, a, box = GProp_GProps(), GProp_GProps(), Bnd_Box()
            BRepGProp.VolumeProperties_s(placed, v, 1e-12)
            BRepGProp.SurfaceProperties_s(placed, a, 1e-12)
            BRepBndLib.AddOptimal_s(placed, box, False, False)
            c = v.CentreOfMass()
            corners = box.CornerMin(), box.CornerMax()
            gap = box.GetGap()
            lo, hi = [[p.X(), p.Y(), p.Z()] for p in corners]
            numbers = lambda xs: ",".join(repr(x) for x in xs)
            rows.append(
                [
                    stem,
                    digest,
                    "/".join(products),
                    "/".join(occurrences),
                    str(int(BRepCheck_Analyzer(placed).IsValid())),
                    repr(v.Mass()),
                    repr(a.Mass()),
                    numbers([c.X(), c.Y(), c.Z()]),
                    numbers([x + gap for x in lo] + [x - gap for x in hi]),
                    own,
                    ";".join("%s*%d" % kv for kv in sorted(faces.items())) or "-",
                ]
            )

    def walk(label, products, occurrences, location):
        products = products + [name_of(label)]
        if not XCAFDoc_ShapeTool.IsAssembly_s(label):
            leaf(label, products, occurrences, location)
            return
        components = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetComponents_s(label, components)
        for i in range(1, components.Length() + 1):
            c = components.Value(i)
            target = TDF_Label()
            assert XCAFDoc_ShapeTool.GetReferredShape_s(c, target)
            inner = location.Multiplied(XCAFDoc_ShapeTool.GetLocation_s(c))
            walk(target, products, occurrences + [name_of(c)], inner)

    free = TDF_LabelSequence()
    shapes.GetFreeShapes(free)
    for i in range(1, free.Length() + 1):
        walk(free.Value(i), [], [], TopLoc_Location())
    return rows


# --- fixtures -----------------------------------------------------------------


def placed(angle, axis, offset):
    turn, shift = gp_Trsf(), gp_Trsf()
    turn.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*axis)), angle)
    shift.SetTranslation(gp_Vec(*offset))
    return TopLoc_Location(shift.Multiplied(turn))


def rgb(r, g, b):
    return Quantity_Color(r, g, b, Quantity_TOC_sRGB)


def wheel():
    return parts.cut(parts.cyl(parts.ax(0, 0, 0), 0.05, 0.02), parts.cyl(parts.ax(0, 0, -0.01), 0.01, 0.04))


def cart():
    """A deck on two axles; each axle a rod with two wheels (one part)."""
    doc = document()
    shapes = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    colours = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())

    def part(shape, name, colour=None):
        label = shapes.AddShape(shape, False)
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name))
        if colour is not None:
            colours.SetColor(label, colour, XCAFDoc_ColorSurf)
        return label

    def assembly(name, members):
        label = shapes.NewShape()
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name))
        for target, own, location in members:
            c = shapes.AddComponent(label, target, location)
            TDataStd_Name.Set_s(c, TCollection_ExtendedString(own))
        return label

    w = wheel()
    w_label = part(w, "wheel", rgb(0.2, 0.2, 0.25))
    tread = parts.faces_of(w)[0]
    colours.SetColor(shapes.AddSubShape(w_label, tread), rgb(0.9, 0.1, 0.0), XCAFDoc_ColorSurf)
    rod = part(parts.cyl(parts.ax(0, 0, 0), 0.01, 0.2), "rod")
    axle = assembly(
        "axle",
        [
            (rod, "rod", TopLoc_Location()),
            (w_label, "left", placed(0.0, (0, 0, 1), (0, 0, -0.02))),
            (w_label, "right", placed(math.pi, (1, 0, 0), (0, 0, 0.22))),
        ],
    )
    deck = part(parts.holed_bracket(), "deck", rgb(0.0, 0.5, 1.0))
    assembly(
        "cart",
        [
            (deck, "deck", placed(0.3, (1, 2, 3), (0.05, 0.02, 0.08))),
            (axle, "front", placed(-0.5 * math.pi, (1, 0, 0), (0.3, 0, 0))),
            (axle, "rear", placed(-0.5 * math.pi, (1, 0.1, 0), (-0.1, 0.01, 0.02))),
        ],
    )
    shapes.UpdateAssemblies()
    return doc


def write_document(path, doc, unit):
    writer = STEPCAFControl_Writer()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    Interface_Static.SetCVal_s("write.step.unit", unit)
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    Interface_Static.SetIVal_s("write.surfacecurve.mode", 0)
    Interface_Static.SetIVal_s("write.step.assembly", 1)
    writer.SetColorMode(True)
    writer.SetNameMode(True)
    assert writer.Transfer(doc, STEPControl_AsIs)
    assert writer.Write(path) == IFSelect_RetDone
    with open(path, encoding="latin-1") as f:
        text = f.read()
    text = re.sub(r"(FILE_NAME\('[^']*',)'[^']*'", r"\1'" + parts.FIXED_STAMP + "'", text, count=1)
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        f.write(text)


def copies():
    """One block placed three times in a compound: OpenCascade's plain writer."""
    b = parts.box(0, 0, 0, 0.03, 0.02, 0.01)
    at = [placed(0.0, (0, 0, 1), (0, 0, 0)), placed(1.0, (0, 1, 1), (0.1, 0, 0)), placed(2.0, (1, 0, 0), (0, 0.1, 0.05))]
    return parts.compound(*(b.Moved(l) for l in at))


def turned_relations(text):
    """Each relationship written from the assembly to the component, items too."""

    def edit(_, body):
        if "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" in body:
            return re.sub(r"(RELATIONSHIP\('[^']*','[^']*',)(#\d+),(#\d+)", r"\1\3,\2", parts.flat(body), count=1)
        return exchanged(body)

    return parts.rewrite(text, edit)


def exchanged(body):
    if parts.entity(body) != "ITEM_DEFINED_TRANSFORMATION":
        return None
    a = parts.args(parts.flat(body))
    return "ITEM_DEFINED_TRANSFORMATION(%s,%s,%s,%s)" % (a[0], a[1], a[3], a[2])


def swapped_items(text):
    """Only the two placements exchanged: each belongs to the other representation."""
    return parts.rewrite(text, lambda _, body: exchanged(body))


EDITS = [("cart_turned_relations", "cart", turned_relations), ("cart_swapped_items", "cart", swapped_items)]


def record(paths, out):
    rows = [COLUMNS]
    for p in paths:
        rows += read(p)
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.writelines("\t".join(r) + "\n" for r in rows)
    print(len(rows) - 1, "solid occurrences in", len(paths), "files")


def main():
    if sys.argv[1] == "read":
        record(sorted(glob.glob(os.path.join(sys.argv[2], "*.step"))), sys.argv[3])
        return
    out = sys.argv[2] if len(sys.argv) > 2 else "crates/kstep/tests/fixtures/assembly"
    os.makedirs(out, exist_ok=True)
    write_document(os.path.join(out, "cart.step"), cart(), "MM")
    parts.write_fixture(os.path.join(out, "copies.step"), copies(), "AP214IS", "M", False)
    names = ["cart", "copies"]
    for name, source, edit in EDITS:
        with open(os.path.join(out, source + ".step"), encoding="latin-1") as f:
            text = edit(f.read())
        with open(os.path.join(out, name + ".step"), "w", encoding="latin-1", newline="\n") as f:
            f.write(text)
        names.append(name)
    record([os.path.join(out, n + ".step") for n in names], os.path.join(out, "manifest.tsv"))


if __name__ == "__main__":
    main()
