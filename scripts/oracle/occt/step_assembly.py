#!/usr/bin/env python3
"""Assemblies, names and colours in STEP files, as OpenCascade sees them.

Dev-time only (not a CI or repository dependency):

    occt-python scripts/oracle/occt/step_assembly.py make [OUT_DIR]
    occt-python scripts/oracle/occt/step_assembly.py read DIR OUT.tsv
    occt-python scripts/oracle/occt/step_assembly.py mapped DIR

`make` writes the fixtures `crates/kstep/tests/fixtures/assembly/*.step` with
OpenCascade's document writer (`STEPCAFControl_Writer`: names, colours, nested
and shared components) and its plain writer (a compound of located copies),
edits some of them by text (`EDITS`), and records in `manifest.tsv` what
OpenCascade reads back. `read` records the same of every `DIR/*.step`, files
written by `crates/kstep` (`tests::assembly::write_documents`). `mapped` rewrites only the two files
derived from `DIR/cart.step` that place components by `MAPPED_ITEM`, and
compares the solids OpenCascade's plain reader finds in them with the cart's
(`make` does so as well; it writes the styles in an order that varies).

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
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader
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


PAINT = {"left": (0, 1, 0), "rod": (1, 1, 0), "rear": (1, 0, 1), "deck": (0.5, 0, 0)}


def painted():
    """The cart with colours of single occurrences besides those of its parts."""
    doc = cart()
    shapes = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    colours = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
    labels = TDF_LabelSequence()
    shapes.GetShapes(labels)
    for i in range(1, labels.Length() + 1):
        components = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetComponents_s(labels.Value(i), components)
        for k in range(1, components.Length() + 1):
            colour = PAINT.get(name_of(components.Value(k)))
            if colour is not None:
                colours.SetColor(components.Value(k), rgb(*colour), XCAFDoc_ColorSurf)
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


def mapped(text, occurrences):
    """Every placement as a `MAPPED_ITEM` of the assembly's representation, with or without its occurrence."""
    entities = dict((i, parts.flat(b)) for i, b in re.findall(r"(?ms)^(#\d+) = (.*?);$", text))
    items, gone, new = {}, set(), []
    fresh = max(int(i[1:]) for i in entities)
    for i, body in entities.items():
        if not body.startswith("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"):
            continue
        relation, shape = re.findall(r"#\d+", body)
        child, parent = re.search(r"RELATIONSHIP\('[^']*','[^']*',(#\d+),(#\d+)", entities[relation]).groups()
        transformation = re.search(r"TRANSFORMATION\((#\d+)", entities[relation]).group(1)
        target = parts.args(entities[transformation])[3]
        # The world placement every representation of OpenCascade's lists first.
        own = re.findall(r"#\d+", entities[child])[0]
        usage = re.findall(r"#\d+", entities[shape])[-1]
        name = parts.args(entities[usage])[1]
        new.append("#%d = REPRESENTATION_MAP(%s,%s);" % (fresh + 1, own, child))
        new.append("#%d = MAPPED_ITEM(%s,#%d,%s);" % (fresh + 2, name, fresh + 1, target))
        items.setdefault(parent, []).append("#%d" % (fresh + 2))
        fresh += 2
        gone |= {i, relation, transformation} | (set() if occurrences else {shape, usage})

    def edit(i, body):
        if i in items:
            # Not the targets: OpenCascade would move everything by the last placement listed.
            return re.sub(r"\((#\d+)[^()]*\)", lambda m: "(%s,%s)" % (m[1], ",".join(items[i])), parts.flat(body), count=1)
        return None

    lines = re.sub(r"(?ms)^(#\d+) = (.*?);\n", lambda m: "" if m[1] in gone else "%s = %s;\n" % (m[1], edit(m[1], m[2]) or m[2]), text)
    end = lines.rindex("ENDSEC;")
    return lines[:end] + "\n".join(new) + "\n" + lines[end:]


EDITS = [("cart_turned_relations", "cart", turned_relations), ("cart_swapped_items", "cart", swapped_items)]
MAPPED = [("cart_mapped", True), ("cart_mapped_alone", False)]


def solids(path):
    """Volume and centroid of each solid as OpenCascade's plain reader places it."""
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    assert reader.ReadFile(path) == IFSelect_RetDone, path
    reader.TransferRoots()
    out = []
    for i in range(1, reader.NbShapes() + 1):
        for solid in explore(reader.Shape(i), TopAbs_SOLID):
            v = GProp_GProps()
            BRepGProp.VolumeProperties_s(solid, v, 1e-12)
            c = v.CentreOfMass()
            out.append((v.Mass(), c.X(), c.Y(), c.Z()))
    return sorted(out, key=lambda r: [round(x, 9) for x in r])


def write_mapped(out):
    """The mapped forms of the cart, which place its solids where the cart does.

    The document reader (`read`) crashes on them, so they have no rows of
    their own in the manifest; the plain reader is asked instead.
    """
    source = os.path.join(out, "cart.step")
    with open(source, encoding="latin-1") as f:
        text = f.read()
    expected = solids(source)
    for name, occurrences in MAPPED:
        path = os.path.join(out, name + ".step")
        with open(path, "w", encoding="latin-1", newline="\n") as f:
            f.write(mapped(text, occurrences))
        found = solids(path)
        near = lambda a, b: all(abs(x - y) < 1e-12 for x, y in zip(a, b))
        rest = list(found)
        for solid in expected:
            rest.remove(next(f for f in rest if near(f, solid)))
        # Without occurrences every product is a root as well: the deck, the
        # axle with its three solids, the rod and the wheel, where they are made.
        assert len(rest) == (0 if occurrences else 6), (name, len(rest))
        print(name, "places the solids of the cart;", len(rest), "more from products as roots", flush=True)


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
    if sys.argv[1] == "mapped":
        write_mapped(sys.argv[2])
        return
    out = sys.argv[2] if len(sys.argv) > 2 else "crates/kstep/tests/fixtures/assembly"
    os.makedirs(out, exist_ok=True)
    write_document(os.path.join(out, "cart.step"), cart(), "MM")
    write_document(os.path.join(out, "cart_painted.step"), painted(), "MM")
    parts.write_fixture(os.path.join(out, "copies.step"), copies(), "AP214IS", "M", False)
    names = ["cart", "cart_painted", "copies"]
    for name, source, edit in EDITS:
        with open(os.path.join(out, source + ".step"), encoding="latin-1") as f:
            text = edit(f.read())
        with open(os.path.join(out, name + ".step"), "w", encoding="latin-1", newline="\n") as f:
            f.write(text)
        names.append(name)
    write_mapped(out)
    record([os.path.join(out, n + ".step") for n in names], os.path.join(out, "manifest.tsv"))


if __name__ == "__main__":
    main()
