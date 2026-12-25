#!/usr/bin/env python3
"""Generate the OpenCascade import-breadth STEP fixtures for `crates/kstep`.

Dev-time only (not a CI or repository dependency). Run with the OCCT oracle
wrapper:

    occt-python scripts/oracle/occt/step_import_fixtures.py [OUT_DIR]

OUT_DIR defaults to `crates/kstep/tests/fixtures/import`. OpenCascade builds
solids of the classes the kernel's own corpus covers (its own fillets and
chamfers, thick solids, mirrored copies, cavities, several solids per file,
full and partial revolves, elbows of torus pieces and cylinders, faces split
at their seams), writes each with `STEPControl_Writer` under a chosen schema
(AP203, AP214, AP242) and length unit (metre, millimetre, inch), and the
`FILE_NAME` time stamp is fixed so regeneration is reproducible.

Some fixtures are text edits of an OpenCascade file that keep the solid
(`EDITS`): the degree as plane-angle unit, the solid under a
`MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, every face bound reversed, every
edge reversed, planes turned over with `same_sense` flipped, and seams
written as two edges on one line. Every file (edited ones included) is
re-read by OCCT; `manifest.tsv` records OCCT's verdict, solid count, volume,
area, centroid and counts, so OCCT itself confirms an edit kept the solid.

`manifest.tsv` columns: OCCT's `valid` verdict (0 for the files OCCT itself
rejects, `OCCT_REJECTS`, which the kernel must refuse too), solids, volume and
area (integrated to 1e-12, see `precise`), OCCT's face/edge/vertex/seam
counts, centroid. Regeneration is byte-identical except `thick_box_arc`,
whose entity order OCCT's offset algorithm does not fix (same solid).

Only results whose faces are planes, cylinders, cones, spheres and tori are
kept (`assert_analytic`); a builder producing anything else fails loudly.
"""

import math
import os
import re
import sys

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepOffset import BRepOffset_Skin
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GC import GC_MakeArcOfCircle, GC_MakeSegment
from OCP.GeomAbs import (
    GeomAbs_Arc,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Intersection,
    GeomAbs_Plane,
    GeomAbs_Sphere,
    GeomAbs_Torus,
)
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideClosed, ShapeUpgrade_ShapeDivideClosedEdges
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.TopTools import TopTools  # noqa: F401
from OCP.OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_step import check_file  # noqa: E402
from step_section_cases import SECTIONS, SESSION

FIXED_STAMP = "2026-01-01T00:00:00"
ANALYTIC = {GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Cone, GeomAbs_Sphere, GeomAbs_Torus}


def ax(x, y, z, dx=0.0, dy=0.0, dz=1.0):
    return gp_Ax2(gp_Pnt(x, y, z), gp_Dir(dx, dy, dz))


def box(x, y, z, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


def cyl(a, r, h):
    return BRepPrimAPI_MakeCylinder(a, r, h).Shape()


def sphere(x, y, z, r):
    return BRepPrimAPI_MakeSphere(ax(x, y, z), r).Shape()


def boolean(kind, a, b):
    op = kind(a, b)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def cut(a, b):
    return boolean(BRepAlgoAPI_Cut, a, b)


def fuse(a, b):
    return boolean(BRepAlgoAPI_Fuse, a, b)


def common(a, b):
    return boolean(BRepAlgoAPI_Common, a, b)


def compound(*shapes):
    comp = TopoDS_Compound()
    builder = BRep_Builder()
    builder.MakeCompound(comp)
    for s in shapes:
        builder.Add(comp, s)
    return comp


def edges_of(shape):
    out = []
    exp = TopExp_Explorer(shape, TopAbs_EDGE)
    while exp.More():
        e = TopoDS.Edge(exp.Current())
        if not any(e.IsSame(o) for o in out):
            out.append(e)
        exp.Next()
    return out


def faces_of(shape):
    out = []
    exp = TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        out.append(TopoDS.Face(exp.Current()))
        exp.Next()
    return out


def mid(edge):
    curve = BRep_Tool.Curve_s(edge, 0.0, 1.0)
    t0, t1 = BRep_Tool.Range_s(edge)
    p = curve.Value(0.5 * (t0 + t1))
    return p.X(), p.Y(), p.Z()


def pick(shape, wanted):
    """Edges whose mid point satisfies `wanted(x, y, z)`."""
    return [e for e in edges_of(shape) if not BRep_Tool.Degenerated_s(e) and wanted(*mid(e))]


def near(a, b):
    return abs(a - b) < 1e-9


def fillet(shape, r, edges):
    op = BRepFilletAPI_MakeFillet(shape)
    for e in edges:
        op.Add(r, e)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def chamfer(shape, d, edges):
    op = BRepFilletAPI_MakeChamfer(shape)
    for e in edges:
        op.Add(d, e)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def thick(shape, open_faces, offset, join):
    faces = TopTools_ListOfShape()
    for f in open_faces:
        faces.Append(f)
    op = BRepOffsetAPI_MakeThickSolid()
    op.MakeThickSolidByJoin(shape, faces, offset, 1e-7, BRepOffset_Skin, False, False, join)
    op.Build()
    assert op.IsDone()
    return op.Shape()


def top_face(shape, z):
    """The planar face whose centre lies at height `z`."""
    for f in faces_of(shape):
        s = BRepAdaptor_Surface(f)
        if s.GetType() == GeomAbs_Plane:
            u0, u1, v0, v1 = s.FirstUParameter(), s.LastUParameter(), s.FirstVParameter(), s.LastVParameter()
            p = s.Value(0.5 * (u0 + u1), 0.5 * (v0 + v1))
            if near(p.Z(), z) and abs(s.Plane().Axis().Direction().Z()) > 0.999:
                return f
    raise AssertionError("no face at z = %r" % z)


def mirrored(shape, origin, normal):
    trsf = gp_Trsf()
    trsf.SetMirror(gp_Ax2(gp_Pnt(*origin), gp_Dir(*normal)))
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def rotated(shape, angle, axis, offset):
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*axis)), angle)
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(*offset))
    return BRepBuilderAPI_Transform(shape, shift.Multiplied(trsf), True).Shape()


def polygon_face(points):
    poly = BRepBuilderAPI_MakePolygon()
    for x, y, z in points:
        poly.Add(gp_Pnt(x, y, z))
    poly.Close()
    return BRepBuilderAPI_MakeFace(poly.Wire()).Face()


def l_prism():
    face = polygon_face([(0, 0, 0), (0.08, 0, 0), (0.08, 0.02, 0), (0.03, 0.02, 0), (0.03, 0.06, 0), (0, 0.06, 0)])
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, 0.025)).Shape()


# --- the solids -------------------------------------------------------------


def fillet_box_edges():
    """Three edges of a box meeting at a corner filleted: cylinders and a sphere."""
    b = box(0, 0, 0, 0.1, 0.08, 0.06)
    corner = pick(b, lambda x, y, z: (near(x, 0.1) + near(y, 0.08) + near(z, 0.06)) == 2)
    return fillet(b, 0.01, corner)


def chamfer_box():
    b = box(0, 0, 0, 0.1, 0.08, 0.06)
    return chamfer(b, 0.008, pick(b, lambda x, y, z: near(z, 0.06)))


def cylinder_rims():
    """A cylinder with its top rim chamfered (a cone) and bottom rim filleted (a torus)."""
    c = cyl(ax(0.01, 0.02, 0), 0.03, 0.05)
    top = pick(c, lambda x, y, z: near(z, 0.05))
    c = chamfer(c, 0.004, top)
    bottom = pick(c, lambda x, y, z: near(z, 0.0))
    return fillet(c, 0.006, bottom)


def drilled_plate_rims():
    """A plate with a bore whose two rims are chamfered (two cone faces)."""
    p = cut(box(-0.04, -0.03, 0, 0.08, 0.06, 0.012), cyl(ax(0, 0, -0.01), 0.008, 0.04))
    rims = pick(p, lambda x, y, z: (near(z, 0) or near(z, 0.012)) and math.hypot(x, y) < 0.01)
    assert len(rims) == 2
    return chamfer(p, 0.002, rims)


def rounded_block():
    """A box with every edge filleted: cylinders and sphere-octant corners."""
    b = box(-0.03, -0.02, -0.01, 0.06, 0.04, 0.02)
    return fillet(b, 0.004, edges_of(b))


def thick_box_open():
    b = box(0, 0, 0, 0.1, 0.08, 0.05)
    return thick(b, [top_face(b, 0.05)], -0.005, GeomAbs_Intersection)


def thick_box_arc():
    """Outward thick wall with rounded (arc) joins: cylinders and spheres."""
    b = box(0, 0, 0, 0.06, 0.05, 0.04)
    return thick(b, [top_face(b, 0.04)], 0.004, GeomAbs_Arc)


def thick_cup():
    c = cyl(ax(0, 0, 0), 0.03, 0.05)
    return thick(c, [top_face(c, 0.05)], -0.003, GeomAbs_Intersection)


def box_sphere_cavity():
    return cut(box(0, 0, 0, 0.1, 0.1, 0.1), sphere(0.05, 0.05, 0.05, 0.03))


def block_two_cavities():
    b = box(0, 0, 0, 0.2, 0.1, 0.1)
    b = cut(b, box(0.02, 0.02, 0.02, 0.05, 0.06, 0.06))
    return cut(b, cyl(ax(0.14, 0.05, 0.03), 0.02, 0.04))


def three_solids():
    """A sphere, a torus and a frustum with a spherical cavity, side by side."""
    return compound(
        sphere(0, 0, 0, 0.02),
        BRepPrimAPI_MakeTorus(ax(0.1, 0, 0, 0, 1, 0), 0.03, 0.01).Shape(),
        cut(BRepPrimAPI_MakeCone(ax(0.2, 0, 0), 0.03, 0.015, 0.05).Shape(), sphere(0.2, 0, 0.02, 0.008)),
    )


def profile_face(points_and_arcs):
    """A planar face in the xz plane from line segments and three-point arcs."""
    wire = BRepBuilderAPI_MakeWire()
    for piece in points_and_arcs:
        pts = [gp_Pnt(x, 0, z) for x, z in piece]
        if len(pts) == 2:
            wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeSegment(pts[0], pts[1]).Value()).Edge())
        else:
            wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(pts[0], pts[1], pts[2]).Value()).Edge())
    return BRepBuilderAPI_MakeFace(wire.Wire()).Face()


def knob_profile():
    """Off-axis profile: lines and an arc (revolves into a ring with a torus bead)."""
    c, r = (0.04, 0.02), 0.01
    return profile_face(
        [
            ((0.02, 0.0), (0.05, 0.0)),
            ((0.05, 0.0), (0.05, 0.01)),
            ((0.05, 0.01), (c[0] + r * math.cos(math.pi / 4), c[1] + r * math.sin(math.pi / 4)), (0.04, 0.03)),
            ((0.04, 0.03), (0.02, 0.03)),
            ((0.02, 0.03), (0.02, 0.0)),
        ]
    )


def revolve_full():
    return BRepPrimAPI_MakeRevol(knob_profile(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))).Shape()


def revolve_partial():
    return BRepPrimAPI_MakeRevol(knob_profile(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 1.5 * math.pi).Shape()


def elbow():
    """A tube: straight run, quarter bend (torus pieces), straight run."""
    ro, ri, bend = 0.012, 0.008, 0.05

    def disc(r):
        circ = gp_Circ(ax(0, 0, 0), r)
        edge = BRepBuilderAPI_MakeEdge(circ).Edge()
        return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire()).Face()

    def solid(r):
        run = BRepPrimAPI_MakePrism(disc(r), gp_Vec(0, 0, 0.04)).Shape()
        # Bend about the line x = bend, z = 0.04 (parallel to y), toward +x.
        top = rotated(disc(r), 0.0, (0, 0, 1), (0, 0, 0.04))
        arc = BRepPrimAPI_MakeRevol(top, gp_Ax1(gp_Pnt(bend, 0, 0.04), gp_Dir(0, 1, 0)), 0.5 * math.pi).Shape()
        out = rotated(disc(r), 0.5 * math.pi, (0, 1, 0), (bend, 0, 0.04 + bend))
        tail = BRepPrimAPI_MakePrism(out, gp_Vec(0.03, 0, 0)).Shape()
        return fuse(fuse(run, arc), tail)

    return cut(solid(ro), solid(ri))


def split_cylinder():
    """A tube whose closed faces and closed edges are split, as systems without seams write them."""
    t = cut(cyl(ax(0, 0, 0), 0.03, 0.04), cyl(ax(0, 0, -0.01), 0.015, 0.06))
    faces = ShapeUpgrade_ShapeDivideClosed(t)
    faces.SetNbSplitPoints(1)
    faces.Perform()
    edges = ShapeUpgrade_ShapeDivideClosedEdges(faces.Result())
    edges.SetNbSplitPoints(1)
    edges.Perform()
    return edges.Result()


def split_sphere_zone():
    z = common(sphere(0, 0, 0, 0.03), box(-1, -1, -0.01, 2, 2, 0.03))
    faces = ShapeUpgrade_ShapeDivideClosed(z)
    faces.SetNbSplitPoints(2)
    faces.Perform()
    return faces.Result()


def holed_bracket():
    """The schema and unit reference part: an L prism with a bore and a filleted corner."""
    p = l_prism()
    p = cut(p, cyl(ax(0.015, 0.045, -0.01), 0.006, 0.05))
    return fillet(p, 0.004, pick(p, lambda x, y, z: near(x, 0.08) and near(y, 0.02)))


def mirrored_bracket():
    return mirrored(holed_bracket(), (0.1, 0, 0), (1, 0.3, 0))


def mirrored_rims():
    return mirrored(cylinder_rims(), (0, 0, 0.1), (0.2, 0, 1))


def tilted_rounded_block():
    return rotated(rounded_block(), 0.6, (1, 2, 3), (0.1, -0.05, 0.2))


def open_box_shell():
    """Five faces of a box as an open shell (no solid: a surface model)."""
    from OCP.TopoDS import TopoDS_Shell

    b = box(0, 0, 0, 0.05, 0.04, 0.03)
    shell = TopoDS_Shell()
    builder = BRep_Builder()
    builder.MakeShell(shell)
    keep = top_face(b, 0.03)
    for f in faces_of(b):
        if not f.IsSame(keep):
            builder.Add(shell, f)
    return shell


MM, INCH = "MM", "INCH"

# Solid counts other than one.
SOLIDS = {"three_solids": 3}

# (name, schema, unit, pcurves, builder)
FIXTURES = [
    ("fillet_box_edges", "AP214IS", "M", False, fillet_box_edges),
    ("chamfer_box", "AP214IS", "M", False, chamfer_box),
    ("cylinder_rims", "AP214IS", "M", True, cylinder_rims),
    ("drilled_plate_rims", "AP214IS", "M", False, drilled_plate_rims),
    ("rounded_block", "AP214IS", "M", False, rounded_block),
    ("tilted_rounded_block", "AP214IS", "M", False, tilted_rounded_block),
    ("thick_box_open", "AP214IS", "M", False, thick_box_open),
    ("thick_box_arc", "AP214IS", "M", False, thick_box_arc),
    ("thick_cup", "AP214IS", "M", False, thick_cup),
    ("box_sphere_cavity", "AP214IS", "M", True, box_sphere_cavity),
    ("block_two_cavities", "AP214IS", "M", False, block_two_cavities),
    ("three_solids", "AP214IS", "M", False, three_solids),
    ("revolve_full", "AP214IS", "M", False, revolve_full),
    ("revolve_partial", "AP214IS", "M", False, revolve_partial),
    ("elbow", "AP214IS", "M", False, elbow),
    ("split_cylinder", "AP214IS", "M", False, split_cylinder),
    ("split_sphere_zone", "AP214IS", "M", False, split_sphere_zone),
    ("mirrored_bracket", "AP214IS", "M", False, mirrored_bracket),
    ("mirrored_rims", "AP214IS", "M", False, mirrored_rims),
    ("bracket_ap203", "AP203", "M", False, holed_bracket),
    ("bracket_ap214", "AP214IS", "M", False, holed_bracket),
    ("bracket_ap242", "AP242DIS", "M", False, holed_bracket),
    ("bracket_mm", "AP214IS", MM, False, holed_bracket),
    ("bracket_inch", "AP214IS", INCH, False, holed_bracket),
    ("open_box_shell", "AP214IS", "M", False, open_box_shell),
]

# Text edits of a fixture that keep its solid: (name, source, edit).


def precise(path, r):
    """Volume, area and centroid integrated to relative accuracy 1e-12.

    `BRepGProp`'s default adaptive integration stops near 1e-9 on blended
    faces (`thick_box_arc` moves by 1.3e-9); the manifest records these.
    """
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    assert reader.ReadFile(path) == IFSelect_RetDone
    reader.TransferRoots()
    shape = reader.OneShape()
    vprops, sprops = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, vprops, 1e-12)
    BRepGProp.SurfaceProperties_s(shape, sprops, 1e-12)
    c = vprops.CentreOfMass()
    r["volume"], r["area"], r["centroid"] = vprops.Mass(), sprops.Mass(), [c.X(), c.Y(), c.Z()]


def assert_analytic(name, shape):
    for f in faces_of(shape):
        kind = BRepAdaptor_Surface(f).GetType()
        assert kind in ANALYTIC, (name, kind)


def write_fixture(path, shape, schema, unit, pcurves, session="M"):
    writer = STEPControl_Writer()  # constructing first initializes the statics
    Interface_Static.SetCVal_s("xstep.cascade.unit", session)
    Interface_Static.SetCVal_s("write.step.unit", unit)
    Interface_Static.SetCVal_s("write.step.schema", schema)
    Interface_Static.SetIVal_s("write.surfacecurve.mode", 1 if pcurves else 0)
    assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
    assert writer.Write(path) == IFSelect_RetDone
    with open(path, encoding="latin-1") as f:
        text = f.read()
    text = re.sub(r"(FILE_NAME\('[^']*',)'[^']*'", r"\1'" + FIXED_STAMP + "'", text, count=1)
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        f.write(text)


# --- text edits ---------------------------------------------------------------


def instances(text):
    """`{id: (start, end, body)}` of the data section; bodies may span lines."""
    out = {}
    for m in re.finditer(r"^#(\d+) = (.*?);\s*$", text, flags=re.M | re.S):
        out[int(m.group(1))] = (m.start(2), m.end(2), m.group(2))
    return out


def rewrite(text, fn):
    """Replace each instance body by `fn(id, body)` (unchanged when it returns None)."""
    pieces, last = [], 0
    for m in re.finditer(r"^#(\d+) = (.*?);[ \t]*$", text, flags=re.M | re.S):
        new = fn(int(m.group(1)), m.group(2))
        if new is not None:
            pieces.append(text[last : m.start(2)])
            pieces.append(new)
            last = m.end(2)
    pieces.append(text[last:])
    return "".join(pieces)


def flat(body):
    return re.sub(r"\s+", "", body)


def args(body):
    """Top-level arguments of `NAME(a,b,...)` (body already flattened)."""
    inner = body[body.index("(") + 1 : body.rindex(")")]
    out, depth, cur, quoted = [], 0, "", False
    for ch in inner:
        if ch == "'":
            quoted = not quoted
        if not quoted and ch == "(":
            depth += 1
        if not quoted and ch == ")":
            depth -= 1
        if not quoted and depth == 0 and ch == ",":
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return out


def entity(body):
    return flat(body).split("(", 1)[0]


def flip(b):
    return ".F." if b == ".T." else ".T."


def degrees(text):
    """Declare the degree as plane-angle unit and convert cone semi-angles."""
    radian = "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )"
    assert text.count(radian) == 1
    top = max(int(n) for n in re.findall(r"^#(\d+) =", text, flags=re.M))
    factor, exponents, si = top + 1, top + 2, top + 3
    text = text.replace(
        radian,
        "( CONVERSION_BASED_UNIT('DEGREE',#%d) NAMED_UNIT(#%d) PLANE_ANGLE_UNIT() )" % (factor, exponents),
    )

    def cone(i, body):
        if entity(body) != "CONICAL_SURFACE":
            return None
        a = args(flat(body))
        return "CONICAL_SURFACE(%s,%s,%s,%r)" % (a[0], a[1], a[2], float(a[3]) * 180.0 / math.pi)

    text = rewrite(text, cone)
    extra = (
        "#%d = PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(%r),#%d);\n"
        "#%d = DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
        "#%d = %s;\n" % (factor, math.pi / 180.0, si, exponents, si, radian)
    )
    return text.replace("ENDSEC;\nEND-ISO-10303-21;", extra + "ENDSEC;\nEND-ISO-10303-21;", 1)


def surface_rep(text):
    """The solid under a MANIFOLD_SURFACE_SHAPE_REPRESENTATION."""
    assert text.count("ADVANCED_BREP_SHAPE_REPRESENTATION") == 1
    return text.replace("ADVANCED_BREP_SHAPE_REPRESENTATION", "MANIFOLD_SURFACE_SHAPE_REPRESENTATION")


def reversed_bounds(text):
    """Every face bound reversed: orientation flipped, edge list reversed, every use flipped."""
    inst = instances(text)
    loops = {}
    for i, (_, _, body) in inst.items():
        if entity(body) in ("FACE_BOUND", "FACE_OUTER_BOUND"):
            a = args(flat(body))
            loops[int(a[1][1:])] = None
    uses = set()

    def edit(i, body):
        name = entity(body)
        if name in ("FACE_BOUND", "FACE_OUTER_BOUND"):
            a = args(flat(body))
            return "%s(%s,%s,%s)" % (name, a[0], a[1], flip(a[2]))
        if name == "EDGE_LOOP" and i in loops:
            a = args(flat(body))
            refs = a[1][1:-1].split(",")
            uses.update(int(r[1:]) for r in refs)
            return "EDGE_LOOP(%s,(%s))" % (a[0], ",".join(reversed(refs)))
        return None

    text = rewrite(text, edit)

    def edge(i, body):
        if i in uses and entity(body) == "ORIENTED_EDGE":
            a = args(flat(body))
            return "ORIENTED_EDGE(%s,%s,%s,%s,%s)" % (a[0], a[1], a[2], a[3], flip(a[4]))
        return None

    return rewrite(text, edge)


def reversed_edges(text):
    """Every EDGE_CURVE runs the other way (ends swapped, same_sense flipped); uses flip."""

    def edit(i, body):
        name = entity(body)
        if name == "EDGE_CURVE":
            a = args(flat(body))
            return "EDGE_CURVE(%s,%s,%s,%s,%s)" % (a[0], a[2], a[1], a[3], flip(a[4]))
        if name == "ORIENTED_EDGE":
            a = args(flat(body))
            return "ORIENTED_EDGE(%s,%s,%s,%s,%s)" % (a[0], a[1], a[2], a[3], flip(a[4]))
        return None

    return rewrite(text, edit)


def turned_planes(text):
    """Every plane's placement turned over (z negated) with its faces' same_sense flipped."""
    inst = instances(text)
    planes, axes = {}, {}
    for i, (_, _, body) in inst.items():
        if entity(body) == "PLANE":
            planes[i] = int(args(flat(body))[1][1:])
    for i, (_, _, body) in inst.items():
        if entity(body) == "AXIS2_PLACEMENT_3D" and i in planes.values():
            axes[i] = args(flat(body))
    top = max(inst)
    extra, new_axes = [], {}
    for k, (i, a) in enumerate(sorted(axes.items())):
        z = inst[int(a[2][1:])][2]
        comps = args(flat(z))[1][1:-1].split(",")
        neg = ",".join(repr(-float(c)) if float(c) != 0.0 else "0." for c in comps)
        d = top + 1 + k
        extra.append("#%d = DIRECTION('',(%s));\n" % (d, neg))
        new_axes[i] = d

    def edit(i, body):
        name = entity(body)
        if name == "AXIS2_PLACEMENT_3D" and i in new_axes:
            a = args(flat(body))
            return "AXIS2_PLACEMENT_3D(%s,%s,#%d,%s)" % (a[0], a[1], new_axes[i], a[3])
        if name == "ADVANCED_FACE":
            a = args(flat(body))
            if int(a[2][1:]) in planes:
                return "ADVANCED_FACE(%s,%s,%s,%s)" % (a[0], a[1], a[2], flip(a[3]))
        return None

    # A placement shared with something other than a plane would move it too.
    for i, (_, _, body) in inst.items():
        if entity(body) not in ("PLANE",):
            for r in re.findall(r"#(\d+)", flat(body)):
                assert int(r) not in new_axes or entity(body) == "PLANE", (i, body)
    text = rewrite(text, edit)
    return text.replace("ENDSEC;\nEND-ISO-10303-21;", "".join(extra) + "ENDSEC;\nEND-ISO-10303-21;", 1)


def split_seams(text):
    """Each seam (an EDGE_CURVE used twice by one face) written as two EDGE_CURVEs on one curve."""
    inst = instances(text)
    oriented = {}
    for i, (_, _, body) in inst.items():
        if entity(body) == "ORIENTED_EDGE":
            oriented[i] = int(args(flat(body))[3][1:])
    seams = {}
    for i, (_, _, body) in inst.items():
        if entity(body) != "EDGE_LOOP":
            continue
        refs = [int(r[1:]) for r in args(flat(body))[1][1:-1].split(",")]
        seen = {}
        for r in refs:
            e = oriented[r]
            if e in seen:
                seams.setdefault(e, []).append(r)
            seen[e] = r
    top = max(inst)
    extra, clone = [], {}
    for k, e in enumerate(sorted(seams)):
        clone[e] = top + 1 + k
        extra.append("#%d = %s;\n" % (top + 1 + k, flat(inst[e][2])))
    second = {r: clone[e] for e, rs in seams.items() for r in rs}
    assert second, "no seam"

    def edit(i, body):
        if i in second:
            a = args(flat(body))
            return "ORIENTED_EDGE(%s,%s,%s,#%d,%s)" % (a[0], a[1], a[2], second[i], a[4])
        return None

    text = rewrite(text, edit)
    return text.replace("ENDSEC;\nEND-ISO-10303-21;", "".join(extra) + "ENDSEC;\nEND-ISO-10303-21;", 1)


EDITS = [
    ("cylinder_rims_deg", "cylinder_rims", degrees),
    ("drilled_plate_rims_mm_deg", "drilled_plate_rims_mm", degrees),
    ("bracket_surface_rep", "bracket_ap214", surface_rep),
    ("rims_reversed_bounds", "cylinder_rims", reversed_bounds),
    ("rims_reversed_edges", "cylinder_rims", reversed_edges),
    ("bracket_turned_planes", "bracket_ap214", turned_planes),
    ("cavity_reversed_bounds", "box_sphere_cavity", reversed_bounds),
    ("rims_split_seams", "cylinder_rims", split_seams),
]

# Files OpenCascade itself does not read as a valid solid (recorded with
# `valid` 0; the kernel's reader must refuse them too).
OCCT_REJECTS = {"rims_split_seams", "open_box_shell"}

# Sources of edits that are not fixtures themselves (written, edited, removed).
EXTRA_SOURCES = [("drilled_plate_rims_mm", "AP214IS", MM, False, drilled_plate_rims)]


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/import"
    os.makedirs(out, exist_ok=True)
    header = "fixture\tschema\tunit\tvalid\tsolids\tvolume_m3\tarea_m2\tfaces\tedges\tvertices\tseams\tseam_vertices\tcentroid_m"
    rows = [header]
    texts = {}

    def record(name, schema, unit):
        path = os.path.join(out, name + ".step")
        r = check_file(path)
        if r["transferred"]:
            precise(path, r)
        if name in OCCT_REJECTS:
            assert not r["valid"], (name, r)
        else:
            assert r["transferred"] and r["valid"], (name, r)
            assert r["solids"] == SOLIDS.get(name, 1), (name, r["solids"])
        rows.append(
            "\t".join(
                [name, schema, unit, str(int(r["valid"])), str(r["solids"]), repr(r["volume"]), repr(r["area"])]
                + [str(r[k]) for k in ("faces", "edges", "vertices", "seams", "seam_vertices")]
                + [",".join(repr(c) for c in r["centroid"])]
            )
        )
        print(name, {k: r[k] for k in ("solids", "volume", "area", "faces", "edges", "vertices")})
        return r

    results = {}
    for name, schema, unit, pcurves, build in FIXTURES + EXTRA_SOURCES:
        shape = build()
        assert_analytic(name, shape)
        path = os.path.join(out, name + ".step")
        write_fixture(path, shape, schema, unit, pcurves)
        with open(path, encoding="latin-1") as f:
            texts[name] = f.read()
        if (name, schema, unit, pcurves, build) in EXTRA_SOURCES:
            continue
        results[name] = record(name, schema, unit)
    for name, source, edit in EDITS:
        path = os.path.join(out, name + ".step")
        with open(path, "w", encoding="latin-1", newline="\n") as f:
            f.write(edit(texts[source]))
        unit = "MM" if "_mm" in name else "M"
        r = record(name, "AP214IS", unit)
        if name in OCCT_REJECTS:
            continue
        base = results.get(source) or results.get(source.replace("_mm", ""))
        for key in ("volume", "area"):
            assert abs(r[key] - base[key]) <= 1e-7 * base[key], (name, key, r[key], base[key])
    for name, *_ in EXTRA_SOURCES:
        os.remove(os.path.join(out, name + ".step"))
    write_manifest(out, rows)
    # Section curves, in the sibling directory `section`.
    out = os.path.join(os.path.dirname(os.path.abspath(out)), "section")
    os.makedirs(out, exist_ok=True)
    rows = [header]
    for name, schema, unit, pcurves, build in SECTIONS:
        shape = build()
        assert_analytic(name, shape)
        write_fixture(os.path.join(out, name + ".step"), shape, schema, unit, pcurves, SESSION)
        record(name, schema, unit)
    write_manifest(out, rows)


def write_manifest(out, rows):
    with open(os.path.join(out, "manifest.tsv"), "w", newline="\n") as f:
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
