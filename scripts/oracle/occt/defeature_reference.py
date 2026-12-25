#!/usr/bin/env python3
"""Check face deletion against OpenCascade's `BRepAlgoAPI_Defeaturing`.

Builds the solids of `crates/kmodel/src/resurface/tests_heal.rs` listed below
with OpenCascade, removes the faces that do not lie on the solid without the
feature, and prints one TSV row per case:

    case status faces volume area plain_faces plain_volume plain_area

`status` is `agree` when the healed solid is valid and has the volume and
area of the plain one within 1e-9 relative, which is what the kernel's tests
require of its own result; `differ`, `invalid` or `failed` otherwise. The
exit code is 1 when any case does not agree.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/defeature_reference.py
"""

from __future__ import annotations

import math
import sys

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Defeaturing, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp, BRepGProp_Face
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
)
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS


def box(lo, hi):
    return BRepPrimAPI_MakeBox(gp_Pnt(*lo), gp_Pnt(*hi)).Shape()


def axis(origin, direction):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction))


def rod(origin, direction, radius, height):
    return BRepPrimAPI_MakeCylinder(axis(origin, direction), radius, height).Shape()


def merged(shape):
    unify = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    unify.Build()
    return unify.Shape()


def cut(a, b):
    return merged(BRepAlgoAPI_Cut(a, b).Shape())


def unite(a, b):
    return merged(BRepAlgoAPI_Fuse(a, b).Shape())


def parts(shape, kind):
    explorer = TopExp_Explorer(shape, kind)
    found = []
    while explorer.More():
        part = explorer.Current()
        if not any(part.IsSame(known) for known in found):
            found.append(part)
        explorer.Next()
    return found


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-11)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-11)
    return volume.Mass(), area.Mass()


def inside_point(face):
    """A point of the face, away from its edges."""
    face = TopoDS.Face(face)
    bounds = BRepGProp_Face(face)
    u0, u1, v0, v1 = bounds.Bounds()
    best = None
    edges = parts(face, TopAbs_EDGE)
    for i in range(1, 12):
        for j in range(1, 12):
            point, normal = gp_Pnt(), gp_Vec()
            bounds.Normal(u0 + (u1 - u0) * i / 12, v0 + (v1 - v0) * j / 12, point, normal)
            vertex = BRepBuilderAPI_MakeVertex(point).Vertex()
            if BRepExtrema_DistShapeShape(vertex, face).Value() > 1e-7:
                continue
            near = min(BRepExtrema_DistShapeShape(vertex, e).Value() for e in edges)
            if best is None or near > best[0]:
                best = (near, vertex)
    return best[1]


def feature(solid, plain):
    """The faces of `solid` that are not on the boundary of `plain`."""
    skin = parts(plain, TopAbs_FACE)
    out = []
    for face in parts(solid, TopAbs_FACE):
        point = inside_point(face)
        if min(BRepExtrema_DistShapeShape(point, s).Value() for s in skin) > 1e-6:
            out.append(face)
    return out


def blended(solid, maker, count):
    edges = parts(solid, TopAbs_EDGE)
    build = maker(solid)
    for edge in edges[:count]:
        build.Add(0.3, TopoDS.Edge(edge))
    build.Build()
    return build.Shape()


def cases():
    up = (0.0, 0.0, 1.0)
    plate = box((0, 0, 0), (8, 6, 3))
    yield "through hole", cut(plate, rod((3, 3, -1), up, 1.0, 5.0)), plate
    yield "blind hole", cut(plate, rod((3, 3, 1), up, 1.0, 5.0)), plate
    pocket = box((2, 2, 1), (5, 4, 4))
    yield "pocket", cut(plate, pocket), plate
    yield "boss", unite(plate, pocket), plate
    yield "round boss", unite(plate, rod((3, 3, 2), up, 1.0, 3.0)), plate
    yield "slot", cut(plate, box((2, -1, 1), (5, 7, 4))), plate
    yield "notch in an edge", cut(plate, box((2, -1, 1), (5, 2, 4))), plate
    yield "notch in a corner", cut(plate, box((-1, -1, 1), (2, 2, 4))), plate
    drilled = cut(plate, rod((3, 3, -1), up, 0.5, 5.0))
    sink = BRepPrimAPI_MakeCone(axis((3, 3, 2.5), up), 0.5, 1.5, 1.0).Shape()
    yield "countersink", cut(drilled, sink), drilled
    yield "countersunk hole", cut(drilled, sink), plate
    yield "counterbore", cut(drilled, rod((3, 3, 2), up, 1.0, 3.0)), drilled
    shaft = rod((0, 0, 0), up, 2.0, 9.0)
    ring = cut(rod((0, 0, 4), up, 3.0, 1.0), rod((0, 0, 3), up, 1.5, 3.0))
    yield "groove", cut(shaft, ring), shaft
    yield "keyway", cut(shaft, box((1, -0.4, 5), (3, 0.4, 10))), shaft
    short = rod((0, 0, -2), up, 1.0, 4.0)
    yield "cross hole", cut(short, rod((-2, 0, 0), (1, 0, 0), 0.5, 4.0)), short
    yield "cross hole off axis", cut(short, rod((-2, 0.35, 0), (1, 0, 0), 0.4, 4.0)), short
    for name, maker in (
        ("fillet", BRepFilletAPI_MakeFillet),
        ("chamfer", BRepFilletAPI_MakeChamfer),
    ):
        yield f"one {name}", blended(plate, maker, 1), plate
        yield f"every {name}", blended(plate, maker, 12), plate


def run(name, solid, plain):
    tool = BRepAlgoAPI_Defeaturing()
    tool.SetShape(solid)
    for face in feature(solid, plain):
        tool.AddFaceToRemove(face)
    tool.Build()
    want = measure(plain)
    faces = len(parts(plain, TopAbs_FACE))
    if not tool.IsDone():
        return name, "failed", 0, math.nan, math.nan, faces, *want
    healed = merged(tool.Shape())
    got = measure(healed)
    if not BRepCheck_Analyzer(healed).IsValid():
        status = "invalid"
    elif all(math.isclose(a, b, rel_tol=1e-9) for a, b in zip(got, want)):
        status = "agree"
    else:
        status = "differ"
    return name, status, len(parts(healed, TopAbs_FACE)), *got, faces, *want


def main():
    rows = [run(*case) for case in cases()]
    for row in rows:
        print("\t".join(str(field) for field in row))
    return int(any(row[1] != "agree" for row in rows))


if __name__ == "__main__":
    sys.exit(main())
