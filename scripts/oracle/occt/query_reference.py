#!/usr/bin/env python3
"""OpenCascade answers to inquiries on the intersection-edge fixture solids.

Draws points, rays, section planes and pairs of the solids of
`section_solids.py` from a fixed seed and prints one line per question with
OpenCascade's answer:

    point   solid  p                      signed distance to the boundary
    ray     solid  origin  direction      parameters of the hits
    plane   solid  origin  normal         area of the section
    pair    solid  solid  offset  axis  angle   distance, or "overlap"

(the second solid of a pair is turned about the axis through the origin and
then moved). Distances are `BRepExtrema_DistShapeShape`, sides
`BRepClass3d_SolidClassifier`, rays `IntCurvesFace_ShapeIntersector`, areas
`BRepGProp` of `BRepAlgoAPI_Common` with a planar face, overlaps a volume of
the common solid. The solids' section edges are B-splines within about 1e-7
of the exact curve.

`crates/kmodel/src/query/curved_reference.tsv` is the output for `2`; the full
comparison runs the test that reads it on a larger one:

    occt-python scripts/oracle/occt/query_reference.py 40 > /path/full.tsv
    GEOCORE_CURVED_REFERENCE=/path/full.tsv cargo test --release -p kmodel \\
        --lib curved_answers_agree_with_opencascade -- --nocapture
"""

import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeVertex,
    BRepBuilderAPI_Transform,
)
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.TopAbs import TopAbs_FACE, TopAbs_IN
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax1, gp_Dir, gp_Lin, gp_Pln, gp_Pnt, gp_Trsf, gp_Vec

from section_solids import CASES


def unit(rng):
    while True:
        v = [rng.uniform(-1, 1) for _ in range(3)]
        n = math.sqrt(sum(c * c for c in v))
        if 0.1 < n < 1:
            return [c / n for c in v]


def faces(shape):
    found, walk = [], TopExp_Explorer(shape, TopAbs_FACE)
    while walk.More():
        found.append(walk.Current())
        walk.Next()
    return found


def signed_distance(shape, p):
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*p)).Vertex()
    gap = min(BRepExtrema_DistShapeShape(vertex, f).Value() for f in faces(shape))
    inside = BRepClass3d_SolidClassifier(shape, gp_Pnt(*p), 1e-9).State() == TopAbs_IN
    return -gap if inside else gap


def ray(shape, o, d):
    cast = IntCurvesFace_ShapeIntersector()
    cast.Load(shape, 1e-9)
    cast.Perform(gp_Lin(gp_Pnt(*o), gp_Dir(*d)), 0.0, 1e3)
    hits = sorted(cast.WParameter(k + 1) for k in range(cast.NbPnt()))
    return [t for k, t in enumerate(hits) if k == 0 or t - hits[k - 1] > 1e-7]


def area(shape, o, n):
    plane = gp_Pln(gp_Pnt(*o), gp_Dir(*n))
    face = BRepBuilderAPI_MakeFace(plane, -9.0, 9.0, -9.0, 9.0).Face()
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(BRepAlgoAPI_Common(shape, face).Shape(), props, 1e-10)
    return props.Mass()


def moved(shape, offset, axis, angle):
    turn, shift = gp_Trsf(), gp_Trsf()
    turn.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*axis)), angle)
    shift.SetTranslation(gp_Vec(*offset))
    return BRepBuilderAPI_Transform(shape, shift.Multiplied(turn), True).Shape()


def clearance(a, b):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(BRepAlgoAPI_Common(a, b).Shape(), props)
    gap = BRepExtrema_DistShapeShape(a, b).Value()
    # The common solid sometimes comes out empty; boundaries that meet in a
    # random position cross.
    if props.Mass() > 1e-9 or gap < 1e-9:
        return "overlap"
    return repr(gap)


def main():
    count = int(sys.argv[1])
    rng = random.Random(20)
    shapes = [BRepAlgoAPI_Cut(solid, tool).Shape() for _, (solid, tool) in CASES]

    def show(kind, *values):
        flat = []
        for v in values:
            flat.extend(v if isinstance(v, list) else [v])
        print("\t".join([kind] + [v if isinstance(v, str) else repr(v) for v in flat]))

    for i, shape in enumerate(shapes):
        for _ in range(count):
            p = [rng.uniform(-2.8, 2.8) for _ in range(3)]
            show("point", i, p, signed_distance(shape, p))
        for _ in range(count):
            o = [rng.uniform(-3, 3) for _ in range(3)]
            to = [rng.uniform(-1.4, 1.4) for _ in range(3)]
            d = [b - a for a, b in zip(o, to)]
            n = math.sqrt(sum(c * c for c in d))
            d = [c / n for c in d]
            show("ray", i, o, d, ray(shape, o, d))
        for _ in range(count):
            o = [rng.uniform(-0.8, 0.8) for _ in range(3)]
            n = unit(rng)
            show("plane", i, o, n, area(shape, o, n))
    for i in range(len(shapes)):
        for _ in range(count):
            j = rng.randrange(len(shapes))
            offset = [c * rng.uniform(2.5, 5.0) for c in unit(rng)]
            axis, angle = unit(rng), rng.uniform(0, 2 * math.pi)
            other = moved(shapes[j], offset, axis, angle)
            show("pair", i, j, offset, axis, angle, clearance(shapes[i], other))


if __name__ == "__main__":
    main()
