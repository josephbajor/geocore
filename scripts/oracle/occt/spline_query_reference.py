#!/usr/bin/env python3
"""OpenCascade answers to inquiries on the spline and ellipse profile solids.

The questions of `query_reference.py`, drawn from a fixed seed about the
solids of `curved_solids.py` (as built there, in the world frame), and one
more:

    box     solid  direction              least and greatest coordinate
    point   solid  p                      signed distance to the boundary
    ray     solid  origin  direction      parameters of the hits
    plane   solid  origin  normal         area of the section
    pair    solid  solid  offset  axis  angle   distance, or "overlap"

A box is read off the distances from two far planes across the direction:
`BRepBndLib.AddOptimal` is wide by up to a unit on the ring. Sections are cut
by a plane large enough for the ring. The other answers come as in
`query_reference.py`.

`crates/kmodel/src/query/spline_reference.tsv` is the output for `1`; the
full comparison runs the test that reads it on a larger one:

    occt-python scripts/oracle/occt/spline_query_reference.py 40 > /path/full.tsv
    GEOCORE_SPLINE_REFERENCE=/path/full.tsv cargo test --release -p kmodel \\
        --lib spline_answers_agree_with_opencascade -- --nocapture
"""

import math
import random
import sys

import query_reference as ask
from curved_solids import solids
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
from OCP.GProp import GProp_GProps

# Beyond every solid.
FAR = 30.0


def extent(shape, d):
    def beyond(sign):
        at, normal = gp_Pnt(*[sign * FAR * c for c in d]), gp_Dir(*d)
        face = BRepBuilderAPI_MakeFace(gp_Pln(at, normal), -FAR, FAR, -FAR, FAR).Face()
        return FAR - BRepExtrema_DistShapeShape(shape, face).Value()

    return [-beyond(-1.0), beyond(1.0)]


def area(shape, o, n):
    face = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(*o), gp_Dir(*n)), -FAR, FAR, -FAR, FAR).Face()
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(BRepAlgoAPI_Common(shape, face).Shape(), props, 1e-10)
    return props.Mass()


def show(kind, *values):
    flat = []
    for v in values:
        flat.extend(v if isinstance(v, list) else [v])
    print("\t".join([kind] + [v if isinstance(v, str) else repr(v) for v in flat]))


def main():
    count = int(sys.argv[1])
    rng = random.Random(21)
    shapes = [(shape, values[2:]) for _, (shape, values) in solids()]
    sizes = [3.5, 3.5, 2.5, 4.5, 4.5, 3.5, 3.0, 8.5]

    def near(i, share):
        return [c + share * sizes[i] * rng.uniform(-1, 1) for c in shapes[i][1]]

    for i, (shape, _) in enumerate(shapes):
        for _ in range(count):
            d = ask.unit(rng)
            show("box", i, d, extent(shape, d))
        for _ in range(count):
            p = near(i, 1.0)
            show("point", i, p, ask.signed_distance(shape, p))
        for _ in range(count):
            o, to = near(i, 1.5), near(i, 0.5)
            d = [b - a for a, b in zip(o, to)]
            n = math.sqrt(sum(c * c for c in d))
            d = [c / n for c in d]
            show("ray", i, o, d, ask.ray(shape, o, d))
        for _ in range(count):
            o, n = near(i, 0.3), ask.unit(rng)
            show("plane", i, o, n, area(shape, o, n))
    for i, (shape, _) in enumerate(shapes):
        for _ in range(count):
            j = rng.randrange(len(shapes))
            reach = sizes[i] + sizes[j]
            offset = [c * reach * rng.uniform(0.4, 1.0) for c in ask.unit(rng)]
            axis, angle = ask.unit(rng), rng.uniform(0, 2 * math.pi)
            other = ask.moved(shapes[j][0], offset, axis, angle)
            show("pair", i, j, offset, axis, angle, ask.clearance(shape, other))


if __name__ == "__main__":
    main()
