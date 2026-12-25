#!/usr/bin/env python3
"""Evaluate the edge-blend differential case file with OpenCascade.

Reads `crates/kmodel/tests/fixtures/blend/cases.txt` (grammar in the README
beside it), builds every base solid with OpenCascade primitives and Booleans
(merged with `ShapeUpgrade_UnifySameDomain`, as the CSG reference does),
selects the edges of each blend stage geometrically, applies
`BRepFilletAPI_MakeChamfer` (symmetric distance) or `BRepFilletAPI_MakeFillet`
(constant radius), checks the result with `BRepCheck_Analyzer`, and prints
one TSV row per case:

    case status kind solids volume area faces cx cy cz edges approx occt_volume occt_area

`status` is `ok` (a reference), or why the case is excluded from comparison:

* `failed:<step>`      OpenCascade did not complete (an exception or not done);
* `invalid`            the result fails `BRepCheck_Analyzer`;
* `select:<stage>`     a selector matched no edge;
* `chain:<stage>`      OpenCascade extended the stage along a tangent chain
                       beyond the selected edges (it always blends whole G1
                       chains);
* `corner:<stage>`     a chamfer stage on a non-convex input has three or more
                       selected edges at a vertex (see `kind`).

`kind` says what the reference is: `occt` (OpenCascade's blend as built) or
`mitre`. At a vertex where three or more chamfered edges meet OpenCascade
cuts the corner by an extra face through the points where the chamfer edges
meet the original faces; the kernel extends the chamfer planes until they
meet. For a convex polyhedral input the mitre is computed independently here
as the input intersected with the half-spaces behind each chamfer plane
(OpenCascade Booleans), and `occt_volume`/`occt_area` keep OpenCascade's own
chamfer for the record. Every chamfer stage on a convex polyhedral input is
cross-checked this way; a stage without such a vertex whose two answers
differ is reported on stderr (none do).

`edges` is the number of edges each stage selected (`+`-joined); `approx` the
number of result faces whose surface is not a plane, cylinder, cone, sphere
or torus. Volumes and areas use adaptive integration (`--adaptive`, default
1e-10 relative).

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/blend_reference.py CASES > reference.tsv
"""

from __future__ import annotations

import math
import sys

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GeomAbs import (
    GeomAbs_Circle,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Line,
    GeomAbs_Plane,
    GeomAbs_Sphere,
    GeomAbs_Torus,
)
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

# Selector tolerance (absolute, model units), as in the README.
TOL = 1.0e-6
ADAPTIVE = 1.0e-10


def frame(values):
    origin = np.array(values[0:3], dtype=float)
    z = np.array(values[3:6], dtype=float)
    z /= np.linalg.norm(z)
    x = np.array(values[6:9], dtype=float)
    x -= x.dot(z) * z
    x /= np.linalg.norm(x)
    return origin, x, np.cross(z, x), z


def ax2(origin, z, x):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*z), gp_Dir(*x))


def make_block(v):
    o, x, y, z = frame(v)
    d = np.array(v[9:12], dtype=float)
    corner = o - 0.5 * (d[0] * x + d[1] * y + d[2] * z)
    return BRepPrimAPI_MakeBox(ax2(corner, z, x), *d).Shape()


def make_cylinder(v):
    o, x, _, z = frame(v)
    return BRepPrimAPI_MakeCylinder(ax2(o, z, x), v[9], v[10]).Shape()


def make_cone(v):
    o, x, _, z = frame(v)
    return BRepPrimAPI_MakeCone(ax2(o, z, x), v[9], v[10], v[11]).Shape()


def make_prism(v):
    o, x, y, z = frame(v)
    height, flat = v[9], v[10:]
    polygon = BRepBuilderAPI_MakePolygon()
    for i in range(0, len(flat), 2):
        polygon.Add(gp_Pnt(*(o + flat[i] * x + flat[i + 1] * y)))
    polygon.Close()
    face = BRepBuilderAPI_MakeFace(polygon.Wire()).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(*(height * z))).Shape()


def make_sphere(v):
    o, x, _, z = frame(v)
    return BRepPrimAPI_MakeSphere(ax2(o, z, x), v[9]).Shape()


def make_torus(v):
    o, x, _, z = frame(v)
    return BRepPrimAPI_MakeTorus(ax2(o, z, x), v[9], v[10]).Shape()


PRIMITIVES = {
    "block": make_block,
    "cylinder": make_cylinder,
    "cone": make_cone,
    "prism": make_prism,
    "sphere": make_sphere,
    "torus": make_torus,
}
OPERATORS = {"unite": BRepAlgoAPI_Fuse, "subtract": BRepAlgoAPI_Cut, "intersect": BRepAlgoAPI_Common}
SELECTORS = {"line": 6, "circle": 7, "arc": 10}
STAGES = {"chamfer": 1, "fillet": 1, "chamfer2": 2, "chamfer_angle": 2}


def parse(path):
    """Cases as (name, family, program, stages); a stage is (kind, sizes, selectors, on)."""
    cases, current = [], None
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.split("#", 1)[0].split()
            if not line:
                continue
            head, values = line[0], [float(t) for t in line[1:]] if line[0] not in ("case", "class") else line[1:]
            if head == "case":
                current = {"name": values[0], "family": "", "program": [], "stages": []}
            elif head == "class":
                current["family"] = values[0]
            elif head == "end":
                cases.append(current)
                current = None
            elif head in PRIMITIVES or head in OPERATORS:
                if current["stages"]:
                    raise ValueError(f"{current['name']}: solid after a blend stage")
                current["program"].append((head, values))
            elif head in STAGES:
                if len(values) != STAGES[head]:
                    raise ValueError(f"{current['name']}: bad stage {raw.strip()}")
                current["stages"].append([head, values, [], None])
            elif head == "on":
                current["stages"][-1][3] = values
            elif head in SELECTORS:
                if len(values) != SELECTORS[head]:
                    raise ValueError(f"{current['name']}: bad selector {raw.strip()}")
                current["stages"][-1][2].append((head, values))
            else:
                raise ValueError(f"unknown case line: {raw.strip()}")
    return cases


def unique(shape, kind):
    out = []
    explorer = TopExp_Explorer(shape, kind)
    while explorer.More():
        current = explorer.Current()
        if not any(current.IsSame(o) for o in out):
            out.append(current)
        explorer.Next()
    return out


def unify(shape):
    operation = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    operation.Build()
    return operation.Shape()


def build(program):
    stack = []
    for head, values in program:
        if head in PRIMITIVES:
            stack.append(PRIMITIVES[head](values))
            continue
        right, left = stack.pop(), stack.pop()
        operation = OPERATORS[head](left, right)
        operation.Build()
        if not operation.IsDone():
            raise RuntimeError(f"{head} not done")
        stack.append(operation.Shape())
    (shape,) = stack
    return unify(shape)


def point(p):
    return np.array([p.X(), p.Y(), p.Z()])


def vertex_point(v):
    return point(BRep_Tool.Pnt_s(TopoDS.Vertex(v)))


def on_segment(p, a, b):
    ab = b - a
    t = np.clip((p - a).dot(ab) / ab.dot(ab), 0.0, 1.0)
    return np.linalg.norm(a + t * ab - p) <= TOL


def edge_matches(edge, selector):
    kind, v = selector
    curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
    if kind == "line":
        if curve.GetType() != GeomAbs_Line:
            return False
        a, b = np.array(v[0:3]), np.array(v[3:6])
        ends = [point(curve.Value(curve.FirstParameter())), point(curve.Value(curve.LastParameter()))]
        return all(on_segment(e, a, b) for e in ends)
    if curve.GetType() != GeomAbs_Circle:
        return False
    circ = curve.Circle()
    centre, axis = point(circ.Location()), point(circ.Axis().Direction())
    want = np.array(v[3:6]) / np.linalg.norm(v[3:6])
    if np.linalg.norm(centre - np.array(v[0:3])) > TOL or abs(circ.Radius() - v[6]) > TOL:
        return False
    if np.linalg.norm(np.cross(axis, want)) > TOL:
        return False
    if kind == "circle":
        return True
    mid = point(curve.Value(0.5 * (curve.FirstParameter() + curve.LastParameter())))
    return np.linalg.norm(mid - np.array(v[7:10])) <= TOL


def select(shape, selectors):
    edges = unique(shape, TopAbs_EDGE)
    chosen = []
    for selector in selectors:
        found = [e for e in edges if edge_matches(e, selector)]
        if not found:
            return None
        for e in found:
            if not any(e.IsSame(c) for c in chosen):
                chosen.append(e)
    return chosen


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, ADAPTIVE)
    BRepGProp.SurfaceProperties_s(shape, area, ADAPTIVE)
    c = volume.CentreOfMass()
    return volume.Mass(), area.Mass(), (c.X(), c.Y(), c.Z())


ANALYTIC = {GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Cone, GeomAbs_Sphere, GeomAbs_Torus}


def approx_faces(shape):
    return sum(1 for f in unique(shape, TopAbs_FACE) if BRepAdaptor_Surface(TopoDS.Face(f)).GetType() not in ANALYTIC)


def plane_face(shape, on):
    """The planar face through the point facing the direction."""
    p, n = np.array(on[0:3]), np.array(on[3:6]) / np.linalg.norm(on[3:6])
    found = []
    for face in unique(shape, TopAbs_FACE):
        plane = outward_plane(face)
        if plane is not None and plane[0].dot(n) > 1 - 1e-9 and abs(plane[0].dot(p) - plane[1]) <= TOL:
            found.append(TopoDS.Face(face))
    (face,) = found
    return face


def blend(shape, kind, sizes, edges, on):
    maker = BRepFilletAPI_MakeFillet(shape) if kind == "fillet" else BRepFilletAPI_MakeChamfer(shape)
    for e in edges:
        edge = TopoDS.Edge(e)
        if kind in ("fillet", "chamfer"):
            maker.Add(sizes[0], edge)
        elif kind == "chamfer2":
            maker.Add(sizes[0], sizes[1], edge, plane_face(shape, on))
        else:
            maker.AddDA(sizes[0], sizes[1], edge, plane_face(shape, on))
    maker.Build()
    if not maker.IsDone():
        raise RuntimeError("blend not done")
    blended = sum(maker.NbEdges(i) for i in range(1, maker.NbContours() + 1))
    return maker.Shape(), blended


# Planes of a convex polyhedron and the chamfer mitre ----------------------


def outward_plane(face):
    """(normal, offset) of a planar face, normal outward, or None."""
    face = TopoDS.Face(face)
    surface = BRepAdaptor_Surface(face)
    if surface.GetType() != GeomAbs_Plane:
        return None
    position = surface.Plane().Position()
    n = point(position.Direction())
    if not position.Direct():
        n = -n
    if face.Orientation() == TopAbs_REVERSED:
        n = -n
    return n, n.dot(point(surface.Plane().Location()))


def convex_polyhedron(shape):
    planes = [outward_plane(f) for f in unique(shape, TopAbs_FACE)]
    if any(p is None for p in planes):
        return False
    corners = [vertex_point(v) for v in unique(shape, TopAbs_VERTEX)]
    return all(n.dot(c) <= d + 1e-9 for n, d in planes for c in corners)


def faces_of(shape, edge):
    return [f for f in unique(shape, TopAbs_FACE) if any(e.IsSame(edge) for e in unique(f, TopAbs_EDGE))]


def mitre(shape, size, edges):
    """The input cut by the half-spaces behind each chamfer plane."""
    result = shape
    for edge in edges:
        a = vertex_point(TopExp.FirstVertex_s(TopoDS.Edge(edge)))
        b = vertex_point(TopExp.LastVertex_s(TopoDS.Edge(edge)))
        t = (b - a) / np.linalg.norm(b - a)
        (n1, _), (n2, _) = (outward_plane(f) for f in faces_of(shape, edge))
        b1, b2 = np.cross(t, n1), np.cross(t, n2)
        b1 = b1 if b1.dot(n2) < 0 else -b1
        b2 = b2 if b2.dot(n1) < 0 else -b2
        p1, p2 = a + size * b1, a + size * b2
        m = np.cross(p2 - p1, t)
        m /= np.linalg.norm(m)
        if m.dot(a - p1) > 0:
            m = -m
        span = 1000.0
        x = np.cross(m, t)
        corner = p1 - 0.5 * span * (t + x)
        half = BRepPrimAPI_MakeBox(ax2(corner, m, t), span, span, span).Shape()
        operation = BRepAlgoAPI_Common(result, half)
        operation.Build()
        if not operation.IsDone():
            raise RuntimeError("mitre not done")
        result = operation.Shape()
    return unify(result)


def corner_vertex(edges):
    """Whether three or more of `edges` share a vertex."""
    ends = []
    for e in edges:
        for v in (TopExp.FirstVertex_s(TopoDS.Edge(e)), TopExp.LastVertex_s(TopoDS.Edge(e))):
            ends.append(vertex_point(v))
    return any(sum(np.linalg.norm(p - q) <= TOL for q in ends) >= 3 for p in ends)


def solids(shape):
    return len(unique(shape, TopAbs_SOLID))


def evaluate(case, notes):
    """(status, kind, shape, occt_shape, edge counts)."""
    shape = build(case["program"])
    counts, kind, occt_shape = [], "occt", None
    for index, (blend_kind, sizes, selectors, on) in enumerate(case["stages"]):
        edges = select(shape, selectors)
        if edges is None:
            return f"select:{index}", kind, None, None, counts
        counts.append(len(edges))
        try:
            result, blended = blend(shape, blend_kind, sizes, edges, on)
        except Exception:  # noqa: BLE001 - any OpenCascade failure is recorded
            return f"failed:blend{index}", kind, None, None, counts
        if blended != len(edges):
            return f"chain:{index}", kind, None, None, counts
        if blend_kind == "chamfer":
            corner = corner_vertex(edges)
            if convex_polyhedron(shape):
                cut = mitre(shape, sizes[0], edges)
                (v1, a1, _), (v2, a2, _) = measure(result), measure(cut)
                same = abs(v1 - v2) <= 1e-9 * abs(v2) and abs(a1 - a2) <= 1e-9 * abs(a2)
                if corner:
                    occt_shape, result, kind = result, cut, "mitre"
                elif not same:
                    notes.append(f"{case['name']}: chamfer differs from mitre without a corner ({v1} vs {v2})")
            elif corner:
                return f"corner:{index}", kind, None, None, counts
        shape = result
    return "ok", kind, shape, occt_shape, counts


def main(argv):
    global ADAPTIVE
    if "--adaptive" in argv:
        index = argv.index("--adaptive")
        ADAPTIVE = float(argv[index + 1])
        del argv[index : index + 2]
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    print("case\tstatus\tkind\tsolids\tvolume\tarea\tfaces\tcx\tcy\tcz\tedges\tapprox\tocct_volume\tocct_area")
    notes = []
    for case in parse(argv[1]):
        name = case["name"]
        try:
            status, kind, shape, occt_shape, counts = evaluate(case, notes)
        except Exception as error:  # noqa: BLE001 - report any OpenCascade failure per case
            status, kind, shape, occt_shape, counts = f"failed:{type(error).__name__}", "occt", None, None, []
        edges = "+".join(str(c) for c in counts) or "-"
        if shape is not None and not (solids(shape) and BRepCheck_Analyzer(shape).IsValid()):
            status = "invalid"
        if status != "ok":
            print(f"{name}\t{status}\t{kind}\t0\tnan\tnan\t0\tnan\tnan\tnan\t{edges}\t0\tnan\tnan")
            continue
        volume, area, centre = measure(shape)
        ov, oa = (measure(occt_shape)[:2]) if occt_shape is not None else (volume, area)
        print(
            f"{name}\tok\t{kind}\t{solids(shape)}\t{volume!r}\t{area!r}\t{len(unique(shape, TopAbs_FACE))}"
            f"\t{centre[0]!r}\t{centre[1]!r}\t{centre[2]!r}\t{edges}\t{approx_faces(shape)}\t{ov!r}\t{oa!r}",
            flush=True,
        )
    for note in notes:
        print(note, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
