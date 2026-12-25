#!/usr/bin/env python3
"""Evaluate operation-chain recipes with OpenCascade, one row per step.

The recipe language is documented in
`examples/kernel-lifecycle/examples/chain_runner/recipe.rs`. Rows are

    recipe step kind verdict label selected solids volume area cx cy cz
           faces edges vertices free

where `verdict` is `ok`, `failed` (OpenCascade did not complete), `suspect`
(it completed with a result its own analyzer rejects, or with a volume that
contradicts a second OpenCascade construction of the same solid),
`noref` (no OpenCascade counterpart is defined for the configuration) or
`unselected` (the recipe's selection matched nothing). `free` counts result
faces on surfaces other than planes, cylinders, cones, spheres and tori,
whose reference values are approximations. Only `ok` rows are references.

The reference for each operation:

* solids and Booleans: `BRepPrimAPI`, `BRepAlgoAPI`, merged with
  `ShapeUpgrade_UnifySameDomain`; sweeps are fused from one prism or partial
  revolve per path piece;
* fillet and chamfer: `BRepFilletAPI`. OpenCascade always blends a whole
  tangent chain, so a selection it extends is `noref`, as are three or more
  chamfers at a vertex, where it cuts an extra corner face by convention;
* drafted extrusion: a prism with its sides drafted about the profile plane;
  walls and grown profiles: prisms on `BRepOffsetAPI_MakeOffset` outlines;
* shell: `BRepOffsetAPI_MakeThickSolid` with sharp (intersection) joins, a
  closed cavity by cutting the inward offset;
* offset: `BRepOffset_MakeOffset` with one offset per face; for planar faces
  whose neighbours are all parallel to the move, and for whole cylindrical
  bands between planes normal to their axis, the same solid is also built
  with a Boolean, and a disagreement makes the row `suspect`;
* draft: `BRepOffsetAPI_DraftAngle`;
* delete: `BRepAlgoAPI_Defeaturing`; reimport: the solid itself;
* shell of a base solid less tools, inward: from sets (`chain_local.py`);
* move: whole holes and bosses along planes, from sets (`chain_local.py`),
  whole cylindrical bands (holes and bosses) by filling and cutting
  again, planar faces along their normal as an offset; else `noref`;
  A face with fillets along it is moved by `chain_rolling.py`;
* mirror, scale and copy: `BRepBuilderAPI_Transform`.

Standard input is read with `-`, a row being flushed per step; besides
recipe lines it takes three queries, answered with one row each:

    read PATH       solids, validity, volume, area of a STEP file, and
                    whether faces of one solid cross or touch away from
                    shared edges (`crossing`), or only faces of two solids
                    (`touching`), or none (`simple`)
    fuzzy           the last step, which was `ok`, evaluated again with
                    Booleans that close gaps below 1e-7 (its new row)
    estimate        volume of the last Boolean step by point membership:
                    `estimate VOLUME SIGMA`, from the previous solid's
                    classifier and the tool's, sampled over the tool's box

    occt-python scripts/oracle/occt/chain_reference.py RECIPES|- > rows.tsv
"""

from __future__ import annotations

import math
import sys

from OCP.Bnd import Bnd_Box
from OCP.BOPAlgo import BOPAlgo_ArgumentAnalyzer
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeVertex,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Skin
from OCP.BRepOffsetAPI import (
    BRepOffsetAPI_DraftAngle,
    BRepOffsetAPI_MakeOffset,
    BRepOffsetAPI_MakeOffsetShape,
    BRepOffsetAPI_MakeThickSolid,
)
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.BRepTools import BRepTools_WireExplorer
from OCP.GC import GC_MakeArcOfCircle
from OCP.GeomAbs import (
    GeomAbs_Arc,
    GeomAbs_Circle,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Ellipse,
    GeomAbs_Intersection,
    GeomAbs_Line,
    GeomAbs_Plane,
    GeomAbs_Sphere,
    GeomAbs_Torus,
)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.Message import Message, Message_Gravity
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import (
    TopAbs_EDGE,
    TopAbs_FACE,
    TopAbs_IN,
    TopAbs_REVERSED,
    TopAbs_SHELL,
    TopAbs_SOLID,
    TopAbs_VERTEX,
    TopAbs_WIRE,
)
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.collections import (
    IndexedDataMap_TopoDS_Shape_List_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeListMap,
    IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap,
    List_TopoDS_Shape as ShapeList,
)
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pln, gp_Pnt, gp_Trsf, gp_Vec

ADAPTIVE = 1.0e-10
# Fuzzy tolerance of Booleans; see `Evaluator.refuzz`.
FUZZY = 0.0
ANALYTIC = {GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Cone, GeomAbs_Sphere, GeomAbs_Torus}
BOOLEANS = {"unite": BRepAlgoAPI_Fuse, "subtract": BRepAlgoAPI_Cut, "intersect": BRepAlgoAPI_Common}


class Verdict(Exception):
    """A step that produced no reference: (verdict, label)."""


# Vectors ------------------------------------------------------------------


def add(a, b, s=1.0):
    return tuple(x + s * y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = norm(a)
    return tuple(x / n for x in a)


def xyz(p):
    return (p.X(), p.Y(), p.Z())


class Frame:
    def __init__(self, v, w=1.0):
        self.o, self.z = tuple(w * c for c in v[0:3]), unit(v[3:6])
        hint = tuple(v[6:9])
        self.x = unit(add(hint, self.z, -dot(hint, self.z)))
        self.y = cross(self.z, self.x)

    def at(self, u, v, w=0.0):
        return add(add(add(self.o, self.x, u), self.y, v), self.z, w)

    def ax2(self, origin=None):
        return gp_Ax2(gp_Pnt(*(origin or self.o)), gp_Dir(*self.z), gp_Dir(*self.x))


# Reading a step line ------------------------------------------------------


class Words:
    """A step line; `w` multiplies every length read from it."""

    def __init__(self, text, w=1.0):
        self.words, self.w = text.split(), w
        self.i = 0

    def more(self):
        return self.i < len(self.words)

    def word(self):
        self.i += 1
        return self.words[self.i - 1]

    def num(self):
        return float(self.word())

    def nums(self, n):
        return tuple(self.num() for _ in range(n))

    def length(self):
        return self.w * self.num()

    def lengths(self, n):
        return tuple(self.length() for _ in range(n))

    def frame(self):
        return Frame(self.nums(9), self.w)

    def selectors(self):
        out = []
        while self.more():
            kind = self.word()
            read = self.lengths if kind in ("at", "box") else self.nums
            out.append((kind, read(6 if kind == "box" else 3)))
        return out

    def profile(self):
        """Loops of (kind, end, centre, ccw) or ("C", centre, radius)."""
        loops = [[]]
        while self.more() and self.words[self.i] != ";":
            kind = self.word()
            if kind == "|":
                loops.append([])
            elif kind == "L":
                loops[-1].append(("L", self.lengths(2)))
            elif kind == "A":
                loops[-1].append(("A", self.lengths(2), self.lengths(2), self.num() != 0))
            elif kind == "C":
                loops[-1].append(("C", self.lengths(2), self.length()))
            else:
                raise ValueError(f"unknown profile segment {kind}")
        return loops


# Shapes -------------------------------------------------------------------


def subshapes(shape, kind):
    found = ShapeMap()
    TopExp.MapShapes_s(shape, kind, found)
    return [found.FindKey(i) for i in range(1, found.Extent() + 1)]


def count_solids(shape):
    return len(subshapes(shape, TopAbs_SOLID))


def valid(shape):
    return BRepCheck_Analyzer(shape).IsValid()


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, ADAPTIVE)
    BRepGProp.SurfaceProperties_s(shape, area, ADAPTIVE)
    return volume.Mass(), area.Mass(), xyz(volume.CentreOfMass())


def compound(solids):
    if len(solids) == 1:
        return solids[0]
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for solid in solids:
        builder.Add(out, solid)
    return out


def unify(shape):
    operation = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    operation.Build()
    return operation.Shape()


def boolean(kind, left, right):
    if FUZZY == 0.0:
        operation = BOOLEANS[kind](left, right)
    else:
        operation, first, second = BOOLEANS[kind](), ShapeList(), ShapeList()
        first.Append(left)
        second.Append(right)
        operation.SetArguments(first)
        operation.SetTools(second)
        operation.SetFuzzyValue(FUZZY)
    operation.Build()
    if not operation.IsDone():
        raise Verdict("failed", kind)
    return compound(subshapes(unify(operation.Shape()), TopAbs_SOLID) or [operation.Shape()])


def region_face(frame, loops):
    def point(p):
        return gp_Pnt(*frame.at(*p))

    wires = []
    for loop in loops:
        maker = BRepBuilderAPI_MakeWire()
        previous = loop[-1][1]
        for segment in loop:
            if segment[0] == "C":
                axes = gp_Ax2(point(segment[1]), gp_Dir(*frame.z), gp_Dir(*frame.x))
                edge = BRepBuilderAPI_MakeEdge(gp_Circ(axes, segment[2])).Edge()
            elif segment[0] == "L":
                edge = BRepBuilderAPI_MakeEdge(point(previous), point(segment[1])).Edge()
            else:
                _, end, centre, ccw = segment
                radius = math.dist(previous, centre)
                z = frame.z if ccw else tuple(-c for c in frame.z)
                circle = gp_Circ(gp_Ax2(point(centre), gp_Dir(*z), gp_Dir(*frame.x)), radius)
                arc = GC_MakeArcOfCircle(circle, point(previous), point(end), True).Value()
                edge = BRepBuilderAPI_MakeEdge(arc).Edge()
            maker.Add(edge)
            previous = segment[1]
        wires.append(maker.Wire())
    plane = gp_Pln(gp_Pnt(*frame.o), gp_Dir(*frame.z))
    outer = BRepBuilderAPI_MakeFace(plane, wires[0], True).Face()
    if len(wires) == 1:
        return oriented(outer)
    maker = BRepBuilderAPI_MakeFace(outer)
    for wire in wires[1:]:
        # A hole must run against the outer loop; try both senses.
        hole = BRepBuilderAPI_MakeFace(plane, wire, True).Face()
        maker.Add(TopoDS.Wire(subshapes(hole, wire.ShapeType())[0].Reversed()))
    return oriented(maker.Face())


def oriented(face):
    from OCP.ShapeFix import ShapeFix_Face

    fix = ShapeFix_Face(face)
    fix.FixOrientation()
    fix.Perform()
    return fix.Face()


def positive(shape):
    """The shape with outward orientation (extrusion senses vary)."""
    if measure(shape)[0] < 0.0:
        return shape.Reversed()
    return shape


def prism(face, vector):
    return positive(BRepPrimAPI_MakePrism(face, gp_Vec(*vector)).Shape())


def revolved(face, point, direction, angle):
    axis = gp_Ax1(gp_Pnt(*point), gp_Dir(*direction))
    maker = BRepPrimAPI_MakeRevol(face, axis, angle) if angle else BRepPrimAPI_MakeRevol(face, axis)
    return positive(maker.Shape())


def build_solid(words):
    kind, f = words.word(), None
    f = words.frame()
    if kind == "block":
        d = words.lengths(3)
        corner = f.at(-0.5 * d[0], -0.5 * d[1], -0.5 * d[2])
        return BRepPrimAPI_MakeBox(f.ax2(corner), *d).Shape()
    if kind == "cylinder":
        return BRepPrimAPI_MakeCylinder(f.ax2(), *words.lengths(2)).Shape()
    if kind == "cone":
        return BRepPrimAPI_MakeCone(f.ax2(), *words.lengths(3)).Shape()
    if kind == "sphere":
        return BRepPrimAPI_MakeSphere(f.ax2(), words.length()).Shape()
    if kind == "torus":
        return BRepPrimAPI_MakeTorus(f.ax2(), *words.lengths(2)).Shape()
    if kind == "extrude":
        height = words.length()
        return prism(region_face(f, words.profile()), tuple(height * c for c in f.z))
    if kind == "extrude2":
        up, down, angle, plane = *words.lengths(2), words.num(), words.word()
        return extruded_both(f, words.profile(), up, down, angle, plane == "split")
    if kind == "wall":
        height, out, into = words.lengths(3)
        profile = words.profile()
        solid = grown_prism(f, profile, out, height)
        return boolean("subtract", solid, grown_prism(f, profile, -into, height))
    if kind == "grown":
        height, growth = words.lengths(2)
        return grown_prism(f, words.profile(), growth, height)
    if kind == "revolve":
        a, b, angle = words.lengths(2), words.lengths(2), words.num()
        start = f.at(*a)
        return revolved(region_face(f, words.profile()), start, add(f.at(*b), start, -1.0), angle)
    if kind == "sweep":
        pieces = []
        for _ in range(int(words.word())):
            line = words.word() == "l"
            pieces.append(("l" if line else "a", words.length(), *words.nums(0 if line else 3)))
        return swept(f, words.profile(), pieces)
    raise ValueError(f"unknown solid {kind}")


def extruded_both(f, profile, up, down, angle, split):
    def part(low, high):
        """Prism over a range of heights, its sides leaning about height 0."""
        moved = Frame((*add(f.o, f.z, low), *f.z, *f.x))
        solid = prism(region_face(moved, profile), tuple((high - low) * c for c in f.z))
        if angle == 0.0:
            return solid
        caps = [n is not None and abs(dot(n, f.z)) > 0.5 for n in map(outward_normal, subshapes(solid, TopAbs_FACE))]
        sides = [s for s, cap in zip(subshapes(solid, TopAbs_FACE), caps) if not cap]
        # The section shrinks along the direction of a positive angle.
        lean = -angle if split and high <= 0.0 else angle
        return draft(solid, lean, f.z, f.o, sides)

    if not split or up == 0.0 or down == 0.0:
        return part(-down, up)
    return boolean("unite", part(0.0, up), part(-down, 0.0))


def grown_prism(f, profile, growth, height):
    """Prism on a profile offset outward by `growth`, new corners rounded."""

    def outline(loop, distance_):
        face = region_face(f, [loop])
        if distance_ == 0.0:
            return prism(face, tuple(height * c for c in f.z))
        maker = BRepOffsetAPI_MakeOffset(TopoDS.Face(face), GeomAbs_Arc)
        maker.Perform(distance_)
        if not maker.IsDone():
            raise Verdict("failed", "outline")
        wires = subshapes(maker.Shape(), TopAbs_WIRE)
        if len(wires) != 1:
            raise Verdict("noref", "outline-pieces")
        # Its edges carry loose tolerances: rebuild the outline from them.
        segments, walk = [], BRepTools_WireExplorer(TopoDS.Wire(wires[0]))
        while walk.More():
            edge = walk.Current()
            curve = BRepAdaptor_Curve(edge)
            ends = [xyz(curve.Value(t)) for t in (curve.FirstParameter(), curve.LastParameter())]
            back = edge.Orientation() == TopAbs_REVERSED
            local = [tuple(dot(add(p, f.o, -1.0), v) for v in (f.x, f.y)) for p in ends]
            if curve.GetType() == GeomAbs_Line:
                segments.append(("L", local[0 if back else 1]))
            else:
                circle = curve.Circle()
                centre = add(xyz(circle.Location()), f.o, -1.0)
                centre = (dot(centre, f.x), dot(centre, f.y))
                if math.dist(*ends) < 1.0e-9 * circle.Radius():
                    segments.append(("C", centre, circle.Radius()))
                else:
                    ccw = (dot(xyz(circle.Axis().Direction()), f.z) > 0.0) != back
                    segments.append(("A", local[0 if back else 1], centre, ccw))
            walk.Next()
        return prism(region_face(f, [segments]), tuple(height * c for c in f.z))

    solid = outline(profile[0], growth)
    for hole in profile[1:]:
        solid = boolean("subtract", solid, outline(hole, -growth))
    return solid


def swept(f, profile, pieces):
    result = None
    for piece in pieces:
        face = region_face(f, profile)
        moved = Frame((*f.o, *f.z, *f.x))
        if piece[0] == "l":
            part = prism(face, tuple(piece[1] * c for c in f.z))
            moved.o = add(f.o, f.z, piece[1])
        else:
            _, radius, angle, tx, ty = piece
            toward = unit(add(add((0.0, 0.0, 0.0), f.x, tx), f.y, ty))
            centre, axis = add(f.o, toward, radius), cross(f.z, toward)
            part = revolved(face, centre, axis, angle)
            turn = gp_Trsf()
            turn.SetRotation(gp_Ax1(gp_Pnt(*centre), gp_Dir(*axis)), angle)
            moved.o = xyz(gp_Pnt(*f.o).Transformed(turn))
            for name in "xyz":
                setattr(moved, name, xyz(gp_Vec(*getattr(f, name)).Transformed(turn)))
        result = part if result is None else boolean("unite", result, part)
        f = moved
    return result


# Selection ----------------------------------------------------------------


def size_of(shape):
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    return xyz(box.CornerMin()), xyz(box.CornerMax())


def distance(point, shape):
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    probe = BRepExtrema_DistShapeShape(vertex, shape)
    return probe.Value() if probe.IsDone() else math.inf


def is_seam(edge, faces):
    return faces.Contains(edge) and any(
        BRep_Tool.IsClosed_s(TopoDS.Edge(edge), TopoDS.Face(f)) for f in faces.FindFromKey(edge)
    )


def edge_faces(shape):
    table = ShapeListMap()
    TopExp.MapShapesAndAncestors_s(shape, TopAbs_EDGE, TopAbs_FACE, table)
    return table


def real_edges(shape):
    """Edges that are neither degenerate nor parametric seams."""
    faces = edge_faces(shape)
    return [
        e
        for e in subshapes(shape, TopAbs_EDGE)
        if not BRep_Tool.Degenerated_s(TopoDS.Edge(e)) and not is_seam(e, faces)
    ]


def edge_middle(edge):
    curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
    if TopExp.FirstVertex_s(TopoDS.Edge(edge)).IsSame(TopExp.LastVertex_s(TopoDS.Edge(edge))):
        if curve.GetType() == GeomAbs_Circle:
            return xyz(curve.Circle().Location())
        if curve.GetType() == GeomAbs_Ellipse:
            return xyz(curve.Ellipse().Location())
    return xyz(curve.Value(0.5 * (curve.FirstParameter() + curve.LastParameter())))


def edge_matches(edge, selector, tolerance):
    kind, v = selector
    if kind == "at":
        return distance(v, edge) <= tolerance
    if kind == "box":
        m = edge_middle(edge)
        return all(v[i] <= m[i] <= v[i + 3] for i in range(3))
    if kind == "dir":
        curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
        if curve.GetType() != GeomAbs_Line:
            return False
        return norm(cross(xyz(curve.Line().Direction()), unit(v))) < 1.0e-6
    raise ValueError(f"unknown edge selector {kind}")


def outward_normal(face):
    """Outward unit normal of a planar face, else None."""
    surface = BRepAdaptor_Surface(TopoDS.Face(face))
    if surface.GetType() != GeomAbs_Plane:
        return None
    position = surface.Plane().Position()
    n = xyz(position.Direction())
    flip = (not position.Direct()) != (face.Orientation() == TopAbs_REVERSED)
    return tuple(-c for c in n) if flip else n


def face_matches(face, selector, tolerance):
    kind, v = selector
    if kind == "at":
        return distance(v, face) <= tolerance
    if kind == "plane":
        n = outward_normal(face)
        return n is not None and norm(add(n, unit(v), -1.0)) < 1.0e-6
    raise ValueError(f"unknown face selector {kind}")


def select(shape, selectors, entities, matches):
    """(solids, index of the owning solid, chosen entities)."""
    low, high = size_of(shape)
    tolerance = 1.0e-6 * math.dist(low, high)
    solids = subshapes(shape, TopAbs_SOLID)
    owner, chosen = None, []
    for i, solid in enumerate(solids):
        for entity in entities(solid):
            if any(matches(entity, s, tolerance) for s in selectors):
                if owner not in (None, i):
                    raise Verdict("unselected", "select-many-bodies")
                owner = i
                chosen.append(entity)
    if owner is None:
        raise Verdict("unselected", "select-none")
    return solids, owner, chosen


def select_edges(shape, selectors):
    return select(shape, selectors, real_edges, edge_matches)


def select_faces(shape, selectors):
    return select(shape, selectors, lambda s: subshapes(s, TopAbs_FACE), face_matches)


# Local operations ---------------------------------------------------------


def same_carrier(a, b):
    """Whether two edges lie on one line or one circle."""
    a, b = BRepAdaptor_Curve(TopoDS.Edge(a)), BRepAdaptor_Curve(TopoDS.Edge(b))
    if a.GetType() != b.GetType() or a.GetType() not in (GeomAbs_Line, GeomAbs_Circle):
        return False
    if a.GetType() == GeomAbs_Circle:
        a, b = a.Circle(), b.Circle()
        apart = math.dist(xyz(a.Location()), xyz(b.Location())) + abs(a.Radius() - b.Radius())
        turned, reach = norm(cross(xyz(a.Axis().Direction()), xyz(b.Axis().Direction()))), a.Radius()
    else:
        d = unit(xyz(a.Line().Direction()))
        to = add(xyz(b.Value(b.FirstParameter())), xyz(a.Value(a.FirstParameter())), -1.0)
        apart, reach = norm(cross(to, d)), 1.0
        turned = norm(cross(d, xyz(b.Line().Direction())))
    return apart < 1.0e-6 * reach and turned < 1.0e-6


def blend(solid, kind, size, edges, reference=None):
    # OpenCascade carries a blend across a notch onto the rest of an
    # interrupted edge, whether or not that part was selected.
    for edge in real_edges(solid):
        if not any(edge.IsSame(e) for e in edges) and any(same_carrier(edge, e) for e in edges):
            raise Verdict("noref", "interrupted-edge")
    maker = BRepFilletAPI_MakeFillet(solid) if kind == "fillet" else BRepFilletAPI_MakeChamfer(solid)
    for edge in edges:
        if reference is None:
            maker.Add(size, TopoDS.Edge(edge))
        elif kind == "chamfer2":
            maker.Add(*size, TopoDS.Edge(edge), TopoDS.Face(reference))
        else:
            maker.AddDA(*size, TopoDS.Edge(edge), TopoDS.Face(reference))
    maker.Build()
    if not maker.IsDone():
        raise Verdict("failed", kind)
    if sum(maker.NbEdges(i) for i in range(1, maker.NbContours() + 1)) != len(edges):
        raise Verdict("noref", "tangent-chain")
    if kind != "fillet":
        ends = []
        for edge in edges:
            ends += [TopExp.FirstVertex_s(TopoDS.Edge(edge)), TopExp.LastVertex_s(TopoDS.Edge(edge))]
        if any(sum(v.IsSame(w) for w in ends) >= 3 for v in ends):
            raise Verdict("noref", "chamfer-corner")
    return maker.Shape()


def as_solids(shape):
    """Solids of an offset result, closing bare shells."""
    solids = subshapes(shape, TopAbs_SOLID)
    if not solids:
        solids = [BRepBuilderAPI_MakeSolid(TopoDS.Shell(s)).Solid() for s in subshapes(shape, TopAbs_SHELL)]
    if not solids:
        raise Verdict("failed", "offset-empty")
    return compound([positive(s) for s in solids])


def shell(solid, outward, thickness, faces, scale, sets=None):
    result = sets and chain_local.shell_of_sets(solid, sets, thickness, faces, scale)
    if result:
        return result
    distance_ = thickness if outward else -thickness
    kept = [f for f in subshapes(solid, TopAbs_FACE) if not any(f.IsSame(g) for g in faces)]
    if any(radius_after(face, distance_) < 0.0 for face in kept):
        # The offset face comes back turned inside out, not removed.
        raise Verdict("noref", "radius-past-zero")
    if not faces:
        maker = BRepOffsetAPI_MakeOffsetShape()
        maker.PerformByJoin(solid, distance_, 1.0e-6 * scale, BRepOffset_Skin, False, False, GeomAbs_Intersection)
        if not maker.IsDone():
            raise Verdict("failed", "offset")
        moved = as_solids(maker.Shape())
        return boolean("subtract", moved, solid) if outward else boolean("subtract", solid, moved)
    removed = ShapeList()
    for face in faces:
        removed.Append(face)
    maker = BRepOffsetAPI_MakeThickSolid()
    maker.MakeThickSolidByJoin(
        solid, removed, distance_, 1.0e-6 * scale, BRepOffset_Skin, False, False, GeomAbs_Intersection
    )
    maker.Build()
    if not maker.IsDone():
        raise Verdict("failed", "thick-solid")
    result = unify(as_solids(maker.Shape()))
    if not outward and measure(result)[0] > 0.999999 * measure(solid)[0]:
        # Seen when the open face has a concave edge: nothing was hollowed.
        raise Verdict("failed", "thick-solid-unchanged")
    return result


def radius_after(face, growth):
    """Radius of a cylinder or sphere moved along its outward normal; zero
    for other surfaces."""
    surface = BRepAdaptor_Surface(TopoDS.Face(face))
    if surface.GetType() == GeomAbs_Cylinder:
        shape = surface.Cylinder()
    elif surface.GetType() == GeomAbs_Sphere:
        shape = surface.Sphere()
    else:
        return 0.0
    hole = shape.Position().Direct() == (face.Orientation() == TopAbs_REVERSED)
    return shape.Radius() - growth if hole else shape.Radius() + growth


def band(face):
    """(axis point, axis, radius, v0, v1, is hole) of a whole cylindrical
    band whose rims are circles normal to its axis, else None."""
    face = TopoDS.Face(face)
    surface = BRepAdaptor_Surface(face)
    if surface.GetType() != GeomAbs_Cylinder:
        return None
    if abs(surface.LastUParameter() - surface.FirstUParameter() - 2.0 * math.pi) > 1.0e-9:
        return None
    rims = [e for e in subshapes(face, TopAbs_EDGE) if not BRep_Tool.IsClosed_s(TopoDS.Edge(e), face)]
    if len(rims) != 2 or any(BRepAdaptor_Curve(TopoDS.Edge(e)).GetType() != GeomAbs_Circle for e in rims):
        return None
    cylinder = surface.Cylinder()
    position = cylinder.Position()
    axis = xyz(position.Direction())
    hole = position.Direct() == (face.Orientation() == TopAbs_REVERSED)
    v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
    return add(xyz(cylinder.Location()), axis, v0), axis, cylinder.Radius(), v1 - v0, hole


def bar(point, axis, radius, height):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*point), gp_Dir(*axis)), radius, height).Shape()


def flat_neighbours(solid, face):
    """Whether both faces across the rims of a band are planar."""
    table = edge_faces(solid)
    for edge in subshapes(face, TopAbs_EDGE):
        for other in table.FindFromKey(edge):
            if not other.IsSame(face) and outward_normal(other) is None:
                return False
    return True


def rebuilt_band(solid, face, offset, growth):
    """The solid with a whole band moved by `offset` and its radius changed
    by `growth` outward along the face normal, by Booleans; or None."""
    found = band(face)
    if found is None or not flat_neighbours(solid, face):
        return None
    point, axis, radius, height, hole = found
    if abs(dot(offset, axis)) > 1.0e-12 * norm(offset) + 1.0e-300:
        return None
    new_radius = radius - growth if hole else radius + growth
    if new_radius <= 0.0:
        return None
    before, after = bar(point, axis, radius, height), bar(add(point, offset), axis, new_radius, height)
    # Only the crescents between the two bars change sides.
    left, entered = BRepAlgoAPI_Cut(before, after).Shape(), BRepAlgoAPI_Cut(after, before).Shape()
    if hole:
        left, entered = entered, left
    for how, tool in (("subtract", left), ("unite", entered)):
        for piece in subshapes(tool, TopAbs_SOLID):
            solid = boolean(how, solid, piece)
    return solid


def rebuilt_plane(solid, face, distance_):
    """The solid with a planar face moved along its normal, by a prism;
    None unless every neighbouring face is swept along the move."""
    n = outward_normal(face)
    if n is None:
        return None
    table = edge_faces(solid)
    for edge in subshapes(face, TopAbs_EDGE):
        for other in table.FindFromKey(edge):
            if other.IsSame(face):
                continue
            surface = BRepAdaptor_Surface(TopoDS.Face(other))
            m = outward_normal(other)
            if m is not None:
                parallel = abs(dot(m, n)) < 1.0e-12
            elif surface.GetType() == GeomAbs_Cylinder:
                parallel = norm(cross(xyz(surface.Cylinder().Axis().Direction()), n)) < 1.0e-12
            else:
                parallel = False
            if not parallel:
                return None
    tool = prism(face, tuple(distance_ * c for c in n))
    return boolean("unite" if distance_ > 0.0 else "subtract", solid, tool)


def offset_faces(solid, distance_, faces, scale):
    maker = BRepOffset_MakeOffset()
    maker.Initialize(solid, 0.0, 1.0e-7 * scale, BRepOffset_Skin, False, False, GeomAbs_Intersection)
    for face in faces:
        maker.SetOffsetOnFace(TopoDS.Face(face), distance_)
    maker.MakeOffsetShape()
    result = as_solids(maker.Shape()) if maker.IsDone() else None
    second = None
    if len(faces) == 1:
        second = rebuilt_plane(solid, faces[0], distance_)
        if second is None:
            second = rebuilt_band(solid, faces[0], (0.0, 0.0, 0.0), distance_)
    if second is None:
        if result is None:
            raise Verdict("failed", "offset")
        before, after = measure(solid)[0], measure(result)[0]
        if abs(after - before) <= 1.0e-12 * before:
            # Seen on spheres cut by planes: the input comes back.
            raise Verdict("failed", "offset-unchanged")
        return result
    if result is not None and valid(result):
        a, b = measure(result)[0], measure(second)[0]
        if abs(a - b) > 1.0e-7 * abs(b):
            raise Verdict("suspect", "offset-constructions-differ")
    return second


def draft(solid, angle, pull, origin, faces):
    maker = BRepOffsetAPI_DraftAngle(solid)
    neutral = gp_Pln(gp_Pnt(*origin), gp_Dir(*pull))
    for face in faces:
        maker.Add(TopoDS.Face(face), gp_Dir(*pull), angle, neutral)
        if not maker.AddDone():
            raise Verdict("failed", "draft-face")
    maker.Build()
    if not maker.IsDone():
        raise Verdict("failed", "draft")
    return maker.Shape()


def tilted(plane, angle, pull, origin):
    """The (point, normal) of a plane drafted about its line at `origin`."""
    pull = unit(pull)
    point = add(plane[0], pull, -dot(add(plane[0], origin, -1.0), pull))
    return point, unit(add(plane[1], pull, math.tan(angle)))


def move_faces(solid, offset, faces, scale):
    if len(faces) == 1:
        result = rebuilt_band(solid, faces[0], offset, 0.0)
        if result is not None:
            return result
        n = outward_normal(faces[0])
        if n is not None:
            return offset_faces(solid, dot(n, offset), faces, scale)
    raise Verdict("noref", "move")


def rolling(solid, faces, scale, move, image):
    """`move(solid, faces)`, the fillets along a face rolling with it;
    `image` maps the (point, normal) of a plane to that of its image."""
    if len(faces) == 1:
        result = chain_rolling.rolled(solid, faces, scale, move)
    else:
        result = chain_local.rolled_planes(solid, faces, scale, move, image)
    return move(solid, faces) if result is None else result


def transformed(shape, trsf):
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


# Steps --------------------------------------------------------------------


class Evaluator:
    """The current solid. Parts smaller than a unit are built a thousand
    times larger, unless `magnify` is off, so that OpenCascade's absolute
    1e-7 tolerances do not limit the reference; rows are scaled back."""

    def __init__(self, magnify=True):
        self.states, self.selected, self.last, self.accepted = [], 0, None, False
        # Per state (base, tools) with the state their difference, or None.
        self.sets, self.now = [], None
        self.magnify, self.w, self.line = magnify, 1.0, ""

    @property
    def current(self):
        if not self.states:
            raise Verdict("unselected", "no-solid")
        return self.states[-1]

    def local(self, choice, apply):
        solids, owner, chosen = choice
        self.selected = len(chosen)
        solids[owner] = apply(solids[owner], chosen)
        return compound([s for shape in solids for s in subshapes(shape, TopAbs_SOLID)])

    def combine(self, kind, tools):
        shape = self.current
        self.last = (kind, shape, tools)
        before = self.sets[-1]
        self.now = (before[0], [*before[1], *tools]) if before and kind == "subtract" else None
        for tool in tools:
            shape = boolean(kind, shape, tool)
        return shape

    def build(self, line):
        self.selected, self.last, self.now = 0, None, None
        if line.startswith("base"):
            self.w = 1.0
            shape = build_solid(Words(line[4:]))
            if self.magnify and math.dist(*size_of(shape)) < 1.0:
                self.w = 1000.0
                shape = build_solid(Words(line[4:], self.w))
            self.now = (shape, [])
            return shape
        words = Words(line, self.w)
        kind = words.word()
        shape = self.current
        low, high = size_of(shape)
        scale = 0.01 * math.dist(low, high)
        if kind in BOOLEANS:
            return self.combine(kind, [build_solid(words)])
        if kind in ("linear", "circular"):
            how = words.word()
            motions = []
            if kind == "linear":
                direction, spacing, count = unit(words.nums(3)), words.length(), int(words.word())
                for i in range(count):
                    motion = gp_Trsf()
                    motion.SetTranslation(gp_Vec(*(i * spacing * c for c in direction)))
                    motions.append(motion)
            else:
                point, axis, step, count = words.lengths(3), words.nums(3), words.num(), int(words.word())
                for i in range(count):
                    motion = gp_Trsf()
                    motion.SetRotation(gp_Ax1(gp_Pnt(*point), gp_Dir(*axis)), i * step)
                    motions.append(motion)
            seed = build_solid(words)
            return self.combine(how, [transformed(seed, m) for m in motions])
        if kind == "tools":
            how, tools = words.word(), [build_solid(words)]
            while words.more():
                words.word()
                tools.append(build_solid(words))
            return self.combine(how, tools)
        if kind in ("chamfer2", "chamferangle"):
            size = (words.length(), words.length() if kind == "chamfer2" else words.num())
            point = words.lengths(3)
            solids, owner, edges = select_edges(shape, words.selectors())
            _, _, faces = select_faces(solids[owner], [("at", point)])
            if len(faces) != 1:
                raise Verdict("noref", "reference-face")
            return self.local((solids, owner, edges), lambda s, e: blend(s, kind, size, e, faces[0]))
        if kind in ("fillet", "chamfer"):
            size = words.length()
            return self.local(select_edges(shape, words.selectors()), lambda s, e: blend(s, kind, size, e))
        if kind == "shell":
            outward, thickness, selectors = words.word() == "out", words.length(), words.selectors()
            choice = (
                select_faces(shape, selectors) if selectors else (subshapes(shape, TopAbs_SOLID), 0, [])
            )
            sets = None if outward or count_solids(shape) > 1 else self.sets[-1]
            return self.local(choice, lambda s, f: shell(s, outward, thickness, f, scale, sets))
        if kind == "delete":
            return self.local(select_faces(shape, words.selectors()), chain_local.delete)
        if kind == "reimport":
            self.now = self.sets[-1]
            return shape
        if kind == "offset":
            size = words.length()
            return self.local(
                select_faces(shape, words.selectors()), lambda s, f: rolling(
                    s, f, scale, lambda t, g: offset_faces(t, size, g, scale), lambda q: (add(q[0], q[1], size), q[1])
                ),
            )
        if kind == "draft":
            angle, pull, origin = words.num(), words.nums(3), words.lengths(3)
            return self.local(
                select_faces(shape, words.selectors()), lambda s, f: rolling(
                    s, f, scale, lambda t, g: draft(t, angle, pull, origin, g), lambda q: tilted(q, angle, pull, origin)
                ),
            )
        if kind == "move":
            offset = words.lengths(3)

            def moved(solid, faces):
                whole = chain_local.moved_feature(solid, offset, faces) if len(faces) > 1 else None
                return whole or rolling(
                    solid, faces, scale, lambda t, g: move_faces(t, offset, g, scale), lambda q: (add(q[0], offset), q[1])
                )

            return self.local(select_faces(shape, words.selectors()), moved)
        motion = gp_Trsf()
        if kind == "mirror":
            point, normal = words.lengths(3), words.nums(3)
            motion.SetMirror(gp_Ax2(gp_Pnt(*point), gp_Dir(*normal)))
            image = transformed(shape, motion)
            return boolean("unite", shape, image) if words.word() == "unite" else image
        if kind == "scale":
            motion.SetScale(gp_Pnt(*words.lengths(3)), words.num())
            return transformed(shape, motion)
        if kind == "copy":
            offset, point, axis, angle = words.lengths(3), words.lengths(3), words.nums(3), words.num()
            turn = gp_Trsf()
            turn.SetRotation(gp_Ax1(gp_Pnt(*point), gp_Dir(*axis)), angle)
            motion.SetTranslation(gp_Vec(*offset))
            return transformed(shape, motion.Multiplied(turn))
        raise ValueError(f"unknown step {kind}")

    def step(self, line):
        """(verdict, label, measures) of one step line."""
        self.accepted, self.line = False, line
        try:
            shape = self.build(line)
            if count_solids(shape) == 0:
                raise Verdict("unselected", "empty-result")
            volume, area, centre = measure(shape)
            if not (volume > 0.0 and valid(shape)):
                raise Verdict("suspect", "invalid")
        except Verdict as verdict:
            return (*verdict.args, None)
        except Exception as error:  # noqa: BLE001 - any OpenCascade failure is a result
            return "failed", type(error).__name__, None
        self.states.append(shape)
        self.sets.append(self.now)
        self.accepted = True
        w = self.w
        return "ok", "-", (volume / w**3, area / w**2, tuple(c / w for c in centre))

    def undo(self):
        self.states.pop()
        self.sets.pop()

    def refuzz(self):
        """The last committed step again, its Booleans treating gaps up to
        the kernel's certified-distinct tolerance as contact."""
        global FUZZY
        self.undo()
        FUZZY = 1.0e-7 * self.w
        try:
            return self.step(self.line)
        finally:
            FUZZY = 0.0

    def counts(self):
        shape = self.states[-1]
        faces = subshapes(shape, TopAbs_FACE)
        free = sum(BRepAdaptor_Surface(TopoDS.Face(f)).GetType() not in ANALYTIC for f in faces)
        return count_solids(shape), len(faces), len(real_edges(shape)), len(subshapes(shape, TopAbs_VERTEX)), free

    def estimate(self, samples=20000):
        """Volume of the last Boolean step by point membership."""
        kind, before, tools = self.last
        inside = lambda classifiers, p: any(  # noqa: E731
            c.Perform(p, 1.0e-9) is None and c.State() == TopAbs_IN for c in classifiers
        )
        old = [BRepClass3d_SolidClassifier(s) for s in subshapes(before, TopAbs_SOLID)]
        new = [BRepClass3d_SolidClassifier(t) for t in tools]
        low, high = size_of(compound(tools))
        box = math.prod(h - l for l, h in zip(low, high))
        state, hits, total = 20260101, 0, measure(before)[0]
        for _ in range(samples):
            u = []
            for l, h in zip(low, high):
                state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                u.append(l + (h - l) * ((state >> 11) / float(1 << 53)))
            p = gp_Pnt(*u)
            if inside(new, p) and inside(old, p) == (kind != "unite"):
                hits += 1
        fraction = hits / samples
        sigma = box * math.sqrt(max(fraction * (1.0 - fraction), 1.0 / samples) / samples)
        changed = {"unite": total + box * fraction, "subtract": total - box * fraction}
        scale = self.w**-3
        return scale * changed.get(kind, box * fraction), scale * sigma


def interferes(shape):
    analyzer = BOPAlgo_ArgumentAnalyzer()
    analyzer.SetShape1(shape)
    analyzer.ArgumentTypeMode = False
    analyzer.SelfInterMode = True
    analyzer.Perform()
    return analyzer.HasFaulty()


def read_step(path):
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    if reader.ReadFile(path) != IFSelect_RetDone:
        return "unreadable"
    reader.TransferRoots()
    shape = reader.OneShape()
    if shape.IsNull() or count_solids(shape) == 0:
        return "no-solid"
    volume, area, _ = measure(shape)
    # The validity check looks at each face alone; this one intersects all
    # pairs. Magnified: its tolerances are absolute.
    if math.dist(*size_of(shape)) < 1.0:
        magnify = gp_Trsf()
        magnify.SetScale(gp_Pnt(0.0, 0.0, 0.0), 1000.0)
        analyzed = transformed(shape, magnify)
    else:
        analyzed = shape
    if any(interferes(solid) for solid in subshapes(analyzed, TopAbs_SOLID)):
        crossing = "crossing"
    else:
        crossing = "touching" if interferes(analyzed) else "simple"
    return f"{count_solids(shape)}\t{str(valid(shape)).lower()}\t{volume!r}\t{area!r}\t{crossing}"


def row(name, index, line, evaluator, step):
    verdict, label, measures = step
    kind = line.split()[0]
    head = f"{name}\t{index}\t{kind}\t{verdict}\t{label}\t{evaluator.selected}"
    if verdict != "ok":
        return head + "\t0" + "\tnan" * 5 + "\t0" * 4
    volume, area, c = measures
    solids, faces, edges, vertices, free = evaluator.counts()
    return (
        f"{head}\t{solids}\t{volume!r}\t{area!r}\t{c[0]!r}\t{c[1]!r}\t{c[2]!r}"
        f"\t{faces}\t{edges}\t{vertices}\t{free}"
    )


def main(argv):
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    for printer in list(Message.DefaultMessenger_s().Printers()):
        printer.SetTraceLevel(Message_Gravity.Message_Fail)
    source = sys.stdin if argv[1] == "-" else open(argv[1], encoding="utf-8")
    evaluator, name, index = Evaluator(), "", 0
    for raw in iter(source.readline, ""):
        line = raw.split("#", 1)[0].strip()
        head, _, rest = line.partition(" ")
        if head in ("", "end"):
            continue
        if head == "recipe":
            evaluator, name, index = Evaluator(), rest.strip(), 0
            continue
        if head == "undo":
            evaluator.undo()
            continue
        if head == "read":
            print(f"read\t{read_step(rest)}", flush=True)
            continue
        if head == "fuzzy":
            print(row(name, index - 1, evaluator.line, evaluator, evaluator.refuzz()), flush=True)
            continue
        if head == "estimate":
            try:
                volume, sigma = evaluator.estimate()
                print(f"estimate\t{volume!r}\t{sigma!r}", flush=True)
            except Exception as error:  # noqa: BLE001
                print(f"estimate\tnan\t{type(error).__name__}", flush=True)
            continue
        expected = head == "refuse"
        step = rest if head in ("refuse", "pending") else line
        print(row(name, index, step, evaluator, evaluator.step(step)), flush=True)
        if expected and evaluator.accepted:
            evaluator.undo()
        index += 1
    return 0


# The two need this module, and must not load a second copy of it.
sys.modules.setdefault("chain_reference", sys.modules[__name__])
import chain_local  # noqa: E402
import chain_rolling  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
