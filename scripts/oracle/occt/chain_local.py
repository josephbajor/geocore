"""References for local operations that OpenCascade does not offer, or gets
wrong, built from operations that do not know the difference.

* `delete`: `BRepAlgoAPI_Defeaturing`, refused when a face stayed.
* `moved_feature`: a hole, pocket or boss moved along the planes it stands
  on: the faces are deleted, and the volume that this fills or removes is cut
  or added again at its new place.
* `shell_of_sets`: the hollow of `A - T1 - T2 ..` is `A` moved inward less
  every `T` grown, whether or not the grown tools meet each other or the
  walls. `BRepOffsetAPI_MakeThickSolid` lets such walls cross.
* `rolled_planes`: several planes moved at once with the fillets between and
  beside them rolling along: fillets off, planes moved, fillets on again. The
  same without the move must give back the solid.
"""

from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepOffset import BRepOffset_MakeOffset, BRepOffset_Skin
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Intersection, GeomAbs_Plane, GeomAbs_Torus
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Trsf, gp_Vec

import chain_reference as occt
import chain_rolling as rolling
from chain_reference import Verdict, add, cross, dot, norm


def faces_of(shape):
    return occt.subshapes(shape, TopAbs_FACE)


def among(face, faces):
    return any(face.IsSame(f) for f in faces)


def delete(solid, faces):
    if len(faces) == len(faces_of(solid)):
        raise Verdict("noref", "every-face")
    maker = BRepAlgoAPI_Defeaturing()
    maker.SetShape(solid)
    for face in faces:
        maker.AddFaceToRemove(face)
    maker.Build()
    if not maker.IsDone():
        raise Verdict("failed", "defeature")
    # A gap it cannot close is left as it was, with a warning only.
    if not all(maker.IsDeleted(face) for face in faces):
        raise Verdict("failed", "defeature-kept")
    if not occt.subshapes(maker.Shape(), TopAbs_SOLID):
        raise Verdict("failed", "defeature-empty")
    return occt.as_solids(maker.Shape())


def moved_feature(solid, offset, faces):
    """The solid with a whole hole or boss translated, or None."""
    table = occt.edge_faces(solid)
    for face in faces:
        for edge in occt.subshapes(face, TopAbs_EDGE):
            for other in table.FindFromKey(edge):
                if among(other, faces):
                    continue
                n = occt.outward_normal(other)
                if n is None or abs(dot(n, offset)) > 1.0e-9 * norm(offset):
                    return None
    healed = delete(solid, faces)
    motion = gp_Trsf()
    motion.SetTranslation(gp_Vec(*offset))
    size = occt.measure(solid)[0]
    for how, whole, part in (("subtract", healed, solid), ("unite", solid, healed)):
        feature = occt.boolean("subtract", whole, part)
        if occt.count_solids(feature) and occt.measure(feature)[0] > 1.0e-9 * size:
            change = occt.measure(healed)[0] - size
            if abs(abs(change) - occt.measure(feature)[0]) > 1.0e-9 * size:
                return None  # it both adds and removes
            return occt.boolean(how, healed, occt.transformed(feature, motion))
    return None


# Shells ---------------------------------------------------------------------


def grown(solid, by, still, scale):
    """The solid with every face moved out by `by`, those in `still` not."""
    maker = BRepOffset_MakeOffset()
    maker.Initialize(solid, by, 1.0e-7 * scale, BRepOffset_Skin, False, False, GeomAbs_Intersection)
    for face in still:
        maker.SetOffsetOnFace(TopoDS.Face(face), 0.0)
    maker.MakeOffsetShape()
    if not maker.IsDone():
        return None
    result = occt.as_solids(maker.Shape())
    low, high = occt.size_of(solid)
    new_low, new_high = occt.size_of(result)
    # Turned inside out when it should have vanished.
    outside = by < 0.0 and any(n < o - 1.0e-6 * scale for n, o in zip((*new_low, *high), (*low, *new_high)))
    if outside or not occt.valid(result) or (occt.measure(result)[0] > occt.measure(solid)[0]) != (by > 0.0):
        return None
    return result


def carried_by(face, owner, scale):
    """The faces of `owner` that carry a face of the result."""
    out = []
    for own in faces_of(owner):
        if rolling.same_surface(own, face, scale) and occt.BRepExtrema_DistShapeShape(own, face).Value() < 1.0e-7 * scale:
            out.append(own)
    return out


def shell_of_sets(solid, sets, thickness, opened, scale):
    """The inward shell of `sets` = (base, tools), or None."""
    base, tools = sets
    shut = [f for f in faces_of(solid) if not among(f, opened)]
    still = {}
    for i, owner in enumerate([base, *tools]):
        still[i] = [own for face in opened for own in carried_by(face, owner, scale)]
        # Another face on the same one stays shut: it cannot be told apart.
        for face in shut:
            if any(among(own, still[i]) for own in carried_by(face, owner, scale)):
                return None
    if any(occt.outward_normal(face) is None for face in opened):
        return None
    if sum(map(len, still.values())) < len(opened):
        return None
    hollow = grown(base, -thickness, still[0], scale)
    if hollow is None:
        return None
    for i, tool in enumerate(tools):
        tool = grown(tool, thickness, still[i + 1], scale)
        if tool is None:
            return None
        hollow = occt.boolean("subtract", hollow, tool)
        if occt.count_solids(hollow) == 0:
            raise Verdict("failed", "nothing-to-hollow")
    return occt.boolean("subtract", solid, hollow)


# Several planes with fillets --------------------------------------------------


def plane_of(face):
    """(point, outward normal) of a planar face, else None."""
    n = occt.outward_normal(face)
    return None if n is None else (occt.xyz(rolling.carrier(face).Plane().Location()), n)


def on_plane(face, plane, scale):
    own = plane_of(face)
    if own is None:
        return False
    apart = abs(dot(plane[1], add(own[0], plane[0], -1.0)))
    return norm(cross(own[1], plane[1])) < 1.0e-9 and apart < 1.0e-6 * scale


def refilleted(sharp, blends, scale):
    table = occt.edge_faces(sharp)
    maker = BRepFilletAPI_MakeFillet(sharp)
    for radius, one, other, p in blends:
        near = []
        for edge in occt.real_edges(sharp):
            around = list(table.FindFromKey(edge))
            if any(on_plane(f, one, scale) for f in around) and any(on_plane(f, other, scale) for f in around):
                near.append((occt.distance(p, edge), edge))
        if not near:
            raise Verdict("noref", "tangent-edge-gone")
        maker.Add(radius, TopoDS.Edge(min(near, key=lambda pair: pair[0])[1]))
    maker.Build()
    if not maker.IsDone():
        raise Verdict("noref", "tangent-refillet")
    return maker.Shape()


def rolled_planes(solid, faces, scale, move, image):
    """`move(solid, faces)` with unselected fillets rolling, None when there
    are none. `image` gives the moved plane of (point, normal)."""
    table = occt.edge_faces(solid)
    blends = []
    for face in faces:
        for blend in rolling.smooth_neighbours(solid, face, table):
            if not among(blend, [*faces, *blends]):
                blends.append(blend)
    if not blends:
        return None
    if any(plane_of(face) is None for face in faces):
        raise Verdict("noref", "tangent-neighbour")
    planes, moved_planes = [], []
    for blend in blends:
        surface = rolling.carrier(blend)
        if surface.GetType() not in (GeomAbs_Cylinder, GeomAbs_Torus):
            raise Verdict("noref", "tangent-neighbour")
        straight = surface.GetType() == GeomAbs_Cylinder
        radius = surface.Cylinder().Radius() if straight else surface.Torus().MinorRadius()
        beside = rolling.smooth_neighbours(solid, blend, table)
        beside = [f for f in beside if rolling.carrier(f).GetType() == GeomAbs_Plane]
        if len(beside) != 2:
            raise Verdict("noref", "tangent-neighbour")
        u = 0.5 * (surface.FirstUParameter() + surface.LastUParameter())
        v = 0.5 * (surface.FirstVParameter() + surface.LastVParameter())
        p = occt.xyz(surface.Value(u, v))
        pair = [plane_of(f) for f in beside]
        planes.append((radius, *pair, p))
        moved_planes.append((radius, *(image(q) if among(f, faces) else q for f, q in zip(beside, pair)), p))
    try:
        sharp = delete(solid, blends)
    except Verdict:
        raise Verdict("noref", "tangent-defeature") from None
    back = refilleted(sharp, planes, scale)
    old, again = occt.measure(solid), occt.measure(back)
    if any(abs(a - b) > 1.0e-9 * a for a, b in zip(old[:2], again[:2])):
        raise Verdict("noref", "tangent-round-trip")
    # A selected face may be one of several on its plane: take the nearest.
    chosen = []
    for face in faces:
        own = [f for f in faces_of(sharp) if on_plane(f, plane_of(face), scale)]
        own.sort(key=lambda f: occt.BRepExtrema_DistShapeShape(f, face).Value())
        if not own:
            raise Verdict("noref", "tangent-defeature")
        if not among(own[0], chosen):
            chosen.append(own[0])
    return refilleted(move(sharp, chosen), moved_planes, scale)
