"""Reference for moving a face that fillets nobody selected blend into.

OpenCascade carries such a move over the whole tangent chain: the wall behind
the fillet moves too. The kernel moves the selected face and lets the fillet
roll along at its radius. That result is built here from operations that do
not know the chain: take the fillets off (`BRepAlgoAPI_Defeaturing`), move the
sharp face, and fillet the sharp edges again. The same without the move must
give back the solid at hand, or there is no reference.
"""

from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Plane, GeomAbs_Torus
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS

import chain_reference as occt
from chain_reference import Verdict, add, cross, dot, norm, xyz


def carrier(face):
    return BRepAdaptor_Surface(TopoDS.Face(face))


def normal(face, p):
    """Unsigned unit normal of a face's carrier at one of its points."""
    surface = carrier(face)
    kind = surface.GetType()
    if kind == GeomAbs_Plane:
        return xyz(surface.Plane().Axis().Direction())
    if kind == GeomAbs_Cylinder:
        axis = surface.Cylinder().Axis()
        away = add(p, xyz(axis.Location()), -1.0)
        d = xyz(axis.Direction())
        return occt.unit(add(away, d, -dot(away, d)))
    if kind == GeomAbs_Torus:
        torus = surface.Torus()
        centre, d = xyz(torus.Location()), xyz(torus.Axis().Direction())
        away = add(p, centre, -1.0)
        flat = occt.unit(add(away, d, -dot(away, d)))
        return occt.unit(add(away, flat, -torus.MajorRadius()))
    raise Verdict("noref", "tangent-neighbour")


def middle(edge):
    curve = BRepAdaptor_Curve(TopoDS.Edge(edge))
    return xyz(curve.Value(0.5 * (curve.FirstParameter() + curve.LastParameter())))


def smooth_neighbours(solid, face, table):
    out = []
    for edge in occt.real_edges(solid):
        around = list(table.FindFromKey(edge))
        if len(around) != 2 or not any(f.IsSame(face) for f in around):
            continue
        other = around[1] if around[0].IsSame(face) else around[0]
        p = middle(edge)
        kinds = [carrier(f).GetType() for f in around]
        if any(k not in (GeomAbs_Plane, GeomAbs_Cylinder, GeomAbs_Torus) for k in kinds):
            continue
        if norm(cross(normal(face, p), normal(other, p))) < 1.0e-7:
            out.append(other)
    return out


def same_surface(a, b, scale):
    a, b = carrier(a), carrier(b)
    if a.GetType() != b.GetType():
        return False
    if a.GetType() == GeomAbs_Plane:
        p, q = a.Plane(), b.Plane()
        n = xyz(p.Axis().Direction())
        gap = abs(dot(n, add(xyz(q.Location()), xyz(p.Location()), -1.0)))
        return norm(cross(n, xyz(q.Axis().Direction()))) < 1.0e-9 and gap < 1.0e-7 * scale
    if a.GetType() == GeomAbs_Cylinder:
        p, q = a.Cylinder(), b.Cylinder()
        d = xyz(p.Axis().Direction())
        off = cross(d, add(xyz(q.Location()), xyz(p.Location()), -1.0))
        turned = norm(cross(d, xyz(q.Axis().Direction())))
        return turned < 1.0e-9 and max(norm(off), abs(p.Radius() - q.Radius())) < 1.0e-7 * scale
    return False


def faces_of(shape):
    return occt.subshapes(shape, TopAbs_FACE)


def refilleted(sharp, face, blends, scale):
    """Fillets between `face` and each blend's far support."""
    table = occt.edge_faces(sharp)
    maker = BRepFilletAPI_MakeFillet(sharp)
    for radius, far, p in blends:
        near = []
        for edge in occt.real_edges(sharp):
            around = list(table.FindFromKey(edge))
            if any(f.IsSame(face) for f in around) and any(same_surface(f, far, scale) for f in around):
                near.append((occt.distance(p, edge), edge))
        if not near:
            raise Verdict("noref", "tangent-edge-gone")
        maker.Add(radius, TopoDS.Edge(min(near, key=lambda pair: pair[0])[1]))
    maker.Build()
    if not maker.IsDone():
        raise Verdict("noref", "tangent-refillet")
    return maker.Shape()


def rolled(solid, faces, scale, move):
    """The solid with `move(solid, faces)` applied to its only selected
    face and the fillets along it rolled; None when it has none."""
    table = occt.edge_faces(solid)
    found = {id(f): smooth_neighbours(solid, f, table) for f in faces}
    if not any(found.values()):
        return None
    face = faces[0]
    if len(faces) != 1 or carrier(face).GetType() not in (GeomAbs_Plane, GeomAbs_Cylinder):
        raise Verdict("noref", "tangent-neighbour")
    blends, removed = [], BRepAlgoAPI_Defeaturing()
    removed.SetShape(solid)
    around = found[id(face)]
    for blend in around:
        surface = carrier(blend)
        if surface.GetType() == GeomAbs_Plane:
            raise Verdict("noref", "tangent-neighbour")
        radius = (
            surface.Cylinder().Radius() if surface.GetType() == GeomAbs_Cylinder else surface.Torus().MinorRadius()
        )
        far = [
            f
            for f in smooth_neighbours(solid, blend, table)
            if not f.IsSame(face) and not any(f.IsSame(b) for b in around)
        ]
        if len(far) != 1:
            raise Verdict("noref", "tangent-neighbour")
        u = 0.5 * (surface.FirstUParameter() + surface.LastUParameter())
        v = 0.5 * (surface.FirstVParameter() + surface.LastVParameter())
        blends.append((radius, far[0], xyz(surface.Value(u, v))))
        removed.AddFaceToRemove(blend)
    removed.Build()
    if not removed.IsDone():
        raise Verdict("noref", "tangent-defeature")
    sharp = occt.as_solids(removed.Shape())
    own = [f for f in faces_of(sharp) if same_surface(f, face, scale)]
    own.sort(key=lambda f: occt.distance(blends[0][2], f))
    if not own:
        raise Verdict("noref", "tangent-defeature")
    back = refilleted(sharp, own[0], blends, scale)
    old, again = occt.measure(solid), occt.measure(back)
    if abs(old[0] - again[0]) > 1.0e-9 * old[0] or abs(old[1] - again[1]) > 1.0e-9 * old[1]:
        raise Verdict("noref", "tangent-round-trip")
    moved = move(sharp, own[:1])
    fresh = [f for f in faces_of(moved) if not any(same_surface(f, g, scale) for g in faces_of(sharp))]
    if len(fresh) != 1:
        raise Verdict("noref", "tangent-neighbour")
    return refilleted(moved, fresh[0], blends, scale)
