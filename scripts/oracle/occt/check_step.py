#!/usr/bin/env python3
"""Load STEP files with OpenCascade and report what OCCT sees, as JSON.

Dev-time only (not a CI or repository dependency):

    occt-python scripts/oracle/occt/check_step.py FILE... [--manifest TSV]

For each file: whether `STEPControl_Reader` transfers it to solids, the
`BRepCheck_Analyzer` verdict, volume and surface area in SI units (the reader
is told the session unit is the metre, so millimetre and inch files are
converted), and face/edge/vertex/seam counts. With `--manifest`, each file is
also compared with the manifest row of the same stem (relative volume and
area error).
"""

import json
import os
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS
def unique(shape, kind):
    """Distinct sub-shapes of `kind` (orientation ignored), in explorer order."""
    out = []
    exp = TopExp_Explorer(shape, kind)
    while exp.More():
        cur = exp.Current()
        if not any(cur.IsSame(o) for o in out):
            out.append(cur)
        exp.Next()
    return out


def count(shape, kind):
    return len(unique(shape, kind))


def index_of(items, shape):
    for i, o in enumerate(items):
        if o.IsSame(shape):
            return i
    return -1


def seam_info(shape):
    """Count seam edges and vertices touched only by seams/closed edges."""
    seams = []
    for f in unique(shape, TopAbs_FACE):
        face = TopoDS.Face(f)
        for e in unique(face, TopAbs_EDGE):
            edge = TopoDS.Edge(e)
            if BRep_Tool.IsClosed_s(edge, face) and index_of(seams, edge) < 0:
                seams.append(edge)
    vertices = unique(shape, TopAbs_VERTEX)
    needed = set()
    for e in unique(shape, TopAbs_EDGE):
        edge = TopoDS.Edge(e)
        v1, v2 = TopExp.FirstVertex_s(edge), TopExp.LastVertex_s(edge)
        if not (index_of(seams, edge) >= 0 or v1.IsSame(v2)):
            needed.add(index_of(vertices, v1))
            needed.add(index_of(vertices, v2))
    return len(seams), len(vertices) - len(needed)


def check_file(path):
    reader = STEPControl_Reader()  # constructing first initializes the statics
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    result = {"file": path, "transferred": False, "valid": False}
    if reader.ReadFile(path) != IFSelect_RetDone:
        result["error"] = "ReadFile failed"
        return result
    reader.TransferRoots()
    shape = reader.OneShape()
    solids = count(shape, TopAbs_SOLID)
    result["transferred"] = solids > 0
    result["solids"] = solids
    result["shells"] = count(shape, TopAbs_SHELL)
    result["valid"] = bool(BRepCheck_Analyzer(shape).IsValid()) and solids > 0
    vprops = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, vprops)
    sprops = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, sprops)
    result["volume"] = vprops.Mass()
    c = vprops.CentreOfMass()
    result["centroid"] = [c.X(), c.Y(), c.Z()]
    result["area"] = sprops.Mass()
    result["faces"] = count(shape, TopAbs_FACE)
    result["edges"] = count(shape, TopAbs_EDGE)
    result["vertices"] = count(shape, TopAbs_VERTEX)
    result["seams"], result["seam_vertices"] = seam_info(shape)
    return result


def load_manifest(path):
    rows = {}
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            cells = line.rstrip("\n").split("\t")
            rows[cells[0]] = dict(zip(header, cells))
    return rows


def main():
    args = sys.argv[1:]
    manifest = None
    if "--manifest" in args:
        i = args.index("--manifest")
        manifest = load_manifest(args[i + 1])
        del args[i : i + 2]
    out = []
    for path in args:
        r = check_file(path)
        stem = os.path.splitext(os.path.basename(path))[0]
        if manifest is not None and stem in manifest:
            row = manifest[stem]
            v, a = float(row["volume_m3"]), float(row["area_m2"])
            r["volume_rel_err"] = abs(r["volume"] - v) / abs(v)
            r["area_rel_err"] = abs(r["area"] - a) / abs(a)
        out.append(r)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
