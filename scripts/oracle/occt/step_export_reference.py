#!/usr/bin/env python3
"""OpenCascade reference for the kstep export differential corpus.

Dev-time only (not a CI or repository dependency). First write the corpus
with the kernel, then read every file with OpenCascade:

    KSTEP_EXPORT_DIR=DIR cargo test -p kstep --lib export::write_export_corpus -- --ignored
    occt-python scripts/oracle/occt/step_export_reference.py DIR \
        crates/kstep/tests/fixtures/export/reference.tsv

`DIR/kernel.tsv` lists the cases (with the FNV-1a hash of each file, carried
into the reference so the Rust test can tell a stale row). For each
`DIR/<case>.step` this records, in SI units (`xstep.cascade.unit` = M):

* `transferred`: `STEPControl_Reader` produced at least one solid;
* `valid`: `BRepCheck_Analyzer` accepts the transferred shape;
* `solids`, the distinct `faces` of the shape, its `edges` that are
  neither seams (closed on a face) nor degenerate, and its `vertices`
  bounding such an edge at two distinct ends: the counts that do not depend
  on how a reader completes periodic faces (OpenCascade adds a seam and
  degenerate pole edges to a whole sphere, for instance);
* `volume`, `cx`, `cy`, `cz`, `area` from `BRepGProp` adaptive Gauss
  integration with relative accuracy `EPS` per face (`volume_err`,
  `area_err` are OpenCascade's own error estimates);
* `flipped`: faces whose orientation in the transferred shape differs from
  the orientation the file states (`ADVANCED_FACE.same_sense`, composed
  with `ORIENTED_CLOSED_SHELL` of a void). OpenCascade's shape healing
  silently re-orients inconsistent faces, so a wrong orientation in the file
  shows up only here. Faces are paired with the file's in shell order
  (outer shell, then voids), which is the order OpenCascade builds them in.
"""

import os
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.StepShape import StepShape_BrepWithVoids, StepShape_ManifoldSolidBrep
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_step import count, index_of, unique  # noqa: E402

EPS = 1e-10

COLUMNS = [
    "case",
    "hash",
    "transferred",
    "valid",
    "solids",
    "volume",
    "area",
    "cx",
    "cy",
    "cz",
    "faces",
    "edges",
    "vertices",
    "flipped",
    "volume_err",
    "area_err",
]


def explore(shape, kind):
    out = []
    exp = TopExp_Explorer(shape, kind)
    while exp.More():
        out.append(exp.Current())
        exp.Next()
    return out


def kept_counts(shape):
    """Edges that are neither seams nor degenerate, and the vertices bounding
    such an edge with distinct ends."""
    seams = []
    for f in unique(shape, TopAbs_FACE):
        face = TopoDS.Face(f)
        for e in unique(face, TopAbs_EDGE):
            edge = TopoDS.Edge(e)
            if BRep_Tool.IsClosed_s(edge, face) and index_of(seams, edge) < 0:
                seams.append(edge)
    vertices = unique(shape, TopAbs_VERTEX)
    kept, needed = 0, set()
    for e in unique(shape, TopAbs_EDGE):
        edge = TopoDS.Edge(e)
        if index_of(seams, edge) >= 0 or BRep_Tool.Degenerated_s(edge):
            continue
        kept += 1
        v1, v2 = TopExp.FirstVertex_s(edge), TopExp.LastVertex_s(edge)
        if not v1.IsSame(v2):
            needed.add(index_of(vertices, v1))
            needed.add(index_of(vertices, v2))
    return kept, len(needed)


def stated_orientations(model):
    """`same_sense` of every face, composed with void shell orientation, in
    file solid order (outer shell, then voids)."""
    out = []
    for i in range(1, model.NbEntities() + 1):
        e = model.Value(i)
        if not isinstance(e, StepShape_ManifoldSolidBrep):
            continue
        outer = e.Outer()
        out += [bool(outer.CfsFacesValue(j).SameSense()) for j in range(1, outer.NbCfsFaces() + 1)]
        if isinstance(e, StepShape_BrepWithVoids):
            for k in range(1, e.NbVoids() + 1):
                void = e.VoidsValue(k)
                shell = void.ClosedShellElement()
                flip = not void.Orientation()
                out += [
                    bool(shell.CfsFacesValue(j).SameSense()) != flip
                    for j in range(1, shell.NbCfsFaces() + 1)
                ]
    return out


def measure(path):
    row = {"transferred": 0, "valid": 0, "solids": 0}
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    if reader.ReadFile(path) != IFSelect_RetDone:
        return row
    reader.TransferRoots()
    shape = reader.OneShape()
    solids = explore(shape, TopAbs_SOLID)
    row["solids"] = len(solids)
    row["transferred"] = int(len(solids) > 0)
    if not solids:
        return row
    row["valid"] = int(bool(BRepCheck_Analyzer(shape).IsValid()))
    v = GProp_GProps()
    row["volume_err"] = BRepGProp.VolumeProperties_s(shape, v, EPS)
    a = GProp_GProps()
    row["area_err"] = BRepGProp.SurfaceProperties_s(shape, a, EPS)
    c = v.CentreOfMass()
    row.update(volume=v.Mass(), area=a.Mass(), cx=c.X(), cy=c.Y(), cz=c.Z())
    row["faces"] = count(shape, TopAbs_FACE)
    row["edges"], row["vertices"] = kept_counts(shape)
    stated = stated_orientations(reader.StepModel())
    actual = [f.Orientation() == TopAbs_FORWARD for s in solids for f in explore(s, TopAbs_FACE)]
    if len(stated) != len(actual):
        row["flipped"] = -1
    else:
        row["flipped"] = sum(1 for s, a in zip(stated, actual) if s != a)
    return row


def fmt(x):
    if isinstance(x, float):
        return repr(x)
    return str(x)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    folder, out = sys.argv[1], sys.argv[2]
    rows = []
    with open(os.path.join(folder, "kernel.tsv")) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            cells = dict(zip(header, line.rstrip("\n").split("\t")))
            if cells.get("class") == "refused" or cells.get("write") != "ok":
                continue
            rows.append(cells)
    with open(out, "w") as f:
        f.write("\t".join(COLUMNS) + "\n")
        for cells in rows:
            name = cells["case"]
            r = measure(os.path.join(folder, name + ".step"))
            r["case"] = name
            r["hash"] = cells["hash"]
            f.write("\t".join(fmt(r.get(c, "")) for c in COLUMNS) + "\n")
            print(name, r.get("valid"), r.get("flipped"), file=sys.stderr)


if __name__ == "__main__":
    main()
