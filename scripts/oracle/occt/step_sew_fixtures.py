#!/usr/bin/env python3
"""Generate STEP files whose faces share no edges, for `crates/kstep`.

Dev-time only (not a CI or repository dependency). Run with the OCCT oracle
wrapper:

    occt-python scripts/oracle/occt/step_sew_fixtures.py [OUT_DIR]

OUT_DIR defaults to `crates/kstep/tests/fixtures/sew`. OpenCascade takes the
solids of `step_import_fixtures.py` and `step_section_cases.py` apart and
writes them as other systems export surfaces: bare shells, open shells that
close together, a compound of separately copied faces, a surface model per
face, and a solid whose faces have edges of their own.
Compounds are written both as assemblies of one-face components and flat.

Every file is read again by OpenCascade, its faces sewn with
`BRepBuilderAPI_Sewing` and made solids; `manifest.tsv` records the number of
closed shells, and volume, area and centroid of the solid they bound (shells
inside another are cavities), integrated to 1e-12. Files that must not close
are recorded with `closed` 0 and OpenCascade's count of free edges.
"""

import os
import sys

from OCP.BRep import BRep_Builder
from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy, BRepBuilderAPI_Sewing, BRepBuilderAPI_Transform
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Shell, TopoDS_Solid

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step_import_fixtures as parts  # noqa: E402
from step_section_cases import SECTIONS, SESSION  # noqa: E402

HEADER = "fixture\tunit\tclosed\tshells\tvolume_m3\tarea_m2\tcentroid_m\tfree_edges"


def copied(shape):
    return BRepBuilderAPI_Copy(shape).Shape()


def separate(shape):
    """The faces of `shape`, none sharing anything with another."""
    return [TopoDS.Face(copied(f)) for f in parts.faces_of(shape)]


def shell(faces):
    out = TopoDS_Shell()
    builder = BRep_Builder()
    builder.MakeShell(out)
    for f in faces:
        builder.Add(out, f)
    return out


def shells_of(shape):
    out = []
    exp = TopExp_Explorer(shape, TopAbs_SHELL)
    while exp.More():
        out.append(TopoDS.Shell(exp.Current()))
        exp.Next()
    return out


def section(name):
    return next(build for n, _, _, _, build in SECTIONS if n == name)()


def loose_solid(shape):
    """A solid whose shell holds copied faces."""
    s = shell(separate(shape))
    s.Closed(True)
    out = TopoDS_Solid()
    builder = BRep_Builder()
    builder.MakeSolid(out)
    builder.Add(out, s)
    return out


def halves(shape):
    faces = separate(shape)
    k = len(faces) // 2
    return parts.compound(shell(faces[:k]), shell(faces[k:]))


def lifted(shape, k, by):
    """Separate faces, the `k`-th moved away by `by` metres."""
    faces = separate(shape)
    move = gp_Trsf()
    move.SetTranslation(gp_Vec(0, 0, by))
    faces[k] = BRepBuilderAPI_Transform(faces[k], move, True).Shape()
    return parts.compound(*faces)


def box():
    return parts.box(0, 0, 0, 0.05, 0.04, 0.03)


# (name, unit, session unit, builder, closes)
CASES = [
    ("rims_shell", "M", "M", lambda: shells_of(parts.cylinder_rims())[0], True),
    ("cavity_shells", "M", "M", lambda: parts.compound(*shells_of(parts.box_sphere_cavity())), True),
    ("cavity_components", "M", "M", lambda: parts.compound(*shells_of(parts.box_sphere_cavity())), True),
    ("bracket_faces", "M", "M", lambda: parts.compound(*separate(parts.holed_bracket())), True),
    ("bracket_faces_mm", "MM", "M", lambda: parts.compound(*separate(parts.holed_bracket())), True),
    ("elbow_faces", "M", "M", lambda: parts.compound(*separate(parts.elbow())), True),
    ("rounded_halves", "M", "M", lambda: halves(parts.rounded_block()), True),
    ("fillet_loose_solid", "M", "M", lambda: loose_solid(parts.fillet_box_edges()), True),
    ("three_solids_faces", "M", "M", lambda: parts.compound(*separate(parts.three_solids())), True),
    ("cross_hole_faces", "MM", SESSION, lambda: parts.compound(*separate(section("cross_offset"))), True),
    ("cross_hole_loose_solid", "MM", SESSION, lambda: loose_solid(section("cross_centred")), True),
    ("box_missing_face", "M", "M", lambda: parts.compound(*separate(box())[1:]), False),
    ("box_lifted_face", "M", "M", lambda: lifted(box(), 5, 1e-5), False),
]


def read(path):
    reader = STEPControl_Reader()
    Interface_Static.SetCVal_s("xstep.cascade.unit", "M")
    assert reader.ReadFile(path) == IFSelect_RetDone
    reader.TransferRoots()
    return reader.OneShape()


def measure(path, closes):
    sewing = BRepBuilderAPI_Sewing(1e-7)
    for f in parts.faces_of(read(path)):
        sewing.Add(f)
    sewing.Perform()
    free = sewing.NbFreeEdges()
    if not closes:
        assert free > 0, path
        return 0, 0, 0.0, 0.0, [0.0] * 3, free
    assert free == 0, (path, free)
    bodies = []
    area = 0.0
    sewed = sewing.SewedShape()
    shells = shells_of(sewed)
    # A face closed by itself stays outside any shell.
    held = [f for s in shells for f in parts.faces_of(s)]
    alone = [f for f in parts.faces_of(sewed) if not any(f.IsSame(o) for o in held)]
    for s in shells + [shell([f]) for f in alone]:
        v, a = GProp_GProps(), GProp_GProps()
        solid = TopoDS_Solid()
        builder = BRep_Builder()
        builder.MakeSolid(solid)
        builder.Add(solid, s)
        BRepGProp.VolumeProperties_s(solid, v, 1e-12)
        BRepGProp.SurfaceProperties_s(s, a, 1e-12)
        c = v.CentreOfMass()
        # An inside-out shell has a negative volume about the same centre.
        bodies.append((abs(v.Mass()), (c.X(), c.Y(), c.Z())))
        area += a.Mass()
    name = os.path.basename(path)
    # The smallest shell of these parts bounds the cavity.
    holes = {"cavity_shells.step": 1, "cavity_components.step": 1, "three_solids_faces.step": 1}.get(name, 0)
    small = sorted(v for v, _ in bodies)[:holes]
    signed = [(-v if v in small else v, c) for v, c in bodies]
    volume = sum(v for v, _ in signed)
    centre = [sum(v * c[i] for v, c in signed) / volume for i in range(3)]
    return 1, len(bodies), volume, area, centre, free


# Written into one representation; by default OpenCascade makes every member
# of a compound a component of its own.
FLAT = {"cavity_shells", "bracket_faces_mm"}


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/sew"
    os.makedirs(out, exist_ok=True)
    rows = [HEADER]
    for name, unit, session, build, closes in CASES:
        path = os.path.join(out, name + ".step")
        parts.STEPControl_Writer()
        Interface_Static.SetIVal_s("write.step.assembly", 0 if name in FLAT else 1)
        parts.write_fixture(path, build(), "AP214IS", unit, False, session)
        closed, shells, volume, area, centre, free = measure(path, closes)
        rows.append(
            "\t".join(
                [name, unit, str(closed), str(shells), repr(volume), repr(area)]
                + [",".join(repr(c) for c in centre), str(free)]
            )
        )
        print(rows[-1])
    parts.write_manifest(out, rows)


if __name__ == "__main__":
    main()
