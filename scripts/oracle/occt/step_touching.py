#!/usr/bin/env python3
"""Bodies with a rim that touches an outline.

Dev-time only (not a CI or repository dependency).

    occt-python scripts/oracle/occt/step_touching.py [OUT_DIR]

builds the bodies of `crates/kstep/src/tests/touching.rs` with OpenCascade's
own Booleans, joins edges they split, writes them as STEP and records its
measures in `OUT_DIR/manifest.tsv` with the columns of `step_assembly.py`.
Seams lie away from the contact except in `seam_at_contact`: there
OpenCascade leaves an edge between two vertices at one point, which the
reader refuses.
"""

import os
import sys

from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step_import_fixtures as parts  # noqa: E402
from step_assembly import record  # noqa: E402

S = 0.001


def box(x, y, z):
    return parts.box(-x / 2 * S, -y / 2 * S, -z / 2 * S, x * S, y * S, z * S)


def turned(x, y, z, seam):
    """Axes at a point whose x direction, where seams start, is `seam`."""
    return gp_Ax2(gp_Pnt(x * S, y * S, z * S), gp_Dir(0, 0, 1), gp_Dir(seam, 0, 0))


def cyl(x, y, z, r, h, seam=-1):
    return parts.cyl(turned(x, y, z, seam), r * S, h * S)


def ball(x, y, z, r):
    return BRepPrimAPI_MakeSphere(turned(x, y, z, -1), r * S).Shape()


BODIES = {
    "boss_on_edge": lambda: parts.fuse(box(40, 40, 20), cyl(15, 0, 10, 5, 10)),
    "boss_on_two_edges": lambda: parts.fuse(box(40, 10, 20), cyl(0, 0, 10, 5, 10)),
    "boss_in_corner": lambda: parts.fuse(box(40, 40, 20), cyl(15, 15, 10, 5, 10)),
    "boss_on_rim": lambda: parts.fuse(cyl(0, 0, -10, 20, 20), cyl(15, 0, 10, 5, 10)),
    "dimple": lambda: parts.cut(box(40, 40, 20), ball(15, 0, 13, 34**0.5)),
    "seam_at_contact": lambda: parts.fuse(box(40, 40, 20), cyl(15, 0, 10, 5, 10, seam=1)),
    "half_out": lambda: parts.fuse(box(40, 40, 20), cyl(20, 0, -10, 5, 20)),
    "half_out_high": lambda: parts.fuse(box(40, 40, 20), cyl(20, 0, -10, 5, 30)),
}


def joined(shape):
    """Edges split by the Boolean made one: rims close on their vertex."""
    unify = ShapeUpgrade_UnifySameDomain(shape, True, True, True)
    unify.Build()
    return unify.Shape()


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "crates/kstep/tests/fixtures/touching"
    os.makedirs(out, exist_ok=True)
    paths = []
    for name, build in BODIES.items():
        paths.append(os.path.join(out, name + ".step"))
        parts.write_fixture(paths[-1], joined(build()), "AP214IS", "MM", False)
    record(paths, os.path.join(out, "manifest.tsv"))


if __name__ == "__main__":
    main()
