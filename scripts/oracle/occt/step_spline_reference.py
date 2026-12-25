#!/usr/bin/env python3
"""OpenCascade's reading of the spline solids `kstep` writes.

Dev-time only (not a CI or repository dependency). Write the files with the
kernel, then read them with OpenCascade:

    KSTEP_EXPORT_DIR=DIR cargo test -p kstep --lib spline_export::write_corpus -- --ignored
    occt-python scripts/oracle/occt/step_spline_reference.py DIR \\
        crates/kstep/tests/fixtures/spline/export.tsv

One row per file: the hash of its bytes, OpenCascade's verdict, solids, faces, volume, area and
centroid in SI units. The measures are those of `step_spline_fixtures`, taken
on ever smaller pieces until they settle (`spread` is the last relative
change), because `BRepGProp` alone is off by up to 1 % on B-spline faces.
"""

import os
import sys

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.TopAbs import TopAbs_SOLID

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import step_import_fixtures as parts  # noqa: E402
from step_spline_fixtures import converged, count, read  # noqa: E402


def fnv(path):
    """FNV-1a of a file, as `kstep`'s tests compute it."""
    value = 0xCBF29CE484222325
    with open(path, "rb") as f:
        for byte in f.read():
            value = ((value ^ byte) * 0x100000001B3) % 2**64
    return f"{value:016x}"


def main():
    folder, out = sys.argv[1:3]
    rows = ["case\thash\tvalid\tsolids\tfaces\tvolume_m3\tarea_m2\tcentroid_m\tspread"]
    for name in sorted(f for f in os.listdir(folder) if f.endswith(".step")):
        path = os.path.join(folder, name)
        shape = read(path)
        valid = int(BRepCheck_Analyzer(shape).IsValid())
        (volume, area, centre), spread = converged(shape)
        cells = [name[:-5], fnv(path), valid, count(shape, TopAbs_SOLID), len(parts.faces_of(shape))]
        cells += [repr(volume), repr(area), ",".join(repr(c) for c in centre), f"{spread:.1e}"]
        rows.append("\t".join(str(c) for c in cells))
        print(rows[-1], flush=True)
    with open(out, "w", newline="\n") as f:
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
