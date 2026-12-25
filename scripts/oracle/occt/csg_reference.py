#!/usr/bin/env python3
"""Evaluate a CSG differential case file with OpenCascade.

Reads the stack-program case file written by `csg_cases.py` and prints one TSV
row per case: name, volume, surface area, solid count, OpenCascade validity,
and a status. Volumes come from OpenCascade's Booleans and `BRepGProp`; each is
cross-checked against a sampled point-membership estimate of the same CSG
expression, which is independent of any boundary evaluation. A case whose two
values disagree beyond sampling error is reported `suspect` and must not be
used as a reference.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/csg_reference.py CASES [--samples N] > reference.tsv
"""

from __future__ import annotations

import math
import sys

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt


def frame(values):
    origin = np.array(values[0:3], dtype=float)
    z = np.array(values[3:6], dtype=float)
    z /= np.linalg.norm(z)
    x = np.array(values[6:9], dtype=float)
    x -= x.dot(z) * z
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    return origin, x, y, z


class Block:
    def __init__(self, values):
        self.origin, self.x, self.y, self.z = frame(values)
        self.half = np.array(values[9:12], dtype=float) / 2.0

    def shape(self):
        corner = self.origin - self.half[0] * self.x - self.half[1] * self.y - self.half[2] * self.z
        axes = gp_Ax2(gp_Pnt(*corner), gp_Dir(*self.z), gp_Dir(*self.x))
        return BRepPrimAPI_MakeBox(axes, *(2.0 * self.half)).Shape()

    def contains(self, points):
        local = points - self.origin
        inside = np.ones(len(points), dtype=bool)
        for axis, half in zip((self.x, self.y, self.z), self.half):
            inside &= np.abs(local @ axis) < half
        return inside

    def bounds(self):
        reach = sum(abs(axis) * half for axis, half in zip((self.x, self.y, self.z), self.half))
        return self.origin - reach, self.origin + reach


class Cylinder:
    def __init__(self, values):
        self.origin, self.x, self.y, self.z = frame(values)
        self.radius, self.height = float(values[9]), float(values[10])

    def shape(self):
        axes = gp_Ax2(gp_Pnt(*self.origin), gp_Dir(*self.z), gp_Dir(*self.x))
        return BRepPrimAPI_MakeCylinder(axes, self.radius, self.height).Shape()

    def contains(self, points):
        local = points - self.origin
        along = local @ self.z
        radial = local - np.outer(along, self.z)
        return (along > 0.0) & (along < self.height) & ((radial * radial).sum(axis=1) < self.radius**2)

    def bounds(self):
        reach = self.radius * np.sqrt(np.maximum(0.0, 1.0 - self.z * self.z))
        ends = np.array([self.origin, self.origin + self.height * self.z])
        return ends.min(axis=0) - reach, ends.max(axis=0) + reach


OPERATORS = {
    "unite": (BRepAlgoAPI_Fuse, lambda a, b: a | b),
    "subtract": (BRepAlgoAPI_Cut, lambda a, b: a & ~b),
    "intersect": (BRepAlgoAPI_Common, lambda a, b: a & b),
}


def parse(path):
    cases, name, program = [], None, []
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.split("#", 1)[0].split()
            if not line:
                continue
            if line[0] == "case":
                name, program = line[1], []
            elif line[0] == "end":
                cases.append((name, program))
            elif line[0] == "block":
                program.append(Block([float(v) for v in line[1:]]))
            elif line[0] == "cylinder":
                program.append(Cylinder([float(v) for v in line[1:]]))
            else:
                program.append(line[0])
    return cases


def solids(shape):
    explorer, count = TopExp_Explorer(shape, TopAbs_SOLID), 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def faces(shape):
    explorer, count = TopExp_Explorer(shape, TopAbs_FACE), 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


def evaluate_occt(program):
    stack = []
    for item in program:
        if isinstance(item, str):
            right, left = stack.pop(), stack.pop()
            operation = OPERATORS[item][0](left, right)
            operation.Build()
            if not operation.IsDone():
                raise RuntimeError(f"OpenCascade {item} did not complete")
            stack.append(operation.Shape())
        else:
            stack.append(item.shape())
    (shape,) = stack
    unify = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    unify.Build()
    shape = unify.Shape()
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume)
    BRepGProp.SurfaceProperties_s(shape, area)
    count = solids(shape)
    valid = BRepCheck_Analyzer(shape).IsValid() if count else True
    return volume.Mass(), area.Mass(), count, faces(shape), valid


def evaluate_sampled(program, samples):
    """Point-membership volume estimate and its one-sigma sampling error."""
    primitives = [item for item in program if not isinstance(item, str)]
    low = np.min([p.bounds()[0] for p in primitives], axis=0)
    high = np.max([p.bounds()[1] for p in primitives], axis=0)
    rng = np.random.default_rng(20260101)
    points = low + (high - low) * rng.random((samples, 3))
    stack = []
    for item in program:
        if isinstance(item, str):
            right, left = stack.pop(), stack.pop()
            stack.append(OPERATORS[item][1](left, right))
        else:
            stack.append(item.contains(points))
    (inside,) = stack
    box = float(np.prod(high - low))
    fraction = inside.mean()
    sigma = box * math.sqrt(max(fraction * (1.0 - fraction), 1.0 / samples) / samples)
    return float(box * fraction), float(sigma)


def main(argv):
    samples = 2_000_000
    if "--samples" in argv:
        index = argv.index("--samples")
        samples = int(argv[index + 1])
        del argv[index : index + 2]
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    print("name\tvolume\tarea\tsolids\tfaces\tvalid\tstatus\tsampled_volume\tsampled_sigma")
    for name, program in parse(argv[1]):
        estimate, sigma = evaluate_sampled(program, samples)
        try:
            volume, area, count, face_count, valid = evaluate_occt(program)
        except Exception as error:  # noqa: BLE001 - report any OpenCascade failure per case
            print(f"{name}\tnan\tnan\t0\t0\tfalse\tfailed:{type(error).__name__}\t{estimate!r}\t{sigma!r}")
            continue
        if count == 0:
            volume, area = 0.0, 0.0
        agrees = abs(volume - estimate) <= 6.0 * sigma + 1e-9
        status = "ok" if (agrees and valid) else "suspect"
        print(
            f"{name}\t{volume!r}\t{area!r}\t{count}\t{face_count}\t{str(valid).lower()}\t{status}"
            f"\t{estimate!r}\t{sigma!r}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
