#!/usr/bin/env python3
"""Evaluate a CSG differential case file with OpenCascade.

Reads the stack-program case file written by `csg_cases.py` and prints one TSV
row per case: name, volume, surface area, solid count, OpenCascade validity,
and a status. Volumes come from OpenCascade's Booleans and `BRepGProp`; each is
cross-checked against a sampled point-membership estimate of the same CSG
expression, which is independent of any boundary evaluation. A case whose two
values disagree beyond sampling error is reported `suspect` and must not be
used as a reference. For cases with spheres, OpenCascade is retried with the
sphere built about other axes (the same point set) before a row is declared
suspect.

Run with the OpenCascade tool interpreter (not a repository dependency):

    occt-python scripts/oracle/occt/csg_reference.py CASES [--samples N] [--adaptive EPS] > reference.tsv

The committed references were written with

    csg_reference.py cases.txt --adaptive 1e-10 > reference.tsv
    csg_reference.py cases_revolved.txt --adaptive 1e-10 > reference_revolved.tsv
    csg_reference.py cases_sections.txt --adaptive 1e-10 > reference_sections.tsv
"""

from __future__ import annotations

import math
import sys

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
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


class Cone:
    """Frustum: base disc in the frame XY plane, top disc at `height`."""

    def __init__(self, values):
        self.origin, self.x, self.y, self.z = frame(values)
        self.base, self.top, self.height = (float(v) for v in values[9:12])

    def shape(self):
        axes = gp_Ax2(gp_Pnt(*self.origin), gp_Dir(*self.z), gp_Dir(*self.x))
        return BRepPrimAPI_MakeCone(axes, self.base, self.top, self.height).Shape()

    def contains(self, points):
        local = points - self.origin
        along = local @ self.z
        radial = local - np.outer(along, self.z)
        limit = self.base + (self.top - self.base) * along / self.height
        return (along > 0.0) & (along < self.height) & ((radial * radial).sum(axis=1) < limit * limit)

    def bounds(self):
        reach = max(self.base, self.top) * np.sqrt(np.maximum(0.0, 1.0 - self.z * self.z))
        ends = np.array([self.origin, self.origin + self.height * self.z])
        return ends.min(axis=0) - reach, ends.max(axis=0) + reach


class Sphere:
    def __init__(self, values):
        self.origin, self.x, self.y, self.z = frame(values)
        self.radius = float(values[9])

    # A sphere is the same point set about any axis, but OpenCascade's
    # result can depend on where its seam and poles fall. Variant 0 is the
    # frame as written; the others are fixed generic axes.
    AXES = [None, ((0.48, -0.6, 0.64), (0.8, 0.6, 0.0)), ((-0.6, 0.64, 0.48), (0.0, 0.6, -0.8))]

    def shape(self, variant=0):
        z, x = (self.z, self.x) if variant == 0 else self.AXES[variant]
        axes = gp_Ax2(gp_Pnt(*self.origin), gp_Dir(*z), gp_Dir(*x))
        return BRepPrimAPI_MakeSphere(axes, self.radius).Shape()

    def contains(self, points):
        local = points - self.origin
        return (local * local).sum(axis=1) < self.radius**2

    def bounds(self):
        return self.origin - self.radius, self.origin + self.radius


class Torus:
    """Spine circle of `major` in the frame XY plane, tube of `minor`."""

    def __init__(self, values):
        self.origin, self.x, self.y, self.z = frame(values)
        self.major, self.minor = float(values[9]), float(values[10])

    def shape(self):
        axes = gp_Ax2(gp_Pnt(*self.origin), gp_Dir(*self.z), gp_Dir(*self.x))
        return BRepPrimAPI_MakeTorus(axes, self.major, self.minor).Shape()

    def contains(self, points):
        local = points - self.origin
        along = local @ self.z
        radial = local - np.outer(along, self.z)
        rho = np.sqrt((radial * radial).sum(axis=1))
        return (rho - self.major) ** 2 + along * along < self.minor**2

    def bounds(self):
        reach = (self.major + self.minor) * np.sqrt(np.maximum(0.0, 1.0 - self.z * self.z)) + self.minor * np.abs(self.z)
        return self.origin - reach, self.origin + reach


PRIMITIVES = {"block": Block, "cylinder": Cylinder, "cone": Cone, "sphere": Sphere, "torus": Torus}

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
            elif line[0] in PRIMITIVES:
                program.append(PRIMITIVES[line[0]]([float(v) for v in line[1:]]))
            elif line[0] in OPERATORS:
                program.append(line[0])
            else:
                raise ValueError(f"unknown case line: {raw.strip()}")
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


# Relative precision requested from OpenCascade's adaptive integration, or
# `None` for its default Gauss rule. The default is exact to rounding for
# planar and cylindrical faces bounded by lines and circles; on other trimmed
# faces it was measured at 1e-8 to 1e-5 relative (sphere lens against the
# closed form), where the adaptive rule reaches about 1e-10.
ADAPTIVE = None


def evaluate_occt(program, variant=0):
    stack = []
    for item in program:
        if isinstance(item, str):
            right, left = stack.pop(), stack.pop()
            operation = OPERATORS[item][0](left, right)
            operation.Build()
            if not operation.IsDone():
                raise RuntimeError(f"OpenCascade {item} did not complete")
            stack.append(operation.Shape())
        elif isinstance(item, Sphere):
            stack.append(item.shape(variant))
        else:
            stack.append(item.shape())
    (shape,) = stack
    unify = ShapeUpgrade_UnifySameDomain(shape, True, True, False)
    unify.Build()
    shape = unify.Shape()
    volume, area = GProp_GProps(), GProp_GProps()
    if ADAPTIVE is None:
        BRepGProp.VolumeProperties_s(shape, volume)
        BRepGProp.SurfaceProperties_s(shape, area)
    else:
        BRepGProp.VolumeProperties_s(shape, volume, ADAPTIVE)
        BRepGProp.SurfaceProperties_s(shape, area, ADAPTIVE)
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
    global ADAPTIVE
    samples = 2_000_000
    if "--adaptive" in argv:
        index = argv.index("--adaptive")
        ADAPTIVE = float(argv[index + 1])
        del argv[index : index + 2]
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
        variants = len(Sphere.AXES) if any(isinstance(item, Sphere) for item in program) else 1
        failure = None
        for variant in range(variants):
            try:
                volume, area, count, face_count, valid = evaluate_occt(program, variant)
            except Exception as error:  # noqa: BLE001 - report any OpenCascade failure per case
                failure = failure or type(error).__name__
                continue
            failure = None
            if count == 0:
                volume, area = 0.0, 0.0
            agrees = abs(volume - estimate) <= 6.0 * sigma + 1e-9
            status = "ok" if (agrees and valid) else "suspect"
            if status == "ok":
                break
        if failure is not None:
            print(f"{name}\tnan\tnan\t0\t0\tfalse\tfailed:{failure}\t{estimate!r}\t{sigma!r}")
            continue
        print(
            f"{name}\t{volume!r}\t{area!r}\t{count}\t{face_count}\t{str(valid).lower()}\t{status}"
            f"\t{estimate!r}\t{sigma!r}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
