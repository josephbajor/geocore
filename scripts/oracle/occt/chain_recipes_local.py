#!/usr/bin/env python3
"""Generate recipes that edit finished parts, on top of `chain_recipes.py`.

Two kinds of recipe. In the first, features are placed and then deleted,
moved along the plane they stand on, drafted and offset with their fillets,
and the part goes through a STEP file in between. In the second, pockets are
cut and the part is hollowed with walls thick enough to run into each other.
The faces of a feature are remembered from the step that made them, with the
blends put on its edges later. Kept apart so that the seeds of the other
generators go on giving the same recipes.

    occt-python scripts/oracle/occt/chain_recipes_local.py FIRST COUNT
"""

from __future__ import annotations

import sys

from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopoDS import TopoDS

import chain_recipes as plain
import chain_reference as occt
import chain_rolling
from chain_local import among
from chain_recipes import PI, NoPlace, fmt
from chain_reference import cross, dot, xyz


class Feature:
    """Faces one step made: a point on each, and the plane it stands on."""

    def __init__(self, points, normal, blend):
        self.points, self.normal, self.blend = points, normal, blend


class Builder(plain.Builder):
    def __init__(self, seed: int) -> None:
        super().__init__(seed)
        self.features: list[Feature] = []
        self.stand = None

    # Remembering features ---------------------------------------------------

    def faces(self):
        return occt.subshapes(self.shape, TopAbs_FACE)

    def on_face(self, face):
        n = occt.outward_normal(face)
        return self.inside(face, n) if n is not None else self.band_point(face)

    def resolve(self, feature):
        """The feature's faces today; NoPlace when one is gone or shared."""
        found = []
        for p in feature.points:
            near = [f for f in self.faces() if occt.distance(p, f) < 1.0e-8 * self.size()]
            if len(near) != 1:
                raise NoPlace
            if not among(near[0], found):
                found.append(near[0])
        return found

    def remember(self, before, line):
        """Record the faces a step added to `before`."""
        kind = line.split()[0]
        if kind in ("scale", "copy", "mirror", "shell"):
            self.features = []
            return
        blend = kind in ("fillet", "chamfer")
        if kind not in ("subtract", "unite") and not blend:
            return
        scale, old = 0.01 * self.size(), occt.subshapes(before, TopAbs_FACE)
        new = [f for f in self.faces() if not any(chain_rolling.same_surface(f, g, scale) for g in old)]
        if not new or len(new) > 12:
            return
        if blend:
            table, taken = occt.edge_faces(self.shape), []
            for feature in self.features:
                try:
                    own = self.resolve(feature)
                except NoPlace:
                    continue
                beside = [f for e in map(lambda g: occt.subshapes(g, TopAbs_EDGE), own) for x in e for f in table.FindFromKey(x)]
                for face in new:
                    if not among(face, taken) and among(face, beside) and not feature.blend and self.rng.chance(0.85):
                        feature.points.append(self.on_face(face))
                        taken.append(face)
            new = [f for f in new if not among(f, taken)]
            for face in new:
                self.features.append(Feature([self.on_face(face)], None, True))
            return
        self.features.append(Feature([self.on_face(f) for f in new], self.stand, False))

    def accept(self, line) -> bool:
        if line == "reimport":
            self.evaluator.step(line)
            self.lines.append(line)
            return True
        before = self.evaluator.states[-1] if self.evaluator.states else None
        if not super().accept(line):
            return False
        if before is not None:
            try:
                self.remember(before, line)
            except NoPlace:
                pass
        return True

    def place(self, *arguments, **named):
        face, n, p, clear = super().place(*arguments, **named)
        self.stand = n
        return face, n, p, clear

    # Steps --------------------------------------------------------------------

    def known(self, blend):
        pool = [f for f in self.features if f.blend == blend]
        if not pool:
            raise NoPlace
        feature = self.rng.pick(pool)
        self.resolve(feature)
        return feature

    def delete(self) -> str:
        """A whole feature, or some of the blends."""
        rng = self.rng
        feature = self.known(rng.chance(0.35))
        points = list(feature.points)
        if feature.blend and rng.chance(0.5):
            points = [p for f in self.features if f.blend for p in f.points]
        elif rng.chance(0.1):
            points = points[:1]
        return f"delete {' '.join(f'at {fmt(p)}' for p in points)}"

    def delete_any(self) -> str:
        return f"delete at {fmt(self.on_face(self.rng.pick(self.faces())))}"

    def move_feature(self) -> str:
        rng, feature = self.rng, self.known(False)
        n = feature.normal
        side = next(self.snap(occt.add(a, n, -dot(a, n))) for a in self.axes if abs(dot(a, n)) < 0.8)
        if rng.chance(0.5):
            side = self.snap(cross(n, side))
        step = self.grid(self.size() * rng.between(0.005, 0.12), 0.1) * rng.pick([1.0, -1.0])
        return f"move {fmt(tuple(step * c for c in side))} {' '.join(f'at {fmt(p)}' for p in feature.points)}"

    def corners(self) -> str:
        """Fillets along one direction, for drafts and moves to meet."""
        rng, planes = self.rng, self.planes()
        if not planes:
            raise NoPlace
        amount = self.grid(self.size() * rng.between(0.01, 0.06), 0.1)
        return f"fillet {fmt([amount])} dir {fmt(rng.pick(planes)[1])}"

    def draft_wall(self) -> str:
        """The walls about one direction, holes along it now and then."""
        rng, planes = self.rng, self.planes()
        if not planes:
            raise NoPlace
        face, pull = rng.pick(planes)
        walls = [(f, n) for f, n in planes if abs(dot(n, pull)) < 1.0e-9]
        bands = [b for b in self.bands() if occt.band(b[0]) is not None and abs(dot(b[2], pull)) > 1.0 - 1.0e-9]
        if bands and rng.chance(0.4):
            chosen = [rng.pick(bands)[0]]
        elif walls:
            chosen = [f for f, _ in walls] if rng.chance(0.5) else [rng.pick(walls)[0]]
        else:
            raise NoPlace
        angle = rng.pick([1, 2, 3, 5, 8]) * PI / 180.0 * rng.pick([1.0, 1.0, -1.0])
        pull = tuple(-c for c in pull)
        origin = xyz(BRepAdaptor_Surface(TopoDS.Face(face)).Plane().Location())
        return f"draft {fmt((angle, *pull, *origin))} {' '.join(f'at {fmt(self.on_face(f))}' for f in chosen)}"

    def push_walls(self) -> str:
        """One to three planar faces offset together."""
        rng, planes = self.rng, self.planes()
        if not planes:
            raise NoPlace
        amount = self.grid(self.size() * rng.between(0.005, 0.05), 0.1) * rng.pick([1.0, -1.0])
        chosen = []
        for _ in range(1 + rng.below(3)):
            face = rng.pick(planes)[0]
            if not among(face, chosen):
                chosen.append(face)
        return f"offset {fmt([amount])} {' '.join(f'at {fmt(self.on_face(f))}' for f in chosen)}"

    def pocket(self) -> str:
        """A cut whose far end or side comes near a wall."""
        rng = self.rng
        _, n, p, clear = self.place(want=0.02)
        wall = self.wall(p, tuple(-c for c in n))
        return f"subtract {self.tool(p, n, clear * rng.pick([0.7, 1.0, 1.1]), wall * rng.pick([1.0, 1.0, 1.2]), False)}"

    def thick_shell(self) -> str:
        rng, planes = self.rng, self.planes()
        if not planes:
            raise NoPlace
        t = self.grid(self.size() * rng.between(0.015, 0.09), 0.1)
        if rng.chance(0.15):
            return f"shell in {fmt([t])}"
        up = [f for f in planes if abs(dot(f[1], self.axes[2])) > 0.9]
        face, n = rng.pick(up) if up and rng.chance(0.5) else rng.pick(planes)
        return f"shell in {fmt([t])} at {fmt(self.inside(face, n))}"

    def reimport(self) -> str:
        if self.lines[-1] == "reimport":
            raise NoPlace
        return "reimport"

    def attempt(self, table) -> None:
        for _ in range(8):
            try:
                if self.accept(self.rng.weighted(table)()):
                    return
            except NoPlace:
                continue

    def run(self) -> list[str]:
        rng, reimport = self.rng, self.reimport
        while not self.accept(f"base {self.base()}"):
            pass
        if rng.chance(0.35):
            for _ in range(1 + rng.below(4)):
                self.attempt([(1, self.pocket)])
            self.attempt([(1, self.thick_shell)])
            for _ in range(rng.below(4)):
                self.attempt([(2, self.pocket), (1, reimport), (2, self.blend), (1, self.delete), (1, self.push_walls)])
            return self.lines
        for index in range(4 + rng.below(6)):
            early = index < 2
            self.attempt(
                [
                    (8 if early else 3, self.feature), (1, self.coaxial), (1, self.shaft_cut),
                    (3 if early else 2, self.corners), (4 if early else 3, self.blend), (6, self.delete),
                    (0.7, self.delete_any), (5, self.move_feature), (4, self.draft_wall), (2.5, self.push_walls),
                    (1.5, reimport), (0.7, self.mirror), (0.7, self.transform), (0.5, self.shell),
                ]  # fmt: skip
            )
        return self.lines


if __name__ == "__main__":
    raise SystemExit(plain.main(sys.argv, Builder))
