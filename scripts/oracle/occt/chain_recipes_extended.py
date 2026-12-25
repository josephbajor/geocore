#!/usr/bin/env python3
"""Generate recipes with the newer step kinds, on top of `chain_recipes.py`.

Bases are two-sided and drafted extrusions, thin walls and offset profiles;
features include unequal chamfers, several tools in one Boolean, and cuts
whose edges lie on no line or conic. Those cuts are written as `pending`:
valid, but refused by a kernel without intersection curves, and reported as
learned when they start to agree. They never advance the chain. Kept apart so
that the seeds of `chain_recipes.py` go on giving the same recipes.

    occt-python scripts/oracle/occt/chain_recipes_extended.py FIRST COUNT
"""

from __future__ import annotations

import math
import sys

from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Circle, GeomAbs_Ellipse, GeomAbs_Line
from OCP.TopoDS import TopoDS

import chain_recipes as plain
import chain_reference as occt
from chain_recipes import NoPlace, edge_point, fmt
from chain_reference import add, dot

CONICS = {GeomAbs_Line, GeomAbs_Circle, GeomAbs_Ellipse}


class Builder(plain.Builder):
    """A recipe that uses the newer step kinds as often as it can."""

    def base(self) -> str:
        g, rng, s = self.grid, self.rng, self.s
        w, d, h = (rng.between(25, 90) * s for _ in range(3))
        kind = rng.weighted([(3, "both"), (4, "draft"), (3, "wall"), (2, "grown"), (2, "plain")])
        if kind == "plain":
            return super().base()
        frame, region = self.fr((0, 0, 0)), self.region(w, d)
        if kind in ("both", "draft"):
            up = g(h * rng.pick([0.3, 0.8]))
            down = g(h * rng.pick([0.2, 0.5])) if kind == "both" or rng.chance(0.5) else 0.0
            angle = rng.pick([-1, 1, 1]) * math.radians(rng.pick([1, 2, 3, 5, 8])) if kind == "draft" else 0.0
            plane = rng.pick(["through", "split"])
            return f"extrude2 {frame} {fmt((up, down, angle))} {plane} {region}"
        t = g(min(w, d) * rng.between(0.02, 0.08))
        if kind == "grown":
            return f"grown {frame} {fmt((g(h * 0.5), rng.pick([-t, t])))} {region}"
        out, into = rng.pick([(t, 0.0), (0.0, t), (t, t)])
        return f"wall {frame} {fmt((g(h * 0.7), out, into))} {region.split(' | ')[0]}"

    def unequal(self) -> str:
        """An unequal chamfer on edges of one face."""
        rng, size = self.rng, self.size()
        faces = occt.edge_faces(self.shape)
        planes = self.planes()
        if not planes:
            raise NoPlace
        face, n = rng.pick(planes)
        edges = [e for e in occt.real_edges(self.shape) if any(f.IsSame(face) for f in faces.FindFromKey(e))]
        chosen = self.chains([rng.pick(edges)] if edges else [])
        if not all(any(e.IsSame(f) for f in edges) for e in chosen):
            raise NoPlace
        points = " ".join(f"at {fmt(edge_point(e))}" for e in chosen)
        first = self.grid(size * rng.between(0.008, 0.04), 0.1)
        if rng.chance(0.5):
            kind, second = "chamfer2", self.grid(first * rng.between(0.4, 2.5), 0.1)
        else:
            kind, second = "chamferangle", math.radians(rng.pick([15, 30, 40, 60]))
        return f"{kind} {fmt((first, second, *self.inside(face, n)))} {points}"

    def tools(self) -> str:
        """Several tools of one kind of Boolean, on one or several faces."""
        rng, solids = self.rng, []
        grow = rng.chance(0.25)
        for _ in range(2 + rng.below(4)):
            _, n, p, clear = self.place()
            solids.append(self.tool(p, n, clear * 0.7, self.wall(p, tuple(-c for c in n)), grow))
        return f"tools {'unite' if grow else 'subtract'} {' ; '.join(solids)}"

    def cross_hole(self) -> str:
        """A hole through the side of a cylinder or across the part."""
        rng, bands = self.rng, [b for b in self.bands() if not b[4]]
        if not bands:
            raise NoPlace
        _, base, axis, r, _ = rng.pick(bands)
        low, high = occt.size_of(self.shape)
        middle = add(base, axis, dot(add(tuple(0.5 * (a + b) for a, b in zip(low, high)), base, -1.0), axis))
        side = next(self.snap(add(a, axis, -dot(a, axis))) for a in self.axes if abs(dot(a, axis)) < 0.8)
        reach = self.grid(2.2 * self.size())
        start = add(middle, side, -0.5 * reach)
        return f"subtract cylinder {self.frame_at(start, side)} {fmt((self.grid(r * rng.between(0.15, 0.5), 0.1), reach))}"

    def free_curves(self) -> bool:
        kinds = (BRepAdaptor_Curve(TopoDS.Edge(e)).GetType() for e in occt.real_edges(self.shape))
        return any(kind not in CONICS for kind in kinds)

    def accept(self, line) -> bool:
        if not super().accept(line):
            return False
        if self.free_curves():
            if len(self.lines) == 1:
                self.lines.clear()
                self.evaluator.undo()
                return False
            self.lines[-1] = f"pending {line}"
            self.evaluator.undo()
        return True

    def run(self) -> list[str]:
        rng = self.rng
        while not self.accept(f"base {self.base()}"):
            pass
        for _ in range(3 + rng.below(4)):
            table = [
                (5, self.unequal), (5, self.tools), (2, self.cross_hole), (2, self.feature), (1, self.trim),
                (1.5, self.pattern), (1, self.shaft_cut), (1.5, self.blend), (1, self.shell), (1, self.offset),
            ]  # fmt: skip
            for _ in range(6):
                try:
                    if self.accept(rng.weighted(table)()):
                        break
                except NoPlace:
                    continue
        return self.lines


if __name__ == "__main__":
    raise SystemExit(plain.main(sys.argv, Builder))
