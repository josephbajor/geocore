#!/usr/bin/env python3
"""Generate recipes that try to make a local edit remove too much.

A small feature sits on or beside a face that is then offset, drafted or
moved by less and by more than the feature's size, in both directions and in
two placements. Where the feature is used up it has to go, and where it is not
it has to stay, however far the change carries it from where it was. The
recipes run through `chain_campaign.py` like those of `chain_recipes.py`:

    python3 scripts/oracle/occt/offset_recipes.py SEED COUNT > RECIPES

OpenCascade's own local operations fail just where a feature is used up. So
each edit of a convex part comes with a twin, `r..` beside `v..`, that makes
the solid from the beginning with its walls where the edit puts them: walls
moved in the outline or cut by a half space, blends made anew on the new
edges, everything else cut by the same tools. `--compare ROWS...` lists the
edits whose volume or area differs from their twin's:

    python3 scripts/oracle/occt/offset_recipes.py --compare ROWS...
"""

from __future__ import annotations

import math
import random
import sys

WORLD = ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
# Rational axes, away from the origin.
TILTED = (
    (31.0, -17.0, 9.0),
    (2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0),
    (-1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0),
    (2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0),
)
RATIOS = (0.25, 0.6, 0.9, 1.3, 2.0, 5.0)


class Part:
    def __init__(self, frame, rng):
        self.frame, self.rng, self.lines = frame, rng, []

    def vector(self, v):
        _, x, y, z = self.frame
        return tuple(v[0] * x[i] + v[1] * y[i] + v[2] * z[i] for i in range(3))

    def point(self, p):
        return tuple(a + b for a, b in zip(self.frame[0], self.vector(p)))

    def text(self, values):
        return " ".join(repr(float(v) + 0.0) for v in values)

    def at(self, p):
        return "at " + self.text(self.point(p))

    def place(self, o, z=(0, 0, 1), x=(1, 0, 0)):
        return self.text((*self.point(o), *self.vector(z), *self.vector(x)))

    def add(self, line):
        self.lines.append(line)


def corners(lines, shift):
    """The outline whose edges lie on `lines` (normal, distance), each moved
    out by its shift; None when an edge of it is gone."""
    out = []
    moved = [(n, c + d) for (n, c), d in zip(lines, shift)]
    for (m, c), (n, d) in zip(moved, moved[1:] + moved[:1]):
        det = m[0] * n[1] - m[1] * n[0]
        out.append(((c * n[1] - d * m[1]) / det, (d * m[0] - c * n[0]) / det))
    for i, (n, _) in enumerate(lines):
        p, q = out[i - 1], out[i]
        if (q[0] - p[0]) * -n[1] + (q[1] - p[1]) * n[0] <= 1.0e-3:
            return None
    return out


class Shape:
    """A prism: its walls as lines, the way each has moved out by height."""

    def __init__(self, lines, height, move=None):
        self.lines, self.height = lines, height
        self.move = move or [(0.0, 0.0)] * len(lines)

    def outline(self, z):
        shift = [a + b * z for a, b in self.move]
        return corners(self.lines, shift)

    def wall(self, i, z):
        """The ends of wall `i` at height `z`."""
        outline = self.outline(z)
        return outline[i - 1], outline[i]

    def middle(self, i, z):
        p, q = self.wall(i, z)
        return (0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), z)


def base(rng):
    """A block, an L or a wedge."""
    a, b, h = rng.uniform(18, 25), rng.uniform(14, 18), rng.uniform(16, 24)
    kind = rng.choice(("block", "block", "ell", "wedge"))
    if kind == "block":
        outline = [(a, -b), (a, b), (-a, b), (-a, -b)]
    elif kind == "ell":
        outline = [(a, -b), (a, 0.0), (0.1 * a, 0.0), (0.1 * a, b), (-a, b), (-a, -b)]
    else:
        lean = b * rng.uniform(0.3, 0.8)
        outline = [(a, -b), (a - lean, b), (-a, b), (-a, -b)]
    lines = []
    for i, (x1, y1) in enumerate(outline):
        x0, y0 = outline[i - 1]
        size = math.hypot(x1 - x0, y1 - y0)
        n = ((y1 - y0) / size, (x0 - x1) / size)
        lines.append((n, n[0] * x1 + n[1] * y1))
    return Shape(lines, h), kind != "ell"


FAR = 120.0


def prism(part, shape):
    """The base, where walls lean one with room cut by half spaces."""
    h = shape.height
    out = [max(a, a + b * h) + (1.0 if b else 0.0) for a, b in shape.move]
    outline = corners(shape.lines, out)
    if outline is None or shape.outline(0.0) is None or shape.outline(h) is None:
        return False
    words = " ".join(f"L {x!r} {y!r}" for x, y in outline)
    part.add(f"base extrude {part.place((0, 0, 0))} {h!r} {words}")
    for i, ((n, _), (_, b)) in enumerate(zip(shape.lines, shape.move)):
        if b:
            half_space(part, shape.middle(i, 0.5 * h), (n[0], n[1], -b), (-n[1], n[0], 0.0))
    return True


def half_space(part, p, n, x):
    """Take away what is beyond the plane through `p` with normal `n`."""
    size = math.sqrt(sum(c * c for c in n))
    n = [c / size for c in n]
    centre = [a + 0.5 * FAR * c for a, c in zip(p, n)]
    part.add(f"subtract block {part.place(centre, n, x)} {FAR!r} {FAR!r} {FAR!r}")


class Feature:
    """Something small next to wall `index`; its size is that of the edits."""

    KINDS = (
        "upright", "upright", "rim", "rim", "ends", "bevelled", "chamfer",
        "unequal", "hole", "slot", "boss", "step", "both",
    )

    def __init__(self, rng, shape):
        self.index = rng.randrange(len(shape.lines))
        self.size = rng.choice((0.4, 1.0, 2.5))
        self.kind = rng.choice(self.KINDS)
        self.radius = rng.choice((0.5, 2.0))
        self.deep = rng.choice((True, False))
        self.shape = shape

    def edges(self, shape):
        """Points of the blended edges, and the walls beside them."""
        i, h, count = self.index, shape.height, len(shape.lines)
        after = (i + 1) % count
        upright = lambda k: ((*shape.wall(k, 0.5 * h)[0], 0.5 * h), (k - 1, k))
        rim = lambda k: (shape.middle(k, h), (k, None))
        return {
            "upright": lambda: [upright(i)],
            "both": lambda: [upright(i), upright(after)],
            "rim": lambda: [rim(i)],
            "ends": lambda: [rim(after)],
            "bevelled": lambda: [rim(after)],
            "chamfer": lambda: [upright(i), rim(i)],
            "unequal": lambda: [rim(i)],
        }[self.kind]()

    def make(self, part, shape, twin):
        """Put the feature on `shape`; for a `twin`, planes and tools stay
        where they are on the shape the feature was made for."""
        size, h = self.size, shape.height
        if self.kind in ("upright", "both", "rim", "ends"):
            part.add(f"fillet {size} " + " ".join(part.at(p) for p, _ in self.edges(shape)))
        elif self.kind in ("bevelled", "chamfer", "unequal"):
            if twin:
                self.bevel(part)
                return
            edges = " ".join(part.at(p) for p, _ in self.edges(shape))
            if self.kind == "unequal":
                wall = part.text(part.point(shape.middle(self.index, 0.5 * h)))
                part.add(f"chamfer2 {size} {1.7 * size} {wall} {edges}")
            else:
                part.add(f"chamfer {size} {edges}")
        else:
            self.tool(part, twin)

    def has_twin(self, after):
        """Not where the wall below a step leans past the one above it: the
        two meet lower down then, and no half space bounds the solid there."""
        a, b = after.move[self.index]
        return self.kind != "step" or min(a, a + b * after.height) > -1.6 * self.size

    def bevel(self, part):
        for p, (one, two) in self.edges(self.shape):
            n, _ = self.shape.lines[one]
            if two is None:
                down, back = self.size, self.size * (1.7 if self.kind == "unequal" else 1.0)
                n, on = (n[0] * down, n[1] * down, back), (p[0], p[1], p[2] - down)
                along = (-self.shape.lines[one][0][1], self.shape.lines[one][0][0], 0.0)
            else:
                m, _ = self.shape.lines[two]
                # The foot of the cut on the wall `one`, back along it.
                on = (p[0] + n[1] * self.size, p[1] - n[0] * self.size, p[2])
                n, along = (n[0] + m[0], n[1] + m[1], 0.0), (0.0, 0.0, 1.0)
            half_space(part, on, n, along)

    def tool(self, part, twin):
        size, h = self.size, self.shape.height
        (nx, ny), _ = self.shape.lines[self.index]
        x, y, _ = self.shape.middle(self.index, 0.0)
        room = 40.0 if twin else 1.0
        if self.kind == "hole":
            # Its side is `size` from the wall.
            r = self.radius
            x, y = x - nx * (size + r), y - ny * (size + r)
            depth = (h + (room if twin else 2.0)) if self.deep else 0.4 * h
            part.add(f"subtract cylinder {part.place((x, y, h + room), (0, 0, -1))} {r} {depth + room!r}")
            return
        # A bar along the wall: a groove in it, a rib on it, a step at its top.
        low, up = {"slot": (0.4 * h, 0.4 * h + 3.0), "boss": (0.4 * h, 0.4 * h + 3.0), "step": (h - size, h + room)}[self.kind]
        into, out = {"slot": (-size, room), "boss": (-(14.0 if twin else 1.0), size), "step": (-1.6 * size, room)}[self.kind]
        p, q = self.shape.wall(self.index, 0.0)
        length = math.dist(p, q) * {"slot": 0.4, "boss": 0.2, "step": 6.0}[self.kind]
        c = 0.5 * (into + out)
        block = part.place((x + c * nx, y + c * ny, 0.5 * (low + up)), (0, 0, 1), (nx, ny, 0))
        op = "unite" if self.kind == "boss" else "subtract"
        part.add(f"{op} block {block} {out - into!r} {length!r} {up - low!r}")


def edit(part, shape, feature):
    """Change the wall, or one beside it, by a multiple of the size; the
    shape without the feature that this leaves."""
    rng, h = part.rng, shape.height
    by = feature.size * rng.choice(RATIOS) * rng.choice((1.0, -1.0))
    index, count = feature.index, len(shape.lines)
    chosen = {
        "own": [index],
        "next": [(index + 1) % count],
        "before": [(index - 1) % count],
        "around": [(index - 1) % count, (index + 1) % count],
        "all": list(range(count)),
    }[rng.choice(("own", "own", "next", "before", "around", "all"))]

    def spot(i):
        (x0, y0), (x1, y1) = shape.wall(i, 0.0)
        # Off the middle, clear of a feature there and of the ends.
        t = 0.8 if i == index else 0.65
        return part.at((x0 + t * (x1 - x0), y0 + t * (y1 - y0), 0.13 * h))

    faces = " ".join(spot(i) for i in chosen)
    kind = rng.choice(("offset", "offset", "draft", "draft", "top"))
    if kind == "top":
        part.add(f"offset {by!r} {part.at((0.07, -3.3, h))}")
        return Shape(shape.lines, h + by)
    if kind == "offset":
        part.add(f"offset {by!r} {faces}")
        moved = (by, 0.0)
    else:
        # The wall's top or foot moves by `by`.
        level = rng.choice((0.0, h, 0.5 * h, -h))
        slope = by / max(abs(level), abs(h - level))
        pull = part.text(part.vector((0, 0, 1)))
        origin = part.text(part.point((0, 0, level)))
        part.add(f"draft {math.atan(slope)!r} {pull} {origin} {faces}")
        moved = (level * slope, -slope)
    return Shape(shape.lines, h, [moved if i in chosen else (0.0, 0.0) for i in range(count)])


def recipe(seed):
    rng = random.Random(seed)
    name, frame = rng.choice((("world", WORLD), ("tilted", TILTED)))
    shape, convex = base(rng)
    feature = Feature(rng, shape)
    out = []
    # Each edit starts from the same part.
    for number in range(4):
        part = Part(frame, rng)
        prism(part, shape)
        feature.make(part, shape, False)
        after = edit(part, shape, feature)
        tag = f"{seed}_{number}_{name}_{feature.kind}"
        out += [f"recipe v{tag}", *part.lines, "end"]
        twin = Part(frame, rng)
        if convex and feature.has_twin(after) and prism(twin, after):
            feature.make(twin, after, True)
            out += [f"recipe r{tag}", *twin.lines, "end"]
    return "\n".join(out)


def compare(paths):
    """Edits that differ from their twins, by OpenCascade where it has them."""
    last = {}
    for path in paths:
        for line in open(path, encoding="utf-8"):
            row = line.rstrip("\n").split("\t")
            last[row[0]] = row
    counts = {"alike": 0, "no edit": 0, "no twin": 0, "DIFFERENT": 0}
    for name, row in sorted(last.items()):
        twin = last.get("r" + name[1:])
        if name[0] != "v":
            continue
        if row[3] not in ("agree", "occt", "WRONG"):
            what = "no edit"
        elif twin is None or twin[3] != "agree":
            what = "no twin"
        else:
            pairs = [(float(row[i]), float(twin[i + 3])) for i in (7, 8)]
            alike = all(abs(a - b) <= 1.0e-7 * abs(b) for a, b in pairs)
            what = "alike" if alike else "DIFFERENT"
        counts[what] += 1
        if what in ("DIFFERENT", "no edit"):
            print(what, *row[:5], *row[7:9], *(twin[3:5] + twin[10:12] if twin else ["-"]))
    print(*(f"{key}: {value}" for key, value in counts.items()), sep=", ")


def main():
    if sys.argv[1] == "--compare":
        compare(sys.argv[2:])
        return
    first, count = int(sys.argv[1]), int(sys.argv[2])
    for seed in range(first, first + count):
        print(recipe(seed))


if __name__ == "__main__":
    main()
