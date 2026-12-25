#!/usr/bin/env python3
"""Pairs of free-form B-spline surfaces and their meetings per OpenCascade.

Writes `cases.txt` (the control nets, so that the Rust tests build exactly the
same surfaces) and `reference.txt` (per pair the connected components that
`GeomAPI_IntSS` finds, each with its closed flag, its length and points on it).

OpenCascade returns walking lines, cut at will; pieces are chained here through
coincident ends into components. Its lines are approximations: the points
written are moved by Newton steps onto both surfaces first, so OpenCascade
supplies topology and place only.

    occt-python scripts/oracle/occt/ssx_reference.py crates/kmodel/tests/fixtures/meet
"""

from __future__ import annotations

import math
import random
import sys
from pathlib import Path

import numpy as np
from OCP.Geom import Geom_BSplineSurface
from OCP.GeomAPI import GeomAPI_IntSS
from OCP.collections import Array1_double, Array1_int, Array2_double, Array2_gp_Pnt
from OCP.gp import gp_Pnt, gp_Vec

SAMPLES = 24


def uniform(count, degree):
    inner = count - degree - 1
    return [0.0] * (degree + 1) + [(i + 1) / (inner + 1) for i in range(inner)] + [1.0] * (degree + 1)


def sheet(height, n=7, degree=3, size=2.0, weights=None):
    """A height field over a square; controls at Greville points."""
    knots = uniform(n, degree)
    grid = [sum(knots[i + 1 : i + degree + 1]) / degree for i in range(n)]
    points = [
        [size * (2 * u - 1), size * (2 * v - 1), height(size * (2 * u - 1), size * (2 * v - 1))]
        for u in grid
        for v in grid
    ]
    return {"degree": degree, "n": n, "knots": knots, "points": np.array(points), "weights": weights}


def moved(s, rotation=None, shift=(0, 0, 0)):
    p = s["points"]
    if rotation is not None:
        p = p @ np.array(rotation).T
    return {**s, "points": p + np.array(shift, dtype=float)}


def rotation(rng):
    q = np.array([rng.gauss(0, 1) for _ in range(4)])
    w, x, y, z = q / np.linalg.norm(q)
    return [
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ]


def cases():
    rng = random.Random(20261225)
    bump = lambda h, s=1.0: lambda x, y: h * math.exp(-(x * x + y * y) / (s * s))
    out = []
    for k, lift in enumerate([0.05, 0.02, 0.005, -0.02]):
        # Tops at +0 and -lift: a loop for a positive overlap, none else.
        a = sheet(bump(0.5))
        top = 0.5 * 0  # controls overshoot: calibrated below by sampling
        b = sheet(lambda x, y: -0.9 * bump(0.5, 0.8)(x, y))
        ha, hb = extreme(a, 1), extreme(b, -1)
        out.append((f"bumps_{k}", a, moved(b, shift=(0.0, 0.0, ha - hb - lift + top))))
    saddle = sheet(lambda x, y: 0.35 * (x * x - y * y))
    dome = sheet(lambda x, y: 0.9 - 0.45 * (x * x + y * y))
    out.append(("saddle_dome_0", saddle, dome))
    out.append(("saddle_dome_1", saddle, moved(dome, shift=(0.3, 0.2, -0.3))))
    wave = lambda x, y: 0.2 * math.sin(1.7 * x) * math.cos(1.3 * y)
    ripple = lambda x, y: wave(x, y) + 0.004 * math.sin(2.1 * x + 0.4) * math.sin(1.9 * y - 0.3)
    for k, gap in enumerate([0.0, 0.002, 0.006, 0.02]):
        out.append((f"sheets_{k}", sheet(wave), moved(sheet(ripple), shift=(0, 0, gap))))
    for k in range(24):
        n = rng.choice([5, 6, 7])
        rough = lambda amplitude: (lambda x, y: rng.uniform(-amplitude, amplitude))
        weigh = lambda: [rng.uniform(0.7, 1.4) for _ in range(n * n)] if k % 3 == 0 else None
        a = sheet(rough(0.6), n=n, weights=weigh())
        b = sheet(rough(0.6), n=n, weights=weigh())
        if k % 2:
            b = moved(b, rotation(rng), [rng.uniform(-0.4, 0.4) for _ in range(3)])
        out.append((f"random_{k:02}", a, b))
    for name in ["bumps_0", "saddle_dome_1", "random_03", "random_06"]:
        _, a, b = next(c for c in out if c[0] == name)
        r, s = rotation(rng), (10000.0, -7000.0, 4000.0)
        out.append((name + "_far", moved(a, r, s), moved(b, r, s)))
    return out


def extreme(s, sign):
    surface = occt(s)
    best = -math.inf
    for i in range(401):
        for j in range(401):
            best = max(best, sign * surface.Value(i / 400, j / 400).Z())
    return sign * best


def occt(s):
    n, d = s["n"], s["degree"]
    points, weights = Array2_gp_Pnt(1, n, 1, n), Array2_double(1, n, 1, n)
    for i in range(n):
        for j in range(n):
            points.SetValue(i + 1, j + 1, gp_Pnt(*map(float, s["points"][i * n + j])))
            weights.SetValue(i + 1, j + 1, s["weights"][i * n + j] if s["weights"] else 1.0)
    distinct = sorted(set(s["knots"]))
    knots = Array1_double(1, len(distinct))
    mults = Array1_int(1, len(distinct))
    for i, k in enumerate(distinct):
        knots.SetValue(i + 1, k)
        mults.SetValue(i + 1, s["knots"].count(k))
    return Geom_BSplineSurface(points, weights, knots, knots, mults, mults, d, d)


def closest(surface, p, uv):
    """Parameters of the nearest point by Newton steps, and that point."""
    for _ in range(30):
        q, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
        surface.D1(*uv, q, du, dv)
        J = np.array([[du.X(), dv.X()], [du.Y(), dv.Y()], [du.Z(), dv.Z()]])
        r = p - np.array([q.X(), q.Y(), q.Z()])
        step = np.linalg.lstsq(J, r, rcond=None)[0]
        uv = np.clip(uv + step, 0.0, 1.0)
        if np.abs(step).max() < 1e-14:
            break
    q, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    surface.D1(*uv, q, du, dv)
    n = du.Crossed(dv)
    n = np.array([n.X(), n.Y(), n.Z()])
    return uv, np.array([q.X(), q.Y(), q.Z()]), n / np.linalg.norm(n)


def seed(surface, p):
    best = None
    for i in range(21):
        for j in range(21):
            q = surface.Value(i / 20, j / 20)
            d = (q.X() - p[0]) ** 2 + (q.Y() - p[1]) ** 2 + (q.Z() - p[2]) ** 2
            if best is None or d < best[0]:
                best = (d, i / 20, j / 20)
    return np.array(best[1:])


def onto(a, b, p):
    """The point moved onto both surfaces."""
    ua, ub = seed(a, p), seed(b, p)
    for _ in range(12):
        ua, qa, na = closest(a, p, ua)
        ub, qb, nb = closest(b, p, ub)
        M = np.array([na, nb, np.cross(na, nb)])
        p = p + np.linalg.lstsq(M, np.array([na @ (qa - p), nb @ (qb - p), 0.0]), rcond=None)[0]
    return p, max(np.linalg.norm(qa - p), np.linalg.norm(qb - p))


def components(a, b):
    meeting = GeomAPI_IntSS(a, b, 1e-7)
    if not meeting.IsDone():
        return None
    pieces = []
    for i in range(1, meeting.NbLines() + 1):
        c = meeting.Line(i)
        lo, hi = c.FirstParameter(), c.LastParameter()
        ts = [lo + (hi - lo) * k / 400 for k in range(401)]
        pieces.append(np.array([[p.X(), p.Y(), p.Z()] for p in map(c.Value, ts)]))
    pieces = [p for p in pieces if np.linalg.norm(np.diff(p, axis=0), axis=1).sum() > 1e-6]
    near = lambda x, y: np.linalg.norm(x - y) < 2e-5
    chains = []
    while pieces:
        chain = pieces.pop(0)
        grown = True
        while grown and not (near(chain[0], chain[-1]) and len(chain) > 3):
            grown = False
            for k, piece in enumerate(pieces):
                for turned in (piece, piece[::-1]):
                    if near(chain[-1], turned[0]):
                        chain = np.vstack([chain, turned[1:]])
                    elif near(chain[0], turned[-1]):
                        chain = np.vstack([turned[:-1], chain])
                    else:
                        continue
                    pieces.pop(k)
                    grown = True
                    break
                if grown:
                    break
        chains.append((near(chain[0], chain[-1]), chain))
    return chains


def text(values):
    return " ".join(repr(float(v)) for v in values)


def main():
    folder = Path(sys.argv[1])
    nets, found = [], []
    for name, a, b in cases():
        nets.append(f"case {name}")
        for s in (a, b):
            nets.append(f"surface {s['degree']} {s['n']} {int(s['weights'] is not None)}")
            nets.append(text(s["knots"]))
            nets.append(text(s["points"].ravel()))
            if s["weights"]:
                nets.append(text(s["weights"]))
        sa, sb = occt(a), occt(b)
        chains = components(sa, sb)
        if chains is None:
            found.append(f"case {name} failed")
            continue
        found.append(f"case {name} {len(chains)}")
        for closed, chain in chains:
            length = np.linalg.norm(np.diff(chain, axis=0), axis=1).sum()
            picks = np.linspace(0, len(chain) - 1, SAMPLES + 2).astype(int)[1:-1]
            points, worst = [], 0.0
            for k in picks:
                p, off = onto(sa, sb, chain[k])
                worst = max(worst, off)
                points.append(p)
            print(name, "closed" if closed else "open", round(length, 6), f"{worst:.1e}")
            found.append(f"component {int(closed)} {length!r} {worst:.1e}".replace("np.float64(", "").replace(")", ""))
            found.append(text(np.array(points).ravel()))
        if not chains:
            print(name, "apart")
    head = "# generated by scripts/oracle/occt/ssx_reference.py\n"
    (folder / "cases.txt").write_text(head + "\n".join(nets) + "\n")
    (folder / "reference.txt").write_text(head + "\n".join(found) + "\n")


if __name__ == "__main__":
    main()
