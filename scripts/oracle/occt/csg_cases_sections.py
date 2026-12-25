"""Cases whose results have general intersection edges, or whose surfaces
would meet in one outside the faces (see `csg_cases.py`).

Three groups, each emitted in world axes and in general position:

* `apart_*`: the carriers of some faces meet in a curve that is no line,
  circle or ellipse, but not inside the faces. The results have only conic
  edges.
* `section_*`: one or more operations that do meet in such curves: cross
  holes with unequal radii and skew axes, pipe tees, drilled balls, cones and
  tori cut by oblique planes.
* `chain_*`: three or more steps in which later tools cross the intersection
  edges earlier ones made.

A seeded family of cross-drilled shafts follows. Tangent contact is avoided
by construction.
"""

from __future__ import annotations

import math

from csg_cases import Lcg, case
from csg_cases_revolved import (
    CLEAR,
    TILTED,
    WORLD,
    Fr,
    block,
    cone,
    cylinder,
    family_frame,
    half_space,
    sphere,
    tilt,
    torus,
)

XZ = (1.0, 0.0, 0.0)
YZ = (0.0, 1.0, 0.0)
ZX = (0.0, 0.0, 1.0)


def across(fr: Fr, offset, radius, half, axis=XZ, x=ZX):
    """A cylinder along `axis` through `offset`, `2 * half` long."""
    start = tuple(o - half * a for o, a in zip(offset, axis))
    return cylinder(fr, start, radius, 2.0 * half, z=axis, x=x)


def curated(fr: Fr, tag: str) -> list[list[str]]:
    o = (0.0, 0.0, 0.0)
    down = (0.0, 0.0, -1.0)
    n20, x20 = tilt(20.0)
    n50, x50 = tilt(50.0, 30.0)
    n70, x70 = tilt(70.0, 10.0)
    n85, x85 = tilt(85.0)
    skew = (math.cos(0.4), 0.0, math.sin(0.4))
    skew_x = (-math.sin(0.4), 0.0, math.cos(0.4))
    shaft = cylinder(fr, o, 1.0, 4.0)
    big = cylinder(fr, o, 1.7, 5.0)
    frustum = cone(fr, o, 1.6, 0.6, 2.4)
    ring = torus(fr, o, 1.6, 0.5)

    def c(name: str, *lines: str) -> list[str]:
        return case(f"{name}{tag}", *lines)

    return [
        # The campaign's three patterns, at its dimensions.
        c("apart_flange_countersink", cylinder(fr, o, 20, 40), cone(fr, (10, 0, 40), 5, 3, 2, z=down), "subtract"),
        c("apart_cone_end_pocket", cone(fr, o, 20, 10, 20), block(fr, (0, 0, 20), (6, 6, 10)), "subtract"),
        c("apart_cone_end_hole", cone(fr, o, 20, 10, 20), cylinder(fr, (3, 0, 20), 2, 10, z=down), "subtract"),
        c(
            "apart_eccentric_tube_chamfer",
            cylinder(fr, o, 10, 20),
            cylinder(fr, (1, 0, -1), 5, 22),
            "subtract",
            cylinder(fr, (0, 0, 19), 12, 3),
            cone(fr, (0, 0, 19), 10, 9, 1),
            "subtract",
            "subtract",
        ),
        c("apart_hole_beside_countersink", cylinder(fr, o, 20, 10), cone(fr, (8, 0, 10), 6, 3, 3, z=down), "subtract", cylinder(fr, (-8, 2, -1), 3, 12), "subtract"),
        c("apart_ball_seat_in_boss", cylinder(fr, o, 6, 8), sphere(fr, (1.5, 0.5, 9), 2.5), "subtract"),
        c("apart_groove_beside_hole", cylinder(fr, o, 8, 6), cylinder(fr, (0.5, 0, -1), 1.5, 8), "subtract", torus(fr, (0, 0, 6), 5, 1), "subtract"),
        c("apart_two_blind_cross_holes", block(fr, o, (12, 12, 12)), cylinder(fr, (-7, 0, 1), 2, 5, z=XZ, x=ZX), "subtract", cylinder(fr, (1, -7, 0), 1.5, 5, z=YZ, x=ZX), "subtract"),
        # Single operations.
        c("section_cross_hole", shaft, across(fr, (0, 0, 2), 0.5, 2), "subtract"),
        c("section_cross_hole_offset", shaft, across(fr, (0, 0.3, 2), 0.45, 2), "subtract"),
        c("section_cross_hole_skew", shaft, across(fr, (0, -0.25, 2), 0.35, 3, skew, skew_x), "subtract"),
        c("section_blind_cross_hole", shaft, cylinder(fr, (0.1, 0.2, 2), 0.4, 2, z=XZ, x=ZX), "subtract"),
        c("section_side_groove", shaft, across(fr, (0, 0.9, 2), 0.4, 2), "subtract"),
        c("section_tee_unite", big, cylinder(fr, (0, 0, 2.5), 1.1, 4, z=XZ, x=ZX), "unite"),
        c("section_tee_offset_unite", big, cylinder(fr, (0, 0.4, 2.5), 0.9, 4, z=XZ, x=ZX), "unite"),
        c("section_lateral_unite", big, cylinder(fr, (0, 0, 2.0), 0.8, 4, z=skew, x=skew_x), "unite"),
        c("section_cross_intersect", big, across(fr, (0, 0.3, 2.5), 1.1, 4), "intersect"),
        c("section_ball_drilled", sphere(fr, o, 1.7), cylinder(fr, (0.5, 0.2, -3), 0.6, 6), "subtract"),
        c("section_ball_notched", sphere(fr, o, 1.7), cylinder(fr, (1.4, 0, -3), 0.6, 6), "subtract"),
        c("section_ball_on_pipe_unite", big, sphere(fr, (1.2, 0.3, 2.5), 1.3), "unite"),
        c("section_ball_and_cone_subtract", sphere(fr, o, 1.7), cone(fr, (0.4, 0, -2), 1.0, 0.3, 4), "subtract"),
        c("section_cone_oblique_steep", frustum, half_space(fr, (0.7, 0, 1.2), n85, x85), "subtract"),
        c("section_cone_oblique_steeper", frustum, half_space(fr, (0.5, 0, 1.2), n70, x70), "subtract"),
        c("section_cone_flat", frustum, half_space(fr, (0.9, 0, 0), XZ, ZX), "subtract"),
        c("section_cone_cross_hole", frustum, across(fr, (0, 0.1, 0.8), 0.35, 3), "subtract"),
        c("section_cone_on_cone_unite", frustum, cone(fr, (0, 0, 0.9), 0.5, 0.3, 3, z=XZ, x=ZX), "unite"),
        c("section_torus_oblique", ring, half_space(fr, (0, 0, 0.05), tilt(8.0)[0], tilt(8.0)[1]), "subtract"),
        c("section_torus_parted", ring, half_space(fr, (0.3, 0, 0), n70, x70), "subtract"),
        c("section_torus_steep", ring, half_space(fr, (0.9, 0.1, 0), n50, x50), "subtract"),
        c("section_torus_chord", ring, half_space(fr, (1.5, 0, 0), XZ, ZX), "subtract"),
        c("section_torus_drilled", ring, cylinder(fr, (1.55, 0.1, -2), 0.2, 4), "subtract"),
        c("section_torus_ball", ring, sphere(fr, (1.6, 0.2, 0.3), 0.7), "unite"),
        # Later tools cross earlier intersection edges.
        c(
            "chain_shaft_two_holes_flat",
            shaft,
            across(fr, (0, 0, 2), 0.5, 2),
            "subtract",
            across(fr, (0, 0, 2), 0.3, 2, YZ),
            "subtract",
            block(fr, (1.2, 0, 2), (0.8, 3, 5)),
            "subtract",
        ),
        c(
            "chain_shaft_hole_slot_hole",
            shaft,
            across(fr, (0, 0.2, 1.8), 0.45, 2),
            "subtract",
            block(fr, (0.9, 0.1, 2.1), (0.7, 0.4, 2.2)),
            "subtract",
            cylinder(fr, (0.1, 0.1, -1), 0.3, 6),
            "subtract",
        ),
        c(
            "chain_tee_bored",
            big,
            cylinder(fr, (0, 0, 2.5), 1.1, 4, z=XZ, x=ZX),
            "unite",
            cylinder(fr, (0, 0, -1), 1.3, 7),
            "subtract",
            cylinder(fr, (0, 0, 2.5), 0.8, 5, z=XZ, x=ZX),
            "subtract",
        ),
        c(
            "chain_ball_drilled_split",
            sphere(fr, o, 1.7),
            cylinder(fr, (0.4, 0.2, -3), 0.6, 6),
            "subtract",
            block(fr, (0, 2.3, 0), (5, 4, 5)),
            "subtract",
            half_space(fr, (0, 0, 1.1), n20, x20),
            "subtract",
        ),
        c(
            "chain_cone_flat_hole_top",
            frustum,
            half_space(fr, (0.8, 0, 0), XZ, ZX),
            "subtract",
            across(fr, (0, 0.2, 0.9), 0.3, 3),
            "subtract",
            half_space(fr, (0, 0, 1.7), n20, x20),
            "subtract",
        ),
        c(
            "chain_torus_sliced_drilled",
            ring,
            half_space(fr, (0, 0, 0.05), tilt(8.0)[0], tilt(8.0)[1]),
            "subtract",
            cylinder(fr, (1.55, 0.1, -2), 0.2, 4),
            "subtract",
            block(fr, (-1.5, 0.3, 0), (2, 0.6, 3)),
            "subtract",
        ),
        c(
            "chain_through_the_edge",
            shaft,
            across(fr, (0, 0, 2), 0.6, 2),
            "subtract",
            cylinder(fr, (0.3, 0.55, 0), 0.35, 5),
            "subtract",
            across(fr, (0, 0.1, 2.5), 0.25, 2),
            "subtract",
        ),
    ]


def shafts(count: int) -> list[list[str]]:
    """Shafts with two cross holes at seeded offsets and angles, sometimes
    crossing each other, then a flat or a bore."""
    rng = Lcg(20261225)
    out = []
    while len(out) < count:
        i = len(out)
        fr = family_frame(i)
        lines = [cylinder(fr, (0, 0, 0), 1.0, 4.0)]
        holes = []
        for _ in range(2):
            r = rng.pick([0.2, 0.3, 0.4, 0.5])
            e = rng.pick([-0.35, -0.2, 0.0, 0.15, 0.3])
            z = rng.pick([1.3, 1.7, 2.1, 2.6])
            a = rng.pick([0.0, 0.5, 1.1, 1.9, 2.6])
            axis = (math.cos(a), math.sin(a), 0.0)
            off = (-e * axis[1], e * axis[0], z)
            lines += [across(fr, off, r, 2.0, axis), "subtract"]
            holes.append((r, e, z, axis))
        gaps = []
        if rng.pick([0, 1]):
            lines += [block(fr, (1.15, 0.1, 2), (rng.pick([0.7, 0.9]), 3, 5)), "subtract"]
        else:
            bore = rng.pick([0.25, 0.45])
            lines += [cylinder(fr, (0.1, -0.05, -1), bore, 6), "subtract"]
            # Offsets of the bore's axis from the holes': all are across `z`.
            gaps = [(bore, r, abs(-0.1 * a[1] - 0.05 * a[0] - e)) for r, e, _, a in holes]
        gaps.append((holes[0][0], holes[1][0], abs(holes[0][2] - holes[1][2])))
        if any(abs(d - abs(p + s * q)) < CLEAR for p, q, d in gaps for s in (1.0, -1.0)):
            continue
        out.append(case(f"shaft_{i:02d}", *lines))
    return out


def cases() -> list[list[str]]:
    return curated(WORLD, "") + curated(TILTED, "_tilted") + shafts(24)
