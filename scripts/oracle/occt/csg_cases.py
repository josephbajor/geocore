#!/usr/bin/env python3
"""Generate the CSG differential case file shared by geocore and OpenCascade.

The case file is a line-oriented stack program, deliberately trivial to parse
in any language:

    case <name>
    block    ox oy oz  zx zy zz  xx xy xz  dx dy dz
    cylinder ox oy oz  zx zy zz  xx xy xz  radius height
    cone     ox oy oz  zx zy zz  xx xy xz  base_radius top_radius height
    sphere   ox oy oz  zx zy zz  xx xy xz  radius
    torus    ox oy oz  zx zy zz  xx xy xz  major_radius minor_radius
    unite | subtract | intersect
    end

`block` pushes a block centred on the frame origin with side lengths along the
frame axes. `cylinder` pushes a cylinder whose base disc lies in the frame XY
plane and which extends by `height` along the frame Z axis. `cone` pushes a
frustum with its base disc of `base_radius` in the frame XY plane and its top
disc of `top_radius` at `height`. `sphere` is centred on the frame origin.
`torus` has its spine circle of `major_radius` in the frame XY plane about the
frame Z axis and a tube of `minor_radius`. The frame is
`(origin, z, x_hint)`: X is the hint made orthogonal to Z, Y = Z x X. An
operator pops the right operand, then the left, and pushes the result.

Output is deterministic: curated feature-style cases first, then seeded
families. Random families avoid tangent contact by construction (grid
positions with off-grid radii) because a regularized result is ill-conditioned
there; coincident coplanar faces are deliberately common.

The default set (`cases.txt`) holds blocks and cylinders. `--set revolved`
writes the second set (`cases_revolved.txt`): cones, spheres, tori, and
oblique plane cuts of cylinders and cones. Its seeded families stay within
configurations whose intersection curves are lines, circles, and ellipses and
reject tangent contact; a few curated cases named `*_nonconic_*` and
`*_tangent_*` deliberately leave that set.

`--set sections` writes the third (`cases_sections.txt`): surfaces meeting in
curves that are no conics, inside the faces or only outside them.

Usage: csg_cases.py OUTPUT [--set revolved|sections]
"""

from __future__ import annotations

import math
import sys

Z = (0.0, 0.0, 1.0)
X = (1.0, 0.0, 0.0)
Y = (0.0, 1.0, 0.0)


class Lcg:
    """Small deterministic generator, identical on every platform."""

    def __init__(self, seed: int) -> None:
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next(self) -> int:
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return self.state >> 33

    def below(self, bound: int) -> int:
        return self.next() % bound

    def pick(self, items):
        return items[self.below(len(items))]

    def unit(self) -> float:
        return self.next() / float(1 << 31)


def fmt(value: float) -> str:
    return repr(float(value))


def block(origin, extents, z=Z, x=X) -> str:
    return "block " + " ".join(fmt(v) for v in (*origin, *z, *x, *extents))


def cylinder(origin, radius, height, z=Z, x=X) -> str:
    return "cylinder " + " ".join(fmt(v) for v in (*origin, *z, *x, radius, height))


def case(name: str, *lines: str) -> list[str]:
    return [f"case {name}", *lines, "end"]


def plate() -> str:
    return block((0, 0, 0), (10, 8, 2))


def l_shape() -> list[str]:
    """L-shaped prism from two flush blocks."""
    return [block((0, 0, 0), (6, 2, 2)), block((-2, 2, 0), (2, 2, 2)), "unite"]


def hex_prism() -> list[str]:
    """Regular hexagonal prism as the intersection of three slabs."""
    lines = []
    for index in range(3):
        angle = index * math.pi / 3.0
        direction = (math.cos(angle), math.sin(angle), 0.0)
        lines.append(block((0, 0, 0), (4, 12, 3), z=Z, x=direction))
        if index:
            lines.append("intersect")
    return lines


def curated() -> list[list[str]]:
    tilt = (0.0, math.sin(0.3), math.cos(0.3))
    return [
        # Planar, convex operands.
        case("plate_unite_overlapping_block", plate(), block((4, 0, 0.5), (4, 3, 2)), "unite"),
        case("plate_subtract_pocket", plate(), block((1, 1, 0.5), (3, 2, 1)), "subtract"),
        case("plate_subtract_through_slot", plate(), block((0, 0, 0), (4, 2, 4)), "subtract"),
        case("plate_subtract_corner_notch", plate(), block((5, 4, 0), (4, 4, 4)), "subtract"),
        case("plate_subtract_edge_step", plate(), block((5, 0, 1), (4, 10, 2)), "subtract"),
        case("plate_intersect_block", plate(), block((4, 3, 0.5), (4, 4, 4)), "intersect"),
        case("plate_unite_flush_boss", plate(), block((0, 0, 2), (4, 3, 2)), "unite"),
        case("plate_unite_flush_side", plate(), block((7, 0, 0), (4, 8, 2)), "unite"),
        case("plate_unite_flush_side_partial", plate(), block((7, 1, 0.5), (4, 3, 1)), "unite"),
        case("plate_unite_disjoint", plate(), block((20, 0, 0), (2, 2, 2)), "unite"),
        case("plate_intersect_disjoint", plate(), block((20, 0, 0), (2, 2, 2)), "intersect"),
        case("plate_subtract_all", plate(), block((0, 0, 0), (12, 10, 4)), "subtract"),
        case("plate_subtract_split_in_two", plate(), block((0, 0, 0), (2, 10, 4)), "subtract"),
        case("plate_subtract_cavity", plate(), block((0, 0, 0), (4, 4, 1)), "subtract"),
        case("plate_unite_tilted_block", plate(), block((0, 0, 1), (3, 3, 3), z=tilt), "unite"),
        case("plate_subtract_tilted_block", plate(), block((0, 0, 1), (3, 3, 3), z=tilt), "subtract"),
        case("block_unite_identical", plate(), plate(), "unite"),
        case("block_intersect_identical", plate(), plate(), "intersect"),
        case("block_subtract_identical", plate(), plate(), "subtract"),
        # Non-convex planar operands and compositions.
        case("l_shape", *l_shape()),
        case("l_shape_subtract_block", *l_shape(), block((1, 0, 0), (1, 1, 4)), "subtract"),
        case("l_shape_unite_block", *l_shape(), block((2, 2, 0), (2, 2, 2)), "unite"),
        case("hex_prism", *hex_prism()),
        case("stair", plate(), block((2.5, 0, 2), (5, 8, 2)), "unite", block((3.75, 0, 4), (2.5, 8, 2)), "unite"),
        case(
            "frame",
            plate(),
            block((0, 0, 0), (6, 4, 4)),
            "subtract",
            block((0, 0, 0), (12, 1, 1)),
            "unite",
        ),
        # Plane / cylinder: axis normal to faces.
        case("plate_unite_boss", plate(), cylinder((0, 0, 1), 1.5, 2), "unite"),
        case("plate_unite_sunk_boss", plate(), cylinder((0, 0, 0), 1.5, 3), "unite"),
        case("plate_subtract_through_hole", plate(), cylinder((0, 0, -2), 1.0, 4), "subtract"),
        case("plate_subtract_flush_through_hole", plate(), cylinder((0, 0, -1), 1.0, 2), "subtract"),
        case("plate_subtract_blind_hole", plate(), cylinder((0, 0, 0), 1.0, 3), "subtract"),
        case("plate_subtract_flush_blind_hole", plate(), cylinder((0, 0, 0), 1.0, 1), "subtract"),
        case("plate_subtract_edge_half_hole", plate(), cylinder((5, 0, -2), 1.0, 4), "subtract"),
        case("plate_subtract_corner_quarter_hole", plate(), cylinder((5, 4, -2), 1.5, 4), "subtract"),
        case("plate_intersect_cylinder", plate(), cylinder((0, 0, -2), 1.5, 4), "intersect"),
        case("plate_intersect_edge_cylinder", plate(), cylinder((5, 0, -2), 1.5, 4), "intersect"),
        case("plate_subtract_inner_cavity", plate(), cylinder((0, 0, -0.5), 1.0, 1), "subtract"),
        case(
            "plate_two_holes",
            plate(),
            cylinder((-3, 0, -2), 1.0, 4),
            "subtract",
            cylinder((3, 0, -2), 1.0, 4),
            "subtract",
        ),
        case(
            "plate_overlapping_holes",
            plate(),
            cylinder((-0.6, 0, -2), 1.0, 4),
            "subtract",
            cylinder((0.6, 0, -2), 1.0, 4),
            "subtract",
        ),
        case(
            "counterbore",
            plate(),
            cylinder((0, 0, -2), 0.6, 4),
            "subtract",
            cylinder((0, 0, 0.25), 1.2, 2),
            "subtract",
        ),
        case(
            "boss_with_hole",
            plate(),
            cylinder((0, 0, 1), 1.5, 2),
            "unite",
            cylinder((0, 0, -2), 0.7, 6),
            "subtract",
        ),
        case("hex_prism_subtract_hole", *hex_prism(), cylinder((0, 0, -3), 1.0, 6), "subtract"),
        case("l_shape_subtract_hole", *l_shape(), cylinder((1, 0, -3), 0.5, 6), "subtract"),
        # Plane / cylinder: axis parallel to faces.
        case("plate_unite_lying_cylinder", plate(), cylinder((-3, 0, 1), 0.75, 6, z=X, x=Y), "unite"),
        case("plate_subtract_groove", plate(), cylinder((-6, 0, 1), 0.75, 12, z=X, x=Y), "subtract"),
        case("plate_subtract_cross_hole", plate(), cylinder((-6, 0, 0), 0.5, 12, z=X, x=Y), "subtract"),
        case("plate_subtract_blind_cross_hole", plate(), cylinder((-6, 0, 0), 0.5, 4, z=X, x=Y), "subtract"),
        # Cylinder / cylinder: coaxial and parallel axes.
        case("tube", cylinder((0, 0, 0), 2.0, 4), cylinder((0, 0, -1), 1.0, 6), "subtract"),
        case("cup", cylinder((0, 0, 0), 2.0, 4), cylinder((0, 0, 1), 1.5, 4), "subtract"),
        case("stacked_cylinders", cylinder((0, 0, 0), 2.0, 2), cylinder((0, 0, 2), 1.0, 2), "unite"),
        case("stepped_shaft", cylinder((0, 0, 0), 2.0, 2), cylinder((0, 0, 1), 1.0, 3), "unite"),
        case("equal_stacked_cylinders", cylinder((0, 0, 0), 1.0, 2), cylinder((0, 0, 2), 1.0, 2), "unite"),
        case("parallel_cylinders_unite", cylinder((0, 0, 0), 1.0, 3), cylinder((1.2, 0, 0), 1.0, 3), "unite"),
        case("parallel_cylinders_intersect", cylinder((0, 0, 0), 1.0, 3), cylinder((1.2, 0, 1), 1.0, 3), "intersect"),
        case("parallel_cylinders_subtract", cylinder((0, 0, 0), 1.0, 3), cylinder((1.2, 0, 1), 1.0, 3), "subtract"),
        case("eccentric_tube", cylinder((0, 0, 0), 2.0, 4), cylinder((0.5, 0, -1), 1.0, 6), "subtract"),
        case("cylinder_subtract_flat", cylinder((0, 0, 0), 2.0, 4), block((2.5, 0, 2), (2, 6, 6)), "subtract"),
        case("cylinder_subtract_keyway", cylinder((0, 0, 0), 2.0, 4), block((2, 0, 2), (1.5, 0.8, 6)), "subtract"),
        case("cylinder_intersect_block", cylinder((0, 0, 0), 2.0, 4), block((0, 0, 2), (3, 3, 2)), "intersect"),
        case("cylinder_halved", cylinder((0, 0, 0), 2.0, 4), block((3, 0, 2), (6, 6, 6)), "subtract"),
        # Beyond the plane/cylinder line/circle class: tracked frontier.
        case("plate_subtract_tilted_hole", plate(), cylinder((0, -1.5, -4), 0.8, 10, z=tilt), "subtract"),
        case("plate_unite_tilted_boss", plate(), cylinder((0, 0, 0), 0.8, 4, z=tilt), "unite"),
        case("crossing_cylinders_unite", cylinder((0, 0, -3), 1.0, 6), cylinder((-3, 0, 0), 0.6, 6, z=X, x=Y), "unite"),
        case("crossing_cylinders_subtract", cylinder((0, 0, -3), 1.0, 6), cylinder((-3, 0, 0), 0.6, 6, z=X, x=Y), "subtract"),
        case("shaft_cross_hole", cylinder((0, 0, -3), 1.0, 6), cylinder((-3, 0, 0), 0.4, 6, z=X, x=Y), "subtract"),
    ]


GRID = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0]
SIZES = [1.0, 2.0, 3.0, 4.0]
RADII = [0.3, 0.7, 1.1]
OPERATORS = ["unite", "subtract", "intersect"]


def grid_block(rng: Lcg) -> str:
    origin = tuple(rng.pick(GRID) for _ in range(3))
    extents = tuple(rng.pick(SIZES) for _ in range(3))
    return block(origin, extents)


def grid_cylinder(rng: Lcg, axes) -> str:
    z, x = rng.pick(axes)
    origin = tuple(rng.pick(GRID) for _ in range(3))
    return cylinder(origin, rng.pick(RADII), rng.pick(SIZES), z=z, x=x)


def random_direction(rng: Lcg):
    while True:
        vector = tuple(2.0 * rng.unit() - 1.0 for _ in range(3))
        norm = math.sqrt(sum(v * v for v in vector))
        if 0.2 < norm <= 1.0:
            return tuple(v / norm for v in vector)


def generic_block(rng: Lcg) -> str:
    origin = tuple(3.0 * rng.unit() - 1.5 for _ in range(3))
    extents = tuple(1.0 + 3.0 * rng.unit() for _ in range(3))
    z = random_direction(rng)
    while True:
        x = random_direction(rng)
        if abs(sum(a * b for a, b in zip(z, x))) < 0.9:
            break
    return block(origin, extents, z=z, x=x)


def parallel_cylinders_clear(specs) -> bool:
    """Reject parallel cylinders whose side walls are tangent or coincident."""
    for i, (ci, ri) in enumerate(specs):
        for cj, rj in specs[i + 1 :]:
            distance = math.hypot(ci[0] - cj[0], ci[1] - cj[1])
            if abs(distance - (ri + rj)) < 1e-3 or abs(distance - abs(ri - rj)) < 1e-3:
                return False
    return True


def families() -> list[list[str]]:
    cases: list[list[str]] = []

    rng = Lcg(0x5EED0001)
    for index in range(40):
        cases.append(case(f"grid_blocks_pair_{index:02d}", grid_block(rng), grid_block(rng), rng.pick(OPERATORS)))

    rng = Lcg(0x5EED0002)
    for index in range(30):
        lines = [grid_block(rng)]
        for _ in range(2 + rng.below(3)):
            lines += [grid_block(rng), rng.pick(OPERATORS)]
        cases.append(case(f"grid_blocks_chain_{index:02d}", *lines))

    rng = Lcg(0x5EED0003)
    for index in range(30):
        cases.append(case(f"generic_blocks_pair_{index:02d}", generic_block(rng), generic_block(rng), rng.pick(OPERATORS)))

    rng = Lcg(0x5EED0004)
    for index in range(15):
        lines = [generic_block(rng)]
        for _ in range(2 + rng.below(2)):
            lines += [generic_block(rng), rng.pick(OPERATORS)]
        cases.append(case(f"generic_blocks_chain_{index:02d}", *lines))

    # Cylinders along Z against grid blocks: holes, bosses, notches.
    rng = Lcg(0x5EED0005)
    z_only = [(Z, X)]
    for index in range(40):
        cases.append(case(f"grid_block_zcyl_{index:02d}", grid_block(rng), grid_cylinder(rng, z_only), rng.pick(OPERATORS)))

    # Cylinders along any coordinate axis against grid blocks.
    rng = Lcg(0x5EED0006)
    any_axis = [(Z, X), (X, Y), (Y, Z)]
    for index in range(40):
        cases.append(case(f"grid_block_axcyl_{index:02d}", grid_block(rng), grid_cylinder(rng, any_axis), rng.pick(OPERATORS)))

    # Parallel-axis cylinder pairs without tangent side walls.
    rng = Lcg(0x5EED0007)
    index = 0
    while index < 30:
        specs = []
        lines = []
        for _ in range(2):
            origin = tuple(rng.pick(GRID) for _ in range(3))
            radius = rng.pick(RADII + [1.6, 2.3])
            specs.append((origin, radius))
            lines.append(cylinder(origin, radius, rng.pick(SIZES)))
        if not parallel_cylinders_clear(specs):
            continue
        cases.append(case(f"parallel_cylinders_{index:02d}", *lines, rng.pick(OPERATORS)))
        index += 1

    # Feature-style chains: a plate with several Z holes, bosses, and pockets.
    rng = Lcg(0x5EED0008)
    index = 0
    while index < 30:
        lines = [block((0, 0, 0), (8, 8, 2))]
        specs = []
        for _ in range(2 + rng.below(4)):
            if rng.below(3) == 0:
                origin = (rng.pick(GRID), rng.pick(GRID), rng.pick([-0.5, 0.0, 0.5, 1.0]))
                lines += [block(origin, (rng.pick(SIZES), rng.pick(SIZES), rng.pick(SIZES))), rng.pick(OPERATORS[:2])]
            else:
                origin = (rng.pick(GRID), rng.pick(GRID), rng.pick([-2.0, -1.0, 0.0, 1.0]))
                radius = rng.pick(RADII)
                specs.append((origin, radius))
                lines += [cylinder(origin, radius, rng.pick(SIZES)), rng.pick(OPERATORS[:2])]
        if not parallel_cylinders_clear(specs):
            continue
        cases.append(case(f"plate_features_{index:02d}", *lines))
        index += 1

    return cases


def main(argv: list[str]) -> int:
    chosen = "default"
    if "--set" in argv:
        index = argv.index("--set")
        if index + 1 >= len(argv) or argv[index + 1] not in ("revolved", "sections"):
            print(__doc__, file=sys.stderr)
            return 2
        chosen = argv[index + 1]
        del argv[index : index + 2]
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    if chosen == "revolved":
        from csg_cases_revolved import revolved_cases

        lines = ["# geocore CSG differential cases, revolved set v1 (generated by scripts/oracle/occt/csg_cases.py --set revolved)"]
        entries = revolved_cases()
    elif chosen == "sections":
        from csg_cases_sections import cases

        lines = ["# geocore CSG differential cases, sections set v1 (generated by scripts/oracle/occt/csg_cases.py --set sections)"]
        entries = cases()
    else:
        lines = ["# geocore CSG differential cases v1 (generated by scripts/oracle/occt/csg_cases.py)"]
        entries = curated() + families()
    names = [entry[0] for entry in entries]
    assert len(names) == len(set(names)), "duplicate case names"
    for entry in entries:
        lines.extend(entry)
    with open(argv[1], "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
