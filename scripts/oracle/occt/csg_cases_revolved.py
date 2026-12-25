"""Revolved-primitive cases for the CSG differential (see `csg_cases.py`).

Cones, spheres, tori, and oblique plane cuts of cylinders and cones. Every
case is written in a local frame and emitted through a rigid frame, so the
same construction appears axis-aligned and in general position.

The seeded families keep to configurations whose surface intersections are
lines, circles, and ellipses:

* a plane meets a sphere in a circle wherever it cuts it;
* surfaces of revolution sharing an axis (a sphere centred on it) meet in
  circles;
* a plane meets a cone or a torus in conics only when it is perpendicular to
  the axis or contains it, and a cylinder or cone in an ellipse when it is
  oblique with a closed section.

They reject tangent contact by construction, because a regularized result is
ill-conditioned there. Curated cases named `nonconic` or `tangent` leave that
set on purpose, to keep the frontier measured.
"""

from __future__ import annotations

import math

from csg_cases import GRID, OPERATORS, RADII, SIZES, X, Y, Z, Lcg, case, fmt

CLEAR = 1e-3


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(v):
    norm = math.sqrt(sum(c * c for c in v))
    return tuple(c / norm for c in v)


class Fr:
    """Rigid frame `(origin, z, x_hint)`; maps local points and directions."""

    def __init__(self, origin=(0.0, 0.0, 0.0), z=Z, x=X) -> None:
        self.o = tuple(float(c) for c in origin)
        self.z = _unit(z)
        dot = sum(a * b for a, b in zip(x, self.z))
        self.x = _unit(tuple(a - dot * b for a, b in zip(x, self.z)))
        self.y = _cross(self.z, self.x)

    def vec(self, v):
        return tuple(v[0] * self.x[i] + v[1] * self.y[i] + v[2] * self.z[i] for i in range(3))

    def pt(self, p):
        return tuple(o + d for o, d in zip(self.o, self.vec(p)))


WORLD = Fr()
TILTED = Fr((0.3, -0.2, 0.1), (0.36, 0.48, 0.8), (0.8, -0.6, 0.0))


def prim(fr: Fr, kind: str, origin, dims, z=Z, x=X) -> str:
    values = (*fr.pt(origin), *fr.vec(z), *fr.vec(x), *dims)
    return kind + " " + " ".join(fmt(v) for v in values)


def block(fr, origin, extents, z=Z, x=X):
    return prim(fr, "block", origin, extents, z, x)


def cylinder(fr, origin, radius, height, z=Z, x=X):
    return prim(fr, "cylinder", origin, (radius, height), z, x)


def cone(fr, origin, base_radius, top_radius, height, z=Z, x=X):
    return prim(fr, "cone", origin, (base_radius, top_radius, height), z, x)


def sphere(fr, origin, radius):
    return prim(fr, "sphere", origin, (radius,))


def torus(fr, origin, major, minor, z=Z, x=X):
    return prim(fr, "torus", origin, (major, minor), z, x)


def tilt(degrees: float, azimuth_degrees: float = 0.0):
    """Unit direction `degrees` away from +Z toward the given azimuth, and an
    in-plane X hint perpendicular to it."""
    t, a = math.radians(degrees), math.radians(azimuth_degrees)
    n = (math.sin(t) * math.cos(a), math.sin(t) * math.sin(a), math.cos(t))
    x = (math.cos(t) * math.cos(a), math.cos(t) * math.sin(a), -math.sin(t))
    return n, x


def half_space(fr, point, n, x, thickness=6.0, lateral=12.0):
    """A block large enough to act as the half-space on the `+n` side of the
    plane through `point` for the unit-scale solids used here."""
    centre = tuple(p + 0.5 * thickness * c for p, c in zip(point, n))
    return block(fr, centre, (lateral, lateral, thickness), z=n, x=x)


def slab(fr, point, n, x, thickness, lateral=12.0):
    """A block centred on `point` with two faces perpendicular to `n`."""
    return block(fr, point, (lateral, lateral, thickness), z=n, x=x)


def curated(fr: Fr, tag: str) -> list[list[str]]:
    o = (0.0, 0.0, 0.0)
    s13 = sphere(fr, o, 1.3)
    s17 = sphere(fr, o, 1.7)
    frustum = cone(fr, o, 1.6, 0.6, 2.4)
    ring = torus(fr, o, 1.6, 0.5)
    plate = block(fr, o, (10, 8, 2))
    n20, x20 = tilt(20.0)
    n25, x25 = tilt(25.0, 40.0)
    n30, x30 = tilt(30.0, -70.0)
    gz, gx = (0.48, -0.6, 0.64), (0.8, 0.6, 0.0)

    def c(name: str, *lines: str) -> list[str]:
        return case(f"{name}{tag}", *lines)

    return [
        # Spheres against planes: every cut is a circle.
        c("sphere_in_block_intersect", s13, block(fr, o, (4, 4, 4)), "intersect"),
        c("sphere_cap_subtract", s13, block(fr, (0, 0, 2.4), (4, 4, 4)), "subtract"),
        c("sphere_zone_intersect", s13, block(fr, (0, 0, 0.1), (4, 4, 1.0)), "intersect"),
        c("sphere_six_caps_intersect", s13, block(fr, o, (2, 2, 2)), "intersect"),
        c("sphere_box_corners_intersect", sphere(fr, o, 1.6), block(fr, o, (2, 2, 2)), "intersect"),
        c("sphere_box_offset_intersect", sphere(fr, (0.3, -0.2, 0.1), 1.5), block(fr, o, (2.2, 1.8, 2.6)), "intersect"),
        c("sphere_box_generic_subtract", s17, block(fr, (0.9, 0.4, 0.7), (2.0, 3.0, 1.6), z=gz, x=gx), "subtract"),
        c("block_corner_sphere_subtract", block(fr, o, (3, 3, 3)), sphere(fr, (1.5, 1.5, 1.5), 1.1), "subtract"),
        c("block_inner_sphere_subtract", block(fr, o, (4, 4, 4)), s13, "subtract"),
        c("block_dome_unite", block(fr, o, (4, 4, 2)), sphere(fr, (0, 0, 1), 1.3), "unite"),
        c("block_edge_sphere_unite", block(fr, o, (4, 4, 2)), sphere(fr, (2, 0, 1), 0.9), "unite"),
        c("block_edge_sphere_subtract", block(fr, o, (4, 4, 2)), sphere(fr, (2, 0, 1), 0.9), "subtract"),
        # Spheres against coaxial cylinders and each other.
        c("napkin_ring_subtract", s17, cylinder(fr, (0, 0, -3), 0.9, 6), "subtract"),
        c("sphere_axial_cylinder_unite", s13, cylinder(fr, (0, 0, -2.5), 0.7, 5), "unite"),
        c("sphere_axial_cylinder_intersect", s17, cylinder(fr, (0, 0, -0.5), 1.1, 3), "intersect"),
        c("sphere_blind_hole_subtract", s17, cylinder(fr, (0, 0, 0.2), 0.7, 3), "subtract"),
        c("spheres_unite", s13, sphere(fr, (1.1, 0.4, 0.3), 0.9), "unite"),
        c("spheres_intersect", s13, sphere(fr, (1.1, 0.4, 0.3), 0.9), "intersect"),
        c("spheres_subtract", s13, sphere(fr, (1.1, 0.4, 0.3), 0.9), "subtract"),
        c("spheres_nested_subtract", s17, sphere(fr, (0.2, 0.1, 0.0), 0.9), "subtract"),
        c("three_spheres_unite", s13, sphere(fr, (1.1, 0.4, 0.3), 0.9), "unite", sphere(fr, (0.5, 1.0, -0.4), 1.1), "unite"),
        c("three_spheres_intersect", s13, sphere(fr, (1.1, 0.4, 0.3), 0.9), "intersect", sphere(fr, (0.5, 1.0, -0.4), 1.1), "intersect"),
        c("sphere_same_intersect", s13, s13, "intersect"),
        c("sphere_nonconic_offaxis_cylinder_subtract", s17, cylinder(fr, (0.5, 0, -3), 0.7, 6), "subtract"),
        c("sphere_tangent_plane_unite", s13, block(fr, (0, 0, 2.3), (4, 4, 2)), "unite"),
        # Frusta.
        c("cone_cylinder_unite", frustum, cylinder(fr, (0, 0, -1), 0.9, 4.4), "unite"),
        c("cone_bore_subtract", frustum, cylinder(fr, (0, 0, -1), 0.3, 4.4), "subtract"),
        c("cone_cylinder_intersect", frustum, cylinder(fr, (0, 0, 0.5), 1.1, 3), "intersect"),
        c("cone_slab_intersect", frustum, block(fr, (0, 0, 1.2), (5, 5, 1.0)), "intersect"),
        c("cone_half_subtract", frustum, block(fr, (2.5, 0, 1.2), (5, 6, 4)), "subtract"),
        c("cone_quarter_intersect", frustum, block(fr, (2.5, 2.5, 1.2), (5, 5, 4)), "intersect"),
        c("cone_oblique_cut_subtract", frustum, half_space(fr, (0, 0, 1.5), n20, x20), "subtract"),
        c("cone_oblique_slab_intersect", frustum, slab(fr, (0, 0, 1.2), n20, x20, 0.6), "intersect"),
        c("cone_sphere_unite", cone(fr, o, 0.4, 1.2, 2.0), sphere(fr, (0, 0, 2.3), 1.3), "unite"),
        c("cone_sphere_intersect", cone(fr, o, 0.4, 1.2, 2.0), sphere(fr, (0, 0, 2.3), 1.3), "intersect"),
        c("cone_sphere_subtract", cone(fr, o, 0.4, 1.2, 2.0), sphere(fr, (0, 0, 2.3), 1.3), "subtract"),
        c("cones_opposed_intersect", frustum, cone(fr, (0, 0, 0.2), 0.5, 1.7, 2.0), "intersect"),
        c("cones_opposed_unite", frustum, cone(fr, (0, 0, 0.2), 0.5, 1.7, 2.0), "unite"),
        c("cones_stacked_unite", frustum, cone(fr, (0, 0, 2.4), 0.6, 1.4, 1.2), "unite"),
        c("cone_same_intersect", frustum, frustum, "intersect"),
        c("cone_nonconic_parallel_plane_subtract", frustum, block(fr, (2.9, 0, 1.2), (5, 6, 4)), "subtract"),
        c("shaft_cone_tip_unite", cylinder(fr, o, 0.7, 3), cone(fr, (0, 0, 3), 0.7, 0.2, 1.0), "unite"),
        c("plate_countersink_subtract", plate, cylinder(fr, (1, 1, -2), 0.5, 4), "subtract", cone(fr, (1, 1, 0.4), 0.5, 1.3, 0.8), "subtract"),
        c("plate_countersink_narrow_subtract", plate, cylinder(fr, (1, 1, -2), 0.5, 4), "subtract", cone(fr, (1, 1, 0.4), 0.3, 1.1, 0.8), "subtract"),
        c("plate_cone_boss_unite", plate, cone(fr, (-2, 1, 1), 1.1, 0.4, 1.2), "unite"),
        c("plate_dimple_subtract", plate, sphere(fr, (-2, 1, 1.6), 0.9), "subtract"),
        c("plate_dome_unite", plate, sphere(fr, (2, -1, 0.7), 0.9), "unite"),
        c("shaft_tangent_ball_end_unite", cylinder(fr, o, 0.7, 3), sphere(fr, (0, 0, 3), 0.7), "unite"),
        # Tori.
        c("torus_slab_intersect", ring, block(fr, (0, 0, 0.1), (6, 6, 0.5)), "intersect"),
        c("torus_half_subtract", ring, block(fr, (3, 0, 0), (6, 7, 3)), "subtract"),
        c("torus_quarter_intersect", ring, block(fr, (3, 3, 0), (6, 6, 3)), "intersect"),
        c("torus_cylinder_subtract", ring, cylinder(fr, (0, 0, -2), 1.4, 4), "subtract"),
        c("torus_cylinder_intersect", ring, cylinder(fr, (0, 0, -2), 1.4, 4), "intersect"),
        c("torus_hub_unite", ring, cylinder(fr, (0, 0, -0.3), 1.3, 0.6), "unite"),
        c("torus_sphere_intersect", ring, s17, "intersect"),
        c("torus_sphere_unite", ring, sphere(fr, (0, 0, 0.4), 1.5), "unite"),
        c("torus_cone_subtract", ring, cone(fr, (0, 0, -1), 2.2, 1.0, 2), "subtract"),
        c("tori_coaxial_unite", ring, torus(fr, (0, 0, 0.4), 1.6, 0.5), "unite"),
        c("tori_coaxial_intersect", ring, torus(fr, (0, 0, 0.4), 1.6, 0.5), "intersect"),
        c("torus_in_block_intersect", ring, block(fr, o, (6, 6, 3)), "intersect"),
        c("block_inner_torus_subtract", block(fr, o, (6, 6, 3)), ring, "subtract"),
        c("o_ring_groove_subtract", cylinder(fr, o, 1.1, 3), torus(fr, (0, 0, 1.5), 1.1, 0.3), "subtract"),
        c("ring_torus_cavity_subtract", cylinder(fr, o, 1.7, 1), cylinder(fr, (0, 0, -1), 0.9, 3), "subtract", torus(fr, (0, 0, 0.5), 1.3, 0.3), "subtract"),
        c("torus_nonconic_oblique_block_subtract", ring, block(fr, (1.2, 0.3, 0.4), (2.0, 3.0, 1.6), z=gz, x=gx), "subtract"),
        # Oblique plane cuts of cylinders: ellipses.
        c("cylinder_bevel_subtract", cylinder(fr, o, 1.1, 4), half_space(fr, (0, 0, 3), n25, x25), "subtract"),
        c("cylinder_wedge_intersect", cylinder(fr, o, 1.1, 4), slab(fr, (0, 0, 2), n25, x25, 1.2), "intersect"),
        c("cylinder_oblique_slab_unite", cylinder(fr, o, 0.7, 4), slab(fr, (0, 0, 2), n30, x30, 0.8, lateral=5.0), "unite"),
        c("plate_oblique_hole_subtract", plate, cylinder(fr, (-1.5, 0.5, -3), 0.7, 6, z=n30, x=x30), "subtract"),
        c("plate_oblique_boss_unite", plate, cylinder(fr, (2.0, -0.5, -0.5), 0.7, 3, z=n25, x=x25), "unite"),
        c("cylinder_generic_block_intersect", cylinder(fr, (0, 0, -2), 1.1, 4), block(fr, (0.4, 0.2, 0.1), (1.4, 3.0, 1.8), z=gz, x=gx), "intersect"),
        c("cylinder_generic_block_subtract", cylinder(fr, (0, 0, -2), 1.1, 4), block(fr, (0.4, 0.2, 0.1), (1.4, 3.0, 1.8), z=gz, x=gx), "subtract"),
        # Mixed chains whose results feed the next operation.
        c(
            "revolved_part_chain",
            cylinder(fr, o, 1.1, 1),
            cone(fr, (0, 0, 1), 1.1, 0.5, 1.2),
            "unite",
            sphere(fr, (0, 0, 2.6), 0.7),
            "unite",
            cylinder(fr, (0, 0, -1), 0.3, 5),
            "subtract",
        ),
        c(
            "knob_chain",
            s17,
            block(fr, (0, 0, 0.2), (5, 5, 2.2)),
            "intersect",
            torus(fr, (0, 0, 0.2), 1.7, 0.3),
            "subtract",
            cylinder(fr, (0, 0, -2), 0.7, 3),
            "unite",
            cone(fr, (0, 0, 0.6), 0.3, 0.9, 0.9),
            "subtract",
        ),
        c(
            "countersunk_plate_chain",
            plate,
            cylinder(fr, (-3, -2, -2), 0.5, 4),
            "subtract",
            cone(fr, (-3, -2, 0.4), 0.5, 1.3, 0.8),
            "subtract",
            cylinder(fr, (3, -2, -2), 0.5, 4),
            "subtract",
            cone(fr, (3, -2, 0.4), 0.5, 1.3, 0.8),
            "subtract",
            sphere(fr, (0, 2, 1.6), 0.9),
            "subtract",
            cone(fr, (0, -0.5, 1), 1.1, 0.4, 1.2),
            "unite",
            cylinder(fr, (0, -0.5, -2), 0.3, 6),
            "subtract",
        ),
    ]


# --- Seeded families -------------------------------------------------------

SPHERE_RADII = [0.6, 0.9, 1.3, 1.7]
ZGRID = [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5]
CYL_RADII = [0.35, 0.8, 1.25, 1.75]
CONE_RADII = [0.25, 0.65, 1.15, 1.55, 2.05]
TORI = [(1.0, 0.3), (1.4, 0.45), (1.9, 0.55), (1.2, 0.7)]


def family_frame(index: int) -> Fr:
    """Every third case of a family is emitted in general position."""
    return TILTED if index % 3 == 2 else WORLD


def block_sphere_clear(origin, extents, centre, radius) -> bool:
    """Reject a sphere tangent to a face plane, an edge line, or a corner."""
    offsets = [(centre[i] - origin[i] + s * extents[i] / 2.0) for i in range(3) for s in (-1.0, 1.0)]
    per_axis = [offsets[0:2], offsets[2:4], offsets[4:6]]
    distances = [abs(a) for axis in per_axis for a in axis]
    for i in range(3):
        for j in range(i + 1, 3):
            distances += [math.hypot(a, b) for a in per_axis[i] for b in per_axis[j]]
    distances += [math.sqrt(a * a + b * b + c * c) for a in per_axis[0] for b in per_axis[1] for c in per_axis[2]]
    return all(abs(d - radius) >= CLEAR for d in distances)


def spheres_clear(specs) -> bool:
    """Reject tangent or coincident sphere pairs."""
    for i, (ci, ri) in enumerate(specs):
        for cj, rj in specs[i + 1 :]:
            d = math.dist(ci, cj)
            if abs(d - (ri + rj)) < CLEAR or abs(d - abs(ri - rj)) < CLEAR:
                return False
    return True


# Meridian profiles in the (rho, z) half-plane of a shared axis: line segments
# `("line", p, q)` and circles `("arc", centre, radius)`.


def profile(spec):
    kind = spec[0]
    if kind == "cylinder":
        _, z0, r, h = spec
        return [("line", (0.0, z0), (r, z0)), ("line", (r, z0), (r, z0 + h)), ("line", (r, z0 + h), (0.0, z0 + h))]
    if kind == "cone":
        _, z0, rb, rt, h = spec
        return [("line", (0.0, z0), (rb, z0)), ("line", (rb, z0), (rt, z0 + h)), ("line", (rt, z0 + h), (0.0, z0 + h))]
    if kind == "sphere":
        _, zc, r = spec
        return [("arc", (0.0, zc), r)]
    _, zc, major, minor = spec
    return [("arc", (major, zc), minor)]


def corners(segments):
    return [p for seg in segments if seg[0] == "line" for p in seg[1:3] if p[0] > 0.0]


def axis_aligned(seg) -> bool:
    (_, p, q) = seg
    return abs(p[0] - q[0]) < 1e-12 or abs(p[1] - q[1]) < 1e-12


def point_segment_distance(c, seg) -> float:
    if seg[0] == "arc":
        return abs(math.dist(c, seg[1]) - seg[2])
    (_, p, q) = seg
    d = (q[0] - p[0], q[1] - p[1])
    t = ((c[0] - p[0]) * d[0] + (c[1] - p[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1])
    t = min(1.0, max(0.0, t))
    return math.dist(c, (p[0] + t * d[0], p[1] + t * d[1]))


def line_distance(c, seg) -> float:
    (_, p, q) = seg
    d = (q[0] - p[0], q[1] - p[1])
    return abs((c[0] - p[0]) * d[1] - (c[1] - p[1]) * d[0]) / math.hypot(*d)


def profiles_clear(a, b) -> bool:
    """Reject tangency and curved edge-on-surface contact between two
    coaxial profiles. Flush planar and cylindrical contact is kept."""
    for first, second in ((a, b), (b, a)):
        for c in corners(first):
            for seg in second:
                if point_segment_distance(c, seg) < CLEAR and not (seg[0] == "line" and axis_aligned(seg)):
                    return False
    for sa in a:
        for sb in b:
            if sa[0] == "arc" and sb[0] == "arc":
                d = math.dist(sa[1], sb[1])
                if abs(d - (sa[2] + sb[2])) < CLEAR or abs(d - abs(sa[2] - sb[2])) < CLEAR:
                    return False
            elif sa[0] == "arc" or sb[0] == "arc":
                arc, line = (sa, sb) if sa[0] == "arc" else (sb, sa)
                if abs(line_distance(arc[1], line) - arc[2]) < CLEAR:
                    return False
            elif not (axis_aligned(sa) and axis_aligned(sb)):
                # Two lines, at least one oblique: reject collinear overlap.
                if line_distance(sa[1], sb) < CLEAR and line_distance(sa[2], sb) < CLEAR:
                    return False
    return True


def random_coaxial(rng: Lcg):
    kind = rng.pick(["cylinder", "cone", "sphere", "torus"])
    if kind == "cylinder":
        return ("cylinder", rng.pick(ZGRID), rng.pick(CYL_RADII), rng.pick(SIZES))
    if kind == "cone":
        while True:
            rb, rt = rng.pick(CONE_RADII), rng.pick(CONE_RADII)
            if rb != rt:
                return ("cone", rng.pick(ZGRID), rb, rt, rng.pick([1.0, 2.0, 3.0]))
    if kind == "sphere":
        return ("sphere", rng.pick(ZGRID), rng.pick(SPHERE_RADII))
    major, minor = rng.pick(TORI)
    return ("torus", rng.pick(ZGRID), major, minor)


def emit_coaxial(fr: Fr, axis, spec) -> str:
    kind = spec[0]
    at = (axis[0], axis[1], spec[1])
    if kind == "cylinder":
        return cylinder(fr, at, spec[2], spec[3])
    if kind == "cone":
        return cone(fr, at, spec[2], spec[3], spec[4])
    if kind == "sphere":
        return sphere(fr, at, spec[2])
    return torus(fr, at, spec[2], spec[3])


def axis_block(fr: Fr, rng: Lcg, axis):
    """A block whose faces are perpendicular to the Z axis through `axis` or
    contain it: each lateral range either spans the solid or ends on the axis."""
    ranges = []
    for centre in axis:
        choice = rng.below(4)
        if choice <= 1:
            ranges.append((centre - 4.0, centre + 4.0))
        elif choice == 2:
            ranges.append((centre, centre + 4.0))
        else:
            ranges.append((centre - 4.0, centre))
    z0 = rng.pick(ZGRID)
    z1 = z0 + rng.pick([0.5, 1.0, 2.0, 4.0])
    ranges.append((z0, z1))
    origin = tuple((lo + hi) / 2.0 for lo, hi in ranges)
    extents = tuple(hi - lo for lo, hi in ranges)
    return block(fr, origin, extents), (z0, z1)


def families() -> list[list[str]]:
    cases: list[list[str]] = []

    # Grid blocks against spheres.
    rng = Lcg(0x5EED1001)
    index = 0
    while index < 40:
        fr = family_frame(index)
        origin = tuple(rng.pick(GRID) for _ in range(3))
        extents = tuple(rng.pick(SIZES) for _ in range(3))
        centre = tuple(rng.pick(GRID) for _ in range(3))
        radius = rng.pick(SPHERE_RADII)
        operator = rng.pick(OPERATORS)
        if not block_sphere_clear(origin, extents, centre, radius):
            continue
        cases.append(case(f"block_sphere_{index:02d}", block(fr, origin, extents), sphere(fr, centre, radius), operator))
        index += 1

    # Sphere pairs.
    rng = Lcg(0x5EED1002)
    index = 0
    while index < 25:
        fr = family_frame(index)
        specs = [(tuple(rng.pick(GRID) for _ in range(3)), rng.pick(SPHERE_RADII + [1.1, 2.3])) for _ in range(2)]
        operator = rng.pick(OPERATORS)
        if not spheres_clear(specs):
            continue
        cases.append(case(f"sphere_pair_{index:02d}", *(sphere(fr, c, r) for c, r in specs), operator))
        index += 1

    # A grid block with two or three spheres.
    rng = Lcg(0x5EED1003)
    index = 0
    while index < 15:
        fr = family_frame(index)
        origin = tuple(rng.pick(GRID) for _ in range(3))
        extents = tuple(rng.pick(SIZES) for _ in range(3))
        specs = [(tuple(rng.pick(GRID) for _ in range(3)), rng.pick(SPHERE_RADII)) for _ in range(2 + rng.below(2))]
        operators = [rng.pick(OPERATORS) for _ in specs]
        if not spheres_clear(specs) or not all(block_sphere_clear(origin, extents, c, r) for c, r in specs):
            continue
        lines = [block(fr, origin, extents)]
        for (c, r), operator in zip(specs, operators):
            lines += [sphere(fr, c, r), operator]
        cases.append(case(f"block_spheres_chain_{index:02d}", *lines))
        index += 1

    # Two to four coaxial surfaces of revolution.
    rng = Lcg(0x5EED1004)
    index = 0
    while index < 50:
        fr = family_frame(index)
        axis = (rng.pick(GRID), rng.pick(GRID))
        specs = [random_coaxial(rng) for _ in range(2 + rng.below(3))]
        operators = [rng.pick(OPERATORS) for _ in specs[1:]]
        shapes = [profile(spec) for spec in specs]
        if not all(profiles_clear(shapes[i], shapes[j]) for i in range(len(shapes)) for j in range(i + 1, len(shapes))):
            continue
        lines = [emit_coaxial(fr, axis, specs[0])]
        for spec, operator in zip(specs[1:], operators):
            lines += [emit_coaxial(fr, axis, spec), operator]
        cases.append(case(f"coaxial_{index:02d}", *lines))
        index += 1

    # Frusta against blocks with faces perpendicular to or through the axis.
    rng = Lcg(0x5EED1005)
    index = 0
    while index < 20:
        fr = family_frame(index)
        axis = (rng.pick(GRID), rng.pick(GRID))
        while True:
            rb, rt = rng.pick(CONE_RADII), rng.pick(CONE_RADII)
            if rb != rt:
                break
        z0, h = rng.pick(ZGRID), rng.pick([1.0, 2.0, 3.0])
        tool, _ = axis_block(fr, rng, axis)
        operator = rng.pick(OPERATORS)
        cases.append(case(f"axis_block_cone_{index:02d}", cone(fr, (*axis, z0), rb, rt, h), tool, operator))
        index += 1

    # Tori against blocks with faces perpendicular to or through the axis.
    rng = Lcg(0x5EED1006)
    index = 0
    while index < 20:
        fr = family_frame(index)
        axis = (rng.pick(GRID), rng.pick(GRID))
        major, minor = rng.pick(TORI)
        zc = rng.pick(ZGRID)
        tool, (z0, z1) = axis_block(fr, rng, axis)
        operator = rng.pick(OPERATORS)
        if any(abs(abs(z - zc) - minor) < CLEAR for z in (z0, z1)):
            continue
        cases.append(case(f"axis_block_torus_{index:02d}", torus(fr, (*axis, zc), major, minor), tool, operator))
        index += 1

    # Cylinders cut by oblique planes: elliptical sections inside the wall.
    rng = Lcg(0x5EED1007)
    index = 0
    while index < 25:
        fr = family_frame(index)
        radius, height = rng.pick(RADII + [1.6]), rng.pick([3.0, 4.0])
        degrees, azimuth = 10.0 + 25.0 * rng.unit(), 360.0 * rng.unit()
        n, x = tilt(degrees, azimuth)
        reach = radius * math.tan(math.radians(degrees))
        zc = rng.pick([1.0, 1.5, 2.0, 2.5])
        thick = rng.pick([0.0, 0.6, 1.0])
        operator = rng.pick(OPERATORS[1:] if thick == 0.0 else OPERATORS)
        half = 0.5 * thick / math.cos(math.radians(degrees))
        if zc - half - reach < 0.2 or zc + half + reach > height - 0.2:
            continue
        tool = half_space(fr, (0, 0, zc), n, x) if thick == 0.0 else slab(fr, (0, 0, zc), n, x, thick)
        cases.append(case(f"oblique_cylinder_{index:02d}", cylinder(fr, (0, 0, 0), radius, height), tool, operator))
        index += 1

    # A plate with one or two tilted through cylinders: elliptical rims.
    rng = Lcg(0x5EED1008)
    for index in range(25):
        fr = family_frame(index)
        lines = [block(fr, (0, 0, 0), (10, 8, 2))]
        for x0 in rng.pick([[0.0], [-2.5, 2.5]]):
            degrees, azimuth = 8.0 + 27.0 * rng.unit(), 360.0 * rng.unit()
            n, x = tilt(degrees, azimuth)
            y0 = rng.pick([-1.0, 0.0, 1.0])
            start = tuple(c - 4.0 * d for c, d in zip((x0, y0, 0.0), n))
            lines += [cylinder(fr, start, rng.pick(RADII), 8.0, z=n, x=x), rng.pick(OPERATORS[:2])]
        cases.append(case(f"tilted_hole_{index:02d}", *lines))

    # Frusta cut by oblique planes with a closed section inside the wall.
    rng = Lcg(0x5EED1009)
    index = 0
    while index < 15:
        fr = family_frame(index)
        rb, rt = rng.pick(CONE_RADII), rng.pick(CONE_RADII)
        height = rng.pick([2.0, 3.0])
        degrees, azimuth = 8.0 + 17.0 * rng.unit(), 360.0 * rng.unit()
        zc = rng.pick([0.75, 1.0, 1.5])
        operator = rng.pick(OPERATORS[1:])
        slope = (rt - rb) / height
        if rb == rt or abs(slope) > 0.7:
            continue
        t = math.tan(math.radians(degrees))
        ends = [(zc - s * t * rb) / (1.0 + s * t * slope) for s in (-1.0, 1.0)]
        if min(ends) < 0.15 or max(ends) > height - 0.15:
            continue
        n, x = tilt(degrees, azimuth)
        cases.append(case(f"oblique_cone_{index:02d}", cone(fr, (0, 0, 0), rb, rt, height), half_space(fr, (0, 0, zc), n, x), operator))
        index += 1

    # Feature-style chains on a plate: every feature is coaxial within itself
    # and meets the others only through the plate's planes.
    rng = Lcg(0x5EED100A)
    sites = [(x, y) for x in (-2.75, 0.0, 2.75) for y in (-2.75, 0.0, 2.75)]
    for index in range(30):
        fr = family_frame(index)
        lines = [block(fr, (0, 0, 0), (9, 9, 2))]
        free = list(sites)
        for _ in range(2 + rng.below(4)):
            x0, y0 = free.pop(rng.below(len(free)))
            feature = rng.below(6)
            if feature == 0:  # countersunk through hole
                hole, depth = rng.pick([0.3, 0.5]), rng.pick([0.4, 0.6])
                base = rng.pick([hole, hole - 0.1])
                lines += [cylinder(fr, (x0, y0, -2), hole, 4), "subtract"]
                lines += [cone(fr, (x0, y0, 1 - depth), base, base + depth + 0.3, depth + 0.3), "subtract"]
            elif feature == 1:  # spherical dimple
                lines += [sphere(fr, (x0, y0, 1 + rng.pick([0.2, 0.35])), rng.pick([0.6, 0.9])), "subtract"]
            elif feature == 2:  # dome
                lines += [sphere(fr, (x0, y0, 1 - rng.pick([0.2, 0.35])), rng.pick([0.6, 0.9])), "unite"]
            elif feature == 3:  # conical boss
                lines += [cone(fr, (x0, y0, 1), rng.pick([0.9, 1.1]), rng.pick([0.4, 0.6]), rng.pick([0.8, 1.2])), "unite"]
            elif feature == 4:  # boss with a toroidal groove
                lines += [cylinder(fr, (x0, y0, 1), 0.7, 1.0), "unite"]
                lines += [torus(fr, (x0, y0, 1.6), 0.7, 0.25), "subtract"]
            else:  # through hole with a spherical pocket
                lines += [cylinder(fr, (x0, y0, -2), rng.pick([0.3, 0.5]), 4), "subtract"]
                lines += [sphere(fr, (x0, y0, 0), 0.8), "subtract"]
        cases.append(case(f"revolved_features_{index:02d}", *lines))

    return cases


def revolved_cases() -> list[list[str]]:
    return curated(WORLD, "") + curated(TILTED, "_tilted") + families()
