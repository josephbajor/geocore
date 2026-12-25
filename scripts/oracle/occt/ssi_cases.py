#!/usr/bin/env python3
"""Generate the surface/surface intersection (SSI) case file.

The case file is line oriented; `#` starts a comment:

    case <name>
    bound <H>                                   (optional, default 20)
    plane    ox oy oz  zx zy zz  xx xy xz
    cylinder ox oy oz  zx zy zz  xx xy xz  r
    cone     ox oy oz  zx zy zz  xx xy xz  r alpha
    sphere   ox oy oz  zx zy zz  xx xy xz  r
    torus    ox oy oz  zx zy zz  xx xy xz  R r

Every case holds exactly two unbounded surfaces. The frame is
`(origin, z, x_hint)`: X is the hint made orthogonal to Z, Y = Z x X.
`plane` is P = O + u X + v Y. `cylinder` is P = O + r(cos u X + sin u Y) + v Z.
`cone` is P = O + (r + v sin a)(cos u X + sin u Y) + v cos a Z with both nappes
(apex at v = -r / sin a), exactly OpenCascade's Geom_ConicalSurface. `sphere`
and `torus` follow Geom_SphericalSurface / Geom_ToroidalSurface (torus spine of
radius R in the frame XY plane, tube radius r).

Bounding convention, shared by the Rust test and `ssi_reference.py`: a plane is
clipped to u, v in [-H, H] in its own frame; a cylinder to v in [-H, H]; a cone
to the two nappe pieces v - v_apex in [-H, -1e-3 H] and [1e-3 H, H]; spheres
and tori are whole.

Names are `<family>_<variant>_<expect>_<w|p>_<index>` where `<expect>` is the
analytic expectation: `none` (0 components), `one_loop`, `ellipse`, `circle`
(1 closed), `two_loops`, `two_circles` (2 closed), `parabola` (1 open),
`hyperbola`, `two_lines` (2 open). `w` cases use a world-aligned frame; each
`p` case repeats the preceding `w` parameters under a seeded random rigid motion
(unit-quaternion rotation, offset of a few units) applied to both surfaces.
Parameters keep a margin from every tangency/topology transition and keep each
closed component well inside the bound (H is enlarged per case when needed).

Pure standard library and deterministic. Usage: ssi_cases.py OUTPUT
"""

from __future__ import annotations

import math
import random
import sys

SEED = 20261225
PI = math.pi


# ---------------------------------------------------------------- vectors
def add(*vs):
    return tuple(sum(c) for c in zip(*vs))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(s, a):
    return tuple(s * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def unit(a):
    n = math.sqrt(dot(a, a))
    return mul(1.0 / n, a)


def perp(z):
    """A unit vector orthogonal to z (deterministic)."""
    h = (1.0, 0.0, 0.0) if abs(z[0]) < 0.9 else (0.0, 1.0, 0.0)
    return unit(sub(h, mul(dot(h, z), z)))


def basis(z, x_hint):
    z = unit(z)
    x = unit(sub(x_hint, mul(dot(x_hint, z), z)))
    return x, cross(z, x), z


def spherical(theta, psi):
    """Unit vector at polar angle theta from +Z, azimuth psi (round-off snapped to 0)."""
    v = (math.sin(theta) * math.cos(psi), math.sin(theta) * math.sin(psi), math.cos(theta))
    return tuple(0.0 if abs(c) < 1e-15 else c for c in v)


X, Y, Z, O = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 0.0)


# ---------------------------------------------------------------- surfaces
# A surface is (kind, origin, z, x_hint, params).
def plane(o, z, x):
    return ("plane", o, z, x, ())


def cylinder(o, z, x, r):
    return ("cylinder", o, z, x, (r,))


def cone_at_apex(apex, z, x, r, alpha):
    """Cone with the given apex: origin placed where the radius is r."""
    z = unit(z)
    return ("cone", add(apex, mul(r / math.tan(alpha), z)), z, x, (r, alpha))


def sphere(o, z, x, r):
    return ("sphere", o, z, x, (r,))


def torus(o, z, x, big, small):
    return ("torus", o, z, x, (big, small))


def apex_of(s):
    _, o, z, _, (r, alpha) = s
    return add(o, mul(-r / math.tan(alpha), unit(z)))


def implicit(s, p):
    """Implicit value (quadrics only) used to sample curves for bound checks."""
    kind, o, z, xh, params = s
    x, y, z = basis(z, xh)
    d = sub(p, o)
    lx, ly, lz = dot(d, x), dot(d, y), dot(d, z)
    if kind == "plane":
        return lz
    if kind == "cylinder":
        return lx * lx + ly * ly - params[0] ** 2
    if kind == "cone":
        r, a = params
        return lx * lx + ly * ly - (r + lz * math.tan(a)) ** 2
    if kind == "sphere":
        return lx * lx + ly * ly + lz * lz - params[0] ** 2
    raise ValueError(kind)


def distance(s, p):
    """Distance (cone: approximate away from the apex) from p to the surface."""
    kind, o, z, xh, params = s
    x, y, z = basis(z, xh)
    d = sub(p, o)
    lx, ly, lz = dot(d, x), dot(d, y), dot(d, z)
    rho = math.hypot(lx, ly)
    if kind == "plane":
        return abs(lz)
    if kind == "cylinder":
        return abs(rho - params[0])
    if kind == "sphere":
        return abs(math.sqrt(rho * rho + lz * lz) - params[0])
    if kind == "torus":
        return abs(math.hypot(rho - params[0], lz) - params[1])
    r, a = params
    h = lz + r / math.tan(a)
    return min(abs(rho * math.cos(a) - h * math.sin(a)), abs(rho * math.cos(a) + h * math.sin(a)))


def bound_need(s, p):
    """The bound H a point needs to lie inside the clipped surface s."""
    kind, o, z, xh, params = s
    x, y, z = basis(z, xh)
    d = sub(p, o)
    if kind == "plane":
        return max(abs(dot(d, x)), abs(dot(d, y)))
    if kind == "cylinder":
        return abs(dot(d, z))
    if kind == "cone":
        r, a = params
        return abs(dot(d, z) / math.cos(a) + r / math.sin(a))
    return 0.0


def rulings(s, count=720):
    """(base point, direction) of `count` rulings of a cylinder or cone."""
    kind, o, z, xh, params = s
    x, y, z = basis(z, xh)
    out = []
    for k in range(count):
        u = 2 * PI * k / count
        e = add(mul(math.cos(u), x), mul(math.sin(u), y))
        if kind == "cylinder":
            out.append((add(o, mul(params[0], e)), z))
        else:
            a = params[1]
            out.append((apex_of(s), add(mul(math.sin(a), e), mul(math.cos(a), z))))
    return out


def ruled_points(base, other, require_all=True):
    """Points where the rulings of `base` meet quadric `other`."""
    points = []
    for p0, d in rulings(base):
        g0 = implicit(other, p0)
        gp, gm = implicit(other, add(p0, d)), implicit(other, sub(p0, d))
        a, b, c = 0.5 * (gp + gm) - g0, 0.5 * (gp - gm), g0
        scale = abs(a) + abs(b) + abs(c)
        if abs(a) <= 1e-12 * scale:
            roots = [-c / b] if abs(b) > 1e-12 * scale else []
        else:
            disc = b * b - 4 * a * c
            if disc < 0:
                roots = []
            else:
                q = -0.5 * (b + math.copysign(math.sqrt(disc), b))
                roots = [q / a, c / q] if q != 0 else [0.0, 0.0]
        if require_all and not roots:
            raise ValueError("ruling misses")
        points.extend(add(p0, mul(t, d)) for t in roots)
    return points


def need_bound(surfaces, points, minimum=20.0, factor=1.3):
    need = max(bound_need(s, p) for s in surfaces for p in points)
    return max(minimum, float(math.ceil(factor * need)))


def pole_clear(sph, other, margin):
    _, o, z, _, (r,) = sph
    z = unit(z)
    return all(distance(other, add(o, mul(sgn * r, z))) >= margin for sgn in (1, -1))


def generic(values, margin):
    values = sorted(values)
    return all(b - a >= margin for a, b in zip(values, values[1:]))


# ---------------------------------------------------------------- families
# Each family takes (rng) and returns (surfaces, bound) in a world frame.
def fam_cylcyl(variant, expect):
    def make(rng):
        while True:
            big, small = rng.uniform(0.5, 3.0), rng.uniform(0.5, 3.0)
            if variant.endswith("meet"):
                d = 0.0
            elif expect == "two_loops":
                d = rng.uniform(0.05, 1.0) * abs(big - small)
            elif expect == "one_loop":
                d = rng.uniform(abs(big - small), big + small)
            else:
                d = rng.uniform(big + small, big + small + 2.0)
            margin = 0.05 * max(big, small)
            if not generic([-big, big, d - small, d + small], margin):
                continue
            if d != 0.0 and d < 0.05:
                continue
            break
        theta = PI / 2 if variant.startswith("perp") else rng.uniform(0.6, 1.25)
        axis = spherical(theta, 0.0)
        shift = rng.uniform(-1.0, 1.0)
        a = cylinder(O, Z, X, big)
        b = cylinder(add((0.0, d, 0.0), mul(shift, axis)), axis, Y, small)
        if expect == "none":
            return [a, b], 20.0
        points = []
        for base, other in ((a, b), (b, a)):
            points += ruled_points(base, other, require_all=False)
        return [a, b], need_bound([a, b], points)

    return make


def fam_plane_cyl(expect):
    def make(rng):
        r = rng.uniform(0.5, 3.0)
        cyl = cylinder(O, Z, X, r)
        psi = rng.uniform(0, 2 * PI)
        if expect == "ellipse":
            n = spherical(rng.uniform(0.15, 1.1), psi)
            x0, y0, _ = basis(n, perp(n))
            origin = add(mul(rng.uniform(-1, 1), Z), mul(rng.uniform(-1, 1), x0), mul(rng.uniform(-1, 1), y0))
            ang = rng.uniform(0, 2 * PI)
            pl = plane(origin, n, add(mul(math.cos(ang), x0), mul(math.sin(ang), y0)))
            return [pl, cyl], need_bound([pl, cyl], ruled_points(cyl, pl))
        n = (math.cos(psi), math.sin(psi), 0.0)
        c = rng.uniform(0.0, 0.9) * r if expect == "two_lines" else r + rng.uniform(0.1, 2.0)
        side = cross(n, Z)
        beta = rng.uniform(0.3, 0.6)
        origin = add(mul(c, n), mul(rng.uniform(3.0, 6.0), Z), mul(rng.uniform(-1, 1), side))
        return [plane(origin, n, add(mul(math.cos(beta), Z), mul(math.sin(beta), side))), cyl], 20.0

    return make


def fam_plane_cone(expect):
    def make(rng):
        alpha = rng.uniform(0.4, 1.0)
        cone = cone_at_apex(O, Z, X, rng.uniform(0.5, 2.0), alpha)
        if expect == "ellipse":
            theta = rng.uniform(0.1, 0.85 * (PI / 2 - alpha))
        elif expect == "hyperbola":
            theta = rng.uniform(PI / 2 - alpha + 0.1, PI / 2)
        else:
            theta = PI / 2 - alpha
        n = spherical(theta, rng.uniform(0, 2 * PI))
        h = rng.uniform(0.5, 2.0) * rng.choice((-1.0, 1.0))
        x0, y0, _ = basis(n, perp(n))
        origin = add(mul(h, n), mul(rng.uniform(-0.5, 0.5), x0), mul(rng.uniform(-0.5, 0.5), y0))
        ang = rng.uniform(0, 2 * PI)
        pl = plane(origin, n, add(mul(math.cos(ang), x0), mul(math.sin(ang), y0)))
        if expect == "ellipse":
            return [pl, cone], need_bound([pl, cone], ruled_points(cone, pl))
        return [pl, cone], 20.0

    return make


def fam_plane_sphere(expect):
    def make(rng):
        while True:
            rs = rng.uniform(0.8, 3.0)
            n = spherical(rng.uniform(0.0, 1.2), rng.uniform(0, 2 * PI))
            c = rng.uniform(-0.9, 0.9) * rs if expect == "circle" else rs + rng.uniform(0.1, 1.0)
            x0, y0, _ = basis(n, perp(n))
            origin = add(mul(c, n), mul(rng.uniform(-1, 1), x0), mul(rng.uniform(-1, 1), y0))
            sph = sphere(O, n, x0, rs)
            pl = plane(origin, n, y0)
            if expect != "circle" or abs(c) >= 0.05 * rs:
                return [pl, sph], 20.0

    return make


def fam_plane_torus(variant, expect):
    def make(rng):
        big = rng.uniform(1.5, 3.0)
        small = rng.uniform(0.3, 0.8 * big)
        tor = torus(O, Z, X, big, small)
        psi = rng.uniform(0, 2 * PI)
        horizontal = (math.cos(psi), math.sin(psi), 0.0)
        side = cross(Z, horizontal)
        villarceau = math.asin(small / big)
        if variant == "perp":
            n, through = Z, mul(rng.uniform(-0.9, 0.9) * small, Z)
        elif variant == "meridian":
            n, through = horizontal, mul(rng.uniform(-1, 1), Z)
        elif variant == "tilt_nested":
            n, through = spherical(rng.uniform(0.1, 0.85 * villarceau), psi), O
        elif variant == "tilt_separate":
            n, through = spherical(rng.uniform(1.15 * villarceau, 1.5), psi), O
        elif expect == "two_loops":
            n, through = horizontal, mul(rng.uniform(0.1, 0.9) * (big - small), horizontal)
        else:
            c = rng.uniform(big - small + 0.1 * small, big + small - 0.1 * small)
            n, through = horizontal, mul(c, horizontal)
        x0, y0, _ = basis(n, side if variant != "perp" else X)
        origin = add(through, mul(rng.uniform(-0.5, 0.5), x0), mul(rng.uniform(-0.5, 0.5), y0))
        return [plane(origin, n, x0), tor], 20.0

    return make


def fam_cyl_sphere(expect):
    def make(rng):
        while True:
            rs, r = rng.uniform(1.0, 3.0), rng.uniform(0.3, 3.0)
            if expect == "two_loops":
                d = rng.uniform(0.0, 1.0) * (rs - r)
                ok = rs - (d + r) >= 0.05 * rs and d >= 0.05
            elif expect == "one_loop":
                d = rng.uniform(abs(rs - r), rs + r)
                ok = generic([d, abs(rs - r), rs + r], 0.05 * rs)
            else:
                if rng.random() < 0.5:
                    d = rs + r + rng.uniform(0.1, 1.0)
                else:
                    r = rng.uniform(rs + 0.2, rs + 2.0)
                    d = rng.uniform(0.0, r - rs - 0.1)
                ok = True
            if ok and abs(d - r) >= 0.1:
                break
        sph = sphere(O, Z, X, rs)
        cyl = cylinder((d, 0.0, rng.uniform(-0.5, 0.5)), Z, X, r)
        return [cyl, sph], 20.0

    return make


def fam_cyl_cone(variant):
    def make(rng):
        while True:
            alpha = rng.uniform(0.5, 1.1)
            cone = cone_at_apex(O, Z, X, rng.uniform(0.5, 2.0), alpha)
            r = rng.uniform(0.5, 2.5)
            if variant == "parallel":
                d = rng.uniform(0.2, 3.0)
                if abs(d - r) < 0.3:
                    continue
                cyl = cylinder((d, 0.0, rng.uniform(-1, 1)), Z, X, r)
            else:
                gamma, e = rng.uniform(0.15, 0.6 * alpha), rng.uniform(0.0, 1.5)
                if abs(e - r) < 0.3:
                    continue
                w = spherical(gamma, rng.uniform(0, 2 * PI))
                p = perp(w)
                cyl = cylinder(mul(e, p), w, cross(w, p), r)
            points = ruled_points(cyl, cone)
            if min(math.sqrt(dot(q, q)) for q in points) < 0.25:
                continue
            return [cyl, cone], need_bound([cyl, cone], points)

    return make


def fam_cone_sphere(variant):
    def make(rng):
        while True:
            alpha = rng.uniform(0.4, 1.1)
            u0 = rng.uniform(0, 2 * PI)
            cone = cone_at_apex(O, Z, (math.cos(u0), math.sin(u0), 0.0), rng.uniform(0.5, 2.0), alpha)
            if variant == "apex_inside":
                rs = rng.uniform(1.0, 3.0)
                centre = mul(rng.uniform(0.15, 0.7) * rs, spherical(rng.uniform(0.3, 1.3), rng.uniform(0, 2 * PI)))
            else:
                dist = rng.uniform(1.5, 3.5) * rng.choice((-1.0, 1.0))
                ruling = spherical(alpha, rng.uniform(0, 2 * PI))
                centre = mul(dist, ruling)
                rs = rng.uniform(0.25, 0.5) * abs(dist) * math.sin(alpha)
            sph = sphere(centre, Z, X, rs)
            if not pole_clear(sph, cone, 0.1 * rs):
                continue
            surfaces = [cone, sph]
            if variant == "apex_inside":
                return surfaces, need_bound(surfaces, ruled_points(cone, sph))
            return surfaces, 20.0

    return make


def fam_cone_cone():
    def make(rng):
        while True:
            alpha = rng.uniform(0.7, 1.1)
            a = cone_at_apex(O, Z, X, rng.uniform(0.5, 2.0), alpha)
            zb = rng.uniform(1.5, 3.0)
            apex_b = add(mul(rng.uniform(0.0, 0.4) * zb * math.tan(alpha), spherical(PI / 2, rng.uniform(0, 2 * PI))), mul(zb, Z))
            gamma = rng.uniform(0.0, 0.25 * alpha)
            w = spherical(gamma, rng.uniform(0, 2 * PI))
            delta = math.acos(max(-1.0, min(1.0, dot(unit(apex_b), w))))
            low, high = delta + 0.2, alpha - gamma - 0.15
            if high - low < 0.05:
                continue
            beta = rng.uniform(low, high)
            b = cone_at_apex(apex_b, w, perp(w), rng.uniform(0.5, 1.5), beta)
            try:
                points = ruled_points(b, a)
            except ValueError:
                continue
            if min(min(math.dist(q, O), math.dist(q, apex_b)) for q in points) < 0.25:
                continue
            return [a, b], need_bound([a, b], points)

    return make


def fam_sphere_torus(variant):
    def make(rng):
        while True:
            big = rng.uniform(1.5, 3.0)
            small = rng.uniform(0.4, 0.7 * big)
            tor = torus(O, Z, X, big, small)
            phi = rng.uniform(0, 2 * PI)
            if variant == "on_surface":
                theta = rng.uniform(0, 2 * PI)
                rho = big + small * math.cos(theta)
                centre = (rho * math.cos(phi), rho * math.sin(phi), small * math.sin(theta))
                radius = rng.uniform(0.25, 0.5) * small
            else:
                centre = (big * math.cos(phi), big * math.sin(phi), 0.0)
                radius = rng.uniform(1.1 * small, 0.9 * (2 * big - small))
            sph = sphere(centre, Z, X, radius)
            if pole_clear(sph, tor, 0.1 * min(radius, small)):
                return [sph, tor], 20.0

    return make


def fam_coax(variant):
    def make(rng):
        if variant == "cyl_cone":
            alpha = rng.uniform(0.4, 1.1)
            cone = cone_at_apex(O, Z, X, rng.uniform(0.5, 2.0), alpha)
            r = rng.uniform(0.5, 3.0)
            cyl = cylinder((0.0, 0.0, rng.uniform(-1, 1)), Z, X, r)
            return [cyl, cone], need_bound([cyl, cone], ruled_points(cyl, cone))
        if variant == "cyl_sphere":
            rs = rng.uniform(1.0, 3.0)
            return [cylinder((0.0, 0.0, rng.uniform(-1, 1)), Z, X, rng.uniform(0.1, 0.9) * rs), sphere(O, Z, X, rs)], 20.0
        if variant in ("cone_sphere_apex", "cone_sphere_nappe"):
            alpha = rng.uniform(0.4, 0.9)
            cone = cone_at_apex(O, Z, X, rng.uniform(0.5, 2.0), alpha)
            if variant == "cone_sphere_apex":
                rs = rng.uniform(1.0, 3.0)
                h = rng.uniform(-0.7, 0.7) * rs
            else:
                h = rng.uniform(1.5, 3.0) * rng.choice((-1.0, 1.0))
                rs = rng.uniform(1.1 * abs(h) * math.sin(alpha), 0.9 * abs(h))
            return [cone, sphere((0.0, 0.0, h), Z, X, rs)], 20.0
        big = rng.uniform(1.5, 3.0)
        small = rng.uniform(0.3, 0.8 * big)
        tor = torus(O, Z, X, big, small)
        if variant == "torus_sphere_centred":
            h = 0.0
            rho = rng.uniform(big - 0.9 * small, big + 0.9 * small)
        else:
            h = rng.uniform(0.3, 1.5) * rng.choice((-1.0, 1.0))
            amp = 2 * small * math.hypot(big, h)
            rho = math.sqrt(big * big + small * small + h * h + rng.uniform(-0.9, 0.9) * amp)
        return [tor, sphere((0.0, 0.0, h), Z, X, rho)], 20.0

    return make


FAMILIES = [
    # (name prefix, count of parameter sets, maker)
    ("cylcyl_perp_meet_two_loops", 4, fam_cylcyl("perp_meet", "two_loops")),
    ("cylcyl_perp_offset_two_loops", 4, fam_cylcyl("perp_offset", "two_loops")),
    ("cylcyl_perp_one_loop", 4, fam_cylcyl("perp", "one_loop")),
    ("cylcyl_perp_none", 2, fam_cylcyl("perp", "none")),
    ("cylcyl_oblique_meet_two_loops", 4, fam_cylcyl("oblique_meet", "two_loops")),
    ("cylcyl_oblique_offset_two_loops", 4, fam_cylcyl("oblique_offset", "two_loops")),
    ("cylcyl_oblique_one_loop", 5, fam_cylcyl("oblique", "one_loop")),
    ("cylcyl_oblique_none", 2, fam_cylcyl("oblique", "none")),
    ("plane_cyl_oblique_ellipse", 6, fam_plane_cyl("ellipse")),
    ("plane_cyl_parallel_two_lines", 4, fam_plane_cyl("two_lines")),
    ("plane_cyl_parallel_none", 1, fam_plane_cyl("none")),
    ("plane_cone_ellipse", 6, fam_plane_cone("ellipse")),
    ("plane_cone_hyperbola", 6, fam_plane_cone("hyperbola")),
    ("plane_cone_parabola", 4, fam_plane_cone("parabola")),
    ("plane_sphere_circle", 5, fam_plane_sphere("circle")),
    ("plane_sphere_none", 1, fam_plane_sphere("none")),
    ("plane_torus_perp_two_circles", 3, fam_plane_torus("perp", "two_circles")),
    ("plane_torus_meridian_two_circles", 3, fam_plane_torus("meridian", "two_circles")),
    ("plane_torus_tilt_nested_two_loops", 3, fam_plane_torus("tilt_nested", "two_loops")),
    ("plane_torus_tilt_separate_two_loops", 3, fam_plane_torus("tilt_separate", "two_loops")),
    ("plane_torus_axis_offset_two_loops", 3, fam_plane_torus("axis_offset", "two_loops")),
    ("plane_torus_axis_offset_one_loop", 4, fam_plane_torus("axis_offset", "one_loop")),
    ("cyl_sphere_two_loops", 5, fam_cyl_sphere("two_loops")),
    ("cyl_sphere_one_loop", 5, fam_cyl_sphere("one_loop")),
    ("cyl_sphere_none", 2, fam_cyl_sphere("none")),
    ("cyl_cone_parallel_two_loops", 5, fam_cyl_cone("parallel")),
    ("cyl_cone_oblique_two_loops", 5, fam_cyl_cone("oblique")),
    ("cone_sphere_apex_inside_two_loops", 5, fam_cone_sphere("apex_inside")),
    ("cone_sphere_on_surface_one_loop", 5, fam_cone_sphere("on_surface")),
    ("cone_cone_two_loops", 6, fam_cone_cone()),
    ("sphere_torus_on_surface_one_loop", 5, fam_sphere_torus("on_surface")),
    ("sphere_torus_spine_two_loops", 5, fam_sphere_torus("spine")),
    ("coax_cyl_cone_two_circles", 3, fam_coax("cyl_cone")),
    ("coax_cyl_sphere_two_circles", 3, fam_coax("cyl_sphere")),
    ("coax_cone_sphere_apex_two_circles", 3, fam_coax("cone_sphere_apex")),
    ("coax_cone_sphere_nappe_two_circles", 3, fam_coax("cone_sphere_nappe")),
    ("coax_torus_sphere_centred_two_circles", 3, fam_coax("torus_sphere_centred")),
    ("coax_torus_sphere_offset_two_circles", 3, fam_coax("torus_sphere_offset")),
]


# ---------------------------------------------------------------- placement
def random_motion(rng):
    q = [rng.gauss(0.0, 1.0) for _ in range(4)]
    n = math.sqrt(sum(c * c for c in q))
    w, x, y, z = (c / n for c in q)
    rot = (
        (1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
        (2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)),
        (2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)),
    )
    offset = tuple(rng.uniform(-3.0, 3.0) for _ in range(3))

    def apply(s):
        kind, o, zz, xh, params = s
        r = lambda v: tuple(dot(row, v) for row in rot)  # noqa: E731
        return (kind, add(r(o), offset), r(zz), r(xh), params)

    return apply


def fmt(v):
    v = float(v)
    return "0.0" if v == 0.0 else repr(v)


def write_case(out, name, bound, surfaces):
    out.append(f"case {name}")
    if bound != 20.0:
        out.append(f"bound {fmt(bound)}")
    for kind, o, z, xh, params in surfaces:
        out.append(" ".join([f"{kind:<8}"] + [fmt(v) for v in (*o, *z, *xh, *params)]))


def main(argv):
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    rng = random.Random(SEED)
    out = ["# geocore SSI cases v1 (generated by scripts/oracle/occt/ssi_cases.py)", f"# seed {SEED}"]
    total = 0
    for prefix, count, make in FAMILIES:
        for index in range(count):
            surfaces, bound = make(rng)
            write_case(out, f"{prefix}_w_{index:03d}", bound, surfaces)
            write_case(out, f"{prefix}_p_{index:03d}", bound, _placed(rng, surfaces))
            total += 2
    with open(argv[1], "w", encoding="ascii") as handle:
        handle.write("\n".join(out) + "\n")
    print(f"wrote {total} cases to {argv[1]}", file=sys.stderr)
    return 0


def _placed(rng, surfaces):
    motion = random_motion(rng)
    return [motion(s) for s in surfaces]


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
