#!/usr/bin/env python3
"""Measures of sweeps with a rotation-minimizing frame, by quadrature.

OpenCascade's corrected Frenet trihedron is fitted and turns about the path by
some 1e-3 radians on the space curve of `sweep_loft_solids.py`, which shows in
every section that is not a disc about the path. This script has no part in
common with it or with the kernel: the frame is integrated by Runge-Kutta from
`u' = -(u . t') t`, and with the profile's moments the volume, area and
centroid are one-dimensional integrals along the path. The area of a spring of
elliptic wire is the closed double integral of the screw surface.

The values pinned in `crates/kmodel/src/build/tests_skin_oracle.rs` are this
output. Needs numpy, which the OpenCascade tool interpreter has:

    occt-python scripts/oracle/occt/sweep_frame_quadrature.py
"""

import numpy as np

POINTS = np.array([(0, 0, 0), (0, 0, 1.5), (1, 0.5, 3), (3, 0, 4), (4.5, 2, 4), (5, 4, 5.5)], float)
KNOTS = [0.0] * 5 + [0.6] + [1.0] * 5
NODES, WEIGHTS = np.polynomial.legendre.leggauss(8)
ANGLES = (np.arange(4000) + 0.5) / 4000 * 2 * np.pi


def de_boor(spline, t):
    p, knots, points = spline
    n = len(points)
    k = max(i for i in range(p, n) if knots[i] <= t and knots[i] < knots[i + 1]) if t < 1 else n - 1
    d = [points[k - p + j].copy() for j in range(p + 1)]
    for r in range(1, p + 1):
        for j in range(p, r - 1, -1):
            i = j + k - p
            a = (t - knots[i]) / (knots[i + p + 1 - r] - knots[i])
            d[j] = (1 - a) * d[j - 1] + a * d[j]
    return d[p]


def derivative(spline):
    p, knots, points = spline
    rows = [
        p * (points[i + 1] - points[i]) / (knots[i + p + 1] - knots[i + 1])
        for i in range(len(points) - 1)
    ]
    return p - 1, knots[1:-1], np.array(rows)


PATH = (4, KNOTS, POINTS)
FIRST = derivative(PATH)
SECOND = derivative(FIRST)


def tangent(t):
    d, dd = de_boor(FIRST, t), de_boor(SECOND, t)
    speed = np.linalg.norm(d)
    unit = d / speed
    return speed, unit, (dd - unit * (dd @ unit)) / speed


def turn(t, u):
    _, unit, rate = tangent(t)
    return -(u @ rate) * unit


def sweep(moments, boundary, cells=150):
    m, mx, my, xx, xy, yy = moments
    x, y, length = boundary
    u, t = np.array([1.0, 0.0, 0.0]), 0.0
    volume, area, first = 0.0, 0.0, np.zeros(3)
    for a, b in ((0.0, 0.6), (0.6, 1.0)):
        h = (b - a) / cells
        for i in range(cells):
            for node, weight in zip(NODES, WEIGHTS):
                step = a + h * i + h * (node + 1) / 2 - t
                k1 = turn(t, u)
                k2 = turn(t + step / 2, u + step / 2 * k1)
                k3 = turn(t + step / 2, u + step / 2 * k2)
                k4 = turn(t + step, u + step * k3)
                u = u + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                t += step
                speed, unit, rate = tangent(t)
                v = np.cross(unit, u)
                ku, kv, w = u @ rate, v @ rate, weight * h / 2
                body = speed * m - ku * mx - kv * my
                volume += w * body
                first += w * (
                    de_boor(PATH, t) * body
                    + u * (speed * mx - ku * xx - kv * xy)
                    + v * (speed * my - ku * xy - kv * yy)
                )
                area += w * np.sum(length * np.abs(speed - x * ku - y * kv))
    return volume, area + 2 * m, first / volume


def ellipse(a, b, cx=0.0, cy=0.0):
    m = np.pi * a * b
    moments = (m, m * cx, m * cy, m * (a * a / 4 + cx * cx), m * cx * cy, m * (b * b / 4 + cy * cy))
    length = np.hypot(a * np.sin(ANGLES), b * np.cos(ANGLES)) * 2 * np.pi / len(ANGLES)
    return moments, (cx + a * np.cos(ANGLES), cy + b * np.sin(ANGLES), length)


def polygon(points):
    moments, xs, ys, lengths = np.zeros(6), [], [], []
    points = np.array(points)
    for a, b in zip(points, np.roll(points, -1, 0)):
        c = a[0] * b[1] - a[1] * b[0]
        moments += [
            c / 2,
            c * (a[0] + b[0]) / 6,
            c * (a[1] + b[1]) / 6,
            c * (a[0] ** 2 + a[0] * b[0] + b[0] ** 2) / 12,
            c * (a[0] * b[1] + 2 * a[0] * a[1] + 2 * b[0] * b[1] + b[0] * a[1]) / 24,
            c * (a[1] ** 2 + a[1] * b[1] + b[1] ** 2) / 12,
        ]
        for node, weight in zip(NODES, WEIGHTS):
            p = a + (b - a) * (node + 1) / 2
            xs.append(p[0])
            ys.append(p[1])
            lengths.append(weight / 2 * np.hypot(*(b - a)))
    return tuple(moments), (np.array(xs), np.array(ys), np.array(lengths))


def spring_area(a, b, distance, pitch, turns):
    rise = pitch / (2 * np.pi)
    r, dr, dz = distance + a * np.cos(ANGLES), -a * np.sin(ANGLES), b * np.cos(ANGLES)
    side = np.sum(np.sqrt(r * r * (dr * dr + dz * dz) + (rise * dr) ** 2)) * 2 * np.pi / len(ANGLES)
    return side * turns * 2 * np.pi + 2 * np.pi * a * b


def main():
    for name, profile in (
        ("sweep ellipse on wire", ellipse(0.4, 0.2)),
        ("sweep triangle on wire", polygon([(0.5, -0.3), (0.1, 0.5), (-0.6, -0.2)])),
        ("sweep disc beside wire", ellipse(0.25, 0.25, 0.3, 0.1)),
    ):
        volume, area, centroid = sweep(*profile)
        print(name, ", ".join(f"{x:.10f}" for x in (volume, area, *centroid)))
    print("helix strip area", f"{spring_area(0.5, 0.2, 2.0, 0.8, 1.75):.10f}")


if __name__ == "__main__":
    main()
