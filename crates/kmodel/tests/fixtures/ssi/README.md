# Surface/surface intersection (SSI) fixtures

`cases.txt`: 294 pairs of unbounded analytic surfaces (format and naming in
`scripts/oracle/occt/ssi_cases.py`); `reference.tsv`: their sections per
OpenCascade. Regenerate both together, never edit by hand:

    python3 scripts/oracle/occt/ssi_cases.py crates/kmodel/tests/fixtures/ssi/cases.txt
    occt-python scripts/oracle/occt/ssi_reference.py crates/kmodel/tests/fixtures/ssi/cases.txt > crates/kmodel/tests/fixtures/ssi/reference.tsv

## Grammar and bounds
`case <name>`, optional `bound <H>` (default 20), two lines
`<kind> ox oy oz zx zy zz xx xy xz <params>`: `plane`, `cylinder r`, `cone r alpha`
(OCCT Geom_ConicalSurface, both nappes, apex at v = -r/sin alpha), `sphere r`,
`torus R r`. X = x_hint made orthogonal to Z, Y = Z x X; numbers are Python
`repr` doubles; `#` starts a comment. Bounds: plane u, v in [-H, H]; cylinder
v in [-H, H]; cone v - v_apex in [-H, -1e-3 H] and [1e-3 H, H]; sphere and torus
whole. Only `two_lines`, `hyperbola`, `parabola` end on a bound (H = 24 for
`cone_cone_two_loops_*_004`, else 20).

## reference.tsv
`name count closed lengths status` (TAB separated, one header line): `closed` is
a comma list of 0/1, `lengths` a comma list (15 significant digits), components
by decreasing length, `-` when empty. All 294 rows are `ok`: no suspect rows,
no OCCT failures; 16 rows have no component, 98 one, 180 two. Counts and closed
flags match the expectation token in every name (`none`, `one_loop`, `ellipse`,
`circle`, `two_loops`, `two_circles`, `parabola`, `hyperbola`, `two_lines`).
Each `_p_` case is the preceding `_w_` one under a rigid motion; their lengths
agree to 1e-14 relative.

## Measurement and accuracy
`BRepAlgoAPI_Section` gives the topology. Lengths are not taken from its
approximate edges: 4097 points per edge are Newton-projected onto the exact
implicit intersection (in the curve's normal plane), open ends onto the exact
bound plane, and chord sums at 1024/2048/4096 intervals are Romberg
extrapolated. Every closed loop is re-traced without OCCT (RK4 on
grad f1 x grad f2 with projection), and where possible compared with graphs over
cylinder/cone rulings or a torus angle (spectral or Gauss-Legendre quadrature,
exact clipping) and closed forms (AGM ellipse perimeter, circles, the
perpendicular cylinder/cylinder integral). Rows become suspect above 1e-9.
Worst relative values per family (raw = OCCT's own `GCPnts_AbscissaPoint`
length, off = OCCT curve distance from the exact curve; `--stats FILE`):

| family (w+p) | n | raw | off | Romberg | traced | independent |
|---|---|---|---|---|---|---|
| cylcyl two_loops | 32 | 3e-09 | 7e-08 | 3e-13 | 2e-14 | 5e-16 |
| cylcyl one_loop | 18 | 2e-09 | 7e-08 | 2e-11 | 9e-12 | - |
| plane/cyl ellipse, lines | 20 | 4e-16 | 6e-15 | 1e-14 | 2e-15 | 4e-16 |
| plane/cone ellipse, hyperbola, parabola | 32 | 7e-15 | 4e-14 | 1e-14 | 4e-15 | 7e-15 |
| plane/sphere, plane/torus circles | 22 | 4e-16 | 3e-15 | 1e-14 | 1e-15 | 8e-16 |
| plane/torus spiric two_loops / one_loop | 26 | 3e-09 | 7e-08 | 7e-13 | 4e-14 | 6e-16 / - |
| cyl/sphere two_loops / one_loop | 20 | 3e-09 | 3e-07 | 1e-13 | 3e-13 | 4e-16 / - |
| cyl/cone parallel, oblique | 20 | 1e-09 | 7e-08 | 7e-13 | 2e-13 | 4e-16 |
| cone/sphere apex_inside / on_surface | 20 | 2e-09 | 7e-08 | 1e-14 | 8e-15 | 4e-16 / - |
| cone/cone two_loops | 12 | 1e-09 | 7e-08 | 2e-13 | 4e-14 | 4e-16 |
| sphere/torus spine / on_surface | 20 | 7e-09 | 7e-08 | 3e-14 | 6e-15 | 5e-16 / - |
| coaxial circles (6 families) | 36 | 1e-15 | 8e-13 | 1e-14 | 3e-15 | 2e-15 |
| none (4 families) | 16 | - | - | - | - | 0 found |

"off" is absolute (model units). OCCT's walked sections are good to ~1e-8 in
length, conics to round-off; the reference to ~1e-11 (one-loop rows: tracer only).
