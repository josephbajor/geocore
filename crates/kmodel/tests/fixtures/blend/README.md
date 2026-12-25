# Edge-blend differential fixtures

`cases.txt` (671 cases, `scripts/oracle/occt/blend_cases.py`) and
`reference.tsv` (`scripts/oracle/occt/blend_reference.py`, OpenCascade
`BRepFilletAPI_MakeChamfer` / `MakeFillet`) drive
`crates/kmodel/src/blend/tests_occt.rs`. Regenerate both together; never edit
either by hand. OpenCascade is a development-time oracle only:

    python3 scripts/oracle/occt/blend_cases.py crates/kmodel/tests/fixtures/blend/cases.txt
    occt-python scripts/oracle/occt/blend_reference.py crates/kmodel/tests/fixtures/blend/cases.txt \
        > crates/kmodel/tests/fixtures/blend/reference.tsv

## Grammar

One case per `case NAME` … `end` block; `#` starts a comment.

    class FAMILY                          generator family (for tallies only)
    block | cylinder | cone ...           primitives of the CSG grammar
    sphere <frame> r | torus <frame> R r
    prism ox oy oz zx zy zz xx xy xz h x1 y1 ... xn yn
    unite | subtract | intersect          as in the CSG grammar
    chamfer D | fillet R                  opens a blend stage
    chamfer2 D1 D2                        distances on the reference face and the other
    chamfer_angle D A                     distance on, and angle (radians) against, the
                                          reference face
    on px py pz nx ny nz                  the reference face of an unequal chamfer: the
                                          plane face through p with outward normal n
    line ax ay az bx by bz                selector: straight edges on segment a-b
    circle cx cy cz nx ny nz r            selector: every edge on this circle
    arc cx cy cz nx ny nz r mx my mz      selector: the edge on the circle whose
                                          parameter mid point is m
    end

Primitives, frames and the Boolean stack are those of
`crates/kmodel/tests/fixtures/csg/README.md` (`csg_cases.py`). `prism` extrudes
the counter-clockwise polygon `(xi, yi)` of the frame's XY plane by `h` along
its Z. A blend stage applies to the solid built so far (the base, or the
previous stage's result) and blends every edge its selectors match, all at
once, with one size. Selector coordinates are world coordinates; matching is
within `1e-6` absolute (points to the segment or circle; axes up to sign).
Both sides record how many edges each stage selected (`edges` column) and
the test fails if they differ.

`campaign.txt` holds modeling-campaign recipes (`recipe NAME VOLUME AREA`, read
by `tests_recipes.rs`; its `block` is centred). The values are OpenCascade's.
Two recipes are rewritten: an offset side face as a smaller block (`s2805`) and
a circular pattern as two cylinders (`s3880`).

## Reference

Columns: `case status kind solids volume area faces cx cy cz edges approx
occt_volume occt_area`. OpenCascade's base solids are merged with
`ShapeUpgrade_UnifySameDomain` before blending; volumes and areas use
adaptive integration at `1e-10` (the 40 world/tilted pairs of identical
cases differ by at most `4e-10` relative). `approx` counts result faces that
are not plane, cylinder, cone, sphere or torus. It is 0 except beside spheres
and tori and between two cylinders, where OpenCascade makes B-spline blends;
three of those chamfers are good to `4e-7` only and are compared at `1e-6`
(`APPROXIMATE` in the test; closed forms in `tests_carriers.rs` decide them).

`status` is `ok` for 623 rows. Excluded rows (no comparable answer):
`failed:blendN` (OpenCascade did not complete stage N: 12 blends wider than a
face, 2 chamfers over a rounded block's top loop with equal radii, 4 blends
deeper than a slot across the edge, 8 blends that run past the corner of the
wall they end on), `invalid` (4 chamfers that pass the end
of a wall; the result fails `BRepCheck_Analyzer`), `chain:N` (16; see below),
`corner:N` (2; see below).

## Semantic differences

- Chamfer distance: OpenCascade's symmetric distance is measured along each
  face from the edge, as the kernel's.
- Tangent chains: OpenCascade always blends the whole G1 chain through a
  selected edge. Cases selecting part of a smooth chain are `chain:N`.
- Two chamfers meeting at a vertex: OpenCascade's corner is the mitre (the
  two chamfer planes extended to their intersection). The script checks this
  for every chamfer stage on a convex polyhedral input against the mitre
  computed independently (the input cut by the half-space behind each
  chamfer plane, OpenCascade Booleans): all agree to `1e-9`.
- Three or more chamfers at a vertex: OpenCascade adds a corner face through
  the points where the chamfer boundaries meet on the original faces; the
  kernel extends the three chamfer planes to their common point. On a block
  corner with distance `d` OpenCascade removes `d³/12` more per corner. For
  those 12 rows `kind` is `mitre`: the reference is the half-space mitre, and
  `occt_volume`/`occt_area` keep OpenCascade's own chamfer. On non-convex
  inputs there is no independent mitre; such rows are `corner:N`.
- Fillets meeting at a vertex: OpenCascade builds the rolling-ball corner
  (spherical where three meet), as the kernel's.
- Edges of both convexities at a vertex: OpenCascade has no answer for three
  chamfers (`corner:N`); the kernel fills or cuts the edge that is alone in
  its kind first and turns the others around the new face. For fillets this is
  OpenCascade's corner too.
- A fill that covers a blind hole (`bracket_hole_8_*`): OpenCascade fills the
  hole as well and drops its faces. The kernel refuses, because the blend
  leaves the face before it reaches its contact line.
- Edge pieces beside a slot shallower than the blend (`nicked_edge_2p0_*`):
  OpenCascade does not complete them; the kernel refuses, because a blend that
  stops at the slot's wall leaves a ridge under the slot.
- A blend past the end of the wall it ends on (`wall_turned_3p0_*`,
  `wall_cavity_3p0_*`, `slant_end_*`): the kernel runs on to the next wall.
  OpenCascade does not complete the first two and returns an invalid solid for
  chamfers of the last; closed forms and OpenCascade Booleans decide them in
  `tests_recipes.rs` and `tests_campaign.rs`. Where the next wall runs along
  the edge (`wall_step_3p0_*`) the kernel refuses and OpenCascade answers.
