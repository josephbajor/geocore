# CSG differential fixtures

`cases.txt` is a stack-program case file (format in
`scripts/oracle/occt/csg_cases.py`, which generates it). `reference.tsv` holds
the volume, surface area, solid count, and merged face count that OpenCascade
computes for each case (`scripts/oracle/occt/csg_reference.py`). Every
reference volume was cross-checked against a sampled point-membership estimate
of the same expression; all rows are `ok`.

Regenerate both together; never edit either by hand. OpenCascade is a
development-time oracle only and is not needed to build or test this
repository.

## Revolved set

`cases_revolved.txt` / `reference_revolved.tsv` add cones (frusta), spheres,
tori, and oblique plane cuts of cylinders and cones: 148 curated cases (74,
each in a world frame and in general position) and 265 seeded ones
(`csg_cases.py OUTPUT --set revolved`; families in
`scripts/oracle/occt/csg_cases_revolved.py`). The seeded families stay within
intersections that are lines, circles, and ellipses and reject tangent
contact; curated cases named `nonconic` or `tangent` leave that set on
purpose.

Reference precision is lower than for `reference.tsv`:

- written with `csg_reference.py cases_revolved.txt --adaptive 1e-10`.
  OpenCascade's default integration was measured at 1e-8 to 1e-5 relative on
  a sphere lens against its closed form; the adaptive rule reaches 1e-10
  there;
- 46 rows with a closed form (caps, zones, napkin ring, frusta, torus
  segments, oblique cylinder cuts) agree with it within 1e-8 relative;
- the 74 world/general-position pairs describe the same solids and differ by
  at most 2.7e-8 relative in volume and 1.7e-8 in area.

Compare against this table at 1e-6 relative, not 1e-7. For four cases
OpenCascade's first result was invalid and disagreed with the sampled
estimate; rebuilding the spheres about another axis (the same point set)
gave valid results that agree, and those are the rows recorded. All 413 rows
are `ok`.

## Sections set

`cases_sections.txt` / `reference_sections.tsv` (`csg_cases.py OUTPUT --set
sections`; `scripts/oracle/occt/csg_cases_sections.py`): 78 curated cases (39,
each in a world frame and in general position) and 24 seeded cross-drilled
shafts whose surfaces meet in curves that are no conics. In `apart_*` they do
so only outside the faces; `chain_*` and `shaft_*` have later tools crossing
earlier intersection edges. Compare at 1e-6 relative.

## Integration

All three tables are written with `--adaptive 1e-10`. The first version of
`reference.tsv` used OpenCascade's default rule, which is off by 7e-7 to 5e-6
on the three rows with intersection-curve edges (`crossing_cylinders_unite`,
`crossing_cylinders_subtract`, `shaft_cross_hole`); against the closed form
(the shared volume of two crossing cylinders as a one-dimensional integral)
the adaptive values are right. The other 316 rows moved by less than 1.4e-10
relative.
