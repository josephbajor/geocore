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
