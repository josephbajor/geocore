# STEP interchange of analytic solids (`crates/kstep`)

STEP (ISO 10303-21) export and import of Plane/Cylinder solids with Line/Circle
edges over `kmodel::brep::Brep`, plus the shared topology normalization pass
`kmodel::normalize`. Serves rung 1 (general Boolean engine): OpenCascade reads
the kernel's results as an independent differential oracle.

Status: implemented; every OCCT fixture and re-export validates in OCCT 8
with the manifest volume. No licensed-host (R5) replay yet.

## Contract

- `kmodel::normalize::normalize(&Brep, Tolerances) -> Result<Brep, NormalizeError>`:
  re-derives bounded ranges from vertex positions (input sweep direction =
  sign of `range.1 - range.0`), removes edges used twice by one face with the
  half-edge rule `next(x) := next(twin(next(x)))`, merges degree-two vertices
  whose two edges continue on one carrier (within `tolerances.linear()`),
  turns full-turn single-vertex circle edges into `Ring`s, compacts tables in
  input order, then validates manifold uses and chained loops. Typed refusals.
- `kstep::write_step(&Brep, &WriteOptions) -> Result<String, StepWriteError>`:
  AP214 IS (`AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }`; OCCT's default
  write schema, read by all mainstream systems; the B-rep entities are the
  same in AP242). Metre or millimetre (`.MILLI.`), uncertainty = 1e-8 m.
  No implicit time stamp. Byte-identical output for identical input.
- `kstep::read_step(&str, &ReadOptions) -> Result<StepImport, StepReadError>`
  (`read_step_bytes` for raw bytes): one `ImportedSolid { brep, entity,
  tolerance }` per solid placement, already normalized, in metres; non-fatal
  `StepNote`s (schema, ignored entity types, assumed units, instancing).
  Verification tolerance = max(file length uncertainty, `min_tolerance`
  (default 1e-8 m)).

Orientation mapping (both directions):

| Neutral form | STEP |
| --- | --- |
| `BrepFace::sense == Forward` | `same_sense .T.` xor each enclosing `ORIENTED_FACE(.F.)`/`ORIENTED_CLOSED_SHELL(.F.)` |
| loop, interior left seen from outside | bound traversed as listed iff `orientation .T.` xor the same flips |
| edge runs `vertices[0] → vertices[1]` along increasing parameter | `EDGE_CURVE` start→end, `same_sense` xor `TRIMMED_CURVE.sense_agreement .F.` |
| `EdgeUse::sense == Forward` | `ORIENTED_EDGE.orientation` xor edge direction disagreement |
| cavity shell (normals into the cavity) | `ORIENTED_CLOSED_SHELL(.., .F.)` over a shell bounding the cavity outward (`BREP_WITH_VOIDS`) |
| `EdgeSpan::Ring` | closed `EDGE_CURVE` on one vertex at the circle's parameter origin |

Writer bounds: on planes the unique loop with positive signed area is
`FACE_OUTER_BOUND`; cylinder loops are all `FACE_BOUND` (a full band has no
outer loop; OCCT accepts two ring bounds and adds its own seam).

## Supported entity subset

- Solids: `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`; shells `CLOSED_SHELL`,
  `ORIENTED_CLOSED_SHELL`; faces `ADVANCED_FACE`, `FACE_SURFACE`,
  `ORIENTED_FACE`; bounds `FACE_BOUND`, `FACE_OUTER_BOUND`; `EDGE_LOOP`;
  `ORIENTED_EDGE`; `EDGE_CURVE`; `VERTEX_POINT`.
- Geometry: `CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS2_PLACEMENT_3D`
  (ISO defaults for `$` axes), `LINE`, `CIRCLE`, `PLANE`,
  `CYLINDRICAL_SURFACE`; wrappers `SURFACE_CURVE`, `SEAM_CURVE`,
  `INTERSECTION_CURVE` (3D curve taken, pcurves ignored), `TRIMMED_CURVE`
  (basis curve; extent from vertices).
- Context: complex `GEOMETRIC_REPRESENTATION_CONTEXT` with
  `GLOBAL_UNIT_ASSIGNED_CONTEXT` / `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`;
  `SI_UNIT` metre with any SI prefix; `CONVERSION_BASED_UNIT` (inch, foot, ...)
  through `*_MEASURE_WITH_UNIT` chains; `UNCERTAINTY_MEASURE_WITH_UNIT`.
  Plane-angle units are not needed by the subset (no angle-valued parameter
  is used).
- Placement: any `*REPRESENTATION(name, items, context)` holding a solid;
  plain `(SHAPE_)REPRESENTATION_RELATIONSHIP`s join coordinate spaces;
  `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` +
  `ITEM_DEFINED_TRANSFORMATION` places `rep_1` (component) into `rep_2`
  (assembly), one output solid per path. Solids outside any representation
  use the file's unique context (else metre, noted).
- Part 21 syntax: simple and complex instances, typed parameters, nested
  lists, `$`, `*`, enumerations, binary literals, `/* */`, `''` and
  `\X\ \X2\ \X4\ \S\ \P` directives (malformed ones kept verbatim),
  multiple `DATA` sections, forward references.

Refused (typed, naming instance and line): any other curve/surface/topology
class inside a solid (`VERTEX_LOOP`, `POLY_LOOP`, `OPEN_SHELL`, B-splines,
cones, complex geometry instances, `AXIS2_PLACEMENT_2D`), `MAPPED_ITEM`s
mapping solids, other transformation kinds, vertices off curves or curves
off surfaces beyond the tolerance, edges whose vertex order contradicts
`same_sense`, coincident distinct vertices, faces whose boundary encloses
non-positive area seen from outside (flags contradicting geometry), non-manifold or inconsistently
oriented boundaries (via `normalize`), unknown units, solids in several
unrelated representations, cyclic references, nesting beyond the bound,
more than `max_solids` placements.

## Evidence

- `kmodel` unit tests `normalize::tests::*` (seamed cylinder → 3 faces, 2
  rings, 0 vertices; midpoint-split block → 12 edges, 8 vertices; reversed
  ranges; two arcs → ring; planar bridge edge; refusals).
- `kstep` unit tests (`cargo test -p kstep`):
  `tests::fixtures::every_occt_fixture_matches_its_manifest` (13 OCCT
  fixtures; independent divergence-theorem volume/area, relative 1e-9;
  counts: faces = OCCT faces, edges = OCCT edges − seams, vertices = OCCT
  vertices − seam-only vertices), `units_are_scaled_to_metres`,
  `assembly_placements_are_applied_per_instance`,
  `wrapper_entities_are_unwrapped_with_their_orientation`,
  `solids_outside_product_structure_are_read`, `fixtures_survive_reexport`;
  `tests::writer::*` (golden hashes, metre/millimetre round trips of block,
  cylinder, tilted tube, block with cavity; refusals);
  `tests::robustness::*` (malformed-input table, 3000-iteration fixed-seed
  mutation loop); `part21::tests::*`, `write::tests::*`.
- Fixtures: `crates/kstep/tests/fixtures/occt/` from `make_step_fixtures.py`;
  `manifest.tsv` holds OCCT's volume, area, counts, seams, centroid.
- OCCT cross-validation (dev-time):
  `KSTEP_REEXPORT_DIR=DIR cargo test -p kstep fixtures_survive_reexport`
  (and `round_trip` for hand-built solids), then
  `occt-python scripts/oracle/occt/check_step.py DIR/*.step --manifest
  crates/kstep/tests/fixtures/occt/manifest.tsv`.

## Open items

- R5 licensed-host replay of written files (SolidWorks/Onshape/NX import).
- Assembly direction follows OCCT (`rep_1` = component); files using the
  opposite convention place components wrongly. Not yet cross-checked with
  `NEXT_ASSEMBLY_USAGE_OCCURRENCE`.
- Writer emits no assembly structure, colours, or names; one product.
  Carrier breadth (ellipse, cone, sphere, torus, B-spline) follows rung 5.
