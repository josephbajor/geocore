# STEP interchange of analytic solids (`crates/kstep`)

STEP (ISO 10303-21) export and import of solids on planes, cylinders, cones,
spheres and tori with line, circle, ellipse and general intersection-curve
edges over `kmodel::brep::Brep`, plus the shared topology normalization pass
`kmodel::normalize`. Serves rung 1 (general Boolean engine): OpenCascade reads
the kernel's results as an independent differential oracle.

Status: implemented; every OCCT fixture except the expected refusal reads,
and every re-export validates in OCCT 8 with the manifest volume (worst
relative error 4.7e-7, see Evidence). No licensed-host (R5) replay yet.

## Contract

- `kmodel::normalize::normalize(&Brep, Tolerances) -> Result<Brep, NormalizeError>`
  (`normalize_traced` also returns `face_origin`, the input face of each
  output face): re-derives bounded ranges from vertex positions (input sweep
  direction = sign of `range.1 - range.0`; a zero-length straight edge is a
  point edge, as a `VERTEX_LOOP` or a degenerate pole edge reads), refuses a
  face touching a cone apex (`ConeApex`), drops point edges (a sphere or
  torus face left without loops covers its carrier), joins faces of one
  shell split along an edge on the same periodic carrier, removes edges used
  twice by one face (seams) with the half-edge rule
  `next(x) := next(twin(next(x)))`, merges degree-two vertices whose two
  edges continue on one carrier (within `tolerances.linear()`), turns
  full-turn single-vertex circle and ellipse edges into `Ring`s, validates
  manifold uses and chained loops, refuses a cone face whose loops wind
  around the axis an odd number of times (it would contain the apex), then
  compacts tables in input order. Typed refusals. Sources:
  `crates/kmodel/src/normalize/{mod,curves,faces,merge,finish}.rs`.
- `kstep::write_step(&Brep, &WriteOptions) -> Result<String, StepWriteError>`:
  AP214 IS (`AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }`; OCCT's default
  write schema, read by all mainstream systems; the B-rep entities are the
  same in AP242). Metre or millimetre (`.MILLI.`), angles in radians,
  uncertainty = 1e-8 m. No implicit time stamp. Byte-identical output for
  identical input.
- `kstep::read_step(&str, &ReadOptions) -> Result<StepImport, StepReadError>`
  (`read_step_bytes` for raw bytes): one `ImportedSolid { brep, entity,
  tolerance }` per solid placement, already normalized, in metres; non-fatal
  `StepNote`s (schema, ignored entity types, assumed units, instancing).
  Verification tolerance = max(file length uncertainty, `min_tolerance`
  (default 1e-8 m)).
- `kstep::write_step_document(&StepDocument, &WriteOptions)` and
  `read_step_document(&str, &ReadOptions) -> StepDocumentImport`: products
  (name, solids with name, colour and face colours, components with name and
  placement frame), each solid held and written once.
  `StepDocument::{roots, check, instances(limit)}`; depth at most 32.
- `kmodel::sew::sew(&[SewFace], tolerance) -> Result<Sewn, SewError>`: closed
  solids from faces that share nothing (rules in `crates/kmodel/src/sew.rs`).

Loose faces (`read/bodies.rs`, `read/soup.rs`, `read/region.rs`):

- Surface models, shells that are items of a representation, and solids in
  which some edge is used by one face go through `sew` at the verification
  tolerance. All loose faces of one coordinate space are sewn together. Faces
  left open in a component placed once are tried again with the assembly's
  other loose faces (OpenCascade writes each face of a compound as a
  component); components that close are joined where one is a cavity of
  another.
- A sphere or torus face may cover either side of its loops. The side is the
  one its seam lies in; without a seam, the one on which the other faces of
  the body agree, if they do; else as the file states.
- Not closing is `StepReadError::Sewing { model, error, faces }`; with
  `SewError::Free` it lists every free edge, its place and the gap to the
  nearest candidate. Beside other solids it is the note `NotSewn`. Shells a
  solid already uses are not read twice.

Product structure (`read/tree.rs`, `read/placement.rs`, `write/document.rs`):

- A product is a set of representations joined by plain relationships. The
  occurrence attached to a transformed relationship says which side is the
  component; two items listed only by each other's representation are
  exchanged. Without an occurrence `rep_1` is the component.
- Refused in the tree: an occurrence without a placement or against its
  relationship, one coordinate space shaping several products, cycles.
- Colours: `COLOUR_RGB` reached from the surface styles of a `STYLED_ITEM` on
  a solid, its shell or a face; an `OVER_RIDING_STYLED_ITEM` goes first.
  Others are noted (`IgnoredColour`).

Intersection-curve edges:

- Read (`read/section.rs`, `read/topo.rs`): an edge given as a B-spline,
  polyline, hyperbola or parabola waits until both faces using it are read;
  `kmodel::ssi::recover::recover(a, b, curve, ends, tolerance)` then returns
  the component of `a ∩ b` the curve follows (conics as conics), its range
  between the vertices, its direction, and a certified bound on the distance
  over the whole span (interval Taylor forms on chained cells), which must
  be within the verification tolerance. Refusals are
  `StepReadError::EdgeCurve { edge, entity, error: RecoverError }`:
  `OffIntersection`, `EndOffCurve`, `Extent`, `Undecided` (guard band or
  work budget), `Section`; with both faces on one surface the curve is
  `Unsupported`. Malformed curve data is `InvalidGeometry`. `ReadOptions::max_curve_points` bounds the
  control points matched over the file.
- Write (`write/spline.rs`): each such edge has its own
  `B_SPLINE_CURVE_WITH_KNOTS` in `EDGE_CURVE`: quintic, C², parametrized by
  the exact curve over the edge's span (over the origin or a whole period of
  2π or 4π as it comes), from `kmodel::ssi::approx::quintic_spline`, proven
  within min(1e-9 × edge size, 1e-9 m). No pcurves: OpenCascade projects the
  3D curve itself and measures these solids within 1e-10 of the kernel
  (1.4e-8 on Viviani's solid, whose edges end where its faces touch).
- Placement axes and line directions are read as the value repeated
  normalization settles on, so a rewritten file repeats its bytes.

Orientation mapping (both directions):

| Neutral form | STEP |
| --- | --- |
| `BrepFace::sense == Forward` | `same_sense .T.` xor each enclosing `ORIENTED_FACE(.F.)`/`ORIENTED_CLOSED_SHELL(.F.)` |
| loop, interior left seen from outside | bound traversed as listed iff `orientation .T.` xor the same flips |
| edge runs `vertices[0] → vertices[1]` along increasing parameter | `EDGE_CURVE` start→end, `same_sense` xor `TRIMMED_CURVE.sense_agreement .F.` |
| `EdgeUse::sense == Forward` | `ORIENTED_EDGE.orientation` xor edge direction disagreement |
| cavity shell (normals into the cavity) | `ORIENTED_CLOSED_SHELL(.., .F.)` over a shell bounding the cavity outward (`BREP_WITH_VOIDS`) |
| `EdgeSpan::Ring` | closed `EDGE_CURVE` on one vertex at the conic's parameter origin (or where a seam meets it) |
| sphere or torus face without loops | sphere: `VERTEX_LOOP` at the pole; torus: one `EDGE_LOOP` of two closed seam circles |
| `CONICAL_SURFACE(position, radius, semi_angle)` | `kgeom::surface::Cone` frame, `radius` at the placement origin, `half_angle` (radians; file unit converted) |

Parameter mapping on read: lengths × length unit, plane angles × plane-angle
unit (`SI_UNIT` radian with prefix, or `CONVERSION_BASED_UNIT` such as the
degree); a cone with radius 0 (apex at the placement) is re-framed one file
unit along its axis; an `ELLIPSE` with `semi_axis_1 < semi_axis_2` is turned
a quarter turn so the major axis is `x`.

Writer bounds: on planes the unique loop with positive signed area is
`FACE_OUTER_BOUND`; other bounds are `FACE_BOUND`. Periodic faces get the
seams consumers expect (`crates/kstep/src/write/seam.rs`): each face's
carrier is re-framed (turned about its axis; for spheres an axis chosen for
the fewest seams, band or cap seams before pole-to-pole, then the largest
pole clearance) so its seam sits on `u = 0`, its loops are classified by
their (u, v) winding (band, tube band, pole, both poles, disc), and the
seam edges (cylinder/cone rulings, sphere meridians, torus tube circles or
outer equator) are added with the loops they join; edges are split and
rings given vertices where seams meet them (`write/plan.rs`). A whole
sphere is a `VERTEX_LOOP` at its pole, a whole torus OCCT's two-seam loop.

## Supported entity subset

- Solids: `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`; shells `CLOSED_SHELL`,
  `ORIENTED_CLOSED_SHELL`; faces `ADVANCED_FACE`, `FACE_SURFACE`,
  `ORIENTED_FACE`; bounds `FACE_BOUND`, `FACE_OUTER_BOUND`; `EDGE_LOOP`;
  `ORIENTED_EDGE`; `EDGE_CURVE`; `VERTEX_POINT`.
- Topology also `VERTEX_LOOP` (as a point edge; normalized away on spheres
  and tori, refused elsewhere as an empty face).
- Geometry: `CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS2_PLACEMENT_3D`
  (ISO defaults for `$` axes), `LINE`, `CIRCLE`, `ELLIPSE`, `PLANE`,
  `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`,
  `TOROIDAL_SURFACE` (ring tori, major > minor); wrappers `SURFACE_CURVE`, `SEAM_CURVE`,
  `INTERSECTION_CURVE` (3D curve taken, pcurves ignored), `TRIMMED_CURVE`
  (basis curve; extent from vertices).
- Edge curves matched with an intersection: `B_SPLINE_CURVE_WITH_KNOTS`,
  `BEZIER_CURVE`, `UNIFORM_CURVE`, `QUASI_UNIFORM_CURVE` (simple, or complex
  with `RATIONAL_B_SPLINE_CURVE`; degree ≤ 25), `POLYLINE`, `HYPERBOLA`,
  `PARABOLA`. A straight degree-1 spline or polyline is a `LINE`.
- Context: complex `GEOMETRIC_REPRESENTATION_CONTEXT` with
  `GLOBAL_UNIT_ASSIGNED_CONTEXT` / `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`;
  `SI_UNIT` metre with any SI prefix; `CONVERSION_BASED_UNIT` (inch, foot, ...)
  through `*_MEASURE_WITH_UNIT` chains; `UNCERTAINTY_MEASURE_WITH_UNIT`.
  `PLANE_ANGLE_UNIT` likewise (radian, degree via `CONVERSION_BASED_UNIT`);
  an uninterpretable plane-angle unit refuses only the cones that need it.
- Placement: any `*REPRESENTATION(name, items, context)` holding a solid;
  plain `(SHAPE_)REPRESENTATION_RELATIONSHIP`s join coordinate spaces;
  `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` +
  `ITEM_DEFINED_TRANSFORMATION` places `rep_1` (component) into `rep_2`
  (assembly) or the reverse (see above), one output solid per path. Solids outside any representation
  use the file's unique context (else metre, noted).
- Part 21 syntax: simple and complex instances, typed parameters, nested
  lists, `$`, `*`, enumerations, binary literals, `/* */`, `''` and
  `\X\ \X2\ \X4\ \S\ \P` directives (malformed ones kept verbatim),
  multiple `DATA` sections, forward references.

Refused (typed, naming instance and line): any other curve/surface/topology
class inside a solid (`POLY_LOOP`, B-spline surfaces,
`DEGENERATE_TOROIDAL_SURFACE`, spindle/horn tori (major ≤ minor), other complex
geometry instances, `AXIS2_PLACEMENT_2D`), cone semi-angles outside
(0, 90°), non-positive radii or semi-axes, faces reaching a cone apex
(`NormalizeError::ConeApex`: the neutral form cannot hold an apex; OCCT's
full cone `cone_full` is the fixture), `MAPPED_ITEM`s
mapping solids, other transformation kinds, vertices off curves or curves
off surfaces beyond the tolerance, edges whose vertex order contradicts
`same_sense`, coincident distinct vertices, faces whose boundary encloses
non-positive area seen from outside (flags contradicting geometry), non-manifold or inconsistently
oriented boundaries (via `normalize`), unknown units, solids in several
unrelated representations, cyclic references, nesting beyond the bound,
more than `max_solids` placements.

## Evidence

- `kmodel` unit tests `normalize::tests::*` (13): seamed cylinder → 3 faces,
  2 rings, 0 vertices; midpoint-split block → 12 edges, 8 vertices; reversed
  ranges; two arcs → ring (and split half bands joined); planar bridge
  edge; sphere `VERTEX_LOOP` → face without loops (on a plane: `EmptyFace`);
  OCCT's seamed whole torus → face without loops; pole-seamed cap → one
  ring; hemispheres on differently framed equal spheres → one face;
  full cone with and without ruling seam → `ConeApex`; two ellipse arcs →
  ring; refusals. Each new case is checked by `check_brep` and idempotent.
- `kstep` unit tests (`cargo test -p kstep`, 29):
  `tests::fixtures::*` (13 plane/cylinder fixtures; independent
  divergence-theorem volume/area, relative 1e-9; counts: faces = OCCT
  faces, edges = OCCT edges − seams, vertices = OCCT vertices − seam-only
  vertices; units, assemblies, wrappers, re-export);
  `tests::curved::*` (15 cone/sphere/torus/ellipse fixtures: 14 read and
  pass `check_brep` with the manifest solid count and pinned neutral
  (faces, edges, vertices), derivations in `curved.rs`; `cone_full` →
  `ConeApex` at (0, 0, 0.05); degree file = radian file, cone half-angle
  atan(1/3); read → write → read keeps counts and is then a table fixed
  point in m and mm, metre bytes repeat; `kmodel::measure` volume/area of
  all 27 readable fixtures: 12 against closed forms (relative 1e-12, worst
  `cone_frustum` 3.6e-13), the rest against the OCCT manifest (1e-9, worst
  `revolve_profile` 1.5e-13));
  `tests::writer::*` (golden hashes, m/mm round trips of block, cylinder,
  tilted tube, block with cavity, hollow sphere, torus, cone frustum;
  refusals); `tests::robustness::*` (malformed-input tables incl. cone
  semi-angle 0/90°/negative, wrong plane-angle unit, torus major ≤ minor,
  zero semi-axes, misplaced ellipse, `DEGENERATE_TOROIDAL_SURFACE`; mutation
  loops: 3000 on `cylinder`, 600 each on 7 curved fixtures).
- Fixtures: `crates/kstep/tests/fixtures/occt/` from `make_step_fixtures.py`
  (deterministic: regenerating reproduces every file byte for byte);
  `manifest.tsv` (13 plane/cylinder rows, unchanged) and
  `curved_manifest.tsv` (15 rows: sphere, torus, cone_frustum, cone_full,
  sphere_cap, sphere_zone, sphere_hole, capsule, cylinder_oblique,
  plate_oblique_hole, torus_half_axial, torus_half_equator,
  revolve_profile, fillet_block, revolve_profile_mm_deg) hold OCCT's
  volume, area, counts, seams, centroid.
- OCCT cross-validation (dev-time, OCCT 8.0, 2026-12-25):
  `KSTEP_REEXPORT_DIR=DIR cargo test -p kstep tests::` writes the hand-built
  solids to `DIR/hand_*`, plane/cylinder fixtures to `DIR/*.step`, every
  readable fixture to `DIR/m/` and `DIR/mm/`; then `occt-python
  scripts/oracle/occt/check_step.py DIR/m/*.step --manifest
  crates/kstep/tests/fixtures/occt/curved_manifest.tsv` (likewise
  `manifest.tsv`, `DIR/mm`). Result: 27 + 27 files, none rejected, all
  `BRepCheck` valid. Worst relative error vs the manifest:
  `cylinder_oblique` 4.7e-7 volume / 5.1e-7 area (OCCT's own fixture is
  1.4e-6 / 2.5e-6 off the closed form, ours 9.1e-7 / 2.0e-6: OCCT's
  integration of the elliptic face), `fillet_block` 5.8e-9 / 6.0e-9
  (corner octants written as seamless three-arc sphere faces), all others
  ≤ 6e-14. Hand-built hollow sphere, torus and frustum match the closed
  forms to 1e-15.

- Export corpus (`tests::export::*`, `tests/corpus.rs`): 266 solids from
  every generator and operation (primitives, Booleans, blends, revolves,
  sweeps, offsets and shells, transforms, windowed periodic faces, section
  edges), each with a re-framed and reversed twin. OpenCascade reads all 532
  files as valid solids with no flipped face, equal entity counts and measures
  within 1e-7 of the kernel (5e-6 on two oblique-ellipse shapes, its pcurve
  approximation), and all re-import with equal measures
  (`fixtures/export/reference.tsv`, `step_export_reference.py`).
- Import breadth (`tests::import::*`, fixtures from
  `step_import_fixtures.py`): 45 OpenCascade-written files (its own
  fillets, chamfers and thick solids, cavities, several solids, mirrors,
  AP203/214/242, mm/inch, degree angles, reversed bound and edge flags, and
  the 12 section solids of `step_section_cases.py` in `fixtures/section`); 43 import within 1e-9
  (`thick_box_arc` 3e-9, `countersunk` 2e-9), 2 are refused by type (a
  B-spline between two halves of one sphere, an open shell).
- Section edges (`tests::section::*`): cross holes (centred, offset,
  oblique, blind), pipe tee, countersunk cross hole, four cone cuts, ball
  drilled off centre, sliced torus: volumes equal quadrature of their
  definitions to 3e-12; written and re-read, every carrier is the same curve
  (`ssi::canon::compare`), measures agree to 1e-14 and the bytes are a fixed
  point from the second file on;
  `every_curve_form_leads_to_the_same_edge`,
  `a_spline_along_a_circle_is_the_circle`,
  `edges_on_a_self_crossing_curve_survive_a_file` (period 4π, closed-form
  measures). Damage pinned by type:
  `robustness::damaged_section_curves_are_refused_by_type`,
  `control_points_are_read_within_a_budget`. Recovery itself:
  `kmodel` `ssi::recover::tests::*`.

- Loose faces (`tests::sewing::*`, `fixtures/sew` from
  `step_sew_fixtures.py`): 11 files give the solids OpenCascade sews (volume,
  area, centroid within 1e-9), 2 are refused with the gap (4 free edges; a
  face 1e-5 m away). `kmodel` `sew::tests::*`: every solid of the Boolean and
  blend corpora, taken apart and damaged within the tolerance, comes back
  with equal measures (1e-10) in two placements.
- Documents (`tests::assembly::*`, `step_assembly.py`): 4
  OpenCascade-written assemblies read into the tree it reads, and it reads our
  4 documents alike: names, colours, and volume, area, centroid and box of
  each of 24 + 24 placed solids. It shows a product's own solids beside
  components as one component more.
- Rims touching an outline (`tests::touching::*`): 7 kernel bodies in 2
  frames read back within 1e-10, OpenCascade agreeing.
- Damage and size (`tests::damage::*`, `tests::scale::*`): truncation and
  structured mutation of these files give typed errors with a line of the
  file; 100 000 entities read in 0.2 s, 0.6 s when sewn (release).

## Open items

- B-spline surfaces are refused on read, as are approximate edges between two
  faces on one surface (no intersection defines them).
- An edge between two distinct vertices at one point is refused (OpenCascade
  writes one where a seam starts at a contact: `seam_at_contact`).
- Sewn faces: two solids sharing a wall or a face given twice are refused
  (`Overused`); colours on an occurrence and `MAPPED_ITEM`s are not read.
- The facade (`crates/kernel/src/step.rs`) cannot commit intersection edges
  to the store yet; the evidence is at `kstep` and `kmodel` level.
- R5 licensed-host replay of written files (SolidWorks/Onshape/NX import).
- The facade reads placed solids only: no tree, names or colours.
- Cone apices: the neutral form has no apex vertex, so a full cone (or any
  face through an apex) is refused on read.
- The kernel facade lowering refuses sphere solids (`LoweringRejected`), so
  `curved_manifest.tsv` is kept apart from `manifest.tsv`, which
  `crates/kernel/src/step.rs` imports row by row.
