# STEP interchange (`crates/kstep`, `crates/kernel/src/step.rs`)

STEP (ISO 10303-21) export and import of solids on planes, cylinders, cones,
spheres, tori and B-spline surfaces, with line, circle, ellipse, B-spline and
general intersection-curve edges, over `kmodel::brep::Brep`; the topology
normalization pass `kmodel::normalize`; sewing (`kmodel::sew`); documents
(products, placements, names, colours) through the facade. Serves rungs 1
(OpenCascade as an independent oracle) and 8 (free form).

Status: implemented; OpenCascade 8 reads every file written as valid solids
with matching measures. No licensed-host (R5) replay yet.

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
  AP214 IS (OCCT's default schema; the B-rep entities are those of AP242),
  metre or millimetre, radians, uncertainty 1e-8 m, no implicit time stamp,
  identical bytes for identical input.
- `kstep::read_step(&str, &ReadOptions) -> Result<StepImport, StepReadError>`
  (`read_step_bytes`): one `ImportedSolid { brep, entity, tolerance }` per
  placement, normalized, in metres, with `StepNote`s. Verification tolerance
  = max(file length uncertainty, `min_tolerance` (default 1e-8 m)).
- `kstep::write_step_document(&StepDocument, &WriteOptions)` and
  `read_step_document(&str, &ReadOptions) -> StepDocumentImport`: products
  (name, solids with name, colour and face colours, components with name and
  placement frame), each solid held and written once.
  `StepDocument::{roots, check, instances(limit)}`; depth at most 32.
- `kmodel::sew::sew(&[SewFace], &SplineTable, tolerance) -> Result<Sewn,
  SewError>`: closed solids from faces that share nothing (rules in
  `crates/kmodel/src/sew.rs`); spline handles are those of the table.

Facade: `PartEdit::import_step` and `Part::export_step` (bodies of one part);
`Session::import_step_document` gives every product with solids a part of its
own and returns a `StepAssembly` (products, bodies with names, body and face
colours by opaque id, components with placements; `roots`, `instances`),
which `Session::export_step_document` writes from any bodies of the session.
A refusal leaves the session as it was. `StepImportNote`s report sewn and
unsewn faces, assumed units, reversed bounds and dropped colours.
Refusals: `OutsideDomain` where the file may be right (class not held, not
decided, not closed), `InconsistentModel` where it is wrong.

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
- A `MAPPED_ITEM` of a shape representation places the representation of its
  `REPRESENTATION_MAP`, origin onto target, and gives its name; it also
  accounts for one occurrence of that component without a placement of its
  own. Items of presentations (drawings, views) place nothing.
- Refused in the tree: an occurrence without a placement or against its
  relationship, one coordinate space shaping several products, cycles.
- Colours: `COLOUR_RGB` or `DRAUGHTING_PRE_DEFINED_COLOUR` reached from the
  surface styles of a `STYLED_ITEM` on a solid, its shell or a face; an
  `OVER_RIDING_STYLED_ITEM` goes first. Others are noted (`IgnoredColour`),
  also those of one occurrence (`PRESENTATION_STYLE_BY_CONTEXT`), which the
  shared solid must not take.

Intersection-curve edges:

- Read (`read/section.rs`, `read/topo.rs`): an edge between two analytic
  faces given as a B-spline, polyline, hyperbola or parabola waits until both
  are read; `kmodel::ssi::recover::recover` then returns the component of
  `a ∩ b` the curve follows (conics as conics), its range and direction, and
  a certified bound on the distance over the whole span, which must be within
  the verification tolerance. Refusals are `StepReadError::EdgeCurve` with a
  `RecoverError`; `ReadOptions::max_curve_points` bounds the control points.
- Write (`write/spline.rs`): one quintic C² `B_SPLINE_CURVE_WITH_KNOTS` per
  edge from `kmodel::ssi::approx::quintic_spline`, proven within
  min(1e-9 × edge size, 1e-9 m). No pcurves: OpenCascade projects the 3D
  curve (measures within 1e-10; 1.4e-8 on Viviani's solid).
- Placement axes and line directions are read as the value repeated
  normalization settles on, so a rewritten file repeats its bytes.

Spline carriers:

- Read (`read/spline.rs`, `read/swept.rs`): every B-spline form of the
  standard (with knots, uniform, quasi-uniform, Bezier, rational; unclamped
  and periodic knots are clamped exactly). `SURFACE_OF_LINEAR_EXTRUSION` and
  `SURFACE_OF_REVOLUTION` become planes, cylinders, cones, spheres or tori
  where that is exact, else splines. A carrier must meet the canonical form
  (degree ≤ 9, tangent continuity, positive weights, certified regular):
  else `StepReadError::Spline { at, entity, error }`.
- An edge with a face on a spline surface keeps the file's curve
  (`read/settle.rs`), certified on both faces by enclosures over the whole
  span; else `SplineEdge { edge, face, error }`. Ends within 1e-12 of a knot
  move onto it. Solids whose orientation is not certified are `NotOriented`.
- Write (`write/patch.rs`): splines go out with their own poles and knots. A
  face on a closed surface is cut from the period: re-opened at a free
  parameter, or bounded by a seam along an isoparametric curve; full-turn
  profiles meeting the axis end in a point edge. `SplineStretch` when a
  piece cannot be cut.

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

Writer bounds: on planes the loop with positive signed area is
`FACE_OUTER_BOUND`. Periodic analytic faces get the seams consumers expect
(`write/seam.rs`, `write/plan.rs`): the carrier is re-framed so its seam sits
on `u = 0` (for spheres on the axis with the fewest seams, then the largest
pole clearance), loops are classified by their (u, v) winding, seam edges
join them, and edges and rings are split where seams meet them. A seam end
within the linear resolution of a vertex (`SNAP`: 1e-8 m, the uncertainty the
file states and the reader's least tolerance) is that vertex. A whole
sphere is a `VERTEX_LOOP` at its pole, a whole torus a two-seam loop.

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
- Splines and swept surfaces as above; curves matched with an intersection
  also as `POLYLINE`, `HYPERBOLA`, `PARABOLA` (degree ≤ 25). A straight
  degree-1 spline or polyline is a `LINE`.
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

Refused (typed, naming instance and line): any other class inside a solid
(`POLY_LOOP`, `DEGENERATE_TOROIDAL_SURFACE`, spindle and horn tori,
`AXIS2_PLACEMENT_2D`), cone semi-angles outside (0, 90°), non-positive radii,
faces reaching a cone apex (fixture `cone_full`), transformation kinds other
than two placements (operators may scale), vertices off curves or curves off
surfaces beyond the tolerance, edges whose vertex order contradicts
`same_sense`, coincident distinct vertices, flags contradicting geometry,
non-manifold boundaries, unknown units, solids in several unrelated
representations, cyclic references, nesting or counts beyond the bounds.

## Evidence

Fixtures are under `crates/kstep/tests/fixtures`, their generators
`scripts/oracle/occt/*.py`; tests are `kstep` unit tests unless said.

- Normalization: `kmodel` `normalize::tests::*`: seams, split rings and
  bands, poles, apices, coplanar joins; each `check_brep`-clean, idempotent.
- `tests::{fixtures, curved}::*` (`occt/`, 28 files; `make_step_fixtures.py`):
  counts, 12 against closed forms (1e-12), the rest against OpenCascade
  (1e-9), read → write → read a fixed point. `tests::writer::*` golden
  hashes; `tests::robustness::*` malformed input and mutation loops.
  Re-exports (`KSTEP_REEXPORT_DIR`, `check_step.py`): 54 files valid, within
  6e-14 except `fillet_block` 6e-9 and `cylinder_oblique` 5e-7 (OpenCascade's
  own integration of the elliptic face).
- Export corpus (`tests::export::*`): 266 solids from every generator and
  operation, each with a reversed twin: OpenCascade reads all 532 as valid
  with equal counts, measures within 1e-7 (5e-6 on two oblique ellipses, its
  pcurve approximation); all re-import (`export/reference.tsv`).
- Import breadth (`tests::import::*`, `import/`, `section/`): of 45
  OpenCascade-written files 44 import within 1e-9 (`thick_box_arc` 3e-9,
  `countersunk` 2e-9); the open shell is refused.
- Section edges (`tests::section::*`): volumes equal quadrature to 3e-12;
  re-read carriers are the same curves, bytes a fixed point; damage refused
  by type.
- Spline import (`tests::spline::*`, `spline/`, `step_spline_fixtures.py`):
  25 OpenCascade solids (prisms, revolutions, lofts, a pipe, cut and filleted
  walls, `BRepBuilderAPI_NurbsConvert`). 23 import: within 1e-9, or 3e-8
  where the file's own edges are approximate; converted quadrics are within
  1e-11 of their closed forms. Refused: `loft_high_degree`, `fillet_spline`
  (degrees 12, 13). All six files of separately copied faces are sewn to the
  same measures. `windows_staggered` has 15 faces here and 18 in the file:
  OpenCascade cuts three pocket walls along their cylinder's seam line. It
  rejects its own re-read of that file, but not ours; it misreads its own
  `revolve_dome_slice` and `turned_rims`, so the manifest measures the solids
  before writing.
- Spline export (`tests::spline_export::*`): the curved solids of `kmodel` in
  two placements and two units come back within 2e-11; OpenCascade reads all
  27 files as one valid solid each, within 1e-9 (6e-8 on approximate edges),
  integrating on small pieces (`spline/export.tsv`,
  `step_spline_reference.py`): its default `BRepGProp` is up to 1% off.
- Loose faces (`tests::sewing::*`, `sew/`): 11 files give the solids
  OpenCascade sews (1e-9), 2 are refused with the gap. `kmodel`
  `sew::tests::*`: the Boolean and blend corpora and the spline solids, taken
  apart and damaged within the tolerance, come back (1e-10).
- Documents (`tests::assembly::*`, `assembly/`, `step_assembly.py`): 4
  OpenCascade assemblies read into the tree it reads, and it reads our 4
  alike (names, colours, volume, area, centroid, box of 24 + 24 solids).
  OpenCascade shows a product's own solids beside components as one
  component more. The cart with `MAPPED_ITEM`s for its placements, with and
  without occurrences, gives the same tree; OpenCascade's plain reader finds
  its solids there. The cart with colours of single occurrences keeps the
  parts' own, as OpenCascade reads it.
- Facade (`kernel` `step::tests*`): the files above into parts and out again;
  the 4 assemblies become 1 or 3 parts and the tree of the manifest; written
  from the session with a spline cam, OpenCascade reads the same 27 placed
  solids (`assembly/facade.tsv`); all 23 spline files round trip (1e-10), and
  OpenCascade measures the example part `cam` as the kernel does.
- Rims touching an outline (`tests::touching::*`): 7 kernel bodies in 2
  frames read back within 1e-10, OpenCascade agreeing. Seams ending 1e-10 to
  9.9e-9 m from a vertex add none.
- Damage and size (`tests::damage::*`, `tests::scale::*`): typed errors with
  a line of the file; 100 000 entities read in 0.2 s, 0.6 s sewn (release).

## Open items

- Splines above degree 9 are refused, not reduced.
- Sewing: nested closed bodies on spline surfaces are refused (`Nesting`)
  and results with splines are not certified free of meeting themselves
  (`Embedding::NotRead`), as queries and the embedding check do not read
  splines; two solids sharing a wall or a face given twice are `Overused`.
- Loose faces: an approximate edge between two analytic faces on one surface
  is refused (in a solid the file's curve is kept).
- An edge between two distinct vertices at one point is refused (OpenCascade
  writes one where a seam starts at a contact: `seam_at_contact`).
- Colours of an occurrence are not kept: a file states them per solid below
  it, so one colour per component would not hold them.
- R5 licensed-host replay of written files (SolidWorks/Onshape/NX import).
- Cone apices: the neutral form has no apex vertex, so a full cone (or any
  face through an apex) is refused on read.
