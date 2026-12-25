# General modeling (`crates/kmodel`)

Rungs 1 and 3 of the critical path: general operations over the neutral
`kmodel::brep::Brep` form. Conventions live in `crates/kmodel/src/brep.rs`
("Conventions") and are authoritative.

## Neutral form boundary: check, extract, build, materialize

### Contract

- `check::check_brep(&Brep, Tolerances) -> Result<(), BrepCheckError>`:
  verifies every `brep` convention (indices; bounded ranges increasing,
  distinct vertices on the carrier at the range ends, arcs below a full turn;
  rings are circles alone in their loop; closed loops; each edge used twice,
  opposed, by two faces of one shell; faces partition into non-empty,
  edge-connected shells; edge carriers on both face surfaces for
  Line/Circle × Plane/Cylinder by closed-form residual bounds plus a rounding
  guard). First violation returned with the offending index. Never panics.
- `extract::extract_solid(&Store, BodyId) -> Result<Brep, ExtractError>`:
  one solid body; each solid region becomes one `BrepSolid` (first shell
  exterior, rest cavities). Accepts edges whose exact carrier is a line or
  circle regardless of descriptor class (plain or verified intersection).
  Store order of faces/loops/uses is kept; shared store geometry handles are
  shared indices; `sources` name the store face/edge/vertex. Arc windows are
  shifted to start in `[0, 2π)`. Refuses: non-solid, closed-surface faces,
  surfaces other than Plane/Cylinder, curve-less or tolerant edges, tolerant
  vertices, other carriers, closed edges with a vertex, seams, non-manifold
  edges, and any convention violation (`ExtractError::Convention`).
- `build::{block, cylinder, extrude_profile}` produce `Brep` directly.
  `Profile { outer, holes }` of `ProfileSegment::{Line, Arc, Circle}`;
  lines → planar sides, arcs → partial cylinder faces (two rulings, two
  arcs), circles → full bands with ring edges, caps → planar faces with one
  loop per profile loop. Validation: finite, non-degenerate, arc radius
  agreement, no collinear/co-circular consecutive segments, simple loops,
  holes strictly inside and unnested; orientation normalized (outer ccw,
  holes cw). Pure-line decisions use exact `orient2d`/`polygon_orientation2d`;
  arc decisions solve closed-form intersections, attributing contacts within
  `1e-6 × profile scale` of a shared join vertex to the join (this admits
  tangent joins).
- `materialize::materialize(&mut Transaction, &Brep, Tolerances) ->
  Result<Vec<BodyId>, MaterializeError>`: runs `check_brep`, builds one
  `AnalyticShellInput` per shell, assembles without committing (caller picks
  the commit level), one body per solid. No cavities → one
  `assemble_analytic_shell_batch`; otherwise one
  `assemble_analytic_shell_region` per solid. Pcurves: plane `Line2d`/
  `Circle2d`; cylinder `(angle, height)` `Line2d`, period charts chained use
  by use; rings carry closure winding. Line edges on a cylinder face are
  re-expressed on the exact signed cylinder axis. Lineage: one unshared
  source → derived-from; one source shared by exactly two faces in one
  assembly call (or two bounded edges of one shell) → binary split; shared
  otherwise → derived-from on each; two sources → face/ring merge or
  bounded-edge two-source derivation; more → `FaceLineage`/`EdgeLineage`.
  Vertex lineage is not representable in the assembler and is dropped.
  Assembler rejections are `MaterializeError::Assembly` with the original
  error.

### Status

Implemented; all listed shapes materialize Fast-valid; Full outcome per
shape is pinned below.

| Shape (world-aligned frame) | Full outcome | Gap kinds |
| --- | --- | --- |
| block, cylinder (`build`) | Valid | — |
| slot | Valid | — |
| rounded rectangle (four tangent fillets) | Valid | — |
| D-shape; D-shape crossing the angular origin | Valid | — |
| plate with two circular holes | Valid | — |
| plate with slot-shaped hole | Valid | — |
| annulus (tube) | Indeterminate | ShellOrientation, ShellSelfIntersection |
| disk | Valid | — |
| block with block cavity | Valid | — |

### Evidence

- `kmodel` unit tests (`cargo test -p kmodel`, < 2 s debug):
  `check::tests::every_convention_violation_has_its_specific_error`,
  `check::tests::arbitrary_nonsense_never_panics`,
  `extract::tests::verified_intersection_edges_extract_and_round_trip`,
  `extract::tests::unsupported_bodies_are_refused_with_typed_errors`,
  `build::tests::generated_primitives_match_ktopo_primitives`,
  `build::tests::extruded_profiles_materialize_with_pinned_full_outcomes`
  (closed-form volume vs tessellation volume, certified volume when
  Full-valid, X_T export/re-import Fast-valid),
  `build::tests::invalid_profiles_are_refused_with_specific_errors`,
  `materialize::tests::ktopo_primitives_round_trip_through_the_neutral_form`,
  `materialize::tests::materialized_copies_extract_again_with_the_same_counts`,
  `materialize::tests::cavities_and_multiple_solids_materialize_as_regions_and_bodies`,
  `materialize::tests::lineage_is_recorded_as_derivation_split_and_merge`,
  `materialize::tests::winding_bounded_loops_on_a_band_are_refused`.

### Open items

- Plane/Cylinder ruling certificates need an exact zero of plane normal ·
  cylinder axis; extrusions in frames whose axes are not exactly
  representable may be refused at assembly (`Assembly`/`PairingCertification`).
- Cylinder/Cylinder rulings must be strict transverse secants: tangent
  arc–arc joins (S-curves) are refused at assembly.
- A band whose bounded loops wind around the axis needs a seam:
  `MaterializeError::WindingLoop`.
- Annulus/tube Full proof gaps (shell orientation and self-intersection for
  coaxial bands) belong to rung 2.
- Merge lineage with more than two sources; vertex lineage.

## General Full proofs (`crates/ktopo`, rung 2)

### Status

- **Plane face loop layout: landed.** Any plane face whose loops are bounded
  `Line2d` spans, `Circle2d` arcs, and full circles is Full-certified by
  crossing-parity containment and cross-loop disjointness
  (`loop_proof/general_plane_layout.rs`), after the older specialized proofs.
  Proven violations are faults (`FaultKind::FaceLoopLayout`, wrong loop
  orientation). Non-convex and arc-bearing profile prisms with holes reach
  Full `Valid` through the mixed profile-prism theorem.
- **Shell embedding: open.** General Plane/Cylinder shells outside the fixed
  theorem list stay Full `Indeterminate` (shell orientation and
  self-intersection gaps); the annulus is the smallest example.

### Evidence

`general_layouts_are_full_valid_with_closed_form_volume`,
`proven_layout_violations_are_invalid_faults`,
`wrong_hole_orientation_is_an_orientation_fault`,
`adversarial_numerics_match_exact_geometry`,
`circle_witnesses_match_an_exact_l_shape_oracle`.

### Open items

- Contact within pcurve rounding (a hole vertex on an outer edge) is a
  containment gap, not a fault.
- Loops without pcurves, ellipse and spline pcurves, cylinder faces.
- Shell embedding by pairwise face intersection: carrier intersection in each
  face chart, crossing-interval classification along the carrier, and exact
  matching against shared edges. It must feed the existing general shell
  certifiers, not add a cascade step.

## General Boolean engine

### Contract

- `boolean::boolean(&Brep, &Brep, BoolOp) -> Result<Brep, BooleanError>`:
  one cell-complex algorithm for Plane/Cylinder solids with Line/Circle
  edges (any face topology, coincident supports, cavities, several lumps,
  earlier results as operands). Output is validated against every `brep`
  convention; faces are maximal; empty results are an empty `Brep`.
  Deterministic; never panics; refusals are typed.
- `boolean::point_in_brep(&Brep, Point3) -> Result<bool, BooleanError>`:
  certified membership (errors on or near the boundary).
- `measure::{volume, area, mass_properties, face_terms, shell_volume}`:
  closed-form divergence/Green integrals (exact arc and band terms).
- `numeric`: the single three-way policy. `EPS_ON = 1e-8` (same),
  `EPS_OFF = 1e-7` (distinct), guard band between them refuses; interval
  enclosures for every coincidence, containment, distance and crossing-side
  decision; angular questions become linear deviations over the extent.
- Stages (one module each under `crates/kmodel/src/boolean/`): `supports`
  (coincident-surface classes, carriers, support-pair intersection curves),
  `events` (global vertex clustering, elementary segments), `locate`
  (point-in-face by chart parity, point-in-solid by ray casting with retry),
  `arrange` (rotation-system loop tracing, hole grouping, cell samples with
  clearance `SLIVER_FLOOR = 2e-7`), `classify` (material above/below each
  cell), `sew` (cancel shared segments per support/orientation, manifold
  edge and vertex-fan checks), `emit` (edge chaining, rings, shells by
  signed volume, cavity assignment by point-in-shell), `validate`.
- Refusals: `InvalidOperand`, `AmbiguousGeometry`, `TangentContact` (faces
  meeting tangentially along a ruling), `NonRepresentableIntersection`
  (oblique plane/cylinder, non-parallel cylinders), `NonManifoldResult`
  (edge or vertex contact), `DegenerateSliver`, `InternalInconsistency`.

### Status

Implemented slice: rung 1 engine for Plane/Cylinder × Line/Circle.
OpenCascade differential: 313/319 succeed, 6 refuse, 0 disagree; max
relative volume error 8.1e-15; merged face counts match on all 313.

Facade: `BooleanBodiesRequest::with_strategy(BooleanStrategy::{Certified,
General, CertifiedThenGeneral})` in `crates/kernel/src/boolean/general.rs`.
`General` extracts both operands, runs the engine, lowers the result with
`materialize`, and commits when Full checking finds no fault; the Full
reports are returned and may be indeterminate. The default stays
`Certified`. `Part::measure_body` (`crates/kernel/src/measure.rs`) gives
closed-form volume, area, centroid, and face areas for bodies without a
Full proof.

Store-level differential (`csg_differential --strategy=...`, 319 cases,
agreement at 1e-7 relative, 0 disagree under every strategy):

| Strategy | Agree, certified | Agree, closed form | Refused |
| --- | --- | --- | --- |
| `certified` | 173 | 0 | 146 |
| `general` | 218 | 73 | 28 |
| `fallback` | 239 | 37 | 43 |

`general` refusals: 22 lowering, 5 non-representable, 1 non-manifold.
`fallback` refuses more because results of the certified planar pipeline
keep coplanar facets; the engine merges them into faces with up to eight
sources, which `materialize` refuses (binary lineage).

### Evidence

`crates/kmodel/src/boolean/tests/`: `occt::occt_differential_ratchet`
(fixtures `crates/kmodel/tests/fixtures/csg/`), `matrix::capability_matrix`
(44 rows), `matrix::set_algebra_identities`,
`oracles::csg_membership_oracle`,
`oracles::random_grid_pairs_match_membership_oracle`,
`oracles::composition_chain_of_twelve_operations`,
`oracles::general_frames_preserve_topology_and_volume`,
`oracles::results_are_bit_identical_across_runs`,
`oracles::near_degenerate_offsets`,
`oracles::corrupted_operands_are_typed_errors`,
`smoke::fixtures_are_valid_with_closed_form_measures`.

### Open items

- Ratcheted refusals: five ellipse/crossing-cylinder cases and
  `grid_blocks_chain_25` (non-manifold edge-contact intermediate).
- Ellipse edges (oblique plane/cylinder), crossing cylinders, tangent face
  contact along rulings, cones/spheres/tori.
- Tangent-ruling and non-representable relevance use face bounding boxes
  (may over-refuse); rotation-system tie/distinct thresholds
  (`ANGLE_TIE`, `ANGLE_DISTINCT`) are float comparisons, not intervals.
- Lineage (`sources`) is filled but not yet exercised by tests (needs store
  handles; cover once extraction feeds the engine).
- The facade path charges no engine work to the operation budget.
- Facade strategy wiring through `extract`/`materialize`.
