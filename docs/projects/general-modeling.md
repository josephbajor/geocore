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
- `build::revolve_profile(frame, profile, RevolveAxis, RevolveSweep::{Full,
  Angle})` (`build/revolve.rs`; facade `PartEdit::revolve_region`): any
  axis in the sketch, either side, either turning sense. Lines sweep
  planes, cylinders, cones; arcs spheres (centred on the axis) and tori.
  Whole turn: ring edges, one shell per chain between axis stretches
  (outermost is the boundary, the rest and revolved holes are cavities);
  partial turn adds two meridian caps. Refuses `CrossesAxis`, `AxisContact`
  (pinch), `ConeApex`, `SpindleTorus`. Evidence: Pappus volume, area and
  centroid to 1e-11 over 12 placements × 6 sweeps × 9 shapes
  (`build::tests_revolve`).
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
- `materialize::materialize_with_report(&mut Transaction, &Brep, Tolerances)
  -> Result<Vec<MaterializedBody { body, tier }>, MaterializeError>`
  (`materialize` is the source-compatible `Vec<BodyId>` wrapper): runs
  `check_brep`, then picks one tier for the whole form before allocating:
  - **Certified** (`LoweringTier::Certified`): every shell translated to an
    `AnalyticShellInput` and preflighted by `validate_analytic_shell_batch`;
    assembled by `assemble_analytic_shell_batch` (no cavities) or one
    `assemble_analytic_shell_region` per solid. Unchanged geometry;
    vertex lineage is now recorded through the seam below.
  - **General** (`LoweringTier::General`), when any certificate or the
    binary lineage is unavailable: interval-certified tolerant incidence
    (`VertexOffCurve`, `EdgeOffSurface`), per-face pcurve/chart planning,
    a scratch-store rehearsal that is Fast-checked (`FastFaults`, nothing
    allocated), then direct `AssemblyStore` allocation in the certified
    region layout (`[void, solid]`, cavities as extra shells plus void
    regions; one surface/curve node per neutral index per body).
  Pcurves: plane `Line2d`/`Circle2d`; cylinder `(angle, height)` lines with
  `PcurveChart` period shifts; rulings snapped onto adjacent arc rows; ring
  pcurves re-ranged to the face's full-period window; repeated circle
  pcurves of one loop get exactly rotated parameterizations. Winding loops
  get a full-period domain `[a, a+2π]` when one exists, else `domain: None`,
  and their loop starts are rotated so the start-to-start cut lies inside
  the face. Lineage of any arity, through
  `ktopo::transaction::Transaction::record_assembly_lineage` (validates that
  every referenced entity is live): derived-from; ordered split of any
  piece count; merge of any source count (faces, ring edges); one
  derived-from per source (bounded edges); vertex derived-from. Both tiers
  end with the Fast gate (`FastFaults`).

### Status

Implemented. A solid is planned once (`plan_lowering`) and the plan
assembled per commit attempt, close to linear. World-aligned shapes keep
the certified tier; a face whose loops span more than a period goes to
the general tier, so seam and ring starts do not matter (`tests_seams`;
tier counts under 40 frames in `materialize::tests_general`). Winding
loops: Fast, meshes, extraction, X_T pass; Full is Indeterminate.

Intersection-curve edges (rung 7): `BrepCurve::Intersection` carries one
connected component of a surface/surface intersection that is not a
conic, exactly (`ssi::SsiCurve`), in the curve's own period (2π or 4π) or
open domain. Check: incidence by construction or by the certified bound
`ssi::metric::surface_distance`, self-crossing edges refused, loop roles
decided by the orientation gate. Measure: boundary integrals with
certified angle lifts (1e-13 relative, 1e-12 inertia). Transform maps the
definition; normalize rejoins arcs through `ssi::canon`. The store carries
such an edge as a cubic B-spline with pcurves, each proven within 1e-9 m
of the exact curve; `extract` recovers the exact curve (`ssi::recover`);
Fast is Valid, Full Indeterminate. Evidence: `ssi::edge_tests::*` over the
13 solids of `ssi/solids.rs` (quadrature oracle, OpenCascade, 38
corruptions), `materialize::tests_section::*`, `kernel::lower::tests`.
Meshes, STEP, queries and carrier substitution take these edges;
Booleans refuse such operands by type.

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
  `materialize::tests::lineage_is_recorded_as_derivation_split_and_merge`.
- Oracle per body (`materialize::tests::oracle_with`): Fast zero faults,
  `commit_full(AllowIndeterminate)` commits, counts, extraction counts and
  geometry, watertight btess with converging closed-form volume, X_T
  export/import Fast-clean with equal counts.
  `materialize::tests_general::rotated_*` (pinned tallies),
  `world_aligned_generators_keep_the_certified_tier`,
  `s_curve_profiles_materialize`,
  `same_sign_tangent_arcs_of_different_radii_materialize`,
  `boolean_shaped_profiles_materialize`,
  `rotated_solids_with_cavities_materialize`,
  `rotated_two_solid_breps_materialize`,
  `materializing_twice_gives_identical_journals_and_exchange_bytes`;
  `materialize::tests_winding::{a_rim_split_into_two_arcs_winds_once_around_the_band,
  both_rims_split_at_different_angles_wind_without_a_common_cut,
  a_rectangular_notch_in_the_rim_closes_with_walls_and_floor,
  winding_face_consumers_are_measured}`;
  `materialize::tests_lineage::{a_face_and_an_edge_split_into_three_pieces_and_vertices_derive,
  a_face_and_a_ring_edge_merge_three_sources,
  bounded_edges_with_several_sources_derive_from_each,
  faces_with_up_to_eight_sources_lower_with_every_source_recorded,
  the_certified_tier_records_vertex_lineage_through_the_seam,
  the_assembly_lineage_seam_refuses_dead_or_empty_references}`;
  `materialize::tests_negative::{a_vertex_off_its_curve_is_refused_with_the_edge_and_end,
  an_edge_off_its_face_surface_is_refused_with_the_edge_and_face,
  offsets_well_inside_tolerance_still_lower,
  a_flipped_face_sense_is_refused_by_the_fast_gate,
  a_deterministic_corruption_sweep_never_commits_a_faulty_body}`.

### Open items and limits

- Winding faces: Full is Indeterminate (loop orientation, shell
  orientation/self-intersection gaps) and body properties refuse them.
- Two winding loops whose vertices share no angle get `domain: None`: the
  Fast rule "every fin endpoint inside the face domain" with domain width
  ≤ period cannot hold for them. A checker change (endpoints modulo the
  period, or a declared seam-free full-period domain) would remove this.
- `check::check_orientation` refuses, before allocation, a face sense that
  contradicts its loops, folded faces, an overcovered closed carrier and a
  shell whose volume sign contradicts its role; a closed-carrier face read
  as a complement that is itself a valid form is not detected.
- btess needs bit-exact collinear UV boundaries at ruling/arc corners (snapped).
- Annulus/tube Full proof gaps (coaxial bands) belong to rung 2.
- No cone face reaches its apex; pierced torus faces do not tessellate.

## General Full proofs (`crates/ktopo`, rung 2)

### Status

- **Plane face loop layout: landed.** Plane faces whose loops are bounded
  `Line2d` spans, `Circle2d` arcs and full circles are Full-certified by
  crossing-parity containment and cross-loop disjointness
  (`loop_proof/general_plane_layout.rs`); proven violations are faults;
  loops that touch themselves at vertices without crossing are accepted.
  Profile prisms with holes reach `Valid` (mixed profile-prism theorem).
- **Pair passes** take candidates from a box index, same predicates
  (`candidates.rs`; plate of 400 holes 40 s to 95 ms; arcs still quadratic).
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
  divergence/Green integrals. Planar faces with line/circle edges and
  cylinder faces with rulings/coaxial circles are closed-form; ellipse
  edges and every cone, sphere and torus face (any conic boundary, apex
  and pole containing, inward facing, zero-loop) use adaptive
  Gauss–Legendre boundary integrals in the surface-of-revolution chart
  (`measure/revolved.rs`), matching closed forms to `1e-12` relative.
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

Implemented: rung 1 engine over Plane/Cylinder/Cone/Sphere/Torus with
Line/Circle/Ellipse edges. Pairs handled: plane×plane; plane×cylinder
(circle, rulings, oblique ellipse); parallel cylinders; plane×sphere;
sphere×sphere; plane×cone (circle, apex rulings, closed ellipse);
plane×torus normal to or through the axis; coaxial revolution pairs; cones
sharing an apex; quadrics of revolution about one inscribed sphere (two
plane conics); contact along a circle; coincident supports of every class.
Decisions do not depend on placement. Engine-level OpenCascade
differential, 0 disagree: v1 set 315/319 agree (1e-7), 4 refuse; revolved
set 406/413 agree (1e-6), 7 refuse; blend set 467 agree, 44 refuse.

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
| `general` | 222 | 93 | 4 |
| `fallback` | 244 | 67 | 8 |

`general` refuses exactly the engine's ratcheted four. A Full proof that
exhausts its work budget does not fail the operation: `lower.rs` commits
on the Fast check without a report, and neutral-path operations raise the
graph visit ceiling (`a_solid_with_many_faces_takes_holes_one_at_a_time`).

### Evidence

`crates/kmodel/src/boolean/tests/`: `occt::{occt_differential_ratchet,
occt_revolved_differential_ratchet}` (fixtures
`crates/kmodel/tests/fixtures/csg/`), `revolved::*`, `monge::*`,
`touching::*`, `general_position::*` (closed forms in world and tilted
frames), `matrix::{capability_matrix, set_algebra_identities}`,
`oracles::*` (membership oracle, random grid pairs, twelve-operation chain,
general frames, bit-identical reruns, near-degenerate offsets, corrupted
operands), `smoke::fixtures_are_valid_with_closed_form_measures`.

### Open items

- Ratcheted refusals: crossing cylinders of unequal radii (3) and
  `grid_blocks_chain_25` (non-manifold); revolved: hyperbolic plane/cone,
  sphere off a revolution axis, oblique plane/torus, `tilted_hole_10`
  (all rung 7: the engine does not yet build intersection-curve edges).
- One Boolean is close to linear in the faces involved (`boolean/cull.rs`,
  results bit-identical to the all-pairs scan) but copies and validates the
  whole body: apply many tools with `subtract_all`/`unite_all` or
  `PartEdit::boolean_tools` (512 holes in 0.23 s; `many`, `random_chains`
  tests). No engine work is charged to the budget.
- Smooth (G1) junctions: a cap edge ending tangent to a coincident support
  is refused as `AmbiguousGeometry` (pinned in
  `build::tests_revolve::two_half_turns_unite_into_the_whole_turn`).
- Not certified: tangents, areas and lengths of generic chart curves are
  finite-difference and polygon estimates that order departures and orient
  loops (crossing parity is interval-certified); rotation-system
  thresholds (`ANGLE_TIE`, `ANGLE_DISTINCT`) are float comparisons.
- Tangent-ruling and non-representable relevance use face boxes (over-refuse).
