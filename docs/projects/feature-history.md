# Feature history (`crates/kfeature`)

Critical-path rung 4: parameters and expressions, ordered features,
constrained sketches driving extrusions, persistent naming from lineage
journals, deterministic regeneration, and a document format, reaching
modeling only through the `kernel` facade.

Status: sketch-driven modeler landed. Sketch features solve with `ksketch`,
their profiles (lines, arcs, whole circles, holes) sweep through
`extrude_region`, combines run the general Boolean engine by default,
consumed bodies are deleted, and results are measured in closed form.
Kernel refusals surface as typed per-feature failures.

## Contract

- **Expressions** (`expr`): decimal/scientific literals, parameter names,
  `+ - * /`, unary sign, parentheses, `^` with a non-negative integer exponent
  (repeated multiplication, at most 1024), `pi`, and `sqrt abs min max sin cos
  tan atan atan2 floor ceil round` via `kcore::math`. Unit suffixes `mm cm m
  in deg rad` convert literals to meters/radians; no dimensional analysis.
  Syntax errors carry a 1-based column; evaluation errors are typed (unknown
  or broken name, division by zero, domain, invalid exponent, non-finite).
  Nesting and length are bounded; no input panics.
- **Parameters** (`params`): ordered table of verbatim expression sources,
  dependency-ordered evaluation, cycles reported as the cycle path, dependents
  of failed parameters fail with `BrokenParameter`, independent ones still
  evaluate. Rename rewrites references by source span (sketch bindings
  included); removal is refused while a parameter or feature references it.
- **Document** (`document`, `feature`): stable `FeatureId`s (never reused),
  names, suppression, insert/remove/move/edit. Insert and move are refused
  when a reference would stop pointing backward; remove applies and returns
  the broken references. A body may be consumed by one feature only. A
  document-level `CombineStrategy` (`Certified | General |
  CertifiedThenGeneral`, default `General`) selects the facade Boolean of
  every combining feature.
- **Feature kinds**: `Block`, `Cylinder`, `Sketch`, `Extrude` (profile,
  signed distance, `NewBody | Add | Cut | Intersect`), `Hole` (blind or
  through-all along placement `-z`; the tool starts a quarter diameter above
  the plane and through-all length comes from a conservative plane/cylinder
  body extent), `Boolean`, `Pattern` (linear/circular repeats of a hole or
  combining extrude, sketch profiles included), `Transform` (rigid copy or
  move). Every numeric input is an `Expr`.
- **Profiles**: `Profile::Polygon` (expression points, polygon holes, swept
  with `extrude_profile`) or `Profile::Sketch(SketchProfile { sketch,
  selection })` with `ProfileSelection::{All, Containing(entity)}`, swept
  with `extrude_region`, one tool per selected profile. A sketch-profile
  extrude's placement is relative to the sketch frame (`Placement::world()`
  is the sketch plane); an `OnFace` base there is refused.
- **Sketches** (`sketch`): `SketchDef { placement, sketch, bindings, rule }`
  stores a `ksketch::Sketch` (starting coordinates in meters), its plane
  (any placement, `OnFace` included), and `DimensionBinding { constraint,
  value: Expr }`. Regeneration copies the stored sketch, writes every bound
  dimension, solves from the stored coordinates (never from an earlier
  regeneration), checks the rule, and extracts profiles. Failures are
  `FeatureFailure::Sketch(SketchFailure)`: `Binding` (sketch refusal),
  `NotSolved` (solve report with diagnostics: conflicting, redundant,
  freedom), `UnderDetermined` (free profile points and radii, under the
  default `ConstraintRule::ProfileDetermined`), `Profile` (open chain,
  branching, crossing, degenerate), `NoProfile`. Redundant consistent
  constraints and free construction geometry are accepted;
  `AllowUnderConstrained` accepts any solved sketch. Dependents of a failed
  or suppressed sketch are `Skipped`.
- **Combines** (`exec`): `Add`/`Cut` with several profiles apply the tools
  one after another and need one current body between steps
  (`ProfileBodyCount`); `Intersect` needs exactly one profile. Result bodies
  of one combine are ordered by closed-form centroid (lexicographic
  `x, y, z`), so `BodyRef { output: k }` follows geometry, not engine order:
  a cut that splits a body yields every piece as an output, all final unless
  consumed. Pattern instances must each leave one body (`PatternBodyCount`).
  General-engine refusals become `GeneralBooleanRefused { op, instance,
  reason, at, refusal }` with one `GeneralBooleanReason` per refusal kind and
  the model-space point when the engine names one; certified refusals stay
  `BooleanRefused`; `extrude_region` refusals are `SweepRefused { profile,
  refusal }`.
- **Body lifecycle**: tool bodies built inside a feature (hole cylinders,
  extrusion tools, pattern intermediates) are deleted with `delete_body`
  once the combine consuming them commits. Consumed document bodies may
  still be read by later placements, so after the last feature every part
  body that is not a final body is deleted (consumed operands and leftovers
  of failed features). The part then holds exactly `live_bodies()`; queries
  on consumed `BodyRef`s report `QueryError::NotLive`.
- **Placement**: world XY/YZ/ZX, explicit origin/normal/x, or on a planar
  face by persistent name (origin = projection of the world origin, x = world
  X or Y projected), then offset and rotation about local z.
- **Execution seam** (`exec`): the only module calling modeling operations;
  one match arm per feature kind plus one per tool kind.
- **Regeneration** (`regen`): from scratch into a fresh `Session`/`Part`.
  Status per feature: `Ok`, `Suppressed` (modifying features pass their target
  through), `Failed(FeatureFailure)`, or `Skipped { input }`. Failures do not
  stop independent features. Final bodies are outputs not consumed by an `Ok`
  or pass-through feature. The result exposes solved sketches, certified
  properties and volume (Full proof), closed-form `measure` (volume, area,
  centroid via `measure_body`, no proof needed), `final_measurements`,
  `total_volume`, tessellation, X_T export, and name resolution.
- **Naming** (`naming`): `FaceName { feature, instance, role, path }` with
  roles `CapStart CapEnd Side(i) HoleSide{hole,edge} CylinderSide
  BlockFace(±x/±y/±z) SketchSide(entity)` and steps `Split(k)`,
  `Copy(feature)`. Primitive roles come from construction geometry (normals in
  the build frame, profile-edge endpoints among side-face vertices), fail
  closed on unmatched/duplicate roles. Sketch sweeps: caps by plane height,
  line sides by both endpoints among the face's vertices, arc and circle
  sides by carrier center and radius (arcs on one carrier by endpoints), each
  named by the generating sketch line/arc/circle id. Pattern instances are
  named by the pattern feature and instance. Several swept profiles share
  the cap roles, told apart by `Split(k)`. Booleans propagate names through
  journal face lineage (`DerivedFrom`, `Split`, `Merge`, `Replaced`); pieces
  of one source face get `Split(k)` in journal order or lexicographic
  smallest-vertex order. Faces without lineage fall back to unique
  coincident-support matching, else stay unnamed. Supports come from
  `SurfaceView::analytic()` when available. Edges/vertices are named by
  sorted adjacent face names plus an ordinal. `resolve` reports `Dangling` or
  `Ambiguous`; `resolve_pieces` returns all split pieces of a name.
- **Text format** (`serialize`): `kfeature-document 2` header,
  `(settings (combine-strategy ...))`, then s-expressions; expressions are
  verbatim strings, sketch numbers use shortest round-trip formatting, and
  sketches are rebuilt with `Sketch::from_snapshot` (invalid data is
  `ParseErrorKind::Sketch`). Version 1 texts still parse and get the
  `Certified` strategy they were written for. `write` is canonical;
  `parse(write(d)) == d`; errors carry line and column.

## Facade lineage observed

| Operation | Lineage emitted |
| --- | --- |
| `create_block`, `create_cylinder`, `extrude_profile`, `extrude_region` | none (creations only) |
| `copy_body_rigid` | exact `DerivedFrom` for every entity |
| `boolean_bodies`, `Certified` | `DerivedFrom` face-to-face for every result face; no edge/vertex lineage |
| `boolean_bodies`, `General` | observed: `DerivedFrom` for faces and edges, binary `Split` for faces; `materialize` also declares two-source `Merge`, and a source shared by more than two pieces gets `DerivedFrom` on each |

## Kernel refusals met

| Scenario | Refusal | Pinned in |
| --- | --- | --- |
| Two side cylinders with perpendicular crossing axes, united | `General(NonRepresentableIntersection { at })` | `crossing_cylinders_are_a_typed_general_refusal_and_later_features_regenerate` |
| Face-to-face union under `Certified` | `BoundaryContact` (built by `General` and `CertifiedThenGeneral`) | `refused_feature_fails_dependents_skip_and_suppression_restores` |

## Evidence

- `kfeature` lib tests (46, whole binary about 6 s debug; the chain tests
  dominate through facade Full checks):
  `expr::tests::*` (8); `params::tests::*` (5);
  `geom::tests::quarter_turn_rotation_and_composition`;
  `tests::plate::{drilled_plate_matches_closed_form_volume_and_names_every_face,
  parameter_change_keeps_names_on_the_moved_faces,
  edges_and_vertices_are_named_by_adjacent_faces,
  regeneration_is_deterministic_and_survives_text_round_trip}`;
  `tests::failures::{refused_feature_fails_dependents_skip_and_suppression_restores,
  deleting_a_referenced_feature_reports_dangling_references,
  dangling_face_name_and_expression_errors_are_typed,
  history_edits_validate_backward_references}`;
  `tests::features::{block_and_cylinder_faces_follow_their_frames,
  negative_extrusion_and_profile_holes_are_named_geometrically,
  circular_pattern_of_holes_matches_closed_form,
  copy_keeps_the_original_and_move_consumes_it,
  through_slot_splits_the_plate_into_two_outputs,
  boss_union_adds_the_protruding_cylinder,
  blind_hole_and_extruded_boss_match_closed_form,
  split_face_pieces_still_define_a_placement_plane, facade_lineage_facts}`;
  `tests::sketch::{slotted_bracket_follows_its_parameters_in_closed_form,
  sketch_on_a_face_and_a_hole_on_a_sketch_side_survive_upstream_changes,
  sketch_cut_that_splits_a_plate_orders_pieces_by_centroid,
  tangent_stadium_slot_survives_parameter_changes_in_any_frame,
  multi_profile_cuts_patterned_sketch_pockets_and_suppressed_sketches}`;
  `tests::sketch_failures::{conflicting_dimensions_fail_the_sketch_with_its_diagnosis,
  open_under_determined_and_empty_sketches_are_typed,
  bad_bindings_and_selections_are_typed,
  crossing_cylinders_are_a_typed_general_refusal_and_later_features_regenerate}`;
  `tests::chain::{eight_feature_chain_matches_closed_form_at_two_parameter_sets,
  regeneration_is_deterministic_and_text_round_trip_regenerates_identically}`;
  `serialize::tests::{round_trip_is_exact_and_canonical,
  malformed_input_reports_typed_positions,
  truncations_and_corruptions_never_panic,
  version_1_documents_still_parse_with_the_certified_strategy}`.
- Closed forms are hand-derived: the bracket's slot is a rectangle plus two
  90-degree circular segments `r^2 (pi/4 - 1/2)`; the chain is
  `L W T - n pi r^2 T + pi R^2 HB - C^2 T`.
- `ksketch::tests::diagnose::per_circle_radius_freedom` covers the additive
  `Diagnostics::circles` used by the `ProfileDetermined` rule.
- Crate doctest: minimal parametric plate with one through hole.

## Open items

- Tangent line/arc joins that are tangent only up to rounding (a re-solved
  stadium slot) build through the general lowering tier: measured in a
  world frame and a tilted, offset, rotated one at three parameter sets.
  Tangent arc/arc joins are not covered by a test.
- General-engine lowering refusals (`LoweringRejected`), ellipse
  intersections, tangent contact, and non-manifold results are surfaced, not
  worked around.
- `volume()`/`properties()` run a Full check on demand; on general-engine
  results it is often indeterminate and slow (about 1 s debug for the chain
  result). Prefer `measure()`.
- Split discriminators follow geometry order and can renumber when a
  parameter change alters the split pattern; multi-body output order
  follows centroids and can swap when pieces trade places.
- Sketch side faces are classified geometrically because `extrude_region`
  journals no segment-to-face map.
- No revolve, fillet/chamfer, or incremental regeneration (per-feature cache
  keyed by evaluated inputs).
