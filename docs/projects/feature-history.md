# Feature history (`crates/kfeature`)

Critical-path rung 4: parameters and expressions, ordered features, persistent
naming from lineage journals, deterministic regeneration, and a document
format, reaching modeling only through the `kernel` facade.

Status: first slice landed; every feature kind regenerates on the facade's
certified Boolean set, and kernel refusals surface as typed per-feature
failures.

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
  evaluate. Rename rewrites references by source span; removal is refused
  while a parameter or feature references the name.
- **Document** (`document`, `feature`): stable `FeatureId`s (never reused),
  names, suppression, insert/remove/move/edit. Insert and move are refused
  when a reference would stop pointing backward; remove applies and returns
  the broken references. A body may be consumed by one feature only.
- **Feature kinds**: `Block`, `Cylinder`, `Extrude` (polygon profile with
  holes, signed distance, `NewBody | Add | Cut | Intersect`), `Hole` (blind or
  through-all along placement `-z`; the tool starts a quarter diameter above
  the plane and through-all length comes from a conservative plane/cylinder
  body extent), `Boolean`, `Pattern` (linear/circular repeats of a hole or
  combining extrude), `Transform` (rigid copy or move). Every numeric input
  is an `Expr`. The `Profile` enum is the marked extension point for
  `ksketch` profiles.
- **Placement**: world XY/YZ/ZX, explicit origin/normal/x, or on a planar
  face by persistent name (origin = projection of the world origin, x = world
  X or Y projected), then offset and rotation about local z.
- **Execution seam** (`exec`): the only module calling modeling operations;
  one match arm per feature kind plus one per tool kind.
- **Regeneration** (`regen`): from scratch into a fresh `Session`/`Part`.
  Status per feature: `Ok`, `Suppressed` (modifying features pass their target
  through), `Failed(FeatureFailure)` (expression, input, reference, dangling
  body/face, kernel error, `BooleanRefused` with the facade refusal), or
  `Skipped { input }`. Failures do not stop independent features. Final bodies
  are outputs not consumed by an `Ok` or pass-through feature. The result
  holds the session and exposes properties, volume, tessellation, X_T export,
  and name resolution.
- **Naming** (`naming`): `FaceName { feature, instance, role, path }` with
  roles `CapStart CapEnd Side(i) HoleSide{hole,edge} CylinderSide
  BlockFace(±x/±y/±z)` and steps `Split(k)`, `Copy(feature)`. Primitive roles
  come from construction geometry (normals in the build frame, profile-edge
  endpoints among side-face vertices), fail closed on unmatched/duplicate
  roles. Booleans propagate names through journal face lineage
  (`DerivedFrom`, `Split`, `Merge`, `Replaced`); pieces of one source face get
  `Split(k)` in journal order or lexicographic smallest-vertex order. Faces
  without lineage fall back to unique coincident-support matching against
  operand faces, else stay unnamed. Edges/vertices are named by sorted
  adjacent face names plus an ordinal. `resolve` reports `Dangling` or
  `Ambiguous`; `resolve_pieces` returns all split pieces of a name.
- **Text format** (`serialize`): `kfeature-document 1` header plus
  s-expressions; expressions stored as verbatim strings. `write` is
  canonical; `parse(write(d)) == d`; errors carry line and column.

## Facade lineage observed

| Operation | Lineage emitted |
| --- | --- |
| `create_block`, `create_cylinder`, `extrude_profile` | none (creations only) |
| `copy_body_rigid` | exact `DerivedFrom` for every entity |
| `boolean_bodies` | `DerivedFrom` face-to-face for every result face; no edge/vertex lineage |

## Evidence

- `kfeature` lib tests (whole binary < 1 s debug):
  `expr::tests::{evaluation_table, syntax_error_table, evaluation_error_table,
  nesting_and_length_limits_are_typed, references_and_rename_preserve_source,
  number_constructor_round_trips}`;
  `params::tests::{cycles_are_reported_and_independent_parameters_survive,
  rename_rewrites_references_and_removal_is_guarded}`;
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
  `serialize::tests::{round_trip_is_exact_and_canonical,
  malformed_input_reports_typed_positions,
  truncations_and_corruptions_never_panic}`.
- Crate doctest: minimal parametric plate with one through hole.

## Open items

- Facade Boolean refusals block most compositions: drilling a notched,
  pocketed, or boss-united body (`UnsupportedOperand NonLineEdge`), patterned
  rectangular pockets, uniting a drilled plate with its copy
  (`FiniteCylinderFaceLayout`), blind counterbores (`BoundaryProofIncomplete`),
  flush unions (`BoundaryContact`). Regenerates once the general engine lands.
- Planar Boolean results partition coplanar faces into many pieces, so a
  source face often resolves only through `resolve_pieces`.
- Split discriminators follow geometry order and can renumber when a
  parameter change alters the split pattern.
- No arc profiles, revolve, fillet/chamfer, or sketch profiles yet.
- Incremental regeneration (per-feature cache keyed by evaluated inputs).
- Consumed operand bodies stay live in the session; the facade has no body
  deletion.
