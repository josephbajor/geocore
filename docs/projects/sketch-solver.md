# Sketch solver (`crates/ksketch`)

Rung 3 ("Sketch to solid") of the critical path: a deterministic 2D
parametric sketch, geometric constraint solver, and closed-profile
extraction feeding extrude/revolve.

Status: 26 base + 7 extended constraint kinds, min-norm LM with sparse
steps and homotopy continuation, rank-certified diagnosis, robust profile
extraction; consumed by `kfeature` sketch features.

## Contract — model

- Points, lines, circles (center + radius unknown), CCW arcs (center, start,
  end; implicit `|end-c| = |start-c|`), each line/circle/arc with a
  construction flag. Per-kind ids are arena slots, never reused.
- Edits are atomic and typed (`SketchError`, `ClassifiedError`, codes in
  `ksketch::error_code::ALL`). Removing an entity cascades its constraints;
  removing a point used by a curve is refused.
- `Sketch::snapshot` / `Sketch::from_snapshot` reproduce ids, values, and
  future id issuance exactly; snapshots are validated like edits and capped
  at `ID_LIMIT` ids per kind.

## Contract — constraints and residuals

- Residuals are documented per kind in `ksketch::residual`; all rows are in
  length units (angular rows scaled by the sketch scale `S`).
- Angle uses `2 S sin((φ-θ)/2)` from dot/cross and `sincos(θ)`: smooth, one
  root on `(-π, π)`, no `atan2` branch.
- Tangency whose contact point is known statically (shared endpoint,
  point-on-curve, through Coincident) uses a first-order contact form;
  otherwise distance form. The curve/curve contact form does not
  distinguish external from internal (nearest configuration kept).
- Jacobians are forward-mode dual numbers over the same expression.
- `ExtendedConstraint` (own enum so exhaustive `Constraint` matches keep
  compiling; `Sketch::add_extended_constraint`, `any_constraint`,
  `all_constraints`, `remove_any_constraint`, snapshot field
  `extended_constraints`, shared id space): `PointOnArc` (span),
  `PointOnSegment`, `ArcLength`, `EqualAngle`, `SignedDistancePointLine`,
  `ParallelOffset`, `TangentLineCurveSided { side: LineSide }`.
- Span constraints add one-sided hinge rows (zero with zero gradient while
  satisfied). Contact-form tangencies use a half-angle residual with one
  root, so `TangencyKind` and `LineSide` survive large changes.

## Contract — solver

- Unknowns: point coordinates (id order), then circle radii.
- Per connected component, LM on weighted minimum-norm steps
  (column-pivoted Householder QR + complete orthogonal decomposition, pivot
  ties to the smallest column). Satisfied components and unreferenced
  unknowns are never moved.
- `Solved` iff every `|r| <= residual_tolerance (1e-10) * S` and all radii
  are positive; otherwise `NotConverged { IterationLimit | NoDescent |
  NonFinite | NonPositiveRadius }` with the sketch bit-identical.
- `drag` weights the dragged point by `DRAG_WEIGHT` and moves its target
  from the current position to the requested one.
- Components above 64 unknowns take the min-norm step in dual form via an
  envelope `L D L^T` of the row Gram matrix (RCM order, dependent rows
  dropped); `SolveReport::factorization_ops` counts multiply-adds.
- `SolveOptions::continuation` (default): homotopy `F(x) - (1-t) F(x0)`
  with predictor/corrector substeps accepted only if converged, motion
  `<= MAX_SUBSTEP_MOTION * S` and corrector `<= 2 x` predictor; halving
  down to `MIN_SUBSTEP`, else `NotConverged`, sketch unchanged.
- Diagnostics (`ksketch::diagnose` docs): rank analysis per component at
  the least-squares point; a conflict needs a dependent row with
  first-order inconsistency `|delta| > tol (1 + sum|c|)`; set-aside groups
  are re-admitted if the rest solves with them. `conflict_sets` /
  `redundancy_sets` give each verdict's circuit (`Dependency`);
  `unsatisfied` lists stalls without a certificate; `entities` gives
  `EntityFreedom { dof, directions }`. Dense Gram-Schmidt up to 200
  unknowns (`RANK_TOLERANCE`), else envelope Gram factor + selected
  inverse (`SPARSE_RANK_TOLERANCE`, `SPARSE_FREEDOM_TOLERANCE`).

## Contract — profiles

- Non-construction lines/arcs/circles; junctions by union-find (same id,
  Coincident, then within `PROFILE_TOLERANCE (1e-9) * extent`).
- Tolerance `t * S` with `t = ProfileOptions::relative_tolerance` (default
  `PROFILE_TOLERANCE`, range `MIN/MAX_RELATIVE_TOLERANCE`, else
  `InvalidTolerance`); `profiles()` = `profiles_with(&default)`.
- Contacts: closed-form candidate closest pairs (segment ends, carrier
  roots, carrier normal pairs). A pair within tolerance is the shared
  junction if both stretches from it stay within tolerance of the other
  carrier (G1 joins, tangent cusps); never at unshared ends.
- Typed refusals: `OpenChain`, `Branching` (edges via
  `Sketch::junction_entities`), `Crossing` (root deeper than tol clear of
  ends, exact `orient2d` line/line, shared-carrier overlap), `NearContact`
  (touching or ambiguous within tol), `Degenerate`, `InconsistentArc`,
  `InvalidTolerance`; `ProfileError::entities()` names the sources.
- Outer loops CCW, holes CW (exact-formula signed area with segment terms);
  nesting by winding numbers with arc correction; an island in a hole starts
  a new profile. Consecutive segments share bit-identical endpoints.

## Evidence

Unit tests in `cargo test -p ksketch` (lib target, ~1 s debug):

- Jacobians: `tests::jacobian::jacobian_matches_central_differences_for_every_constraint_kind`,
  `tests::jacobian::residuals_vanish_on_hand_built_satisfying_configurations`.
- Linear algebra: `tests::linalg::min_norm_solutions_match_closed_form`,
  `tests::linalg::zero_columns_get_bit_exact_zero_steps`,
  `tests::linalg::row_basis_rank_and_membership`.
- Closed-form solves: `tests::solve::triangle_from_three_sides_matches_law_of_cosines`,
  `tests::solve::rectangle_corners_are_exact_and_fully_constrained`,
  `tests::solve::line_tangent_to_circle_from_external_point`,
  `tests::solve::tangent_circles_external_and_internal`,
  `tests::solve::slot_with_radius_and_length_dimensions`,
  `tests::solve::symmetric_point_is_the_reflection`,
  `tests::solve::angle_dimension_across_the_range`,
  `tests::solve::single_constraint_closed_forms`,
  `tests::solve::equal_radius_and_diameter_set_radii`.
- Movement and atomicity: `tests::solve::length_edit_moves_only_along_the_null_space_minimum`,
  `tests::solve::drag_projects_onto_the_constraint_set`,
  `tests::solve::drag_prefers_moving_other_geometry`,
  `tests::solve::unsolvable_sketch_leaves_coordinates_bit_identical`,
  `tests::solve::degenerate_direction_fails_closed_without_moving`,
  `tests::solve::already_satisfied_sketch_takes_no_steps_and_does_not_move`.
- Determinism: `tests::solve::solving_is_bit_deterministic_and_survives_snapshot_rebuild`.
- Extended kinds: `tests::constraints::*` (span clamping, segment
  clamping, arc length, equal angle, signed distance and offset, sided
  tangent picks the far tangent, contact tangency honours kind, id space
  and snapshot round trip).
- Continuation: `tests::continuation::four_bar_crank_jumps_track_the_assembly_branch`,
  `impossible_dimension_fails_typed_and_leaves_the_sketch_unchanged`,
  `drag_far_across_keeps_the_coupler_branch`,
  `slider_crank_sweeps_keep_the_slider_side`,
  `sided_tangent_slot_survives_length_jumps`,
  `bracket_solves_identically_at_every_scale_and_through_width_jumps`.
- Scale: `tests::scale::sparse_step_work_grows_linearly_with_chain_length`,
  `tests::scale::two_thousand_unknowns_solve_and_diagnose`.
- Certified diagnosis: `tests::freedom::*` (stall is not a conflict,
  redundant vs conflicting with circuits, triangle-inequality minimal set,
  entity freedom directions, sparse analysis verdicts at 248 unknowns).
- Diagnostics: `tests::diagnose::dof_counts_match_hand_derivation`,
  `tests::diagnose::per_circle_radius_freedom`,
  `tests::diagnose::duplicate_horizontal_is_redundant_not_conflicting`,
  `tests::diagnose::geometric_redundancy_is_detected`,
  `tests::diagnose::two_different_lengths_on_one_line_conflict`,
  `tests::diagnose::several_conflicts_are_all_reported_in_id_order`,
  `tests::diagnose::per_point_freedom`,
  `tests::diagnose::large_coupled_sketch_solves_and_diagnoses` (168 unknowns).
- Model: `tests::model::*` (stable ids, removal rules, typed edit errors,
  snapshot round trip, malformed snapshots).
- Profiles: `tests::profile::*` (rectangle with hole, CW input, slot,
  D-shape, disjoint + island in hole, Coincident joins + construction,
  typed rejections, unsolved arc, `solved_g1_slots_from_perturbed_starts`,
  `s_curve_of_externally_tangent_arcs`,
  `crescents_of_tangent_and_crossing_arcs`,
  `tangent_cusp_at_a_junction_is_decided_by_separation`,
  `nested_profiles_mixing_lines_and_arcs`,
  `construction_geometry_overlapping_profiles_is_ignored`,
  `near_miss_is_accepted_and_touching_is_refused_with_entities`,
  `profiles_are_scale_invariant`, `options_and_junction_diagnostics`).
- Crate doctest (rectangle, dimension edit, profile).

## Open items

- Conflict verdicts are first-order at the reached least-squares point: a
  satisfiable sketch stuck on a singular manifold (e.g. an exactly
  collinear start) can still be reported conflicting.
- Large-component (> 200 unknowns) rank and freedom use the Gram form,
  which squares conditioning (looser tolerances); redundancy attribution
  there follows canonical order with envelope cost, so hub-heavy sketches
  approach dense cost. No rigid-cluster (DR-plan) decomposition.
- Continuation guards branches by motion and contraction, not by a
  certified path tracker; toggle (singular) positions may switch branch.
- Hinge (span) rows may stop up to one step's overshoot inside the span.
- `kfeature` does not yet serialize `ExtendedConstraint`s
  (`SketchSnapshot::extended_constraints` is dropped on save).
- No ellipse/spline entities. Profile tolerance is one relative band per
  call; pairwise contact checks are `O(n^2)` over segments.
