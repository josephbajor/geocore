# Sketch solver (`crates/ksketch`)

Rung 3 ("Sketch to solid") of the critical path: a deterministic 2D
parametric sketch, geometric constraint solver, and closed-profile
extraction feeding extrude/revolve.

Status: model, 26 constraint kinds, min-norm LM solver, rank diagnostics,
dragging, and profile extraction landed; no downstream consumer yet.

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

## Contract — solver

- Unknowns: point coordinates (id order), then circle radii.
- Per connected component, LM on weighted minimum-norm steps
  (column-pivoted Householder QR + complete orthogonal decomposition, pivot
  ties to the smallest column). Satisfied components and unreferenced
  unknowns are never moved.
- `Solved` iff every `|r| <= residual_tolerance (1e-10) * S` and all radii
  are positive; otherwise `NotConverged { IterationLimit | NoDescent |
  NonFinite | NonPositiveRadius }` with the sketch bit-identical.
- `drag` starts at the target with weight `DRAG_WEIGHT` on the dragged point.
- Diagnostics: bisection over constraint prefixes for conflicts, then an
  incremental Gram-Schmidt row basis (`RANK_TOLERANCE = 1e-7`) for rank,
  DOF, redundant constraints, and `Fixed`/`Free` per point and per circle
  radius (`Diagnostics::circles`).

## Contract — profiles

- Non-construction lines/arcs/circles; junctions by union-find (same id,
  Coincident, then within `PROFILE_TOLERANCE (1e-9) * extent`).
- Typed refusals: `OpenChain`, `Branching`, `Crossing` (exact `orient2d`
  line/line; closed-form line/arc, arc/arc; touching counts), `Degenerate`,
  `InconsistentArc`.
- Outer loops CCW, holes CW (exact-formula signed area with segment terms);
  nesting by winding numbers with arc correction; an island in a hole starts
  a new profile. Consecutive segments share bit-identical endpoints.

## Evidence

Unit tests in `cargo test -p ksketch` (lib target, < 1 s debug):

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
  typed rejections, unsolved arc).
- Crate doctest (rectangle, dimension edit, profile).

## Open items

- "Conflicting" is solver-relative (a non-converging but satisfiable
  addition is reported as conflicting); bisection assumes prefix
  solvability is monotone.
- Dense `O(m n^2)` QR per step; sparse factorization needed past a few
  hundred unknowns.
- Drag is a single solve from the target; no substepping for large jumps.
- No ellipse/spline entities; no equal-angle, point-on-arc-span (only
  carrier), or arc-length constraints.
- Profile tolerance is a fixed relative constant; near-tangent contacts
  within `PROFILE_TOLERANCE` of tangency are refused as touching.
- No consumer yet: `kfeature` serialization and `kmodel` arc-profile
  extrude/revolve are the next steps on rung 3/4.
