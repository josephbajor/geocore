# Sketch solver (`crates/ksketch`)

Rung 3 ("Sketch to solid") of the critical path: a deterministic 2D
parametric sketch, geometric constraint solver, and closed-profile
extraction feeding extrude/revolve.

Status: 26 base + 21 extended constraint kinds on lines, arcs, circles,
ellipses, and splines; certified curve intersections; split, trim, extend,
fillets, chamfers, (self-trimming) chain offsets, patterns, driven
dimensions; branch-preserving min-norm LM, decomposed into parts and
clusters; dragging to the nearest admissible configuration; rank-certified
diagnosis; certified profile extraction.

## Contract — model

- Points, lines, circles (center + radius unknown), CCW arcs (center, start,
  end; implicit `|end-c| = |start-c|`), each line/circle/arc with a
  construction flag. Per-kind ids are arena slots, never reused.
- `Ellipse` (center, vertex point, second semi-axis unknown), `EllipticArc`
  (two points on an ellipse, CCW), `Spline` (up to `MAX_SPLINE_POINTS`
  points: `Interpolated`, C2 with chord-length parameters and optional end
  tangent handles, or `Control`, a clamped uniform cubic B-spline). A spline
  has no unknowns of its own. `Sketch::spline_curve` gives its Bézier pieces
  and B-spline form (`SplineCurve::bspline`).
- `Sketch::measure` evaluates any dimension; `add_driven_dimension` keeps a
  reference dimension (`DrivenId`) that never constrains.
- `ksketch::derive`: `fillet` and `chamfer` at a corner of lines and arcs
  keep both segments' ids, the sharp corner point, and every constraint
  (those measuring to the end move to a construction segment); `offset_chain`
  adds one dimension per run of tangent joints. All are atomic and add as
  many equations as unknowns. Refusals: `NoDerivedGeometry`,
  `UnsupportedEntity`.
- `ksketch::loops`: `offset_loops` is `offset_chain` for offsets that cross
  themselves: the parallels are cut where they meet and what is nearer to
  the chain than the distance goes; one `OffsetLoop` per part left, each
  editable by `set_chain_offset` (which keeps the topology).
- `ksketch::intersect`: `intersections(a, b)` returns every `Meeting` of two
  curves' spans, each with a point, a proven bound, its parameters, the curve
  ends it lies on, and its kind (crossing or contact). Subdivision proves
  each cell apart, one crossing (disjoint direction cones), or one contact
  (disjoint curvature ranges); the rest is `AmbiguousIntersection`.
- `ksketch::recut`: `split`, `trim`, `extend` keep the id of the surviving
  piece, carry constraints along (those measuring the old extent move to a
  construction stand-in), pin new ends to the cutting curve, and add as many
  equations as unknowns; `CurveEdit` lists what was added and removed.
  Splines split at interior through-points only. Refusals:
  `NoIntersection`, `AmbiguousIntersection`, `UnsupportedEntity`.
- `space_on_circle`, `space_evenly`: chains of `Rotated` / `EqualOffset`.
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
- Free-form and pattern kinds: `ArcSweep`, `Direction`, `RadiusOffset`,
  `Rotated`, `EqualOffset`, `MidpointOf`, `PointOnEllipse`,
  `PointOnEllipticArc`, `PointOnSpline`, `SemiAxis`, `MinorSemiAxis`,
  `TangentLineEllipse`, and between any two curves at a point `TangentAt`
  (a smooth continuation, never a cusp, where both end there) and
  `CurvatureAt`; on a spline only at its ends (`NotAtSplineEnd`).
- Span constraints add one-sided hinge rows (zero with zero gradient while
  satisfied). Contact-form tangencies use a half-angle residual with one
  root, so `TangencyKind` and `LineSide` survive large changes.

## Contract — solver

- Unknowns: point coordinates (id order), circle radii, second semi-axes.
- Per connected component, LM on weighted minimum-norm steps
  (column-pivoted Householder QR + complete orthogonal decomposition, pivot
  ties to the smallest column). Satisfied components and unreferenced
  unknowns are never moved.
- `Solved` iff every `|r| <= residual_tolerance (1e-10) * S` and all radii
  are positive; otherwise `NotConverged { IterationLimit | NoDescent |
  NonFinite | NonPositiveRadius | BranchFlip }` with the sketch
  bit-identical.
- Decomposition: independent parts are solved and diagnosed on their own;
  within a part, clusters are eliminated orthogonally before the coupled
  rest; the elimination order is kept between iterations.
- `drag_points` (`ksketch::drag`): `Reached` with the targets as equations
  (least motion of the rest), else `Nearest`: a constrained local minimum of
  the distance to the targets (inertia-checked), else `Stopped` at the last
  admissible place or `Unsolved`. Branch rules 1-3 hold throughout.
- Recoveries (`ksketch::solve`): violated span conditions are first solved
  as equations (the point lands on the end); a failed solve is retried from a
  displaced start (singular starts); a failure whose only solution has a
  tangency or distance on its other side becomes `BranchFlip::Side`.
- Components above 64 unknowns take the min-norm step from a sparse
  `L D L^T` of the saddle matrix `[I J^T; J -lambda]` in minimum-degree
  order (dependent rows dropped); `SolveReport::factorization_ops` counts
  multiply-adds.
- `SolveOptions::continuation` (default): homotopy `F(x) - (1-t) F(x0)`
  with predictor/corrector substeps accepted only if converged, motion
  `<= MAX_SUBSTEP_MOTION * S` and corrector `<= 2 x` predictor; halving
  down to `MIN_SUBSTEP`, else `NotConverged`, sketch unchanged.
- Branch rule (`ksketch::branch`, `SolveOptions::preserve_branch`, default):
  the start decides, and every accepted substep keeps (1) the side of
  unsigned distances and tangencies and the larger circle of an internal
  tangency, (2) arc sweeps away from zero and a full turn, (3) the
  orientation of triangles of three dimensioned distances, (4) after an edit
  of values only, the determinant sign of every irreducible block (up to 64
  unknowns) of a fully constrained component. What cannot be reached so is
  `StallCause::BranchFlip` with `SolveReport::flips`, or the stall that
  stopped it. A start that violates more than values gets one direct solve
  under rules 1-3 when continuation fails.
- Diagnostics (`ksketch::diagnose` docs): rank analysis per component at
  the least-squares point; a conflict needs a dependent row with
  first-order inconsistency `|delta| > tol (1 + sum|c|)`; set-aside groups
  are re-admitted if the rest solves with them. `conflict_sets` /
  `redundancy_sets` give each verdict's circuit (`Dependency`);
  `unsatisfied` lists stalls without a certificate; `entities` gives
  `EntityFreedom { dof, directions }`. Dense Gram-Schmidt up to 200
  unknowns (`RANK_TOLERANCE`), else the same saddle factorization and its
  inverse (`SPARSE_RANK_TOLERANCE`, `SPARSE_FREEDOM_TOLERANCE`).

## Contract — profiles

- Non-construction curves of every kind; junctions by union-find (same id,
  Coincident, then within `PROFILE_TOLERANCE (1e-9) * extent`).
- Tolerance `t * S` with `t = ProfileOptions::relative_tolerance` (default
  `PROFILE_TOLERANCE`, range `MIN/MAX_RELATIVE_TOLERANCE`, else
  `InvalidTolerance`); `profiles()` = `profiles_with(&default)`.
- Contacts: closed-form candidate closest pairs (segment ends, carrier
  roots, carrier normal pairs). A pair within tolerance is the shared
  junction if both stretches from it stay within tolerance of the other
  carrier (G1 joins, tangent cusps); never at unshared ends.
- Pairs with an elliptical arc, ellipse, or spline: certified subdivision
  (chords with deviation bounds prove separation, tangent cones prove that
  two segments meet only at their shared junction); a cusp at a junction is
  `NearContact`. A spline not provably simple is `SelfContact`.
- `ProfileSegment::{EllipticArc, Ellipse, Spline}` carry center, axis vector,
  second semi-axis, sense, or the oriented `SplineCurve`;
  `ProfileSegment::source` names the entity. One spline is one segment.
- Typed refusals: `OpenChain`, `Branching` (edges via
  `Sketch::junction_entities`), `Crossing` (root deeper than tol clear of
  ends, exact `orient2d` line/line, shared-carrier overlap), `NearContact`
  (touching or ambiguous within tol), `Degenerate`, `InconsistentArc`,
  `InvalidTolerance`; `ProfileError::entities()` names the sources.
- Outer loops CCW, holes CW (exact-formula signed area with segment terms);
  nesting by winding numbers with arc correction; an island in a hole starts
  a new profile. Consecutive segments share bit-identical endpoints.

## Evidence

Unit tests in `cargo test -p ksketch` (lib target, ~10 s debug):

- Audit (`tests::audit`): slotted bracket, keyhole, gear tooth, cam, hexagon,
  stadium, flange section, bolt plate, rib, each against its closed-form
  area: `audit_profiles_jump_across_their_ranges`,
  `audit_profiles_take_edits_of_all_dimensions_at_once`,
  `rough_sketches_solve_to_the_drawn_choices_or_fail_typed`,
  `conflict_sets_are_conflicting_and_minimal`,
  `dragging_one_freed_dimension_moves_only_that`.
- Curves, patterns, driven dimensions: `tests::curves::*`; free-form
  profiles (ellipse areas, dense-sampling oracles for contacts):
  `tests::free_profiles::*`.
- Branch: `tests::branch::*`. Derived geometry: `tests::derive::*`.

- Jacobians: `tests::jacobian::jacobian_matches_central_differences_for_every_constraint_kind`,
  `tests::jacobian::residuals_vanish_on_hand_built_satisfying_configurations`.
- Linear algebra: `tests::linalg::min_norm_solutions_match_closed_form`,
  `tests::linalg::zero_columns_get_bit_exact_zero_steps`,
  `tests::linalg::row_basis_rank_and_membership`.
- Closed-form solves, movement, atomicity: `tests::solve::*` (law of cosines,
  tangents from a point, slot, reflection, angles across the range; least
  motion along the null space; failed solves bit-identical).
- Intersections: `tests::intersect::*` (closed forms;
  `random_pairs_hide_nothing_and_invent_nothing` against dense sampling).
- Split, trim, extend: `tests::recut::*` (hand-computed ends, areas, random
  edits re-solved). Self-crossing offsets: `tests::loops::*` (areas, and
  `random_stars_keep_exactly_what_is_far_enough_inside`).
- Dragging: `tests::drag::*` (four-bar coupler curve, nearest points,
  `random_frameworks_hold_and_end_nearest`; times: `drag_times`, ignored).
- Decomposition: `tests::decompose::*` (verdicts against one dense basis),
  `tests::large::*` (known coordinates; times: `family_times`,
  `conflict_times`, ignored). Recoveries: `tests::recovery::*`.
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
  `tests::scale::two_thousand_unknowns_solve_and_diagnose`,
  `tests::scale::factorization_cost_grows_linearly`,
  `tests::scale::ten_thousand_entities_need_no_deep_stack` (256 KiB);
  times: `tests::scale::scale_times` (ignored).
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

- Conflict verdicts are first-order at the reached least-squares point,
  sought from the start and from one displaced start only.
- Conflict sets lose members without which the rest still fails, tested by
  solving; a local solve that stalls keeps a member that is not needed.
- Large-component (> 200 unknowns) rank and freedom compare squared
  distances (looser tolerances). The residual tolerance is relative to the
  extent, so error builds up along long strips (5e-4 at the far end of a
  20,000-unknown truss). Dense two-dimensional meshes grow faster than
  linearly.
- The branch rule is a set of witnesses, not a certified path tracker: two
  flips inside one block at once pass, and components that are under- or
  over-determined or hold a point on a spline have rules 1-3 only. Edits
  that start or end within about 1e-3 of a singular configuration can stall.
- `Nearest` is a local minimum. At most 16 sides are tried to explain a
  failed solve.
- `kfeature` does not call split, trim, extend, `offset_loops` or
  `drag_points` yet.
- No fillet, chamfer, or offset of ellipses and splines; no trim or extend
  of splines; `offset_loops` refuses touching or overlapping parallels; no rational or higher-degree splines, no
  tangency inside a spline. Profile tolerance is one relative band per call.
