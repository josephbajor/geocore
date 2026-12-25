# Feature history (`crates/kfeature`)

Critical-path rungs 3-4: parameters and expressions, ordered features,
constrained sketches driving extrusions and revolves, persistent naming
from lineage journals, deterministic regeneration, and a document format,
reaching modeling only through the `kernel` facade.

Status: sketch-driven modeler with extrude, revolve and path sweep, curved
primitives, blends, shell, press-pull, draft, moved and replaced faces,
mirror, scale and patterns; checked history edits, rollback, configurations,
incremental regeneration, and STEP, X_T, STL and OBJ output.

## Contract

- **Expressions** (`expr`): decimal/scientific literals, parameter names, `+ -
  * /`, unary sign, parentheses, `^` with a non-negative integer exponent
  (repeated multiplication, at most 1024), `pi`, and `sqrt abs min max sin cos
  tan atan atan2 floor ceil round` via `kcore::math`. Unit suffixes `mm cm m in
  deg rad` convert literals to meters/radians; no dimensional analysis. Syntax
  errors carry a 1-based column; evaluation errors are typed (unknown or broken
  name, division by zero, domain, invalid exponent, non-finite). Nesting and
  length are bounded; no input panics, and no input sets the depth of a
  recursion (expressions, parameter chains, text, histories).
- **Parameters** (`params`): ordered table of verbatim expression sources,
  dependency-ordered evaluation, cycles reported as the cycle path, dependents
  of failed parameters fail with `BrokenParameter`, independent ones still
  evaluate. Rename rewrites references by source span (sketch bindings
  included); removal is refused while a parameter or feature references it.
- **Document** (`document`, `feature`): stable `FeatureId`s (never reused),
  names, suppression. A body may be consumed by one feature only. A
  document-level `CombineStrategy` (`Certified | General |
  CertifiedThenGeneral`, default `General`) selects the facade Boolean of every
  combining feature.
- **Editing** (`history`): `add_feature`, `insert_feature`, `splice_feature`
  (later consumers of the target take the new body), `move_feature`,
  `replace_feature_kind`, `rename_feature`, `set_suppressed`, `remove_feature`,
  `bypass_feature` (dependents take its target), `remove_with_dependents`,
  `dependents`. An edit that would leave a dangling, forward or doubly consumed
  reference is refused with `WouldBreak(issues)` and changes nothing.
  `roll_back(n)` keeps the first `n` features active (`active_len`), the rest
  are `RolledBack`; edits carry the marker along.
- **Configurations** (`configuration`): named sets of parameter overrides;
  `configured(name)` is the document with one applied. Renaming a parameter
  reaches them; one they override cannot be removed.
- **Feature kinds**: `Block`, `Cylinder`, `Sphere` (radius), `Cone` (frustum:
  base radius, top radius, height; equal radii are `EqualConeRadii`), `Torus`
  (major, minor; minor below major else `TorusTubeTooThick`), `Sketch`,
  `Extrude` (profile, signed distance, `NewBody | Add | Cut | Intersect`),
  `Revolve` (below), `Hole` (blind or through-all along placement `-z`; the
  tool starts a quarter diameter above the plane and through-all length comes
  from a conservative plane/cylinder body extent), `Boolean`, `Pattern`
  (linear/circular repeats of a hole or combining extrude, revolve or sweep),
  `Transform` (rigid copy or move), `Chamfer`/`Fillet`, `Shell`, `OffsetFaces`,
  `Mirror`, `Scale`, `Sweep`, `BodyPattern` (below). Every numeric input is an
  `Expr`.
- **Profiles**: `Profile::Polygon` (expression points, polygon holes, swept
  with `extrude_profile`) or `Profile::Sketch(SketchProfile { sketch, selection
  })` with `ProfileSelection::{All, Containing(entity)}`, swept with
  `extrude_region`, one tool per selected profile. A sketch-profile extrude's
  placement is relative to the sketch frame (`Placement::world()` is the sketch
  plane); an `OnFace` base there is refused.
- **Revolve**: `Revolve { placement, profile, axis, extent, mode }` with
  placement and profile as for `Extrude`. `RevolveAxis::Points([[Expr; 2]; 2])`
  (profile-plane coordinates, first to second) or
  `RevolveAxis::SketchLine(LineId)` (read at the solved sketch; needs a sketch
  profile). `RevolveExtent::Full | Angle(Expr)`: radians (`deg` converts),
  right-handed about the axis when positive; `|a|` within
  `REVOLVE_FULL_TURN_TOLERANCE` (1e-8 rad) of a turn is a whole turn; zero is
  `ZeroAngle`, beyond a turn `AngleBeyondFullTurn`. Facade refusals are
  `RevolveRefused { profile, reason: RevolveReason, refusal }`. Revolves seed
  patterns.
- **Blends** (`exec::blend`, `naming::blend`): `Chamfer { target, edges:
  Vec<EdgeRef>, distance }`, `Fillet { target, edges, radius }`. Each `EdgeRef`
  resolves on the regenerated target (`EdgeUnresolved { index, edge, error:
  EdgeRefError }`), then one `blend_edges` call. Facade refusals are
  `BlendRefused { index, edge, reason, at, refusal }`: one `BlendReason` per
  `BlendRefusal` kind and the offending reference when the facade names an
  edge. Trimmed faces keep their names (lineage, else geometric fallback); each
  other face gets `Blend(i)` of the feature for the reference `i` whose two
  faces it borders (nearest edge when several do; `Split(k)` if split), else
  stays unnamed.
- **Shell and press-pull** (`exec::shell`, `naming::shell`): `Shell { target,
  open: Vec<FaceName>, thickness, side: Inward | Outward }` and `OffsetFaces {
  target, faces: Vec<(FaceName, Expr)> }` (signed outward distances). Faces are
  names on the consumed target, each covering its split pieces (`FaceUnresolved
  { index, face, error }`). Refusals: `ShellRefused { reason: ShellReason,
  face, at, refusal }`. A shell's kept faces and rims keep their names; a wall
  is its source face's name plus `Shell(feature)` (inner wall inward, outer
  wall outward).
- **Mirror, scale, body pattern** (`exec::transform`): `Mirror { target, plane:
  Placement, mode }` with `Image` (replaces the target, names kept), `Copy`
  (target only read), `Unite`; image faces of the last two append
  `Mirror(feature)`. A face merged across the plane has both names as sources
  and keeps the smaller, which is the target's (a name sorts before itself plus
  a step). `Scale { target, center, factor }` keeps names. `BodyPattern {
  target, layout, unite }` repeats a whole body where `Pattern` repeats a seed
  feature's tool; copies append `Instance { feature, instance }`. Refusals:
  `TransformRefused { reason, refusal }`. `Copy` and non-unite patterns have no
  output when suppressed.
- **Draft, moved and replaced faces** (`exec::local`): `Draft { target, faces,
  neutral, angle }` (pull = the plane's `z`; positive narrows a boss),
  `MoveFaces { target, faces, motion }`, `ReplaceFace { target, face,
  placement, surface: Plane | Cylinder | Sphere }`. Topology and names are
  kept. Refusals: `LocalOpRefused { reason: LocalOpReason, face, at, refusal
  }`.
- **Sweep** (`exec::sweep`, `naming::sweep`): `Sweep { placement, profile,
  path: Vec<PathSegment>, mode }`, `PathSegment::{Line { length }, Arc {
  radius, angle, toward }}`, one region per sweep (`SweepNeedsOneProfile`).
  Refusals: `PathSweepRefused { reason, pieces, refusal }`. Side faces are the
  segment's role plus `Piece(j)`, the first path piece of a run that merged
  into one face; caps as for `Extrude`.
- **Inquiry** (`inquiry`): `RegenResult::{inertia, bounds, bounds_in, section,
  placement_frame}` on live bodies; frames and planes are `Placement`s
  (`OnFace` included), refusals `QueryError::{BoundsRefused, SectionRefused,
  MeasureRefused, ZeroVolume, Placement}`. `mesh` (closed `BodyMesh`, `to_stl`,
  `to_obj`) and `export_final_step` write final bodies.
- **Sketches** (`sketch`): `SketchDef { placement, sketch, bindings, rule }`
  stores a `ksketch::Sketch` (starting coordinates in meters), its plane (any
  placement, `OnFace` included), and `DimensionBinding { constraint, value:
  Expr }`. Regeneration copies the stored sketch, writes every bound dimension,
  solves from the stored coordinates (never from an earlier regeneration),
  checks the rule, and extracts profiles. Failures are
  `FeatureFailure::Sketch(SketchFailure)`: `Binding` (sketch refusal),
  `NotSolved`, `UnderDetermined` (free profile geometry under the default
  `ConstraintRule::ProfileDetermined`), `Profile` (open chain, branching,
  crossing, degenerate), `NoProfile`. The first two carry a `SketchDiagnosis`
  (`SketchFailure::diagnosis`): minimal conflicting sets, redundant sets,
  unsatisfied constraints, free entities with their dof and directions.
  `add_constraint`/`add_dimension` take extended constraints. Redundant
  consistent constraints and free construction geometry are accepted;
  `AllowUnderConstrained` accepts any solved sketch. Dependents of a failed or
  suppressed sketch are `Skipped`.
- **Combines** (`exec`): `Add`/`Cut` with several profiles apply the tools one
  after another and need one current body between steps (`ProfileBodyCount`);
  `Intersect` needs exactly one profile. Result bodies of one combine are
  ordered by closed-form centroid (lexicographic `x, y, z`), so `BodyRef {
  output: k }` follows geometry, not engine order: a cut that splits a body
  yields every piece as an output, all final unless consumed. Pattern instances
  must each leave one body (`PatternBodyCount`). General-engine refusals become
  `GeneralBooleanRefused { op, instance, reason, at, refusal }` with one
  `GeneralBooleanReason` per refusal kind and the model-space point when the
  engine names one; certified refusals stay `BooleanRefused`; `extrude_region`
  refusals are `SweepRefused { profile, refusal }`.
- **Body lifecycle**: tool bodies are deleted once the combine consuming them
  commits, consumed document bodies after the last feature (later placements
  may read them). The part then holds exactly `live_bodies()`; queries on
  consumed `BodyRef`s report `QueryError::NotLive`.
- **Placement**: world XY/YZ/ZX, explicit origin/normal/x, or on a planar face
  by persistent name (origin = projection of the world origin, x = world X or Y
  projected), then offset and rotation about local z.
- **Execution seam** (`exec`): the only module calling modeling operations; one
  match arm per feature kind plus one per tool kind.
- **Regeneration** (`regen`): status per feature: `Ok`, `Suppressed` (modifying
  features pass their target through), `RolledBack`, `Failed(FeatureFailure)`,
  or `Skipped { input }` (`blocked_by` finds the cause). Failures do not stop
  independent features. Final bodies are outputs not consumed by an `Ok` or
  pass-through feature. The result exposes solved sketches, certified
  properties and volume (Full proof), closed-form `measure` (volume, area,
  centroid via `measure_body`, no proof needed), `final_measurements`,
  `total_volume`, tessellation, X_T export, and name resolution.
- **Incremental** (`incremental`): a `Regenerator` keeps a model across edits
  and builds only features whose evaluated inputs or input bodies changed
  (failures are kept too); `report()` lists built and reused. The model equals
  `Document::regenerate()`, which is the same pass on an empty cache. The
  certified Boolean pipelines depend on the session's past, so under the other
  two strategies any change rebuilds everything.
- **Naming** (`naming`): `FaceName { feature, instance, role, path }` with
  roles `CapStart CapEnd Side(i) HoleSide{hole,edge} CylinderSide ConeSide
  SphereFace TorusFace BlockFace(±x/±y/±z) SketchSide(entity) Blend(i)` and
  steps `Split(k)`, `Copy(f)`, `Mirror(f)`, `Shell(f)`, `Piece(j)`,
  `Instance{f,k}`. Primitive roles come from construction geometry (normals in
  the build frame, profile-edge endpoints among side-face vertices), fail
  closed on unmatched/duplicate roles. Sketch sweeps: caps by plane height,
  line sides by both endpoints among the face's vertices, arc and circle sides
  by carrier center and radius (arcs on one carrier by endpoints), each named
  by the generating sketch line/arc/circle id. Revolved faces
  (`naming::revolve`) get the same roles (`CapStart` = profile-plane cap,
  `CapEnd` = turned cap of a partial turn), matched in the meridian half plane
  by carrier; segments on one carrier are told apart by off-axis endpoints
  among the face's vertices and coaxial ring edges. Pattern instances are named
  by the pattern feature and instance. Several swept profiles share the cap
  roles, told apart by `Split(k)`. Booleans propagate names through journal
  face lineage (`DerivedFrom`, `Split`, `Merge`, `Replaced`); pieces of one
  source face get `Split(k)` in journal order or lexicographic smallest-vertex
  order. Faces without lineage fall back to unique coincident-support matching,
  else stay unnamed. Supports come from `SurfaceView::analytic()` when
  available. Edges/vertices are named by sorted adjacent face names plus an
  ordinal. `resolve` reports `Dangling` or `Ambiguous`; `resolve_pieces`
  returns all split pieces of a name.
- **Edge references** (`naming::edges`): `EdgeRef { faces: [FaceName; 2], nth:
  Option<u32> }` (`between`, `nth`); each face name matches its face and split
  pieces; shared edges are ordered lexicographically by a model-space key
  (vertex midpoint, else ring-circle center). `RegenResult::{resolve_edge_ref,
  edges_between}` fail with `QueryError::Edge(EdgeRefError::{NoSuchFace,
  NoSuchEdge, Ambiguous, Geometry})`; coincident keys are `Ambiguous`.
- **Text format** (`serialize`): `kfeature-document 5` header, `(settings
  (combine-strategy ...) (rollback n))`, `(configurations ...)`, then
  s-expressions; expressions are verbatim strings, sketch numbers use shortest
  round-trip formatting, and sketches are rebuilt with `Sketch::from_snapshot`
  (invalid data is `ParseErrorKind::Sketch`). The grammar per version is in the
  module docs; version 5 adds rollback, configurations, `draft`, `move-faces`
  and `replace-face`. A text is written back in the version it was read in, or
  the first that holds its content (4 for new documents). A construct newer
  than the header is `NewerConstruct { construct, since }`. Older texts load
  unchanged, version 1 with the `Certified` strategy it was written for.
  `write` is canonical; `parse(write(d)) == d`; errors carry line and column.

## Facade lineage observed

| Operation | Lineage emitted |
| --- | --- |
| `create_block`, `create_cylinder`, `extrude_profile`, `extrude_region` | none (creations only) |
| `revolve_region`, `create_sphere`, `create_cone`, `create_torus` | created topology only (no segment-to-face map); names come from geometric classification |
| `copy_body_rigid` | exact `DerivedFrom` for every entity |
| `blend_edges` | face lineage from the source: in the `tests::blends` models every trimmed face was named by lineage, none by geometry |
| `shell_body` | exact: a kept face is `Split` into piece 0 on its surface and piece 1, its wall; the rim is `DerivedFrom` the open face. Naming tells wall from face by support, not by piece order |
| `offset_faces`, `draft_faces`, `move_faces`, `replace_face`, `mirror_body`, `scale_body`, `pattern_body_*` | exact `DerivedFrom` per face |
| `sweep_region` | none; names are geometric (carried segment midpoint and normal on the face's support, then segment ends among its vertices) |
| `boolean_bodies`, `Certified` | `DerivedFrom` face-to-face for every result face; no edge/vertex lineage |
| `boolean_bodies`, `General` | observed: `DerivedFrom` for faces and edges, binary `Split` for faces; `materialize` also declares two-source `Merge`, and a source shared by more than two pieces gets `DerivedFrom` on each |

## Kernel refusals met

| Scenario | Refusal | Pinned in |
| --- | --- | --- |
| Two side cylinders with perpendicular crossing axes, united | `General(NonRepresentableIntersection { at })` | `crossing_cylinders_are_a_typed_general_refusal_and_later_features_regenerate` |
| Face-to-face union under `Certified` | `BoundaryContact` (built by `General` and `CertifiedThenGeneral`) | `refused_feature_fails_dependents_skip_and_suppression_restores` |
| Torus bead (spine `Rc + r`) resting on a shaft, united | `General(AmbiguousGeometry { at })` on the touching circle; flip to `pi Rc^2 L + 2 pi^2 (Rc + r) r^2` | `tests::primitives::tangent_junctions_on_a_shaft` |
| Fillets on two block edges meeting at a corner | `EngineRefused(NonRepresentableIntersection)`; flip `LWH - (L+W)(1-pi/4)r^2 + (5/3-pi/2)r^3` | `tests::blend_failures::fillets_that_meet_at_a_vertex_are_pinned` |
| Fillet of a rounded plate's top loop, one parameter set of three (the others and every chamfer build) | `EngineRefused(AmbiguousGeometry)`; flip `(LW-(4-pi)r^2)T - A(s)(2(L-2r)+2(W-2r)) - 2pi(r-c(s))A(s)` | `tests::blend_failures::smooth_edge_chains_are_blended` |
| Shell inward by `t >= r` of a filleted corner | `ShellRefused(SurfaceCollapses)`; flip has a sharp cavity | `tests::refusals::shell_at_least_as_thick_as_a_fillet_is_pinned` |
| Shell of a body with sphere corners (three fillets) | `ShellRefused(AmbiguousGeometry { at })` | `tests::refusals::shell_with_sphere_corners_is_pinned` |
| Flange on an elbow whose straight leg is shorter than `R + r + flange` | `General(NonRepresentableIntersection)`; builds with a longer leg | `tests::refusals::flange_on_a_short_elbow_leg_is_pinned` |
| Cap of a bored block moved or replaced: the bore's rims start at different angles, so its face window exceeds a turn | `LocalOpRefused(LoweringRejected)`; flip `(LW - pi r^2) H'` | `tests::local::a_cap_moves_unless_a_bore_ends_in_it` |

## Evidence

- `cargo test -p kfeature` (124 lib tests, two doctests). Models are
  regenerated at several parameter sets, mostly in a world and a tilted
  frame, with names compared across the sets and a text round trip.
  - `tests::{plate, features, chain, failures}`: plates, holes, patterns,
    slots, history edits, isolation of failures, `facade_lineage_facts`.
  - `tests::{sketch, sketch_failures, sketch_diagnosis, extended_sketch}`:
    sketch profiles, typed failures, hand-derived conflict and freedom sets,
    all seven extended constraint kinds driving one extrusion.
  - `tests::{revolve, turned, primitives}`: Pappus and sphere-cap forms.
  - `tests::{edges, blends, blend_failures}`: edge references; section area
    times length, rims by Pappus, the mitred cube `s^3 - 6sd^2 + 6d^3`.
  - `tests::shells`: `LWH - (L-2t)(W-2t)(H-t)`, outward and closed shells,
    offset of a drilled block, `facade_lineage_of_new_operations`.
  - `tests::mirrors`: `2V` across a face, reflected centroids, `V k^3`, body
    patterns end to end and as a plus `(4Rw - w^2)T`.
  - `tests::sweeps`: elbows, channels, U-bends, jogs, rings by Pappus;
    handles added and patterned, a groove cut.
  - `tests::local`: drafted walls `abc - (a+b)tc^2 + 4/3 t^2c^3`, conical
    bores, moved and re-surfaced faces, a dome; closed meshes.
  - `tests::{history, incremental}`: edits, rollback, configurations; 75
    random edits, each compared with a fresh model bit for bit.
  - `tests::stack_budget`: longest and deepest legal inputs, 224 KiB stack.
  - `tests::inquiry`: block-minus-cylinder inertia, rotated box extents,
    sections across, along and oblique to a bore.
  - `tests::refusals` and the pins above: flip values in closed form.
  - `expr`, `params`, `geom`, `serialize` unit tests; every construct
    round trips, older texts are written back unchanged.
- `examples/parametric-part`: six parts with closed-form volumes at three
  parameter sets each, through text, STEP and a kept model; `export` writes
  STEP, STL and OBJ; `time` compares incremental with full regeneration
  (release, last feature: elbow 25 of 74 ms, mirrored 10 of 38 ms).
- Closed forms are hand-derived: Pappus with the first moment as a boundary
  integral, sphere caps, lenses `2/3 pi (Rs^3 - (Rs^2 - Rc^2)^(3/2))`.
- `ksketch::tests::diagnose::per_circle_radius_freedom` covers the additive
  `Diagnostics::circles` used by the `ProfileDetermined` rule.

## Open items

- Tangent arc/arc joins of a profile are not covered by a test (line/arc joins,
  tangent up to rounding, are).
- General-engine lowering refusals (`LoweringRejected`), ellipse intersections,
  tangent contact, and non-manifold results are surfaced, not worked around.
- `volume()`/`properties()` run a Full check on demand; on general-engine
  results it is often indeterminate and slow (about 1 s debug for the chain
  result). Prefer `measure()`.
- Split discriminators follow geometry order and can renumber when a parameter
  change alters the split pattern; multi-body output order follows centroids
  and can swap when pieces trade places.
- Sketch side and revolved faces are classified geometrically because
  `extrude_region`/`revolve_region` journal no segment-to-face map; a facade
  map (loop, segment) -> created faces per body would make it exact.
- `RevolveReason::{AssemblyRejected, CandidateTopologyInvalid}` are mapped but
  no test input reaches them.
- Sphere corner patches where three fillets meet stay unnamed.
- Deleting superseded bodies costs a kept model 5-35 % when an edit reaches
  every feature.
- Sweep names would be exact with a (segment, piece) -> face map from
  `sweep_region`; two coplanar legs of a circle profile fall back to
  `Split(k)`.
- Blends inherit the facade's limits (see `local-features.md`): convex rim
  fillets are `ToolRejected` from `r = R/2`. Lowering, validation and
  `Smooth`/`Sharp` faults are mapped but not reached by a model.
