# Feature history (`crates/kfeature`)

Critical-path rungs 3-4, reaching modeling only through the `kernel` facade.

Status: sketch-driven modeler with extrude (two-sided, drafted, offset,
thin-walled), revolve and path sweep, curved primitives, blends, shell,
press-pull, draft, moved and replaced faces, mirror, scale, patterns, shaped
holes, splits and ribs; history edits, rollback, configurations, incremental
regeneration, inquiry in persistent names; STEP, X_T, STL and OBJ output.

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
- **Feature kinds**: `Block`, `Cylinder`, `Sphere`, `Cone` (frustum), `Torus`,
  `Sketch`, `Extrude` (profile, signed distance, `NewBody | Add | Cut |
  Intersect`, options below), `Revolve`, `Hole` (plain, along placement `-z`;
  the tool starts a quarter diameter above the plane), `Drill`, `Split`,
  `Boolean`, `Pattern` (repeats of a hole, drill or combining sweep),
  `Transform` (rigid copy or move), `Chamfer`/`Fillet`, `Shell`, `OffsetFaces`,
  `Mirror`, `Scale`, `Sweep`, `BodyPattern`. Every numeric input is an `Expr`.
- **Shaped holes** (`exec::drill`): `Drill(DrillDef { target, placement,
  positions, diameter, depth, entry, tip })`. `HolePositions::{At,
  SketchPoints}` (faces carry the index or the raw point id as `instance`),
  `HoleEntry::{Plain, Counterbore, Countersink}`; roles `EntryWall`,
  `EntryFloor`, `DrillTip`. A `Pattern` adds `Instance { drill, hole }`.
- **Split** (`exec::split`): `Split { target, plane, keep: Both | Above | Below
  }`; bodies below come first; cut faces are `CapEnd` below and `CapStart`
  above. A plane with nothing on one side is `PlaneMissesBody`.
- **Pattern layouts** (`exec::layout`): `Linear`, `Circular`, `Grid` (instance
  `i + 1000 j`), `SketchPoints { sketch, points, count }` (instance: raw point
  id + 1; `count` uses the first so many, so a parameter drives how many of the
  points of `space_on_circle` are used), and `Skipping` around any of them.
- **Profiles**: `Profile::Polygon` (expression points, polygon holes),
  `Profile::Sketch` with `ProfileSelection::{All, Containing(entity)}`, one tool
  per profile, or `Profile::Path { sketch, path, thickness }`: a round-ended
  band along sketch lines and arcs (`exec::path`; roles `PathSide`, `PathEnd`,
  `PathCorner`). With a sketch the placement is relative to the sketch frame;
  an `OnFace` base there is refused.
- **Extrude options** (`ExtrudeOptions`, default none; `exec::region`):
  `extent: OneSided | Symmetric | TwoSided { backward }` (the last two need
  distances that are not negative), `ThroughAll { both }` (past the target by
  the distance), `UpToFace(face)` (planar, also slanted; the distance goes past
  it; `EndFaceMeetsProfile`, `EndFaceAlongExtrusion`), `draft { angle, folded }` (positive narrows
  away from the plane; `folded` drafts both sides from it), mitred `offset`,
  `wall { outward, inward }` along every outline, where a hole's outward side
  is its material side. Offset comes first, then wall, then draft. Walls that meet are `WallsMeet`; other refusals are `SweepRefused`.
- **Revolve**: `Revolve { placement, profile, axis, extent, mode }`.
  `RevolveAxis::Points` (profile-plane coordinates, first to second) or
  `SketchLine(LineId)`. `RevolveExtent::Full | Angle(Expr)`, right-handed about
  the axis when positive; within `REVOLVE_FULL_TURN_TOLERANCE` (1e-8 rad) of a
  turn is a whole turn; zero is `ZeroAngle`, beyond a turn
  `AngleBeyondFullTurn`. Refusals: `RevolveRefused { profile, reason, refusal }`.
- **Blends** (`exec::blend`, `naming::blend`): `Chamfer { target, edges:
  Vec<EdgeRef>, distance, shape }`, `Fillet`.
  `ChamferShape::{Equal, Distances { other, reference }, Angle { angle,
  reference }}`: `distance` is measured on the `reference` face
  (`ReferenceFaceUnresolved`), which every edge must bound. Each `EdgeRef`
  resolves on the regenerated target (`EdgeUnresolved { index, edge, error }`),
  then one `blend_edges` call; refusals are `BlendRefused { index, edge, reason,
  at, refusal }` with one `BlendReason` per `BlendRefusal` kind. Trimmed faces
  keep their names; a blend face is `Blend(i)` for the first reference the
  facade made it from, the patch where blends meet `Blend(i)/Corner`.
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
- **Sweep** (`exec::sweep`): `Sweep { placement, profile,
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
- **Probe** (`probe`): `RegenResult::probe(body)` is a self-contained
  `BodyProbe`: `ray_cast`, `pick`, `closest_point`, `signed_distance`,
  `classify`, `clearance(&other)`, `face`, `face_at`, `edge`,
  `edge_at_fraction`, `vertex`, answered with `EntityName`s and asked by name.
  `edge_ref(body, &EdgeName)` turns a picked edge into a feature's reference.
  `check_embedding(s)` name the entities of a violation. Facade refusals are
  `QueryError::InquiryRefused`.
- **Sketches** (`sketch`): `SketchDef { placement, sketch, bindings, rule,
  measures, purpose }` stores a `ksketch::Sketch` (starting coordinates in
  meters), its plane, and dimensions bound to expressions; `bind_chain` and
  `bind_chamfer` bind all dimensions of a derived operation. Regeneration
  solves from the stored coordinates (never from an earlier regeneration),
  checks the rule, and extracts profiles. `SketchFailure`: `Binding`,
  `NotSolved`, `Measure`, `UnderDetermined` (free profile geometry under
  `ConstraintRule::ProfileDetermined`), `Profile`, `NoProfile`. The first two
  carry a `SketchDiagnosis`: conflicting and redundant sets, unsatisfied
  constraints, free entities, and `flips` (what would change sides).
  `SketchPurpose::Layout` needs no closed profile: its points and paths serve
  holes, patterns and ribs (`SketchPointFree` if they can move).
- **Measures** (`SketchMeasure`): a named driven dimension, read like a
  parameter by later features, which are rebuilt only when its value changes.
- **Many tools** (`exec::many`): under `General`, tools proved clear of each
  other go into one `boolean_tools` call (hole and profile patterns, several
  profiles, uniting body patterns). The result is kept only when it shows that
  the sequence gives the same: one body, no split or merged face, no two edges
  whose order would be the engine's. Otherwise, and on any refusal, the tools
  are applied one by one. `RegenResult::difference` against
  `Document::regenerate_one_by_one` states and tests the equality.
- **Combines** (`exec`): `Add`/`Cut` with several profiles need one current
  body between the tools (`ProfileBodyCount`);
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
  by persistent name, then offset (along the base's axes) and rotation about z.
- **Execution seam** (`exec`): the only module calling modeling operations.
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
  two strategies any change rebuilds everything. Results outdated by a rebuild
  are deleted before it, since facade calls slow down with the part's size.
- **Naming** (`naming`): `FaceName { feature, instance, role, path }` with
  roles `CapStart CapEnd Side(i) HoleSide{hole,edge} CylinderSide ConeSide
  SphereFace TorusFace BlockFace(±x/±y/±z) SketchSide(entity) Blend(i)`, those
  of holes and paths above, and steps `Split(k)`, `Copy(f)`, `Mirror(f)`, `Shell(f)`, `Piece(j)`,
  `Instance{f,k}`, `Wall{inner}`, `Corner`. Primitive and plain polygon roles come from construction geometry (normals in
  the build frame, profile-edge endpoints among side-face vertices), fail
  closed on unmatched/duplicate roles. Faces of extruded, revolved and swept
  regions (`naming::generated`) are named by the facade's lineage: the segment
  gives the role (sketch line/arc/circle id, polygon edge), the cap `CapStart`
  or `CapEnd`, the path piece `Piece(j)`; the half of a folded draft behind the
  plane is `Piece(1)`, a wall's side `Wall`, a rounded joint `Corner`.
  Pattern instances are named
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
- **Text format** (`serialize`): `kfeature-document 7`, `(settings ...)`,
  `(configurations ...)`, then s-expressions; expressions are verbatim strings,
  sketches are rebuilt with `Sketch::from_snapshot` (invalid data is
  `ParseErrorKind::Sketch`). The grammar per version is in the module docs;
  version 7 adds free-form sketch geometry, driven dimensions, measures and
  everything on holes, splits, layouts, paths and ends above. A text is written
  back in the version it was read in, or the first that holds its content (4
  for new documents); a construct newer than the header is `NewerConstruct`.
  `write` is canonical; `parse(write(d)) == d`; errors carry line and column.

## Facade lineage observed

| Operation | Lineage emitted |
| --- | --- |
| `create_*`, `extrude_profile` | none (creations only); names are geometric |
| `extrude_region`, `revolve_region`, `sweep_region` | `BodyCreated::lineage()`: segment, cap and path piece of every face |
| `copy_body_rigid` | exact `DerivedFrom` for every entity |
| `blend_edges` | face lineage from the source; `BlendCreated::faces()` gives the edges and vertices of every blend face |
| `shell_body` | exact: a kept face is `Split` into piece 0 on its surface and piece 1, its wall; the rim is `DerivedFrom` the open face. Naming tells wall from face by support, not by piece order |
| `offset_faces`, `draft_faces`, `move_faces`, `replace_face`, `mirror_body`, `scale_body`, `pattern_body_*` | exact `DerivedFrom` per face |
| `boolean_bodies`, `Certified` | `DerivedFrom` face-to-face for every result face; no edge/vertex lineage |
| `boolean_bodies`, `General` | observed: `DerivedFrom` for faces and edges, binary `Split` for faces; `materialize` also declares two-source `Merge`, and a source shared by more than two pieces gets `DerivedFrom` on each |

## Kernel refusals met

| Scenario | Refusal | Pinned in |
| --- | --- | --- |
| Hole across a shaft (square, leaning, beside the axis, notching), pipe tee, hole beside the middle of a ball | `General(NonRepresentableIntersection)`; flip: volumes by quadrature | `tests::cross_holes` and `crossing_cylinders_..._regenerate`, `Today::Refused` to `Builds` |
| Face-to-face union under `Certified` | `BoundaryContact` (built by `General` and `CertifiedThenGeneral`) | `refused_feature_fails_dependents_skip_and_suppression_restores` |
| Torus bead (spine `Rc + r`) resting on a shaft, united | `General(AmbiguousGeometry { at })` on the touching circle; flip to `pi Rc^2 L + 2 pi^2 (Rc + r) r^2` | `tests::primitives::tangent_junctions_on_a_shaft` |
| Drill tip: a cone face cannot reach its apex | `RevolveRefused(ConeApex)`; flip: closed form | `tests::holes::a_drill_tip_waits_for_cones_with_an_apex` |
| Split beside the axis of a countersink (hyperbola) | `General(NonRepresentableIntersection)`; flip: halves add up | `tests::splits::a_cut_along_a_cone_waits_for_hyperbolas` |
| Rib whose round end starts within about 2e-5 m of the plane of a far side | `General(AmbiguousGeometry)` | `tests::kernel_gaps` |
| Cut into, or blend on, a body with an ellipse or spline face | `General(OperandInvalid)`, `BlendRefused`; flip: closed forms | `tests::free_form` |

## Evidence

- `cargo test -p kfeature` (187 lib tests, two doctests). Models are
  regenerated at several parameter sets, mostly in a world and a tilted
  frame, with names compared across the sets and a text round trip.
  - `tests::robustness`: random values over grids, splits, slanted ends, bands
    and rings: sound and as the closed form says, or a typed refusal
    (`KFEATURE_SWEEP=400` for a long run).
  - `tests::{holes, splits, layouts, ends, paths, derived_sketch}`: closed forms.
  - `tests::{plate, features, chain, failures}`: holes, patterns, slots,
    isolation of failures, `facade_lineage_facts`.
  - `tests::{sketch, sketch_failures, sketch_diagnosis, extended_sketch}`:
    profiles, typed failures, hand-derived conflict and freedom sets.
  - `tests::{revolve, turned, primitives}`: Pappus and sphere-cap forms.
  - `tests::{edges, blends, blend_failures, extrude_options, chamfers}`: section
    area times length, rims by Pappus, the mitred cube, frusta, walls.
  - `tests::many`: patterns against their sequences, 14 of them random.
  - `tests::{probe, cross_holes}`: a drilled plate asked by name through
    edits; crossings by quadrature.
  - `tests::{shells, mirrors, sweeps, local}`: hollow blocks, reflected
    centroids, elbows and rings by Pappus, drafted walls, re-surfaced faces.
  - `tests::{history, incremental}`: edits, rollback, configurations; 75
    random edits, each compared with a fresh model bit for bit.
  - `tests::stack_budget`: longest and deepest legal inputs in 224 KiB.
  - `tests::inquiry`: inertia, rotated box extents, sections of a bored block.
  - `serialize`: every construct round trips, older texts are written back
    unchanged; `expr`, `params`, `geom` unit tests.
- `examples/parametric-part`: eight parts with closed-form volumes at three
  parameter sets each, through text, STEP, a kept model and the sequence of
  tools, and at random values near the defaults; `export` writes STEP, STL and OBJ; `time` compares incremental with full regeneration
  (release, last feature: elbow 25 of 74 ms, mirrored 10 of 38 ms).

## Open items

- `volume()`/`properties()` run a Full check, often indeterminate and slow on
  general-engine results; prefer `measure()`.
- Split discriminators follow geometry order and can renumber when a parameter
  change alters the split pattern; multi-body output order follows centroids
  and can swap when pieces trade places.
- Bodies with an ellipse or spline face take no hole, cut, blend, shell or
  STEP export yet (typed refusals, `tests::free_form`); the facade has
  `delete_faces` but no feature offers it.
- Tools that split or merge a face, or that are not proved clear (geometry
  other than planes, cylinders, cones, spheres and tori), go one by one.
- `PlanarRegion::{offset, stroke}` do not say which segment theirs come from:
  bands are named by geometry, rounded offsets are not offered.
- Blends inherit the facade's limits (see `local-features.md`): convex rim
  fillets are `ToolRejected` from `r = R/2`.
