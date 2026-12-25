# Local features (rung 6)

Operations that change a solid near chosen edges or faces. They are written
once against the neutral form (`kmodel::brep`) and reach the store through
the facade's lowering path, like the general Boolean.

## Edge blends: chamfer and fillet

### Contract

- `kmodel::blend::blend_edges_traced(brep, edges, EdgeBlend) -> Blended {
  brep, origins }`; `blend_edges` drops the origins. Shapes: chamfer (equal,
  two distances, distance and angle) and constant-radius fillet. Each edge
  gets a tool solid that the general Boolean engine subtracts (convex) or
  unites (concave).
- An edge is blendable when its motion (a translation, or a turn about its
  axis) carries both faces into themselves: planes and cylinders parallel
  to a line; planes across, coaxial cylinders, cones, tori and centred
  spheres about a circle. The tool is one plane section swept by that
  motion.
- Ends: flat, joined to a smooth neighbour, or cut by the third face's
  surface on a piece of its own (the surface may cross the tool again
  elsewhere). A blend wider than the face its edge ends on runs on to the
  next faces along the boundary (`blend/walls.rs`); no tool end may leave
  a new edge with a blended face (sliver gate). A chain of smoothly joined
  edges is glued along shared sections into one tool (cell by cell, or
  piece by piece in two orders, where the engine refuses it).
- Vertices: two blends mitre, also beyond a reflex corner; three like
  fillets get the ball (`blend/corner.rs`); with mixed convexity the odd
  edge goes first and the others turn around its face.
- Certified, for cut and filled edges alike: a tool moves its own volume
  (`1e-9`); tools of separate edges overlap only where the tool between
  them covers the overlap; each blend meets both
  its faces along its contact curves; the region between the edge and each
  contact curve belongs to the face the contact is with (no strip of a
  tool survives in the result). Otherwise `Interference`.
- Facade: `PartEdit::blend_edges(BlendEdgesRequest)` creates a new body
  (source stays live); `BlendCreated::faces()` names each face's sources;
  unequal chamfers need a reference face; typed `BlendRefusal`.

### Evidence

- `blend/tests.rs`, `tests_carriers.rs`
  (`circular_edges_beside_every_carrier`, `straight_edges_beside_cylinders`,
  `a_shaft_end_becomes_a_hemisphere`), `tests_corners.rs` (reflex, mixed,
  skew, 32 placements, swallowed faces, origins): closed forms to `1e-10`
  in world and tilted frames.
- `blend::tests_occt::occt_blend_differential_ratchet`: 671 cases against
  OpenCascade (`crates/kmodel/tests/fixtures/blend`, grammar in its README;
  regenerate with `scripts/oracle/occt/blend_{cases,reference}.py`): 569
  agree (volume and area `1e-7`, centroid, `check_brep`), 54 refused, 0
  wrong, 48 excluded; `recipes_the_campaign_once_lost` (eight chain recipes
  in two frames). Every solid it produces is embedded, meshes to its
  volume and round-trips through STEP (`meshes_of_blended_solids_*`, kstep
  `blended_solids_round_trip_*`, `embed::tests::valid`).
- `blend::tests_campaign` (pocket rims, shoulders, holes under a fill,
  interrupted rims), `blend::tests_limits` (sizes around every limit build
  to the closed form or refuse by type); `crates/kernel/src/blend.rs`;
  `kfeature::tests::blend_failures`.

### Open items

- Spindle tori (rim fillets wider than the rim); edges whose blend needs a
  hyperbola, spiric or quartic (not built by the blend yet); unequal radii at a
  vertex; two blends of opposite convexity beside a sharp edge; variable
  radius and setbacks.
- Engine: rims ending on slot walls and eccentric tubes need non-conic
  edges; glued chain tools refused although representable (worked around);
  a tangent double root inside the guard band (one pinned case).
- A plane touching a torus in a point (fillet across fillet) and plane
  sections of a torus parallel to its axis are engine refusals; a next
  wall running along the edge, a blend deeper than a slot across it and a
  fill over a hole are refused.

## Body transforms and patterns

- Contract: `kmodel::transform::{Transform, transform}` maps any
  `check_brep`-valid form through a similarity (rigid motion, reflection,
  uniform scale and their compositions), re-framing every carrier
  right-handed; reflections reverse edges and loop order and keep face
  senses and lineage; typed `TransformError`. Facade
  `PartEdit::{mirror_body, scale_body, transform_body}` go through the
  neutral form and return the Full report; `pattern_body_linear` (one or two
  directions) and `pattern_body_circular` use the certified rigid copy in
  one transaction and return bodies in instance order; typed
  `TransformRefusal`/`PatternFault`. Sources stay live.
- Evidence: kmodel `transform::tests::*` and `transform::tests_mirror::*`
  (seven shapes, world and tilted: scaled measures, independently computed
  images, mirror-and-unite against closed forms, mirror twice); kernel
  `transform::tests::*` (measures of images, pattern placements, a circular
  pattern of sectors united into a ring, mirrored curved bodies through
  STEP).
- Open: pattern instances are Fast-checked only; bodies outside the neutral
  form refuse `OutsideDomain`; non-uniform scale is not a similarity and is
  not offered; the engine refuses partial-turn revolves whose end faces
  carry arcs, so their mirrors are checked by measures only.

## Face offsets and shell

- Contract: `kmodel::offset::{offset_faces, shell, shell_outward}` move
  chosen faces along their normals: a plane shifts, a cylinder, sphere or
  torus tube changes radius, a cone keeps its angle. They run on the
  carrier-substitution core below, which takes out faces and edges
  certified to have vanished on the new carriers and joins their
  neighbours; sizes within the guard band of vanishing are refused, exact
  equality is not. Across a tangent junction the edge is the contact
  curve; a constant-radius fillet nobody listed rolls along the faces it
  blends. Open faces of a shell stay in place. `shell` is the Boolean
  difference of the solid and its inner offset; where the engine refuses,
  the wall is sewn along planar open faces once outer and inner faces are
  certified clear of each other; walls that cannot be moved together,
  for whatever reason, are built from parts that can and combined by the
  Boolean engine (`offset/parts.rs`), within a work bound that ends in
  `SearchExhausted`. Typed `OffsetError`. Facade: `PartEdit::{offset_faces,
  shell_body}` (`ShellSide::{Inward, Outward}`), new body, source live.
- Evidence: `offset::tests::*`, `offset::tests_shell::*`,
  `offset::tests_vanish::*` (blends, holes, slots, bosses, bent rods:
  closed forms in two frames, worst relative error `2.3e-15`, meshes),
  `offset::tests_chain::*`, `resurface::{roots,pipes}::tests::*`; kernel
  `shell::tests::*` (Fast check, STEP round trip); two slotted shells that
  took 264 s and 235 s take 0.24 s and 0.04 s (chain fixtures).
- Open: shells of bodies with intersection-curve edges (the engine
  refuses such operands); vertex splits (every edge of a face reversed,
  sides not concurrent), bosses pushed below their base, a cone past its
  apex (`ApexInFace`), loopless spheres and tori, a listed fillet offset
  alone, flips on curved edges, sewing along curved or adjacent open
  faces, a single wall that crosses a feature which cannot be removed
  first, torus grooves whose tube outgrows the ring, and open faces
  tangent to a wall are refused.

## Carrier substitution: draft, move, replace

- Contract: `kmodel::resurface::resurface(&Brep, &[(FaceIx, BrepSurface)])`
  replaces the carriers of chosen faces, keeps topology and sense, and
  re-solves every affected edge and vertex from the new carriers alone
  (transversal meetings and tangential contacts); a moved vertex is the
  nearest crossing that passes the face as the old one did, certified
  nearer than the next; what is certified to have vanished is taken out
  (arcs are followed by the normals of their curved face; a face with two
  sides left is empty only if neither lies inside the other; faces that
  fold the other way along an edge are refused as `TangencyGained`).
  Where two new carriers meet in no line, circle or ellipse the edge takes
  the `ssi` component nearest the old edge, every other component
  certified farther away; existing intersection-curve edges are re-solved
  and become conics where the new meeting is one. Closed edges may merge,
  split or vanish (a cross hole breaks out into a groove and closes
  again). On curved faces a ruling or circle through the face must enter
  and leave it in turn (`resurface::sides`). `draft_faces` tilts walls
  about their line on a neutral plane (planes stay planes, cylinders along
  the pull become cones, corner fillets stay tangent); `move_faces` applies
  one rigid motion to holes, bosses and pockets; `replace_face` takes any
  surface of the five classes (a tilted plane, a dome, another cylinder).
  Guarded three-way decisions; typed `ResurfaceError` for tangency gained
  or lost, a cone face reaching its apex, inverted faces, collapse, and
  planar loops that cross. Facade: `PartEdit::{draft_faces, move_faces,
  replace_face}`, new body, source live, typed `LocalOpRefusal`.
- Deleting faces: `resurface::delete_faces` and `PartEdit::delete_faces`
  remove faces and extend their neighbours until the gap closes; carriers
  never change. The ways the neighbours can meet are searched nearest
  first, solved and certified like any substitution; no closing, or
  several, is refused (`GapNotClosed`, `GapAmbiguous`), and a search that
  reaches its work limit says so (`SearchExhausted`). Holes, pockets and
  bosses moved or grown past their faces are cut anew from the healed
  solid (`resurface/recut.rs`).
- Evidence: `resurface::tests*::*` (prismatoids, frusta, rounded prisms
  with quarter-cone corners, wedges, domes against closed forms in world
  and tilted frames, Boolean identities, a 26-pair carrier table, STEP
  round trips); `resurface::tests_general` (13 intersection-edge fixtures
  in 3 placements against rebuilt solids, `1e-10`), `offset::tests_campaign`,
  `resurface::tests_heal::*` (21 features, blends on eight solids, 19
  solids against OpenCascade's defeaturing, `defeature_reference.py`);
  `resurface::tests_small` (features smaller and larger than the change,
  closed forms), `offset_recipes.py` (1,800 edits, 1,221 equal to twins
  built from scratch, none different); kernel
  `localop::{tests, section_tests}::*`.
- Open: a torus against a cylinder, cone or torus in general position;
  edges that must split (`BoundaryCrosses`); fillets with a non-circular
  spine (a draft beside end fillets); bosses pushed over a fillet; conic
  crossings on curved faces; no draft of faces on spheres or tori; no
  parting-line draft; a wall drafted past a step at one end only
  (`EdgeReverses`); deletion tries at most 24 closings per region.

## Sweep along a line and arc path

- Contract: `kmodel::build::sweep_profile(frame, profile, &[PathPiece])`
  and `PartEdit::sweep_region` sweep a line, arc and circle profile along a
  tangent-continuous path given intrinsically (`Line { length }`,
  `Arc { radius, angle, toward }`). Each piece is an extrusion or partial
  revolve in the moving frame; pieces are stitched at their junction caps
  without Booleans, faces on one carrier are joined across junctions, and a
  path returning to its start frame closes without caps. Typed
  `BuildError`/`SweepRefusal`: empty, degenerate or full-turn pieces, a
  profile reaching an arc's axis, closure mismatch, self-intersection.
- Evidence: `build::tests_sweep::*` (per-piece Pappus integrals: S-bends,
  elbow pipes, spatial paths, racetracks and frames, volume, area and
  centroid to `1e-10`, exact face counts, lowering); kernel
  `sweep::tests::*` (Fast valid, STEP round trip, refusals).
- Open: no twist, scale or free-form path; the embedding gate costs more
  than the sweep itself on bends beyond half a turn.

## Profiles, extrusions and lineage

- Contract: profile loops are separated by certified gaps between their
  actual curves and nested by certified winding; within `1e-7` they are
  refused. Every generated face and edge names its source (cap, or loop,
  segment and path piece in the caller's indices): `BodyCreated::lineage()`
  after `extrude_region`, `revolve_region`, `sweep_region`. Extents:
  forward, symmetric, two-sided; drafts give planes and cones. Offsets:
  mitred (segments kept) or trimmed (arcs at opening corners, closing
  corners cut); strokes and thin walls are built on the trimmed offset. A
  closed sweep of a profile with holes has one cavity per hole.
- Evidence: `build/tests_{profile,lineage,draft,offset,sweep}.rs`;
  `kernel/src/solid/tests_{generators,large}.rs` (a plate with 200 holes
  through every general read operation at default budgets).
- Open: drafts with an arc meeting its neighbour at an angle are refused;
  wall edges carry no sources; the store tessellator and the Full check
  are far from linear in the holes of one face.

## Embedding check and gate

- Contract: `kmodel::embed::check_embedding(&Brep, Tolerances)`: `Ok`
  certifies that faces meet only in shared edges and vertices, loops bound
  one region, cavities nest and solids share no volume (touching is
  allowed); otherwise a violation with entities and a witness, or an
  explicit indeterminate with its kind (guard band `1e-8`/`1e-7`,
  unsupported pair, two touching solids of which one has a spline
  carrier). Spline faces are trees of enclosed cells bounded by certified
  traces of their edges; pairs and single faces are decided by
  subdivision, with certified zones about shared edges, vertices and
  poles. Every edge is certified against
  nearby foreign faces first; then one located point decides each arc of
  a carrier intersection; pairs without a known carrier intersection are
  decided by subdivision. Edges on intersection curves enter through
  certified Taylor models of their arcs; their faces are located by
  plane-section walks. Nothing is accepted by sampling. Facade:
  `Part::check_body_embedding`.
- Gate: offset, shell (the offset solid, before the Boolean), move, draft,
  replace, sweep and blend return only solids certified as embedded;
  otherwise `NotEmbedded` (with witness) or `EmbeddingUndecided`, typed
  through the facade and the feature layer. A Boolean result is refused
  (`NonManifoldResult`) only when the check proves that it meets itself;
  one the check cannot decide is built.
- Evidence: `embed::tests::valid::*` (both Boolean corpora, the blend
  corpus, generators, sweeps, offsets, as built and tilted: none refused),
  `producers::*`, `corrupt::*`, `random::*` (750 cavity pairs against
  closed-form containment, all decided); kernel `embedding::tests::*`
  (`faces_moved_through_a_hole_floor_are_refused`,
  `a_cross_drilled_shaft_is_embedded_until_its_top_reaches_the_hole`);
  `sections::*` (13 fixtures in 3 placements; five families against
  closed-form clearance), `angled::*`, `campaign::*` (walls of 5e-6 and
  2e-7, rings with a moved end), `splines::*` (eight fixtures in three
  placements; five families with known clearance of both signs down to
  `1e-6`), `tangent::*`. Form check of a shaft with 200 cross holes:
  4.3 s before, 30 ms now.
- Open (undecided): two solids that touch, one with a spline carrier;
  with a spline face or edge involved, faces folding back at angle zero
  along a shared edge or leaving a shared vertex in one direction; a
  spline face without a normal away from a pole. The spline generators
  do not call the gate yet (about 0.3-3 s per solid).
