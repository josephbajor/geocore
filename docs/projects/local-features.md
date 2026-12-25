# Local features (rung 6)

Operations that change a solid near chosen edges or faces. They are written
once against the neutral form (`kmodel::brep`) and reach the store through
the facade's lowering path, like the general Boolean.

## Edge blends: chamfer and fillet

### Contract

- `kmodel::blend::blend_edges(brep, edges, EdgeBlend::{Chamfer{distance},
  Fillet{radius}}) -> Result<Brep, BlendError>`. For each edge a tool solid
  is generated that fills the region between the edge and the blend face;
  the general Boolean engine subtracts it (convex edge) or unites it
  (concave edge). All tools come from the input; they are applied in order.
- Cross-section: chamfer, the triangle `E, E + d·b₁, E + d·b₂`; fillet, the
  region between `E` and the circle of radius `r` tangent to both faces at
  `E + (r / tan(θ/2))·bᵢ`, where `bᵢ` leave the edge inside each face.
- Supported edges: a straight edge between two planar faces (tool extruded;
  it stops flat where the edge continues smoothly or meets a perpendicular
  plane, and on the plane of an oblique third face); a circle or circular
  arc between faces of revolution about its axis — plane normal to the
  axis, coaxial cylinder or cone (tool revolved through the edge's angle).
- Interference is decided exactly in volume: applied to the input alone, a
  tool must change the volume by its own, to `1e-9` of the solid. A blend
  wider than a neighbouring face, or running into a hole, is refused.
- Chamfers of edges meeting at a vertex are made independently and mitre.
- Three fillets meeting at a corner of three planes, all convex or all
  concave: the rolling ball's centre `c` is `r` from each face; each edge
  tool starts at the foot of `c` on its edge, and a seven-face corner tool
  (`blend/corner.rs`: the cell between the faces and the three
  cross-sections, less the ball) supplies the spherical patch. Other
  three-fillet vertices are refused (`BlendDomain::Corner`).
- Facade: `PartEdit::blend_edges(BlendEdgesRequest::new(body, edges,
  EdgeBlendShape))` creates a new body (source stays live) and returns its
  Full reports; store edges map to neutral edges through `sources`.
  Refusals are `BlendRefusal` values; the part is unchanged.

### Evidence

- `crates/kmodel/src/blend/tests.rs`, world and tilted frames, volume and
  area to `1e-10` against section closed forms (triangle; kite less sector)
  swept straight or by Pappus: one block edge; four upright edges (rounded
  prism); all twelve cube edges (`s³ − 6sd² + 6d³`); rims of a cylinder, a
  frustum (both), a drilled hole, and the foot of a boss (concave);
  the inner corner of an L prism; an edge with oblique end faces; an arc
  over a half cylinder; four top edges of a block; edges of an earlier
  chamfer (135°); both rims at once; refusals; determinism.
- `crates/kernel/src/blend.rs`: block edge chamfer/fillet with Fast check
  and tessellated volume; drilled plate with chamfered rims, then filleted
  corners, then STEP export and import with equal measures; refusals leave
  the part unchanged.
- `blend::tests_occt::occt_blend_differential_ratchet`: 366 cases referenced
  to OpenCascade (`crates/kmodel/tests/fixtures/blend`, grammar in its
  README): block, prism (oblique, concave), rim, arc, chain and staged
  blends. 308 agree (volume and area `1e-7`, centroid, `check_brep`), 46
  refusals pinned by class, 0 wrong, 12 excluded (no comparable reference).
  Three or more chamfers at a vertex are compared with the plane-extended
  mitre (OpenCascade adds a corner face, `d³/12` per block corner).
  Regenerate with `scripts/oracle/occt/blend_cases.py` and
  `blend_reference.py`.

### Open items

- Three fillets at a corner are joined by the spherical patch and a whole
  block rounds to a box grown by a ball
  (`three_fillets_meet_in_a_spherical_corner`, closed forms, 26 faces). One
  corner alone is refused in the tilted frame (`AmbiguousGeometry`: a
  tangency of an edge tool inside the engine's guard band; pinned there).
- Two fillets meeting at a vertex cross as equal cylinders; the engine
  refuses (`fillets_that_meet_and_chains_of_smooth_edges`). Their meeting
  curve is an ellipse (common inscribed sphere) and could be represented.
- Chains of smoothly joined edges are blended by one tool per edge (same
  test: the top loop of a rounded prism, chamfer and fillet, closed forms);
  there is no single swept chain tool, so a chain whose neighbouring tools
  would overlap is refused as interference.
- Rim fillets whose radius exceeds the rim's (the tool would be a spindle
  torus) are refused where OpenCascade completes them, as are a few rounded
  loops in the tilted frame (pinned in the ratchet: 308 agree, 46 refused).
- Neighbours on spheres or tori, straight edges beside cylinders, curved
  third faces at an edge's end, variable radius, setbacks: not supported.
- The interference test does not detect a blend that stays inside the
  solid but swallows a whole neighbouring face of equal extent.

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
  chosen faces along their normals and keep the topology. A plane shifts, a
  cylinder, sphere or torus tube changes radius, a cone keeps its angle.
  They run on the carrier-substitution core below: each edge is recomputed
  as the meeting curve of its moved faces (lines, circles, ellipses on
  cylinders and cones, tube circles of partial tori) or, across a tangent
  junction, as the contact curve (equal distances required). Vertices are
  certified on every carrier around them. Decisions use the engine's
  guard band; collapse, reversal, unrepresentable meetings and faces that
  stop meeting are typed `OffsetError`s. `shell` subtracts the solid with
  kept faces moved in by the wall and open faces moved out. Facade:
  `PartEdit::{offset_faces, shell_body}` (`ShellSide::{Inward, Outward}`),
  new body, source live, Full reports.
- Evidence: `offset::tests::*` (press-pull against resized blocks, holes,
  frusta, spheres, tori, rounded and re-entrant prisms, Boolean-cut solids
  with conic edges, refusals) and `offset::tests_shell::*` (open box, cup,
  drilled plate, tangent-junction prisms, a revolved bottle through its
  neck, hollow ball and torus with one cavity each, outward walls) against
  closed forms in world and tilted frames; kernel `shell::tests::*` with
  Fast check and STEP round trip.
- Open: faces sharing no edge passing through each other are not detected
  (thin walls crossing, a boss grown into a remote feature; planar loops
  that cross or leave each other are refused); a moved vertex is certified
  on its carriers but not as the nearest root; topology-changing offsets
  (a wall thicker than a fillet's radius, pinned in
  `kfeature::tests::refusals`), unequal offsets across tangent edges, and
  meeting curves beyond conics are refused.

## Carrier substitution: draft, move, replace

- Contract: `kmodel::resurface::resurface(&Brep, &[(FaceIx, BrepSurface)])`
  replaces the carriers of chosen faces, keeps topology and sense, and
  re-solves every affected edge and vertex from the new carriers alone
  (transversal meetings and tangential contacts; the candidate nearest the
  old entity is certified nearer than the rest). `draft_faces` tilts walls
  about their line on a neutral plane (planes stay planes, cylinders along
  the pull become cones, corner fillets stay tangent); `move_faces` applies
  one rigid motion to holes, bosses and pockets; `replace_face` takes any
  surface of the five classes (a tilted plane, a dome, another cylinder).
  Guarded three-way decisions; typed `ResurfaceError` for tangency gained
  or lost, a cone face reaching its apex, inverted faces, collapse, and
  planar loops that cross. Facade: `PartEdit::{draft_faces, move_faces,
  replace_face}`, new body, source live, typed `LocalOpRefusal`.
- Evidence: `resurface::tests*::*` (prismatoids, frusta, rounded prisms
  with quarter-cone corners, wedges, domes against closed forms in world
  and tilted frames, Boolean identities, a 26-pair carrier table, STEP
  round trips); kernel `localop::tests::*`.
- Open: topology never changes (a face or edge that would vanish is
  refused); global self-intersection as for offsets; no draft of faces on
  spheres or tori; no parting-line draft.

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
- Open: self-intersection is certified only by interior points carried
  along the path (thin or grazing overlaps, touching, and an end cap
  meeting the start outside the closure window are not detected); no
  twist, scale or free-form path.

## Inquiry: inertia, bounding boxes, plane sections

- Contract: `kmodel::measure::MassProperties` (facade `BodyInertia`) adds
  second moments, inertia about the origin and the centroid, and principal
  moments; an axis is named only when its moment is separated by
  `AXIS_SEPARATION`. A cone face is measured on whichever nappe of its
  carrier it lies. `kmodel::query::{bounds, bounds_in}` and
  `Part::body_bounds` give the tight box in any frame (exact edge extremes;
  sphere and torus critical points located on their faces).
  `kmodel::query::section` and `Part::section_body` return regions (outer
  counter-clockwise, holes clockwise) of line, arc and ellipse-arc pieces
  with area, perimeter and centroid.
- Evidence: `measure::tests_inertia::*` (closed forms moved rigidly,
  Boolean additivity, worst relative error `3.4e-14`),
  `query::tests_bounds::*` (support functions to `1e-12`),
  `query::tests_section::*`; kernel `measure::tests::*`, `query::tests::*`.
- Open: a plane in a face's plane is refused (`Coincident`), as are
  tangent planes and oblique torus sections (rung 7); an extreme inside the
  point-location guard band is refused unless an edge attains it. Values
  are floating-point with tested error, not enclosures.

## Meshes of solids

- Contract: `kmodel::tess::tessellate(&Brep, &TessOptions)` and
  `Part::mesh_body` give a closed, outward, deterministic triangle mesh of
  any `check_brep`-valid solid. Each edge is discretised once and shared by
  its two faces; every facet and edge segment lies within `chord_tol` by
  closed-form bounds per carrier class (derived in `tess/surface.rs` and
  `tess/edges.rs`); optional angle and length limits; a triangle budget;
  face, edge and vertex attribution; STL and OBJ writers; typed
  `TessError`/`MeshRefusal`. `tessellate_body` (store tessellator) is
  unchanged.
- Evidence: `tess::tests*::*` (26 shapes in world and tilted frames at
  three tolerances: closedness, Euler characteristic, bounds, second-order
  convergence of volume and area), kernel `tessellation::mesh_tests::*`.
  Counts at equal tolerance: cylinder at the theoretical minimum, cone
  about 1.3x, sphere about 1.4x, torus 1.7-2.5x a density estimate.
- Open: facets of different faces are not proved disjoint (a wall thinner
  than the chord tolerance); orientation is certified at facet corners
  only; some bound arithmetic is guarded floating point, not intervals;
  `mesh_body` is not charged to the operation budget; coarse torus counts.
