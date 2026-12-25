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
  blends. 284 agree (volume and area `1e-7`, centroid, `check_brep`), 70
  refusals pinned by class, 0 wrong, 12 excluded (no comparable reference).
  Three or more chamfers at a vertex are compared with the plane-extended
  mitre (OpenCascade adds a corner face, `d³/12` per block corner).
  Regenerate with `scripts/oracle/occt/blend_cases.py` and
  `blend_reference.py`.

### Open items

- Corner patches are generated and verified alone
  (`the_corner_patch_is_a_closed_solid_with_closed_form_measures`, box and
  skew corners, filled and pocket, `1e-12`), but applying one is refused by
  the engine: its sphere touches each face at a vertex (`TangentContact`;
  `three_fillets_meeting_at_a_corner_wait_for_the_engine` holds the closed
  forms to flip to).
- Two fillets meeting at a vertex cross as equal cylinders; the engine
  refuses (`fillets_that_meet_are_refused_by_the_engine`). Their meeting
  curve is an ellipse (common inscribed sphere) and could be represented.
- Chains of smoothly joined edges (the top loop of a rounded prism): a tool
  touches the next face at one point where the carriers meet in a curve the
  engine does not represent (same test). Needs the engine's touching-faces
  proof and smooth-junction handling.
- A fillet over an arc that ends on a face through the axis is refused by
  the engine (tangency at a smooth junction of the tool; pinned in
  `an_arc_edge_is_blended_through_its_angle`).
- Rim fillets whose radius exceeds the rim's (the tool would be a spindle
  torus), one large world-frame cylinder rim fillet (`TangentContact`) and
  three very small tilted shaft-rim fillets (`AmbiguousGeometry`) are
  refused where OpenCascade completes them (pinned in the ratchet).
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
