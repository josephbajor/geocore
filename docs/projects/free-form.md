# Free-form carriers (rung 8)

Spline curves and surfaces as carriers of the neutral form
(`kmodel::brep`), and the certified primitives every consumer builds on.
Serves critical-path rung 8 in `ORCHESTRATION.md`.

Status: stages 1 (neutral form, primitives, generators, check, measure,
normalize, transform), 2 (facade and features), 3 (meshes), 4 (STEP, with
sewing of spline faces; `docs/projects/step-interchange.md`), 5 (queries,
`docs/projects/inquiry.md`; embedding check, `local-features.md`) and 6
(store) landed: a sketch with an ellipse or a spline becomes a committed
solid that can be measured, meshed, queried, checked for embedding,
moved, mirrored and exchanged as X_T, STEP, STL and OBJ. Booleans,
offsets and blends refuse spline carriers by type. The open stages are
listed below.

## Contract

- One NURBS class per dimension (`freeform::{SplineCurve, SplineSurface}`).
  Conics, extrusions, ruled surfaces and revolutions are members of it,
  exact up to rounding of control points (`freeform::make`). An ellipse
  edge on a planar cap stays `BrepCurve::Ellipse`.
- Storage: `Brep.splines: SplineTable` holds `Arc<SplineCurve>` and
  `Arc<SplineSurface>`; `BrepCurve::Spline` and `BrepSurface::Spline` are
  small `Copy` handles into it. `BrepCurve::eval` on a handle returns NaN:
  evaluate through `Brep::curve_point(CurveIx, t)`. Equality is by content.
- Canonical form: clamped, degree at most 9, at most 4096 pieces, positive
  weights, tangent continuous (a corner is `Crease`), certified regular
  (else `Irregular`). A direction is closed when its end rows are bitwise
  equal and join smoothly. A pole is a whole side collapsed to one point
  with one tangent plane; conical tips and poles on adjacent sides are
  refused. The normal is `S_u × S_v`; a mirror negates the curve parameter
  and the surface `u`.
- Certified primitives (`crates/kmodel/src/freeform/`), nothing sampled:
  - enclosures: Bernstein coefficients in outward-rounded intervals;
  - `invert`: all feet within a distance of a point, uniqueness by strong
    convexity, certified distance bounds;
  - `trace`: an edge on a surface as quintic parameter panels with a bound
    on `|S(q(t)) − C(t)|` at every `t`, across seams and poles;
  - `roots`: all curve/surface meetings by subdivision and interval
    Newton; tangency is `Ambiguous`;
  - `section`: all components of a spline surface meeting an analytic
    surface, each fitted by a spline with a certified distance to both
    surfaces (it becomes a `BrepCurve::Spline` edge; `ssi::SsiCurve` stores
    quadratic fibres and cannot carry it);
  - `quad2`: area, volume and moments, certified or estimated.
- Generators: `build::{extrude_curves, revolve_curves}` take
  `CurveProfile`s of lines, arcs, circles, ellipses, elliptical arcs,
  interpolated and control-point splines, open or closed, with holes and
  lineage. Refused: loops that touch or cross, profiles crossing the axis,
  interior corners in a spline, more than 512 interpolation points.
- `check_brep`, `check_orientation`, `measure` (about a point near the
  form), `normalize` and `transform` take spline carriers;
  `measure::freeform::enclosed` returns certified bounds.

- Store boundary (`materialize::spline`, `extract::spline`):
  - a surface or curve is stored with its own poles, weights and knots;
    every fin of a spline face has a pcurve from `trace`, within `1e-9` m
    of its edge at every parameter, or the form is refused
    (`MaterializeError::Geometry`);
  - the store has no spline ring, evaluates pcurves inside the domain only
    and admits faces without loops on spheres and tori only. So lowering
    ends a closed spline edge at a vertex on its start, cuts edges where
    they cross the seam of a closed surface, and cuts whole closed surfaces
    open along seam edges; extraction removes all three. A loop around a
    closed direction is not closed in parameter space across the seam;
  - Fast is `Valid`; Full has no fault but is `Indeterminate`;
  - a rational seam is stored closed, not periodic: `kgeom`'s periodicity
    certificate wants equal weight derivatives, which a full turn lacks.
- Facade: `RegionSegment` has ellipses, elliptical arcs, splines through
  points (end tangents optional) and in control-point form, open or closed.
  Drafts, walls, offsets, strokes and path sweeps refuse them as
  `RegionFaultKind::FreeFormSegment`; a corner in a spline is
  `SplineCorner`.
- `freeform::meet`: the complete meeting of two spline surfaces. Pairs of
  pieces are certified apart, held by a certified chart, or split; a tube
  holds exactly one arc. Curves carry traces on both surfaces (`1e-9`) and
  a bound of their distance from the exact component. Contacts (isolated,
  node, along a curve) are typed: up to `1e-8` a contact, to `1e-7`
  `Ambiguous`. Overlap, budgets and carrier failures are typed errors.
  Branches at a node come as arcs between contacts.

## Evidence

- `freeform::tests*` (inversion, traces, roots and sections against
  closed forms and random patches; a plane through a spline sphere gives
  the exact circle within `1e-9`).
- `build::tests_curved`: eight fixture solids in world and tilted
  placements; volume and area within `1e-9` of independent quadrature and
  of OpenCascade (`scripts/oracle/occt/curved_solids.py`), centroid
  `1e-5`; a spheroid against its closed form; a fixture moved `1e4` from
  the origin keeps volume, area, centroid and central inertia to `1e-9`.
- `materialize::tests_spline`: the eight fixtures in two placements, a
  spheroid and an elliptical ring without edges, and circles across a seam
  lower, pass Fast, extract to the same poles, knots and loops with equal
  measures, and pass through X_T; dense samples keep the pcurve bound.
- `kernel` `solid::tests_free_form`: closed-form volumes, lineage, X_T, and
  today's refusal of every other operation. `kfeature` `tests::free_form`:
  closed forms over parameter edits with stable names. Catalogue part `cam`.
- `consumers_without_spline_support_refuse`: Booleans, offsets and blends each refuse by type.

- `freeform::meet_tests`, `meet_free_tests`: 36 analytic pairs against
  `ssi` (36 world, 34 tilted, 33 at `1e2`, the rest refused by type); 36 of
  38 free-form pairs against OpenCascade
  (`scripts/oracle/occt/ssx_reference.py`) and marching squares; loops that
  vanish or merge (never wrong; undecided inside the band, wider than
  nominal in one tilted case). Long sweeps: `cargo test --release -p kmodel
  --lib freeform::meet_ -- --ignored`.

## Lofts, path sweeps and helices

- `build::loft`: planar sections in order; ruled or curvature continuous,
  open or closed, ends free or normal. Corners correspond when their
  counts match, otherwise by arc length from a start point. Sections are
  exact members of the surfaces.
- `build::sweep_curves`: a profile normal to a tangent-continuous path of
  lines, arcs and splines, with the rotation-minimizing frame or a fixed
  direction. Exact for translations and single rotations; elsewhere the
  fitted surfaces are the solid and `Swept::deviation` bounds their
  distance from the ideal sweep.
- `build::sweep_helix`: a profile in a half-plane through the axis;
  cylindrical, conical or flat; ends in planes through the axis.
- Folds, overlapping turns and self-intersections are refused by
  certificate (`freeform/skin_apart.rs`); undecided cases have their own
  refusals.
- Evidence: `build::tests_loft`, `build::tests_path` (closed forms, part of
  them at `1e4` from the origin); `build::tests_skin_oracle`: 24 solids
  against OpenCascade (`2e-7`) or, where its frame or area is off, against
  quadrature or closed form (`2e-9`); each passes the embedding check and
  a store round trip. Full tables behind `--ignored`.
- Open: the facade and the feature layer do not expose these generators;
  helix ends ground flat across the axis; twist, scale, guide curves, loft
  to a point; closed rational sections of size `2e-3` are refused as
  `Crease`, and at `1e4` from the origin some of size `2e-2`; edges along
  a patch border at `1e6` are refused by the trace; a square pipe on a
  space curve takes about 8 s to build and 9-46 s to check (release).

## Stages still to land

| Stage | Work | Files |
|---|---|---|
| 7 | Booleans on spline faces: spline × analytic from `section`, spline × spline from `meet` | `crates/kmodel/src/boolean/**` |
| 8 | Offset, carrier substitution and blends on spline carriers | `crates/kmodel/src/{offset,resurface,blend}/**` |

## Open items

- `extrude_curves` and `revolve_curves` do not call the embedding gate
  yet (about 0.3-3 s per solid); `check_embedding` decides their solids.
- `mass_properties` on spline faces uses an estimated quadrature error
  (about `4e-13` relative observed); `measure::enclosed` certifies volume,
  area, centroid and inertia about a point near the solid, at seconds per
  solid (86 s for the hollow ring).
- At `1e4` from the origin two fixtures are undecided by the embedding
  check and one is refused by `check_brep`; small rational surfaces placed
  there can be refused as `Crease` (the join test in `freeform/curve.rs`).
- The degree limit of 9 sets array sizes (`ORDER` in `bern.rs`); with it at
  15 the `freeform` tests pass at the same cost and two more STEP fixtures
  import (measured, not landed).
- A fitted section curve is certified close to both surfaces but not
  proven to stay within its own component's tube.
- `meet` refuses: contacts and nodes at a pole in some placements, a touch
  along a curve through a pole, meetings along a border or through a
  corner, closed curves far from the origin (`joins_smoothly` is not
  centred), and many nearly parallel nodes (budget; OpenCascade reports no
  intersection for that pair, wrongly). Its budgets do not bound the time
  inside `trace_curve`; times are from an optimised test build, not release.
- `trace::attempt` with an aim below the tolerance halves spans down to
  `1e-4` of their length (13,981 panels for a 120-node curve); a curve that
  misses a pole by about `1e-12` is `Ambiguous`.
- `section` refuses a curve that reaches the open rim of a surface with a
  pole on the other side of that direction (a dome cut through its base
  circle), and `section::fit` is slow (an oblique plane through a vase did
  not finish in 60 s); queries trace sections with `query/slice.rs`.
- `SplineCurve::is_simple`, used by the generators and STEP, compares all
  pairs of pieces (and refuses valid curves of more than about 632
  pieces); `check_brep` no longer does (`embed_simple::visits_once`).
- OpenCascade's adaptive `BRepGProp` is off by up to 1% on extruded
  B-spline faces (the oracle script measures profiles instead).
- The store keeps a rational seam closed, not periodic. `kgeom` now has a
  geometric periodicity certificate, but the X_T reader
  (`crates/kxt/src/recon.rs`) insists on the stricter one: writer, reader
  and `ktopo/src/body_copy.rs` must change together.
