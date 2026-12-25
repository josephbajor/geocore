# Free-form carriers (rung 8)

Spline curves and surfaces as carriers of the neutral form
(`kmodel::brep`), and the certified primitives every consumer builds on.
Serves critical-path rung 8 in `ORCHESTRATION.md`.

Status: stage 1 landed (neutral form, primitives, generators, check,
measure, normalize, transform). Every other consumer refuses spline
carriers by type. Stages 2-8 are listed below with their files.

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

## Evidence

- `freeform::tests*` (inversion, traces, roots and sections against
  closed forms and random patches; a plane through a spline sphere gives
  the exact circle within `1e-9`).
- `build::tests_curved`: eight fixture solids in world and tilted
  placements; volume and area within `1e-9` of independent quadrature and
  of OpenCascade (`scripts/oracle/occt/curved_solids.py`), centroid
  `1e-5`; a spheroid against its closed form; a fixture moved `1e4` from
  the origin keeps volume, area, centroid and central inertia to `1e-9`.
- `consumers_without_spline_support_refuse`: tessellation, lowering,
  Booleans, offsets, blends, queries and embedding each refuse by type.

## Stages still to land

| Stage | Work | Files |
|---|---|---|
| 2 | Facade and features: `ksketch::ProfileSegment` to `CurveSegment`; lift the refusal in `kfeature::sketch::solve` | `crates/kernel/src/solid.rs`, `crates/kfeature/src/exec/**` |
| 3 | Meshes on traced parameter loops | `crates/kmodel/src/tess/**` |
| 4 | STEP import and export of B-spline carriers | `crates/kstep/src/{read,write}/**` |
| 5 | Queries and embedding through `invert` and `roots` | `crates/kmodel/src/{query,embed}/**` |
| 6 | Store lowering and extraction | `crates/kmodel/src/materialize/**`, `extract.rs` |
| 7 | Booleans: spline × analytic from `section`, then spline × spline (four unknowns, certified continuation tubes, complete seeding) | `crates/kmodel/src/boolean/**`, new files in `freeform/` |
| 8 | Offset, carrier substitution and blends on spline carriers | `crates/kmodel/src/{offset,resurface,blend}/**` |

## Open items

- `check_brep` does not test spline faces for self-intersection and
  `embed` answers `GapKind::SplineCarrier`: generated solids rest on the
  generators' profile validation, not on an embedding certificate.
- `mass_properties` on spline faces uses an estimated quadrature error
  (about `4e-13` relative observed); only `enclosed` is certified, and it
  integrates about the world origin.
- A fitted section curve is certified close to both surfaces but not
  proven to stay within its own component's tube.
- Spline × spline surface intersection is not implemented.
- `kgeom::nurbs` has no closed interpolation, degree elevation or knot
  removal; OpenCascade's adaptive `BRepGProp` is off by up to 1% on
  extruded B-spline faces (the oracle script measures profiles instead).
