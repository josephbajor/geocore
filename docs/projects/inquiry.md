# Inquiry and meshes

Read-only operations on solids: measures, bounding boxes, sections, rays,
nearest points, clearances and triangle meshes. They are written once
against the neutral form (`kmodel::brep`) and reached through the facade.
Split from `local-features.md`.

## Inquiry: inertia, bounding boxes, plane sections

- Contract: `kmodel::measure::MassProperties` (facade `BodyInertia`) adds
  second moments, inertia about the origin and the centroid, and principal
  moments; an axis is named only when its moment is separated by
  `AXIS_SEPARATION`. A cone face is measured on whichever nappe of its
  carrier it lies. `kmodel::query::{bounds, bounds_in}` and
  `Part::body_bounds` give the tight box in any frame (exact edge extremes;
  sphere and torus critical points located on their faces).
  `kmodel::query::section` and `Part::section_body` return regions (outer
  counter-clockwise, holes clockwise) of line, arc, ellipse-arc and
  intersection-curve pieces with area, perimeter and centroid; a section
  is traced on the solid, without a Boolean. Check and measures decide
  independently of placement and scale (integrated about a point near the
  form; edge incidence by Taylor models where expanded residuals do not
  settle).
- Evidence: `measure::tests_inertia::*` (closed forms moved rigidly,
  Boolean additivity, worst relative error `3.4e-14`),
  `query::tests_bounds::*` (support functions to `1e-12`),
  `query::tests_section::*`, `check::tests_placement::*`,
  `measure::tests_charts::*`; kernel `measure::tests::*`, `query::tests::*`.
- Open: a plane in a face's plane is refused (`Coincident`), as are
  planes tangent to the solid; an extreme inside the point-location guard
  band is refused unless an edge attains it; incidence bounds exceed
  `1e-8` for carriers of about `3e5` and larger. Values are floating-point
  with tested error, not enclosures.

## Rays, picking, nearest points, clearances, entity values

- Contract: `kmodel::query::Inquiry` prepares a solid once; `ray_cast`,
  `pick`, `closest_point`, `signed_distance`, `classify` and `distance` are
  certified or refused at the kernel tolerance (on below `1e-8`, off above
  `1e-7`). Contacts come from interval subdivision of the signed distance,
  nearest pairs from the common normals of carrier skeletons, crossing
  faces from `ssi::components`, nesting from one point per shell; contact
  between face interiors needs no Boolean. Edges on intersection curves
  are answered through a certified polynomial arc model (`ssi::model`).
  Rays use a face tree. Entity values (length, area, curvature, chart
  extent) are floating point.
  Facade: `Part::inquire_body` returns an owned `BodyInquiry` that answers
  with facade ids.
- Evidence: `query::tests_{ray,nearest,distance,entity,occt,curved}`,
  `kernel::inquiry::tests`, `kernel::curved_tests` (12 OpenCascade files).
  OpenCascade: 840 points, 840 rays, 560 pairs, worst difference
  `7.8e-11`; on intersection-edge solids 520 of each, `3.9e-8`.
- Open: equidistant continua that do not cancel term by term (level chain
  links); contact along edges of intersection-edge bodies
  (`OverlapUndecided`, needs the engine).

## Meshes of solids

- Contract: `kmodel::tess::tessellate(&Brep, &TessOptions)` and
  `Part::mesh_body` give a closed, outward, deterministic triangle mesh of
  any `check_brep`-valid solid. Each edge is discretised once and shared by
  its two faces; every facet and edge segment lies within `chord_tol` by
  closed-form bounds per carrier class (derived in `tess/surface.rs` and
  `tess/edges.rs`); optional angle and length limits; a triangle budget;
  face, edge and vertex attribution; STL and OBJ writers; typed
  `TessError`/`MeshRefusal`; `mesh_body` is charged to the operation's
  work budget. `tessellate_body` (store tessellator) is unchanged.
- Evidence: `tess::tests*::*` (26 shapes in world and tilted frames at
  three tolerances: closedness, Euler characteristic, bounds, second-order
  convergence of volume and area), kernel `tessellation::mesh_tests::*`.
  Counts at equal tolerance: cylinder at the theoretical minimum, cone
  about 1.3x, sphere about 1.4x, torus 1.7-2.5x a density estimate.
- Intersection-curve edges are divided by equal certified size: chord
  bound `h²/8 max|P'' × d|` across the chord, total curvature (at most a
  third of a turn per segment) and the course of each periodic face
  parameter, all in interval arithmetic (`tess/section.rs`,
  `ssi::metric::bend`). Evidence: `tess::tests_section::*` (13 solids in 3
  placements at three tolerances, oracle convergence, grazing openings,
  Viviani's solid through a tangency node).
- Open: facets of different faces are not proved disjoint (a wall thinner
  than the chord tolerance); orientation is certified at facet corners
  only; curves through a cone's apex are untested; coarse torus counts.
