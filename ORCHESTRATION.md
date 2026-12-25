# ORCHESTRATION.md — read this first

This file is the standing contract for every agent and human working on this
repository. It defines the goal, the rules that keep autonomous work pointed
at the goal, and how success is measured. It overrides habit, precedent in
old commits, and any doc that contradicts it. Keep it under 200 lines; it is
read at every handoff.

## North star

An open-source, Parasolid-interoperable B-rep modeling kernel that a real CAD
application can build on. The unit of progress is a **modeling capability an
application could not use yesterday and can use today** — failure-atomic,
journaled, checker-clean, deterministic, and externally validated through the
X_T oracle loop.

Certification breadth, robustness hardening, and documentation are support
work. They matter exactly as far as a capability on the critical path needs
them, and no further.

## Critical path

The active slice is the **parametric modeling vertical**. It was replanned on
2026-12-18 after a facade probe of 32 feature-style Booleans: 10 committed;
non-convex operands, flush contact, coaxial tubes, and most compositions of
earlier results were refused. Per-configuration certification no longer moves
the north star, so the queue is ordered by what an application needs to build
a parametric part. The queue head is the next unfinished rung:

1. **General Boolean engine** (`crates/kmodel`). One algorithm over the
   neutral `kmodel::brep` form for Plane/Cylinder solids with Line/Circle
   edges: any face topology, coincident supports, cavities, multiple lumps,
   and results of earlier operations as operands. Every decision is a
   certified tolerant predicate or a typed refusal. Opt-in facade strategy;
   the certified pipelines stay the default.
2. **General Full proofs** (`crates/ktopo`). Line/arc planar loop containment
   and Plane/Cylinder shell embedding, so general results reach Full `Valid`
   and feed certified properties.
3. **Sketch to solid.** `crates/ksketch` constraint solver and closed-profile
   extraction; arc-profile extrusion and revolve through `kmodel`.
4. **Feature history** (`crates/kfeature`). Parameters and expressions,
   ordered features, persistent naming from lineage journals, deterministic
   regeneration, and a document format.
5. **Open interchange** (`crates/kstep`). STEP AP214 import and export over
   the neutral form. It also carries rung 1's independent oracle: results are
   read back and measured by OpenCascade, and
   `crates/kmodel/tests/fixtures/csg` pins its reference values.
6. **Local features and carrier breadth.** Chamfer, fillet, shell, patterns;
   then ellipse edges and cone/sphere/torus faces in rung 1.
7. **Non-conic intersection edges.** Faces whose carriers meet in a curve
   that is not a line, circle or ellipse (crossing cylinders of unequal
   radii, plane/cone hyperbolas, oblique torus sections), as a cross hole
   in a shaft needs them. One edge class for such curves, carried through
   the neutral form, the engine, the store boundary, measurement,
   tessellation and STEP.
8. **Free-form carriers.** Spline and ellipse segments in sketches and
   profiles and the surfaces they generate (extruded, revolved, lofted,
   swept), staged like rung 7: neutral form on certified enclosures,
   generators, then engine, store boundary, meshes, STEP and queries.

Status 2026-12-25: rungs 1-5 cover planes, cylinders, cones, spheres and
tori with line, circle and ellipse edges end to end (generators, revolve,
sweep, Booleans, measurement, store boundary, STEP, feature history).
Rung 6 has landed as slices recorded in `docs/projects/local-features.md`
and `docs/projects/inquiry.md`: edge blends, face offsets and shell with
vanishing faces, draft, face moves, replacement and deletion, mirror,
scale and patterns, region generators with lineage, inquiry,
chord-bounded meshes, sewing, and an embedding check that offsets,
shells, moves, sweeps and blends call before returning a solid.
Rung 7 has landed: its curve class (`kmodel::ssi`) is carried by the
neutral form, the store boundary, meshes, STEP, queries, carrier
substitution, the embedding check and the Boolean engine. The queue head
is rung 8, which has its neutral form, certified primitives (including
spline/spline intersection), generators (extrude, revolve, loft, path
sweep, helix; the last three not yet at the facade), store boundary,
facade and feature wiring (`docs/projects/free-form.md` lists the stages):
a sketch with an ellipse or spline becomes a committed, measurable solid
that meshes, answers queries, passes the embedding check and goes through
STEP; Booleans, offsets and blends refuse spline carriers by type.
`examples/parametric-part` is the end-to-end check; operation chains
against OpenCascade (`docs/projects/quality-harness.md`) are the
differential check, and their open defects are pinned in
`examples/kernel-lifecycle/tests/fixtures/chain/wrong.txt`. A Full proof
for whole-turn solids of revolution is held on branch
`held/revolution-shell-proof`: it adds a shell certifier, which the spine
freeze reserves for operator review.

The **first boolean ladder** (roadmap tranche 3) is paused at rung 4
(block/cylinder). Its landed slices, evidence, and open strata are recorded in
`docs/kernel-roadmap.md` (M5) and the `modeling.booleans`, `modeling.sectioning`,
and `intersection.general` ledger rows; licensed-host replay of its queued
payloads remains owed under R5 before any conformance claim.

Work that does not advance the queue head needs an explicit justification
linking it to a rung. "The foundation could be stronger" is not a
justification; the rungs decide which foundation gaps are real.

## Hard rules

**R1 — General algorithms only.** The enumeration test: *if supporting a new
input configuration requires code that names that configuration — a new
function per layout, a new match arm over case shapes, a new "family" or
"sample-count" variant — you are enumerating an infinite space, not solving
it.* Implement the general algorithm, or return an honest
`Indeterminate`/`Unsupported` and record the gap. Hand-enumerated case
taxonomies will not be accepted in review, no matter how well-tested or
well-documented. (History: `sphere_sphere.rs` reached 9,400 lines enumerating
coincident-window region layouts before being rewritten; do not recreate
that.)

**R2 — Size is a smell.** A solver file above ~1,500 lines or a function
above ~150 lines requires a written decomposition rationale in the PR/commit
body. No file may exceed 3,000 lines.

**R3 — Red main blocks new work.** If CI on `main` is failing, the only
permitted work is fixing it. CI evidence claims in docs must reference an
actually-green run. Fuzz findings are real bugs; fix them before resuming.

**R4 — Docs are contracts and pointers, not narration.** Implementation
history lives in git; evidence lives in test names. Budgets (enforced by
`scripts/doc_budget.py` in CI):
- `ORCHESTRATION.md` ≤ 200 lines; `docs/kernel-roadmap.md` ≤ 500;
  each `docs/projects/*.md` ≤ 300; `README.md` ≤ 120.
- No table cell over 400 characters anywhere in `docs/`.
- A doc entry states: contract, status (one line), evidence pointer (test
  target names), open items. Nothing else. If you are pasting an
  accomplishment summary into a doc, delete it and improve the commit
  message instead.

**R5 — External validation on cadence.** Licensed-host runs are manually
dispatched, API-assisted catch-up batches; CI checks bundle/record identity
offline only. Mark affected evidence stale and queue it whenever writer bytes
change; certify the final batch, not superseded revisions, only after material
changes accumulate or before a release/conformance claim. Age alone does not
spend the host request budget. Self-round-trip is never certification.

**R6 — Preserve the non-negotiables.** Bit-exact cross-platform determinism
(kernel-owned math, no fast-math, golden hashes); exact predicates or
certified intervals for every topological decision; fail-closed
`Indeterminate` over guessed answers; typed errors, no panics on invalid
input; checked transactions for all topology mutation; `unsafe_code = forbid`.
These came from the project's first principles and are why the codebase is
sound. Nothing in R1–R5 licenses weakening them.

**R7 — Tests must pull their weight.** New tests assert values against
independent oracles or exact invariants, not the implementation's own output.
No template-stamped test-file families (one table-driven test instead). Every
new integration test target must state its wall-time budget; anything over
60s needs the corpus-ratchet justification used by the existing 14.

## Work-selection protocol (each handoff)

1. Read this file, then `docs/kernel-roadmap.md` (contracts + queue), then
   the specific project doc for your item.
2. Take the queue head unless it is blocked; if blocked, take the blocker.
3. Before writing code, state in one sentence which critical-path rung (or
   explicitly-queued support item) the work advances.
4. Land the smallest slice that moves the rung: code + tests + one-line doc
   status update. Run `python3 scripts/test_lanes.py fast` before commit and
   `standard` before handoff.
5. Update the ledger row only when its exit evidence actually changed.

## Success metrics (reviewed at each orchestrator checkpoint)

- **Primary:** critical-path rung count; new externally-validated modeling
  capabilities per week (ledger rows moving to `implemented_slice` or
  `conformant` with oracle evidence).
- **Health:** CI green streak on `main`; offline oracle-record freshness,
  queued recertification debt, and annual host request budget; `full` lane wall
  time (budget: 30 min, do not grow it); doc budget compliance.
- **Anti-metrics (high values are a warning, not progress):** commits/day,
  lines/day, count of `Certify`/`Document`/`Reconcile` commits between
  capability commits. Three consecutive days without a primary-metric change
  triggers a replan, not more hardening.

## Environment notes

- macOS Gatekeeper (`syspolicyd`) malware-scans every freshly built test
  binary on first run and can inflate test lanes ~75× (measured: `standard`
  63s → 4,700s). Exempt the terminal running agents via System Settings →
  Privacy & Security → Developer Tools, or run tests in a Linux container.
  Do not write timing docs from a contaminated host.
- Test lanes need Python ≥ 3.11 (`mise` shim: `python3.14`).
- The GitHub repository is `josephbajor/geocore`; CI is
  `.github/workflows/ci.yml`.

## Document map

- `ORCHESTRATION.md` (this file) — standing rules, queue head, metrics.
- `docs/kernel-spec.md` — target contract (stable).
- `docs/kernel-roadmap.md` — milestone contracts, gates, and the ordered
  queue detail.
- `docs/kernel-support.tsv` — capability ledger (status + evidence pointers).
- `docs/projects/*.md` — per-project contracts and open items.
- `docs/oracle-loop.md` — external certification procedure.
