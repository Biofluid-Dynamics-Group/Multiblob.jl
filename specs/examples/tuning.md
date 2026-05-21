# Tutorial: Model Tuning

Specification for the `tuning/` worked example. The tutorial demonstrates
the **tuning → emergent** round-trip: a first simulation with
prescribed phase velocities records the generalised forces required to
realise the chosen kinematics; a second simulation prescribes those
recorded forces and reproduces the same trajectory. The recorded forces
are the "tuned" forcing function for the body.

This is the first entry in the example collection (see
[`README.md`](README.md) for the taxonomy). It also serves as the
template prospective `stokes_drag`, `cilia`, and `half_space` tutorials
will follow.

## Purpose

The package supports a closed calibration → measured → emergent loop end
to end (see
[`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
§Reaction-Force Recovery and
[`solver/simulation_loop.md`](../solver/simulation_loop.md)
§Timestep Flow, which articulates the per-step contract the round-trip
relies on). The canonical regression for the loop is
[`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl),
which asserts equivalence within GMRES-residual tolerances. That test is
structured for the test runner, not for a reader. This tutorial is the
prose version: the same workflow, written so a user familiar with the
constrained-multiblob method (blobs, bodies, k-/u-DOF partition) can
follow it end-to-end and adapt it to their own body.

The tutorial is **not** a method primer. It points at
[`theory/`](../../theory/) and
[`data-handling/prescriptions.md`](../data-handling/prescriptions.md) for
background and focuses exclusively on the workflow.

## Core Idea

A `RigidSphere` body is set up with prescribed translational velocity on
DOF 1 (a small sinusoid, mirroring
[`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl)
lines 22–32) and zero phase velocity on the remaining five DOFs. The
**calibration** simulation runs that body, recording the generalised
force trajectory $\mathbf{Q}(t)$ that the constraint solver needed to
realise the prescribed kinematics. The tutorial then calls
`extract_prescriptions` to wrap that trajectory into a per-DOF
`TabulatedSource` and writes it to disk as a measured prescription
record. The **emergent** simulation is a fresh `RigidSphere` of identical
geometry, but every DOF is now u-type and loads its forcing from the
recorded file via `load_prescriptions`. Visualising the two simulations
side by side shows the trajectories coincide; the recorded forcing
function is itself plotted as the "tuned" output of the workflow.

The demonstration body is a `RigidSphere`. It is cheap, deterministic,
and matches the existing regression test. It is a **placeholder**: once
the cilia model lands, the tutorial swaps in a single cilium with a
prescribed Fulford–Blake beat. Multi-cilium interaction is a later
extension. Each replacement is its own design pass against this spec.

## Data and Ownership

### Source

```
examples/tuning/
├── README.md           # short overview + run instructions
├── Project.toml        # dev ConstrainedMultiblob + Literate + CairoMakie
└── tuning.jl           # Literate.jl source
```

### Produced output (committed)

```
data/examples/tuning/
├── reference/
│   ├── simulation.h5
│   ├── simulation.xmf
│   ├── metadata.toml
│   └── summary.toml
├── prescriptions_measured/
│   └── body_1.h5
├── emergent/
│   ├── simulation.h5
│   ├── simulation.xmf
│   ├── metadata.toml
│   └── summary.toml
└── figures/
    ├── recovered_force.png   # tuned generalised force per DOF
    ├── equivalence.png       # calibration vs emergent overlay
    └── paraview/             # static screenshots from §8
```

The HDF5/XDMF/TOML files come from `run!` unchanged — see
[`interface/simulation_builder.md`](../interface/simulation_builder.md)
§Output Directory Layout. `prescriptions_measured/body_1.h5` comes from
`extract_prescriptions` — see
[`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
§Reaction-Force Recovery. Figures are produced by the tutorial itself.

Every artefact is committed. Per the collection-wide constraint in
[`README.md`](README.md) §Commit Policy, the tutorial must size its
problem so each `simulation.h5` ≪ 1 MB.

## Tutorial Outline

The literate script is structured as nine sections. Each section is one
or more `# ...` prose blocks followed by the code it explains.

1. **Motivation: tuning a model.** One paragraph framing the round-trip
   (calibrate by prescribing kinematics, measure the required
   generalised forces, replay them as input for an emergent simulation
   in which every DOF is now u-type). Points the reader at
   [`theory/`](../../theory/) and
   [`data-handling/prescriptions.md`](../data-handling/prescriptions.md).
   No blob/body/calibration primer.
2. **Problem statement.** Single `RigidSphere`, small `num_blobs` and
   short `t_end` (matching
   [`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl)
   lines 13–18), prescribed translational velocity on DOF 1 (sinusoid),
   zero on the remaining five. Note: placeholder demonstration body;
   reader is invited to substitute their own body.
3. **Building the calibration simulation.** `PhysicsConfig` →
   `SolverConfig` → `TimeConfig` → `IOConfig` with
   `fields = (:blob_positions, :generalised_forces)`. Output to
   `data/examples/tuning/reference/`. References
   [`interface/simulation_builder.md`](../interface/simulation_builder.md).
4. **Running and inspecting outputs.** `run!(sim, t_end; show_progress
   = false)`. Brief peek at the `simulation.h5` group structure using
   `HDF5.h5open`, calling out that `:generalised_forces` was recorded —
   the field that carries the calibration → emergent hand-off (see
   [`data-handling/io.md`](../data-handling/io.md) §Generalised forces).
5. **Extracting measured prescriptions.**
   `extract_prescriptions(sim_h5, 1, body_parameters(body_cal))` writes
   `prescriptions_measured/body_1.h5`. Followed by a Makie.jl plot of
   the recovered per-DOF generalised-force function — six subplots, one
   per local DOF, $Q_i(t)$ on the $y$-axis, $t$ on the $x$-axis. Saved
   to `data/examples/tuning/figures/recovered_force.png`. This figure
   is the *tuning output* — the artefact a user takes away.
6. **Building the emergent simulation.** `load_prescriptions(measured,
   params)` returns an `NTuple{6, PrescribedGeneralisedForce}`; a fresh
   `RigidSphere` of identical geometry is constructed with that tuple
   so every DOF is now u-type. New `IOConfig("emergent"; ...)`. Output
   to `data/examples/tuning/emergent/`.
7. **Visualising equivalence.** A Makie.jl figure overlays the
   calibration and emergent trajectories — blob-1 position vs time is
   sufficient and reads cleanly; per-DOF generalised forces can be
   added as a second panel. Saved to
   `data/examples/tuning/figures/equivalence.png`. The figure *is* the
   demonstration; the tutorial states no `@test` assertion. The
   test-suite-side regression guard remains
   [`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl).
8. **Visualising in ParaView.** Walkthrough: open
   `data/examples/tuning/calibration/simulation.xmf`, attach a Glyph
   filter for the blob centres, enable time-aware playback, save a
   `.pvsm` state file for one-click reproducibility. Static screenshots
   committed to `data/examples/tuning/figures/paraview/`. The `.pvsm`
   itself is optional.
9. **Next steps.** Pointer to future tutorials (cilia substitution,
   multi-body interaction) and the open invitation to replace the
   demonstration body with the reader's own.

## Required Interface

The tutorial exercises only public exports from
[`src/ConstrainedMultiblob.jl`](../../src/ConstrainedMultiblob.jl). The
required surface is:

- Bodies: `RigidSphere`.
- Orientation: `Orientation`.
- Mobility: `RPYMobility`.
- Prescriptions: `PrescribedPhaseVelocity`,
  `PrescribedGeneralisedForce`, `ConstantSource`, `AnalyticSource`,
  `TabulatedSource`, `body_parameters`.
- Builder + driver: `PhysicsConfig`, `SolverConfig`, `TimeConfig`,
  `IOConfig`, `Simulation`, `run!`.
- Integrator: `ExplicitEulerIntegrator`.
- I/O helpers: `extract_prescriptions`, `load_prescriptions`.

If a future revision needs a name not on this list, that name must be
exported first (separate pass), not introduced unannounced by the
tutorial.

## Acceptance Criteria

The tutorial is considered shipped when:

1. `examples/tuning/tuning.jl` runs to completion from a clean clone
   with `julia --project=examples/tuning` and produces every artefact
   in §Data and Ownership.
2. Each committed `simulation.h5` is ≪ 1 MB.
3. `data/examples/tuning/figures/recovered_force.png` shows the
   recovered $\mathbf{Q}(t)$ trajectories with axes, labels, units, and
   one subplot per local DOF.
4. `data/examples/tuning/figures/equivalence.png` shows calibration and
   emergent trajectories overlaid with a visibly negligible difference
   at the documented problem size, with axes, labels, units, and a
   legend distinguishing the two runs.
5. The tutorial body contains no `@test` calls.
6. A smoke test (see Sub-pass B below) exercises the script for
   non-throwing completion as part of the regular test suite.
7. The rendered Markdown (`Literate.markdown(...)` output) reads as a
   single coherent narrative without requiring the reader to consult
   the test suite to follow along.

The existing regression
[`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl)
is the test-suite-side equivalence guard and is **not** removed or
modified by tutorial work — the tutorial and the test serve different
audiences.

## Sub-Passes

The tutorial ships in four sub-passes, each sized 1–3 commits per the
`PLAN.md` discipline.

- **A — Tooling scaffold.** `examples/tuning/Project.toml` (devs
  `ConstrainedMultiblob`, plus `Literate` and `CairoMakie`), tutorial
  build helper `scripts/build_examples.jl` that activates each
  tutorial's local env and runs Literate into a gitignored
  `build/examples/`. Spec edit: build-command + per-tutorial-env
  conventions in [`README.md`](README.md). No tutorial content.
- **B — Calibration half + recovered-force plot.** Implements outline
  §§1–5. Commits `data/examples/tuning/calibration/*`,
  `prescriptions_measured/body_1.h5`,
  `figures/recovered_force.png`. Adds a smoke test
  (`test/test_examples.jl` or extension of `runtests.jl`) that runs the
  script to completion at the documented problem size; non-throwing
  only — no physics assertions.
- **C — Emergent half + equivalence plot.** Implements outline §§6–7.
  Commits `data/examples/tuning/emergent/*` and
  `figures/equivalence.png`.
- **D — ParaView appendix + screenshots.** Implements outline §8.
  Commits `figures/paraview/*` and the written walkthrough. `.pvsm`
  state file is optional.

Future-body replacements (single cilium, multiple cilia) are their own
design passes against this spec; they will edit §Core Idea, §Tutorial
Outline §2, and §Acceptance Criteria as appropriate and replay sub-passes
B–D with the new body.

## Out of Scope

- Documenter.jl integration. Deferred to a separate design pass.
- Test-suite-side equivalence assertions. The tutorial demonstrates
  equivalence via plots; `test/test_calibration_emergent_loop.jl`
  remains the regression guard.
- Parameter sweeps and convergence studies. The `stokes_drag` tutorial
  (separate design pass) is the home for those patterns.
- Half-space domain and cilia model. Tracked separately in `PLAN.md`.

## References

- [`README.md`](README.md) — example-collection taxonomy and shared
  conventions.
- [`data-handling/io.md`](../data-handling/io.md) — output file format,
  §Generalised forces for the hand-off field.
- [`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
  §Reaction-Force Recovery — the `extract_prescriptions` /
  `load_prescriptions` round-trip.
- [`solver/simulation_loop.md`](../solver/simulation_loop.md) — per-step
  contract and the calibration → emergent invariant.
- [`interface/simulation_builder.md`](../interface/simulation_builder.md)
  — grouped-builder API the tutorial walks through.
- [`test/test_calibration_emergent_loop.jl`](../../test/test_calibration_emergent_loop.jl)
  — substantive ground truth; the tutorial is the prose version of
  this test.
