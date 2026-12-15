# Tutorial: Tuning the Fulford & Blake beat

Specification for the `tuning/` worked example. The tutorial tunes a **cilium**
— a prescribed-shape filament attached to a wall, whose body-frame shape is the
Fulford & Blake beat — via the **calibration → emergent** round-trip over the
beat *phase*: a first simulation drives the beat at a constant phase rate and
records the generalised force $Q(\psi)$ that sustains it; a second simulation
prescribes $Q(\psi)$ and recovers the same beat. The recorded $Q(\psi)$ is the
intrinsic driving law of the cilium.

This is the first entry in the example collection (see [`README.md`](README.md)
for the taxonomy).

## Purpose

The package supports a closed calibration → measured → emergent loop end to end
over an intrinsic phase axis (see
[`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
§Reaction-Force Recovery and
[`bodies/fourier_cilium.md`](../bodies/fourier_cilium.md)
§Phase-Axis Calibration Support). The canonical regression for the cilium loop
is
[`test/test_cilium_calibration_emergent.jl`](../../test/test_cilium_calibration_emergent.jl),
which asserts equivalence within GMRES-residual tolerances. That test is
structured for the test runner, not for a reader. This tutorial is the prose
version: the same workflow, written so a user familiar with the
constrained-multiblob method and the Fourier-beat cilium can follow it
end-to-end and adapt it to their own body.

The tutorial is **not** a method primer. It points at [`theory/`](../../theory/)
and [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
for background and focuses on the workflow.

## Core Idea

A `Cilium` body is built from the Fulford & Blake beat
(`fulford_blake_beat`) and attached to the no-slip wall at the origin, with its
surface normal along $\hat{\boldsymbol{z}}$ and its stroke direction along
$\hat{\boldsymbol{x}}$, so the beat sweeps in the $x$–$z$ plane. `filament_length`
and `num_blobs` are chosen so every blob clears the wall ($z \ge a$) across the
whole cycle.

The **calibration** simulation prescribes the single phase DOF (k-type) at a
constant rate $\dot{\psi} = \omega$ and runs one full period on the half-space
wall (`domain = HalfSpace()`), recording the blob positions, the phase state
$\psi(t)$, and the generalised force $Q$. Because $\psi = \omega t$ advances
linearly, the tutorial calls `extract_prescriptions` with
`axes = (PhaseStateAxis{1}(),)` to recover $Q$ as a **periodic** function of the
phase, $Q(\psi)$, written to disk as a measured prescription record.

The **emergent** simulation is a fresh `Cilium` of identical geometry, but the
phase DOF is now u-type: it loads $Q(\psi)$ via `load_prescriptions` and the
phase velocity is solved from the dynamics. For a single cilium this reproduces
the calibrated beat. The tutorial plots $Q(\psi)$ (the tuning output), the
beating filament over one cycle, and a calibration-vs-emergent equivalence
check.

## Data and Ownership

### Source

```
examples/tuning/
├── README.md           # short overview + run instructions
├── Project.toml        # dev Multiblob + Literate + CairoMakie
└── tuning.jl           # Literate.jl source
```

### Produced output

```
data/examples/tuning/
├── calibration/
│   ├── simulation.vtkhdf
│   ├── metadata.toml
│   ├── summary.toml
│   ├── prescriptions/
│   │   └── body_1.h5             # run-start serialised prescriptions
│   └── prescriptions_measured/
│       └── body_1.h5             # output of extract_prescriptions: Q(ψ)
├── emergent/
│   ├── simulation.vtkhdf
│   ├── metadata.toml
│   ├── summary.toml
│   └── prescriptions/
│       └── body_1.h5
└── figures/
    ├── driving_force.png    # tuned Q(ψ) over the beat phase
    ├── beating_cilium.png   # filament shapes over one cycle (x–z)
    └── equivalence.png      # calibration vs emergent tip trajectory
```

The per-run `prescriptions/body_<i>.h5` files are the run-start serialisation
written automatically by `run!`. The `prescriptions_measured/body_1.h5` file is
the *recovered* periodic $Q(\psi)$ written by `extract_prescriptions`. Figures
are produced by the tutorial itself.

Per the collection-wide constraint in [`README.md`](README.md) §Commit Policy,
the tutorial sizes its problem so each `simulation.vtkhdf` ≪ 1 MB. Run outputs
are not committed, only figures ([`data/README.md`](../../data/README.md)); the
source script and this spec are the primary deliverables.

## Tutorial Outline

The literate script is structured as seven sections. Each section is one or more
`# ...` prose blocks followed by the code it explains.

1. **The beat and the cilium.** Frame the round-trip and build
   `fulford_blake_beat(T)` and the wall-attached `Cilium` (base on the wall,
   normal $\hat{\boldsymbol{z}}$, stroke $\hat{\boldsymbol{x}}$). Note the wall
   clearance constraint on `filament_length` / `num_blobs`.
2. **The calibration run.** k-type $\dot{\psi} = \omega$, `domain =
   HalfSpace()`, one period `t_end = 2π/ω`; the run file records, among the
   rest, the blob positions, the phase state and the generalised forces. Output
   to `data/examples/tuning/calibration/`.
3. **Extracting the driving force over the phase.**
   `extract_prescriptions(run_directory, 1, params; axes = (PhaseStateAxis{1}(),))`
   returns the path of the prescriptions file it writes; `load_prescriptions`
   then yields an `NTuple{1, PrescribedGeneralisedForce}` backed by a periodic
   phase source.
4. **The forcing over the phase.** A Makie plot of the recovered $Q(\psi)$ on a
   fine phase grid, overlaid with the calibration samples. Saved to
   `figures/driving_force.png`. This figure is the *tuning output*.
5. **The emergent run.** A fresh `Cilium` of identical geometry driven by the
   prescribed $Q(\psi)$ (u-type). Output to `data/examples/tuning/emergent/`.
6. **Visualising the beating cilium.** The filament (base + node positions) in
   the $x$–$z$ plane at several phases across one cycle, coloured by phase.
   Saved to `figures/beating_cilium.png`.
7. **Equivalence of calibration and emergent.** The cilium tip trajectory
   ($x$ and $z$ vs time) overlaid for the two runs. Saved to
   `figures/equivalence.png`. The figure *is* the demonstration; the tutorial
   states no `@test`. The test-suite-side guard is
   [`test/test_cilium_calibration_emergent.jl`](../../test/test_cilium_calibration_emergent.jl).

## Required Interface

The tutorial exercises only public exports from
[`src/Multiblob.jl`](../../src/Multiblob.jl). The required surface is:

- Bodies / beats: `Cilium`, `fulford_blake_beat`.
- Orientation: `SVector`-based construction (no `Orientation` needed directly).
- Domain: `HalfSpace` (→ `RPBMobility`).
- Prescriptions: `PrescribedPhaseVelocity`, `PrescribedGeneralisedForce`,
  `ConstantSource`, `TabulatedSource`, `PhaseStateAxis`, `evaluate`,
  `body_parameters`.
- Builder + driver: `PhysicsConfig`, `SolverConfig`, `TimeConfig`, `IOConfig`,
  `Simulation`, `run!`.
- Integrator: `ExplicitEulerIntegrator`.
- I/O helpers: `extract_prescriptions`, `load_prescriptions`, `blob_series`;
  everything else is read from the run file's documented layout with HDF5.jl.

If a future revision needs a name not on this list, that name must be exported
first (separate pass), not introduced unannounced by the tutorial.

## Acceptance Criteria

The tutorial is considered shipped when:

1. `examples/tuning/tuning.jl` runs to completion from a clean clone with
   `julia --project=examples/tuning` and produces every artefact in §Data and
   Ownership.
2. Each `simulation.vtkhdf` is ≪ 1 MB.
3. `figures/driving_force.png` shows the recovered $Q(\psi)$ (a periodic curve
   through the calibration samples) with axes and labels.
4. `figures/beating_cilium.png` shows the filament shapes over one cycle rooted
   on the wall, coloured by phase.
5. `figures/equivalence.png` shows calibration and emergent tip trajectories
   overlaid with a visibly negligible difference, with axes, labels, and a
   legend.
6. The tutorial body contains no `@test` calls.
7. The rendered narrative reads coherently without consulting the test suite.

The regression
[`test/test_cilium_calibration_emergent.jl`](../../test/test_cilium_calibration_emergent.jl)
is the test-suite-side equivalence guard and is **not** replaced by tutorial
work — the tutorial and the test serve different audiences.

## Out of Scope

- Multi-cilium interaction and metachronal waves: see
  [`emergent_cilia.md`](emergent_cilia.md).
- ParaView walkthrough + screenshots. Deferred (Track I / TUT-D); the runtime
  VTK output still ships.
- Documenter.jl integration. Deferred to a separate design pass.
- Parameter sweeps and convergence studies. The `stokes_drag` tutorial is the
  home for those patterns.

## References

- [`README.md`](README.md) — example-collection taxonomy and shared conventions.
- [`bodies/fourier_cilium.md`](../bodies/fourier_cilium.md) — the cilium body
  and its phase-axis calibration support.
- [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
  — the beat, attachment, kinematics, and tuning.
- [`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
  §Reaction-Force Recovery — the `extract_prescriptions` / `load_prescriptions`
  round-trip.
- [`interface/simulation_builder.md`](../interface/simulation_builder.md) —
  grouped-builder API the tutorial walks through.
- [`test/test_cilium_calibration_emergent.jl`](../../test/test_cilium_calibration_emergent.jl)
  — substantive ground truth; the tutorial is the prose version of this test.
