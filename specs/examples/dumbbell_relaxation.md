# Tutorial: Dumbbell Relaxation

This specification defines the `dumbbell_relaxation` tutorial: two
`BeadSpringDumbbell` bodies relaxing in their self-generated Stokes flow, with
the simulated spring lengths validated against the closed-form isolated-dumbbell
relaxation ODE and the residual deviation exhibited as the hydrodynamic
interaction between the two bodies.

Tutorial source: [`examples/dumbbell_relaxation/`](../../examples/dumbbell_relaxation/).
Taxonomy and conventions: [`README.md`](README.md).

## Purpose

The first dynamical body ([`bodies/bead_spring_dumbbell.md`](../bodies/bead_spring_dumbbell.md))
ships with test-suite regressions but no user-facing walkthrough. This tutorial
demonstrates the passive-body workflow end-to-end on the public API:

- constructing dumbbells (spring parameters, off-axis initial directions,
  stretched and compressed initial lengths),
- a multi-body free-space simulation via the grouped-builder API with no
  prescribed forcing — motion driven entirely by each body's elastic energy,
- reading the per-body phase-state time series (`:phase_state`) back from
  `simulation.h5`,
- plot-led physical validation against theory
  ([`theory/dynamical-bodies/bead_spring_dumbbell.md`](../../theory/dynamical-bodies/bead_spring_dumbbell.md) §7).

## Core Idea

A free dumbbell relaxes along the scalar ODE

$$
\dot{l} = -2 k (l - l_0)\left(\mu_{\text{self}} - \mu_\parallel(l)\right),
$$

with stationary midpoint and constant direction (theory note §7). Two
dumbbells at finite separation are *not* isolated: each one's relaxation flow
weakly strains the other. The tutorial makes both facts visible in one figure:
the simulated $l(t)$ curves track the isolated-dumbbell ODE closely, and the
deviation $|l(t) - l_{\text{ODE}}(t)|$ — orders of magnitude above the solver
tolerance — *is* the hydrodynamic interaction.

## Data and Ownership

### Source

```
examples/dumbbell_relaxation/
├── README.md
├── Project.toml               # dev Multiblob + CairoMakie, HDF5, Literate, StaticArrays
├── Manifest.toml
└── dumbbell_relaxation.jl     # Literate.jl source
```

### Produced output (committed)

```
data/examples/dumbbell_relaxation/
├── relaxation/                # single simulation directory (run! output)
│   ├── simulation.h5          # :phase_state + :blob_positions
│   ├── simulation.xmf
│   ├── metadata.toml
│   ├── summary.toml
│   ├── prescriptions/
│   └── paraview/              # simulation.pvd + per-frame .vtp
└── figures/
    ├── relaxation.png         # l(t) + isolated-ODE overlays; deviation panel
    └── elastic_energy.png     # U(t) decay, log scale
```

## Physical Setup

Nondimensional free-space units (`a = μ = 1`, RPY — [`theory/mobility/rpy.md`](../../theory/mobility/rpy.md) §2):

- **Dumbbell A (stretched):** $k = 5$, $l_0 = 3$, $l(0) = 4.5$, direction
  $(1,1,1)/\sqrt{3}$, first bead at the origin. Relaxation time
  $\tau_A = 1/(2k(\mu_{\text{self}} - \mu_\parallel(l_0))) \approx 3.5$.
- **Dumbbell B (compressed):** $k = 8$, $l_0 = 3$, $l(0) = 2.2$, direction
  $\hat{\boldsymbol{x}}$, first bead at $(0, 12, 0)$. $\tau_B \approx 2.2$.
- Every bead separation stays $> 2a$ for the whole run, so the far-field RPY
  branch (and the closed-form $\mu_\parallel$) applies throughout.
- All 14 DOFs carry the default all-u-type zero prescription: fully passive.
- Explicit Euler, $\Delta t = 0.02$, $t_{\text{end}} = 14 \approx 4\tau_A$,
  output stride 2 (~350 frames; `simulation.h5` well under the 1 MB budget).
- GMRES relative tolerance $10^{-10}$, so the deviation panel's floor is set
  by physics (hydrodynamic coupling), not solver error.

The isolated-dumbbell reference integrates the §7 scalar ODE with the *same*
explicit Euler scheme and step, with $\mu_{\text{self}} = 1/(6\pi)$ and
$\mu_\parallel(r) = (1 - 2/(3r^2))/(4\pi r)$ written inline from
[`theory/mobility/rpy.md`](../../theory/mobility/rpy.md) §2 — the tutorial does
not call the production kernel to build its own reference.

## Tutorial Outline

1. **Setup** — physical picture, phase DOFs $(\boldsymbol{v}_1,
   \boldsymbol{\omega}, \dot{l})$, pointer to the theory note.
2. **Constructing the dumbbells** — parameters, initial stretch/compression,
   off-axis directions; note the all-u-type zero default (passive body).
3. **Building and running the simulation** — `PhysicsConfig` /
   `SolverConfig` / `TimeConfig` / `IOConfig` with
   `fields = (:phase_state, :blob_positions)`; `run!`; ParaView pointer
   (`simulation.pvd`, Glyph filter).
4. **Reading the phase-state series** — the flat `(Σ phase_state_count,
   n_frames)` layout; per-body row blocks (A: rows 1–8, B: rows 9–16;
   `l` at rows 8 and 16 per
   [`bodies/bead_spring_dumbbell.md`](../bodies/bead_spring_dumbbell.md)
   §Phase State Packing).
5. **Isolated-dumbbell reference** — Euler-integrate the §7 ODE on the
   simulation's time grid.
6. **Relaxation figure** — $l(t)$ for both dumbbells with dashed same-colour
   isolated-ODE overlays; second panel: $|l - l_{\text{ODE}}|$ on a log axis,
   read as the hydrodynamic-interaction signal.
7. **Elastic energy figure** — $U_i(t) = \tfrac{1}{2}k_i(l_i - l_{0,i})^2$
   per dumbbell on a log axis: monotone decay (the fluid dissipates the
   spring energy; $\mathrm{d}U/\mathrm{d}t = -\mathbf{\Lambda}^T \mathbf{M}
   \mathbf{\Lambda} \le 0$).

## Required Interface

Public API only: `BeadSpringDumbbell`, `PhysicsConfig(domain = FreeSpace())`,
`SolverConfig`, `TimeConfig`, `ExplicitEulerIntegrator`, `IOConfig`,
`Simulation`, `run!`, plus `HDF5.h5open` for read-back and `CairoMakie` for
figures. No solver internals, no test helpers.

## Acceptance Criteria

1. Runs to completion via `scripts/build_examples.jl dumbbell_relaxation`.
2. `data/examples/dumbbell_relaxation/relaxation/simulation.h5` ≪ 1 MB.
3. `relaxation.png`: both $l(t)$ curves visibly relax monotonically to their
   resting lengths and visually overlay their isolated-ODE references; the
   deviation panel sits well above $10^{-10}$ (interaction, not solver noise)
   and well below the $|l - l_0|$ scale (isolated ODE is a good model).
4. `elastic_energy.png`: monotone decay for both dumbbells.
5. Quantitative physics assertions stay in
   [`test/test_bead_spring_dumbbell.jl`](../../test/test_bead_spring_dumbbell.jl);
   the tutorial demonstrates, the test suite regresses.

## Out of Scope

- Active (prescribed) dumbbell forcing and the calibration → emergent
  round-trip on $\dot{l}$ — unvalidated for this body by decision
  ([`bodies/bead_spring_dumbbell.md`](../bodies/bead_spring_dumbbell.md)
  §Prescribed Data).
- Imposed background flow (no ambient-flow term exists; separate backlog item).
- Wall-bounded (half-space) dumbbells.
- Parameter sweeps and the general phase-storage schema / $\psi(t)$ accessor
  (Track I design item; this tutorial reads the existing flat
  `:phase_state` layout directly).

## References

- [`theory/dynamical-bodies/bead_spring_dumbbell.md`](../../theory/dynamical-bodies/bead_spring_dumbbell.md) — §7 relaxation ODE.
- [`theory/mobility/rpy.md`](../../theory/mobility/rpy.md) §2 — mobility factors.
- [`bodies/bead_spring_dumbbell.md`](../bodies/bead_spring_dumbbell.md) — body contract.
- [`data-handling/io.md`](../data-handling/io.md) — `:phase_state` output layout.
- [`README.md`](README.md) — tutorial taxonomy and build pipeline.
