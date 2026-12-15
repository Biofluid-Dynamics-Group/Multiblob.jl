# Tutorial: Emergent coordination of three cilia on a plane

Specification for the `emergent_cilia/` worked example. The tutorial tunes the
driving law $Q(\psi)$ from a **single** cilium on a wall, then drives **three**
cilia with that one law and lets the shared hydrodynamics coordinate them. The
cilia start out of phase; nothing imposes a relationship between their phases at
any point after $t = 0$.

## Purpose

[`tuning.md`](tuning.md) closes the calibration → measured → emergent loop for
one cilium, where the emergent run merely reproduces the calibrated beat.
[`multi_cilium_io.md`](multi_cilium_io.md) runs four cilia through the I/O path,
but under `PrescribedPhaseVelocity(ConstantSource(ω))`, so their phase offsets
are imposed and preserved exactly — the row is a kinematic travelling wave, not
a dynamical one.

This tutorial is the join: `M` cilia, one measured $Q(\psi)$, and phases free to
evolve. It shows that the coordinated state is **selected by the dynamics**, not
prescribed, by reaching the same state from two different initial conditions
approached from opposite directions.

It is not a method primer. Background is
[`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md),
§6 in particular.

## Core Idea

### One law, three cilia

Theory §6 gives the driving law of an isolated cilium,

$$Q(\psi) = \omega\, \mathbf{K}^{T}(\psi)\, \mathbf{M}^{-1}(\psi)\, \mathbf{K}(\psi),$$

and states the modelling assumption that carries the multi-cilium case: for $M$
cilia on the wall, each cilium $m$ is driven by $Q(\psi_m)$ evaluated at its
*own* phase — one scalar law shared by every cilium (identical, load-independent
cilia, Solovev and Friedrich 2022).

The tutorial measures $Q(\psi)$ exactly as [`tuning.md`](tuning.md) does, from a
single cilium, and attaches the same measured record to all three bodies.

`load_prescriptions` gates reuse on `body_parameters`, which includes
`base_position`, so the record is loaded **once** against the calibration body's
own parameter dictionary and the resulting tuple is then attached to each of the
three cilia. The gate fires on load, not on attach. That is correct rather than
evasive: the half-space is homogeneous in $x$ and $y$, so translating a cilium
along the wall leaves $Q(\psi)$ unchanged. The tutorial says so in prose.

### Why coordination is emergent

Under u-type driving the coupled system is

$$\mathbf{A}(\psi)\,\dot{\boldsymbol{\psi}} = \boldsymbol{Q}(\boldsymbol{\psi}),
\qquad A_{mn} = \mathbf{K}_m^{T}\,\mathbf{M}^{-1}\,\mathbf{K}_n .$$

The off-diagonal blocks are the hydrodynamic coupling through the shared
mobility, so $\dot{\psi}_m \neq \omega$: each cilium's phase speed is modulated
by its neighbours' flow. The phase differences therefore have their own
dynamics, and the coordinated state is a fixed structure of that dynamics.

### Geometry

Three cilia, bases on the wall along $\hat{\boldsymbol{y}}$ at
$y = 0, 10, 20$; `surface_normal` $= \hat{\boldsymbol{z}}$, `stroke_direction`
$= \hat{\boldsymbol{x}}$. The beat's third shape component is identically zero
([`bodies/fourier_cilium.md`](../bodies/fourier_cilium.md)), so each cilium stays
in its own $y = y_0$ plane and the stroke is **perpendicular to the placement
axis** — the side-by-side configuration.

Fixed parameters, and the reason each is what it is:

| parameter | value | reason |
|---|---|---|
| `filament_length` | $20$ | with `num_blobs = 8`, every node clears $z \ge a$ over the whole cycle |
| `num_blobs` | $8$ | the wall-clearance-validated pair, as in [`tuning.md`](tuning.md) |
| spacing | $10 = L/2$ | inter-cilium blob separation is a constant $10 \gg 2a$, so no overlap; close enough that coupling locks the row inside a tutorial-sized run |
| $\omega$ | $1$ | sets the time unit |
| steps per period | $60$ | measured as converged; see below |
| integrator | `ExplicitEulerIntegrator` | adequate at this step size over 60 periods |
| periods | $60$ | long enough to show the transient *and* the settled state |

The spacing is the one parameter that trades physics against runtime, and it is
the placement axis rather than the beat plane that it acts along: halving it
strengthens coupling without ever bringing blobs closer than the spacing itself.

### Time-step convergence

$60$ steps per period is not a guess. At $30$, $60$, $120$ and $240$ steps per
period, $\Delta\psi_{21}/2\pi$ at period $20$ is $0.2419$, $0.2404$, $0.2405$,
$0.2399$ — agreement to $\approx 0.002$ across an eightfold refinement, so the
trajectory is resolved and not an integration artefact.

The same refinement gives cilium 1 a 60-period mean rate of $0.9954$, $0.9946$,
$0.9945$ and $0.9944\,\omega$, converging as the step shrinks; once coordinated,
the row runs at $0.993\,\omega$. The $\approx 0.7\%$ phase-rate deficit against
an isolated cilium is **physical** (the extra viscous load of the neighbours),
not Euler error. The tutorial reports it.

### The coordinated state

From the splay start the row does not lock in phase; it settles into a
**metachronal wave** with a near-constant lag, reached through a damped
oscillation of period $\approx 14$ beats. After $\approx 40$ periods the phase
differences sit in a narrow band with a small residual modulation. The tutorial
must describe the result in those terms — a narrow band, not an exact fixed
point — because that is what the data shows.

Two emergent runs establish that the band is an attractor:

| run | initial phases | $\Delta\psi_{21}/2\pi$ at $t=0$ | $\Delta\psi_{31}/2\pi$ at $t=0$ |
|---|---|---|---|
| `emergent_splay` | $(0,\ 2\pi/3,\ 4\pi/3)$ | $0.3333$ | $0.6667$ |
| `emergent_offset` | $(0,\ 0.9,\ 1.6)$ | $0.1432$ | $0.2546$ |

They approach the band from **opposite sides** — the splay start contracts onto
it, the offset start expands onto it — which is what makes the two runs evidence
rather than repetition.

Neither initial condition may satisfy $\psi_1 = \psi_3$: the row is mirror
symmetric about the middle cilium, so that subspace is invariant and would
produce a symmetry-protected result rather than the attractor. The mirror image
of the wave is itself an attractor, reached from a reversed start; that is
recorded here but not run.

## Data and Ownership

### Source

```
examples/emergent_cilia/
├── README.md              # short overview + run instructions
├── Project.toml           # dev Multiblob + HDF5 + Literate + CairoMakie + StaticArrays
└── emergent_cilia.jl      # Literate.jl source
```

### Produced output

```
data/examples/emergent_cilia/
├── calibration/
│   ├── simulation.vtkhdf
│   ├── metadata.toml
│   ├── summary.toml
│   ├── prescriptions/body_1.h5
│   └── prescriptions_measured/body_1.h5   # the measured Q(ψ)
├── emergent_splay/
│   ├── simulation.vtkhdf                  # the ParaView subject
│   ├── metadata.toml
│   ├── summary.toml
│   └── prescriptions/body_{1,2,3}.h5
├── emergent_offset/
│   └── ...                                # same shape
└── figures/
    ├── phase_differences.png
    ├── phase_plane.png
    └── coordination_snapshots.png
```

Nothing under `data/` is committed except the figures — `.gitignore` excludes
`*.vtkhdf` and `*.h5` ([`README.md`](README.md) §Regeneration policy).

`initial_phase` is **not** part of `body_parameters`, so the run's parameters do
not record the per-cilium initial phases. They are frame 1 of each cilium's
`phase_state`, which the run file always records.

### Output configuration

Both emergent runs write at `stride = 4`, giving $901$ frames over $60$ periods
— $15$ frames per beat, smooth enough for video, in a run file of about a
megabyte — and leave out the phase
velocities, generalised forces, blob velocities and blob forces
(`IOConfig(exclude = ...)`): neither figure nor the video needs them, and they
would roughly triple the run file. What remains is the phase state, the blob
positions, and the `phase` colouring array
([`data-handling/io.md`](../data-handling/io.md) §Colouring), which the run file
adds because a cilium's `phase` is a circle variable. It is what makes the video
legible — each blob carries its own cilium's wrapped phase, so coordination is
the moment the three colours stop differing.

## Tutorial Outline

1. **Setup.** Beat, geometry, the parameter table above, and why the stroke is
   perpendicular to the placement axis.
2. **Calibrate one cilium.** k-type $\dot{\psi} = \omega$, one period,
   `HalfSpace()`.
3. **Measure $Q(\psi)$.** `extract_prescriptions` over `PhaseStateAxis{1}()`,
   then `load_prescriptions` against the calibration body's parameters. The
   one-law-three-cilia paragraph lives here.
4. **Run three cilia out of phase.** The splay run, then the offset run.
5. **Coordination figures.** `phase_differences.png` (the result),
   `phase_plane.png` (the attractor), `coordination_snapshots.png` (the row).
6. **In ParaView.** The render recipe, including the wall.

## Required Interface

The tutorial uses only these exported names:

```
Cilium, fulford_blake_beat, body_parameters,
PrescribedPhaseVelocity, PrescribedGeneralisedForce, ConstantSource,
PhaseStateAxis, extract_prescriptions, load_prescriptions,
PhysicsConfig, SolverConfig, TimeConfig, IOConfig, HalfSpace,
ExplicitEulerIntegrator, Simulation, run!, blob_series
```

and reads everything else from the run file's documented layout with HDF5.jl. If
a future revision needs a name not on this list, that name must be exported
first, in a separate pass.

## Viewing in ParaView

The wall has **no geometry in the run file**. `HalfSpace()` is a domain
selector; the no-slip plane enters through the RPB image system and is never
discretised, so there is nothing to write. It is added in ParaView as a `Plane`
source. The tutorial prints the run's actual $x$ and $y$ extrema so the reader
can size it, and the README quotes concrete values from a real run.

The recipe, in full:

1. Open `emergent_splay/simulation.vtkhdf`.
2. Representation **Point Gaussian**, `Gaussian Radius = 1`,
   `Shader Preset = Sphere`: the blobs at their true radius
   ([`data-handling/io.md`](../data-handling/io.md) §Blobs at their true radius).
3. Colour by `phase` with a **cyclic** colourmap, range rescaled to
   $[0, 2\pi]$. A sequential map puts a false discontinuity at the wrap.
4. `Sources → Plane` at $z = 0$ spanning the printed extrema, Surface
   representation, grey, opacity $\approx 0.4$.
5. Optional: `Threshold` on `body_index` to isolate one cilium.

ParaView on Windows cannot open an HDF5 file over a WSL path — it fails at
`REQUEST_DATA_OBJECT`, which looks exactly like a malformed file. Copy the run
directory to the Windows filesystem first
([`data-handling/io.md`](../data-handling/io.md) §Viewing in ParaView).

## Acceptance Criteria

1. The tutorial runs end-to-end from a clean environment in under a minute, via
   `julia scripts/build_examples.jl emergent_cilia`, exit status zero.
2. The produced tree matches §Produced output.
3. Both emergent runs are driven by the **same** measured record, loaded once;
   no run prescribes a phase velocity.
4. Over the last 20 periods of each emergent run, $\Delta\psi_{21}/2\pi$ lies
   within $[0.19, 0.27]$ and $\Delta\psi_{31}/2\pi$ within $[0.35, 0.43]$.
   *Measured:* settled means $(0.2276, 0.3958)$ for `emergent_splay` and
   $(0.2265, 0.3972)$ for `emergent_offset`.
5. The two runs' settled means agree to within $0.005$ (units of $2\pi$) in both
   $\Delta\psi_{21}$ and $\Delta\psi_{31}$, and the two runs enter the band from
   opposite directions. *Measured:* $0.0011$ and $0.0014$, from starts of
   $(0.3333, 0.6667)$ and $(0.1432, 0.2546)$ — one above the band, one below.
6. `phase_differences.png` shows both runs' phase differences against time, with
   the band marked, over a shared axis. `phase_plane.png` shows both
   trajectories converging on the same region of the
   $(\Delta\psi_{21}, \Delta\psi_{31})$ plane.
7. Each emergent `simulation.vtkhdf` carries a `phase` point array, finite on
   every blob, valued in $[0, 2\pi)$.
8. Each emergent `simulation.vtkhdf` is under 1.2 MB. *Measured:* 1.09 MB at
   $901$ frames (2026-12-15; 936 KB before the run file gained per-frame
   diagnostics and step numbers) — the margin is thin, so raising `n_periods` or
   lowering `stride` requires re-checking this rather than assuming headroom.
9. The tutorial body contains no `@test` calls. The physics regression is
   [`test/test_emergent_cilia_coupling.jl`](../../test/test_emergent_cilia_coupling.jl).

## Out of Scope

- **Wall geometry in the output.** Prose-only by decision; see §Viewing in
  ParaView. A domain-geometry exporter remains a candidate, and is the natural
  companion to a ParaView `.pvsm` state file.
- **The mirror attractor.** Recorded in §The coordinated state, not run.
- **More than three cilia, and metachronal-wavelength analysis.** Kymographs and
  wave-speed extraction belong to phase space-time tooling planned for a
  cilia-specific sister package.
- **Beat-cycle wall clearance over the free phase evolution.** The RPB guard
  checks the initial configuration only; the chosen $(L, \texttt{num\_blobs})$
  pair is the validated one, and a phase-grid sweep is tracked separately.

## References

- [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
  §6 — the driving law and the shared-$Q$ assumption.
- [`tuning.md`](tuning.md) — the single-cilium loop this builds on.
- [`multi_cilium_io.md`](multi_cilium_io.md) — the imposed-offset contrast.
- [`data-handling/io.md`](../data-handling/io.md) §Colouring, §Viewing in
  ParaView.
- [`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
  §Reaction-Force Recovery.
