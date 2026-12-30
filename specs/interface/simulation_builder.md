# Simulation Builder Interface

This specification defines the user-facing top-level interface for
configuring and running a constrained-multiblob simulation. It maps the
README "Future usage" workflow onto a small set of plain-data
configuration structs and a single `run!` driver.

## Purpose

The lower-level `Simulation(workspace, mobility, integrator; ...)`
constructor and `advance_timestep!(sim, dt; ...)` entry point require the
caller to hand-wire the workspace, the saddle-point operator, the
integrator, and to drive the timestep loop manually. This is appropriate
for solver tests but not for application use. The builder interface
collapses the eleven README "Future usage" steps into four declarative
configs plus one call to `run!`.

## README Mapping

| README "Future usage" step | Lives on |
|---|---|
| 1. Domain (free space / half-space / periodic) | `PhysicsConfig.domain` keyword — selects the Green's function under the hood. Free-space and half-space are implemented; periodic is *deferred* |
| 2. Domain size | *deferred* (relevant once a parameterised domain such as periodic boxes ships) |
| 3. Number and type of solids | `PhysicsConfig.bodies` |
| 4. Initial conditions | folded into body construction (`RigidSphere`/`RigidBody` ctor args) |
| 5. Per-DOF prescription ($\dot{\boldsymbol{\psi}}$ for k-type, $\boldsymbol{Q}$ for u-type) | explicit `prescriptions::NTuple{d, AbstractPrescription}` constructor argument on each body — see [prescriptions.md](../data-handling/prescriptions.md) |
| 6. Number of blobs per solid | folded into body construction |
| 7. Mobility solver | derived from `PhysicsConfig.domain`; advanced callers may override via `PhysicsConfig.mobility` |
| 8. Preconditioner | *deferred* — saddle-point operator has no concrete need yet |
| 9. Time integration scheme | `TimeConfig.integrator` |
| 10. Timestep size, output strides, what to leave out | `TimeConfig.dt`, `IOConfig.stride`, `IOConfig.blob_stride`, `IOConfig.exclude` |
| 11. Run | `run!(sim, t_end)` |

Step 5 is the per-DOF prescription choice — for each phase DOF, the user picks either a `PrescribedPhaseVelocity(source)` (k-type) or a `PrescribedGeneralisedForce(source)` (u-type). The choice is surfaced on the body constructor as an `NTuple{d, AbstractPrescription}` argument, with the tuple position indicating the local DOF index and the tag type carrying the partition. Three user paths cover the common cases:

- **Explicit per-DOF construction** — the user assembles the tuple by hand:
  ```julia
  prescriptions = (
      PrescribedPhaseVelocity(ConstantSource(2π)),
      PrescribedGeneralisedForce(ConstantSource(0.0)),
      ...
  )
  body = RigidSphere(num_blobs, radius, x0, q0, prescriptions)
  ```
- **`default_prescriptions(body; phase_velocity = v)` / `default_prescriptions(body; generalised_force = q)`** — produce a uniform tuple. Convenient for calibration runs (all-velocity-prescribed) and passive emergent runs (all-force-prescribed at zero).
- **`load_prescriptions(path, body_parameters_dict)`** — read a prior run's `prescriptions/body_<i>.h5` file, validate body parameters, return the full reconstructed tuple. Combine with `Base.setindex` on the tuple to override selected DOFs before construction.

The full prescription API — value sources (`ConstantSource`, `AnalyticSource`, `TabulatedSource`), the per-DOF axis interface, on-disk layout, and load-time validation — lives in [prescriptions.md](../data-handling/prescriptions.md).

Periodic domains and preconditioners remain in the backlog.

## Configuration Structs

Four immutable, plain-data structs separate concerns so a caller can swap
one without touching the others. They contain no allocations and no file
handles, and may be built directly in the REPL or read from TOML/dict
input.

### `PhysicsConfig{Bodies,DomainT,MobilityT}`

- `bodies::Bodies` — `Tuple` of concrete body types. Type parameter
  preserves per-position concreteness for type-stable iteration.
- `domain::DomainT` — the `AbstractDomain` chosen, kept so the run file can
  record it ([io.md](../data-handling/io.md) §Settings); `nothing` when the
  deprecated `mobility` keyword is used.
- `mobility::MobilityT` — concrete `AbstractMobility`. Populated either
  by the `domain` constructor keyword (recommended) or by the deprecated
  `mobility` keyword (escape hatch).

#### `domain` keyword (recommended)

The `domain` keyword is the high-level selector for the hydrodynamic
domain. It accepts an `AbstractDomain` instance:

- `FreeSpace()` — unbounded $\mathbb{R}^3$. Default.
- `HalfSpace()` — wall-bounded
  $\mathbb{R} \times \mathbb{R} \times [0, \infty)$ with a no-slip
  plane at $z = 0$.

Each domain dispatches internally to the appropriate Green's-function
mobility via `_mobility_for(domain, T)`, where `T` is extracted from the
bodies' element type:

| `domain` | mobility | spec |
|---|---|---|
| `FreeSpace()` | `RPYMobility{T}()` | [mobility/free_space_rpy.md](../mobility/free_space_rpy.md) |
| `HalfSpace()` | `RPBMobility{T}()` | [mobility/half_space_rpb.md](../mobility/half_space_rpb.md) |

For the run file, a domain reports `parameters(domain)`
([io.md](../data-handling/io.md) §Settings): `FreeSpace()` gives
`"name" => "free space"`; `HalfSpace()` gives `"name" => "half space"` and
`"wall" => "no-slip plane at z = 0; fluid in z > 0"`.

Users never name the mobility type directly under this path. Future
domains (periodic boxes, FCM-style fast methods) will extend the
dispatch table without touching the public API — this is the single
supported extension point for a new kernel: add an `AbstractDomain`
subtype and its `_mobility_for` method.

#### `mobility` keyword (deprecated)

The `mobility` keyword accepts any `AbstractMobility` and bypasses the
domain dispatch:

```julia
PhysicsConfig(bodies = (b,), mobility = MyCustomMobility{Float64}())
```

It is **deprecated** (A6.7): a call emits a `Base.depwarn`, and the
recommended path for a custom kernel is an `AbstractDomain` subtype (see
above), not this keyword. It is retained only as an escape hatch for
kernels not yet wired through a domain and is subject to removal once no
such kernel remains. The lower-level positional constructor
`Simulation(workspace, mobility, integrator; ...)` is unaffected — it is
a separate solver-level entry point, not this escape hatch.

`domain` and `mobility` are **mutually exclusive**. Passing both raises
an `ErrorException` at construction (checked before the deprecation
warning, so the error path is unaffected).

### `SolverConfig{T}`

The settings of the saddle-point solver, whose meaning is in
[saddle_point_solver.md](../solver/saddle_point_solver.md).

- `relative_tolerance::T` (default `1e-6`), relative to the starting residual
- `absolute_tolerance::T` (default `0`)
- `max_iterations::Int` (default `200`)
- `restart::Int` (default `50`)

For the run file it reports `parameters(solver)`: `"method" => "GMRES"`,
`"preconditioner" => "none"`, and its four settings under the same names.

### `TimeConfig{IntegratorT,T}`

- `integrator::IntegratorT` — concrete `AbstractTimeIntegrator`.
- `dt::T` — fixed timestep size.
- `initial_time::T` — start of simulation time clock.

### `IOConfig`

Specified in [data-handling/io.md](../data-handling/io.md) §Output
Configuration: run name and directory, `stride`, `blob_stride`, `exclude`, and
`existing` (`:error`, `:replace` or `:resume`). The builder uses it as the
fourth (optional) positional argument.

The domain, the mobility, `SolverConfig` and the time integrator each report
their settings for the run file through
`parameters(component) -> Dict{String, Any}`
([io.md](../data-handling/io.md) §Settings).

## Builder Constructor

```julia
Simulation(
    physics::PhysicsConfig,
    solver::SolverConfig{T},
    time_config::TimeConfig{<:AbstractTimeIntegrator, T},
    io_config::Union{Nothing, IOConfig} = nothing;
    log::Bool = io_config !== nothing
) -> Simulation
```

The constructor:

1. Builds the workspace from `physics.bodies`.
2. Validates the initial blob configuration against the mobility (for
   `HalfSpace`, every blob at $z \geq a$ —
   [half_space_rpb.md](../mobility/half_space_rpb.md) §Validation). This runs
   before anything touches disk, so a rejected configuration leaves no run
   directory behind.
3. If `io_config` is supplied, opens a
   `SimulationWriter(io_config, physics, solver, time_config, workspace)`: it
   checks the group table and the phase-variable names, creates the run
   directory under `io_config.output_directory/io_config.simulation_name/`
   (removing an old one first for `existing = :replace`), opens
   `simulation.vtkhdf`, records the physics, numerics and output settings (and
   copies them into `metadata.toml`), and creates every dataset the run will
   append to. With
   `existing = :resume` and a run file holding a frame, it instead checks the
   configuration against the run file, opens what the run will append to, and
   cuts back what a kill left beyond the last complete frame; the bodies then
   take the last frame's state and, where the file holds it, the integrator its
   history, and the simulation starts at that frame's time and step
   ([io.md](../data-handling/io.md) §Resume).
4. If `log == true` (default when I/O is attached), creates a `StepLogger`
   named after the integrator and mobility types.
5. Constructs the saddle-point operator, `sim.system`, and its solver, `sim.solver`, which
   holds `solver` as `sim.solver.settings`.
6. Caches `time_config.dt` as `sim.dt` so `run!` does not need to re-thread it.

## `run!` Driver

```julia
run!(sim::Simulation, t_end; show_progress = true) -> Nothing
```

Behaviour:

1. If I/O is attached, records the launch in the run file (`run/launches`,
   status `"running"`). Everything after this runs inside `try`/`finally`
   (step 10), so a `run!` that fails before its first step — a zero `dt`, a
   priming solve that throws — is still a recorded launch, marked failed, and
   its run file is closed.
2. Validates `sim.dt > 0`. The legacy `Simulation(workspace, mobility,
   integrator)` constructor leaves `dt = 0` unless given one; `run!` errors
   loudly in that case and points the caller at the grouped constructor.
3. Counts the steps before taking the first one. From the start time
   $t_0$ = `sim.time[]` it takes `n_full = floor((t_end - t_0) / dt + tol)` full
   steps, then one shortened step only if the remainder
   `t_end - t_0 - n_full * dt` exceeds `tol * dt`. The tolerance is round-off
   measured in steps, `tol = max(1e-8, 4 eps(T) (|t_0| + |t_end|) / dt)` for the
   simulation's float type `T`, so an end time on the step grid up to round-off
   is reached in full steps, in `Float32` as in `Float64`, and no step shorter
   than `1e-8 * dt` is ever taken. Setting `dt = (t_end - t_0) / n` therefore
   runs exactly `n` steps, and with stride 1 the run file holds `n + 1` frames.
   A `t_end` at or before $t_0$ gives no steps: the run records its initial
   frame and completes.
4. Solves with the settings of `sim.solver.settings` and no others, as
   `advance_timestep!` does, so the settings the run file records are the ones
   every solve used. The legacy constructor gives a simulation
   `SolverConfig{T}()` unless given one.
5. If `show_progress = true`, constructs a `ProgressMeter.Progress` sized
   to the number of steps. If a logger is attached, the bar is registered on
   `sim.logger.progress` so the logger's `on_step!` advances it; otherwise
   the run-loop ticks it directly.
6. Performs the priming solve at $t_0$. If I/O is attached and the run is new,
   writes the run-start prescription records and the initial frame; a resumed
   run has both already, its last frame holding the state it starts from.
7. Takes the `n_full` full steps, each the step of `advance_timestep!`. The time at the end of step $k$ is computed from the count,
   $t_0 + k\,\Delta t$, rather than summed step by step, so round-off does not
   accumulate over a run; without a shortened step, the last full step ends
   exactly on `t_end`. Prescriptions are evaluated, and frames recorded, at
   these times. (`advance_timestep!` called directly adds `dt` to the clock.)
8. Takes the shortened final step, if any, from $t_0 + n_\text{full}\,\Delta t$
   to `t_end`. AB2's history assumes a constant `dt`, so the driver calls
   `restart_history!(sim.integrator)` before it (Euler bootstrap for that step)
   and after it (the history no longer matches `dt`, should the simulation be
   run further). Integrators without history ignore it.
9. Writes a final frame at the end time when the last step was not on the
   stride, for the body series and the blob fields alike.
10. The `finally` block finishes the progress meter, prints the logger's
    summary, and ends the launch: its status (`"completed"`, or
    `"failed: <error>"`) goes to the launch and the run, a copy of the run
    summary, read back from the run file, goes to `summary.toml`
    ([io.md](../data-handling/io.md) §Run Directory), and the writer is closed,
    even when ending the launch fails. When the run failed, an error while
    ending it is logged rather than thrown, so it never hides the error that
    ended the run. A killed run never reaches `finally`; its run file is still
    readable up to its last written batch ([io.md](../data-handling/io.md)
    §Crash safety).

## Output Directory Layout

```text
{output_directory}/{simulation_name}/
├── simulation.vtkhdf      # the run file; open this in ParaView
├── metadata.toml          # copy of the run file's settings, for reading by eye
├── summary.toml           # copy of the run summary, for reading by eye
├── log.csv                # optional per-step CSV (only when StepLogger.log_csv_path is set)
├── prescriptions/
│   └── body_<i>.h5        # one per body, written before the first timestep
└── prescriptions_measured/
    └── body_<i>.h5        # only if extract_prescriptions was run
```

Detailed layout is in [data-handling/io.md](../data-handling/io.md).

## View Workflow

ParaView opens `simulation.vtkhdf` directly (no Julia code involved, no
descriptor file, no per-frame files). The whole time series lives in that one
file. Each blob carries a `body_index`, so a `Threshold` filter isolates any
single body; a `Glyph` filter renders the blobs as spheres; each circle phase
variable (a cilium's `phase`) gives an array to colour by. The exact filter
settings, and the WSL/network-path caveat, are in
[data-handling/io.md](../data-handling/io.md) §Viewing in ParaView.

## Out of Scope

The following are tracked in the backlog and are not part of this builder:

- Periodic domains (would extend the `domain` dispatch with a
  parameterised `PeriodicBox` and a corresponding mobility).
- Preconditioner selection (would extend `SolverConfig`).
- Composite bodies (theory in
  [theory/composite-bodies/composite_bodies.md](../../theory/composite-bodies/composite_bodies.md);
  not implemented).

## References

- [data-handling/io.md](../data-handling/io.md) — I/O contract.
- [data-handling/prescriptions.md](../data-handling/prescriptions.md) — per-DOF prescription system.
- [solver/logging.md](../solver/logging.md) — observability layer.
- [solver/simulation_loop.md](../solver/simulation_loop.md) — per-step
  contract.
- [time/explicit_euler.md](../time/explicit_euler.md),
  [time/adams_bashforth_2.md](../time/adams_bashforth_2.md) — integrators.
