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
| 10. Timestep size, output stride, output fields | `TimeConfig.dt`, `IOConfig.stride`, `IOConfig.fields` |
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

### `PhysicsConfig{Bodies,MobilityT}`

- `bodies::Bodies` — `Tuple` of concrete body types. Type parameter
  preserves per-position concreteness for type-stable iteration.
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

GMRES tolerances and limits.

- `gmres_reltol::T` (default `1e-6`)
- `gmres_abstol::T` (default `0`)
- `gmres_maxiter::Int` (default `200`)
- `gmres_restart::Int` (default `50`)

### `TimeConfig{IntegratorT,T}`

- `integrator::IntegratorT` — concrete `AbstractTimeIntegrator`.
- `dt::T` — fixed timestep size.
- `initial_time::T` — start of simulation time clock.

### `IOConfig{N}`

Already specified in [data-handling/io.md](../data-handling/io.md). The
builder uses it as the fourth (optional) positional argument.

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
3. If `io_config` is supplied, opens a `SimulationWriter` (creates the run
   directory under `io_config.output_directory/io_config.simulation_name/`,
   opens `simulation.vtkhdf`, creates extendable datasets per
   `io_config.fields`).
4. If `log == true` (default when I/O is attached), creates a `StepLogger`
   named after the integrator and mobility types.
5. Constructs the saddle-point operator.
6. Caches `time_config.dt` as `sim.dt` and `solver` as
   `sim.solver_config` so `run!` does not need to re-thread them.

## `run!` Driver

```julia
run!(sim::Simulation, t_end; show_progress = true, gmres_overrides...) -> Nothing
```

Behaviour:

1. Validates `sim.dt > 0`. The legacy `Simulation(workspace, mobility,
   integrator)` constructor leaves `dt = 0`; `run!` errors loudly in that
   case and points the caller at the grouped constructor.
2. Computes `n_steps_total = ceil((t_end - sim.time[]) / sim.dt)`.
3. Resolves GMRES kwargs as `merge(sim.solver_config, gmres_overrides)`.
4. If `show_progress = true`, constructs a `ProgressMeter.Progress` sized
   to `n_steps_total`. If a logger is attached, the bar is registered on
   `sim.logger.progress` so the logger's `on_step!` advances it; otherwise
   the run-loop ticks it directly.
5. If I/O is attached, writes `metadata.toml` and the initial frame at
   `t = sim.time[]`.
6. Loops `advance_timestep!(sim, sim.dt; gmres_kwargs...)` until
   `sim.time[] >= t_end - sim.dt / 2`.
7. If a remainder less than `sim.dt` is left, takes a single truncated
   final step. AB2's history is invalidated under variable `dt`; the
   driver calls `restart_history!(sim.integrator)` to drop AB2 back to
   Euler bootstrap for that step.
8. In `finally`: finishes the progress meter, prints the run summary,
   writes `summary.toml` next to the store, and closes the writer, so a
   failed run releases its file handle — hence the `finally`. The store does
   not depend on it: its index is complete on disk after every frame
   ([io.md](../data-handling/io.md) §Crash safety).

## Output Directory Layout

```
{output_directory}/{simulation_name}/
├── simulation.vtkhdf      # the canonical store; open this in ParaView
├── metadata.toml          # date, parameters, integrator, mobility
├── summary.toml           # totals/averages from the run summary
├── log.csv                # optional per-step CSV (only when StepLogger.log_csv_path is set)
├── prescriptions/
│   └── body_<i>.h5        # one per body, written before the first timestep
└── prescriptions_measured/
    └── body_<i>.h5        # only if extract_prescriptions was run
```

`export_hdf5(run_directory)` optionally adds `simulation.h5`, a plain-array
copy for tools that want contiguous `(3, n_blobs, n_frames)` arrays.

Detailed layout is in [data-handling/io.md](../data-handling/io.md).

## View Workflow

ParaView opens `simulation.vtkhdf` directly (no Julia code involved, no
descriptor file, no per-frame files). The whole time series lives in that one
file. Each blob carries a `body_id`, so a `Threshold` filter isolates any
single body; a `Glyph` filter renders the blobs as spheres. The exact filter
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
