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
| 1. Domain (free space / half-space / periodic) | *deferred* — only free-space exists today |
| 2. Domain size | *deferred* (only relevant once domains are introduced) |
| 3. Number and type of solids | `PhysicsConfig.bodies` |
| 4. Initial conditions | folded into body construction (`RigidSphere`/`RigidBody` ctor args) |
| 5. Per-DOF prescription ($\dot{\boldsymbol{\psi}}$ for k-type, $\boldsymbol{Q}$ for u-type) | explicit `prescriptions::NTuple{d, AbstractPrescription}` constructor argument on each body — see [prescriptions.md](../data-handling/prescriptions.md) |
| 6. Number of blobs per solid | folded into body construction |
| 7. Mobility solver | `PhysicsConfig.mobility` |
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

Domain and preconditioner remain in the backlog.

## Configuration Structs

Four immutable, plain-data structs separate concerns so a caller can swap
one without touching the others. They contain no allocations and no file
handles, and may be built directly in the REPL or read from TOML/dict
input.

### `PhysicsConfig{Bodies,MobilityT}`

- `bodies::Bodies` — `Tuple` of concrete body types. Type parameter
  preserves per-position concreteness for type-stable iteration.
- `mobility::MobilityT` — concrete `AbstractMobility`.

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
2. Constructs the saddle-point operator.
3. If `io_config` is supplied, opens an `HDFXDMFWriter` (creates the run
   directory under `io_config.output_directory/io_config.simulation_name/`,
   opens `simulation.h5`, creates extendable datasets per
   `io_config.fields`).
4. If `log == true` (default when I/O is attached), creates a `StepLogger`
   named after the integrator and mobility types.
5. Caches `time_config.dt` as `sim.dt` and `solver` as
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
   writes `summary.toml` next to the HDF5 file, and closes the writer.

## Output Directory Layout

```
{output_directory}/{simulation_name}/
├── simulation.h5
├── simulation.xmf
├── metadata.toml      # date, host, parameters, integrator, mobility
├── summary.toml       # totals/averages from the run summary
└── log.csv            # optional per-step CSV (only when StepLogger.log_csv_path is set)
```

Detailed layout is in [data-handling/io.md](../data-handling/io.md).

## View Workflow

ParaView opens `simulation.xmf` directly (no Julia code involved). Each
frame appears as a `Polyvertex` topology with the selected fields attached
as `Attribute`s. The XDMF references slabs of the chunked HDF5 datasets,
so the file can be explored without copying data.

## Out of Scope

The following are tracked in the backlog and are not part of this builder:

- Half-space and periodic domains (would land as a `DomainConfig` that
  augments `PhysicsConfig`).
- Preconditioner selection (would extend `SolverConfig`).
- Composite bodies (theory in
  [theory/composite-bodies/composite_bodies.md](../../theory/composite-bodies/composite_bodies.md)
  is currently a TODO stub).

## References

- [data-handling/io.md](../data-handling/io.md) — I/O contract.
- [data-handling/prescriptions.md](../data-handling/prescriptions.md) — per-DOF prescription system.
- [solver/logging.md](../solver/logging.md) — observability layer.
- [solver/simulation_loop.md](../solver/simulation_loop.md) — per-step
  contract.
- [time/explicit_euler.md](../time/explicit_euler.md),
  [time/adams_bashforth_2.md](../time/adams_bashforth_2.md) — integrators.
