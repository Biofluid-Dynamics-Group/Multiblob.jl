# Step Logging and Run Summary

This specification defines the per-step observability layer attached to the
simulation as an optional callback.

## Purpose

Each call to `advance_timestep!` exposes a small set of solver and timing
quantities that are interesting to record over a run: the solver's iteration
count and final residual, whether the solve converged, the time spent in the
mobility, and the elapsed wall-clock seconds. The logging layer turns these into structured
records the user can inspect after the run, append to a CSV, or roll up
into a summary.

The logger is optional. When absent, the per-step path emits no records and
incurs no extra work beyond a single dispatch on `Nothing`.

## Core Idea

`advance_timestep!` assembles a metrics namedtuple at the end of each step
and broadcasts it to the simulation's `io` and `logger` fields via
`on_step!`. A no-op `on_step!(::Nothing, _, _)` is dispatched when the field
is `Nothing`, keeping the call site shape-stable.

The logger serves the terminal and the in-memory summary. The I/O writer
receives the same metrics and stores per-frame sums of them, together with its
own write time, in the run file ([io.md](../data-handling/io.md)
§Diagnostics), so a run's cost survives a kill.

## Per-Step Record

The record schema (`StepRecord{T}`) carries:

- `step` — 1-indexed step counter,
- `time` — simulation time *after* the step,
- `dt` — timestep size,
- `solver_iterations` — iterations of the saddle-point solve,
- `solver_residual` — its final residual norm $\|\mathbf{b} - \mathbf{A}\mathbf{x}\|$,
- `solver_converged` — whether that residual met the tolerance
  ([saddle_point_solver.md](saddle_point_solver.md) §Stopping Rule),
- `mobility_wall_clock_seconds` — accumulated wall-clock time spent inside
  `apply_mobility!`,
- `total_wall_clock_seconds` — wall-clock time spent in the entire
  `advance_timestep!`.

Recording mobility timing separately matters because `apply_mobility!` is
the dominant cost inside the solve; the pair
(`solver_iterations`, `mobility_wall_clock_seconds`) splits "slow because
the solver took more iterations" from "slow because each apply got more
expensive". A separate operator-application counter would be redundant —
each iteration corresponds to exactly one `apply_mobility!` invocation up to a
constant offset (warm-start initial residual, restart re-evaluations).

## Mobility Instrumentation

A single `Base.RefValue{UInt64}` accumulator on the simulation —
`mobility_wall_clock_ns`, next to its clock and step counter — is reset to zero
at the start of each `advance_timestep!`. The saddle-point operator
([saddle_point_operator.md](saddle_point_operator.md)) wraps its single
`apply_mobility!` call with `time_ns()` measurements that update the accumulator
at every product.

The instrumentation runs unconditionally (always-on `time_ns()` calls) so
the solve path remains single-shape; the cost is negligible relative to
even the cheapest `apply_mobility!`.

## Logger

`StepLogger{T}` holds:

- `records::Vector{StepRecord{T}}` — append-only history,
- `integrator_name`, `mobility_name` — short type names for the run summary,
- `log_csv_path` — optional path; if set, each record is also tail-written
  as a CSV row,
- `progress` — optional `ProgressMeter.Progress`; if set, each record
  advances the bar with current-time and rolling averages in `showvalues`.

`on_step!(logger, sim, metrics)` constructs a `StepRecord` from the metrics
namedtuple and pushes it.

## Run Summary

`summarise(logger)` returns a `RunSummary{T}` with totals (steps, total
wall-clock, total mobility wall-clock), averages (per-step solver iterations and
mobility seconds), `unconverged_steps` — the number of steps whose solve missed
its tolerance —, the final time, and the integrator/mobility names. `RunSummary` defines a `Base.show` method so
`println(summary)` produces a human-readable table; `run!` prints it when the
run ends. `summary.toml` is not this summary: the I/O writer copies it from the
run file ([io.md](../data-handling/io.md) §Run Directory), so it holds what the
run file records, with or without a logger.

## Terminal Progress Display

The progress meter is independent of file-based logging. It is driven by
the same `on_step!` path: when `logger.progress` is non-nothing,
`ProgressMeter.next!` is called with rolling averages of solver iterations
and mobility wall-clock seconds, the number of unconverged steps so far, the
current simulation time and the last `dt`.

The `Progress` instance is constructed by `run!` (specs/interface/simulation_builder.md)
when `show_progress = true`, sized to the number of steps `run!` counts before
its first one (specs/interface/simulation_builder.md §run! Driver).

## Performance Notes

`on_step!` for the no-op (`Nothing`) overload is a single dispatch with no
allocation. For the active overload, a single push and an optional CSV
append are the only per-step costs; the rolling averages used by the
progress meter run linearly over `logger.records` once per step, which is
acceptable at typical run lengths.

The mobility accumulators are scalar Refs — no allocation per accumulation.

## References

- [simulation_loop.md](simulation_loop.md) — where the metrics tuple is
  assembled and broadcast.
- [adams_bashforth_2.md](../time/adams_bashforth_2.md) — `step!` indexing
  convention used by the integrator dispatch in `advance_timestep!`.
- [io.md](../data-handling/io.md) — sibling callback target.
