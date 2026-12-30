"""
    StepRecord{T}

One row of per-step observability data — specs/solver/logging.md.

Captures both solver metrics (iterations, final residual and whether the
solve met its tolerance) and the mobility-specific wall-clock time, so the
user can distinguish steps that grew slow because the solver needed more
iterations from steps that grew slow because each mobility apply took longer.
"""
struct StepRecord{T<:AbstractFloat}
    step::Int
    time::T
    dt::T
    solver_iterations::Int
    solver_residual::T
    solver_converged::Bool
    mobility_wall_clock_seconds::Float64
    total_wall_clock_seconds::Float64
end

"""
    StepLogger{T} <: AbstractStepLogger

Append-only log of per-step records, plus integrator/mobility metadata.

The optional `log_csv_path` (set by `run!` when an `IOConfig` is attached)
causes each appended record to be tail-written as a CSV row in addition to
being kept in memory. The optional `progress` field carries a
`ProgressMeter.Progress` instance when terminal progress is requested by
`run!`.
"""
mutable struct StepLogger{T<:AbstractFloat}
    records::Vector{StepRecord{T}}
    integrator_name::String
    mobility_name::String
    log_csv_path::Union{Nothing,String}
    # Lazily opened on the first `on_step!` when `log_csv_path` is set, so a
    # single file handle services every row. Closed by `Base.close(logger)`
    # — `run!` wraps that in its `finally`.
    csv_io::Union{Nothing,IOStream}
    progress::Union{Nothing,ProgressMeter.Progress}
    # Running totals kept in lock-step with `records`. Carrying them on the
    # logger collapses the per-step cost of progress-bar averages and run
    # summaries from O(n) (scan all records) to O(1) (one increment).
    sum_solver_iterations::Int
    unconverged_steps::Int
    sum_mobility_wall_clock_seconds::Float64
    sum_total_wall_clock_seconds::Float64
end

"""
    StepLogger{T}(; integrator_name="", mobility_name="") -> StepLogger{T}

Construct an empty logger. `integrator_name` and `mobility_name` are filled
in by `run!` from the simulation it owns; callers driving `advance_timestep!`
directly may set them by hand.
"""
function StepLogger{T}(;
    integrator_name::AbstractString = "",
    mobility_name::AbstractString = "",
    log_csv_path::Union{Nothing,AbstractString} = nothing,
    progress::Union{Nothing,ProgressMeter.Progress} = nothing
) where {T<:AbstractFloat}
    return StepLogger{T}(
        StepRecord{T}[], String(integrator_name), String(mobility_name),
        log_csv_path === nothing ? nothing : String(log_csv_path),
        nothing,
        progress,
        0, 0, 0.0, 0.0
    )
end

const _STEP_LOG_CSV_HEADER = (
    "step,time,dt,solver_iterations,solver_residual,solver_converged," *
    "mobility_wall_clock_seconds,total_wall_clock_seconds"
)

function _ensure_csv_open!(logger::StepLogger)
    logger.csv_io === nothing || return logger.csv_io
    path = logger.log_csv_path
    path === nothing && return nothing
    # Truncate-on-open: a fresh `run!` starts with a fresh CSV. The header is
    # always written so the file is self-describing.
    io = open(path, "w")
    println(io, _STEP_LOG_CSV_HEADER)
    logger.csv_io = io
    return io
end

function _write_csv_row!(io::IO, record::StepRecord)
    println(io,
        record.step, ",", record.time, ",", record.dt, ",",
        record.solver_iterations, ",", record.solver_residual, ",",
        record.solver_converged, ",",
        record.mobility_wall_clock_seconds, ",",
        record.total_wall_clock_seconds
    )
    return nothing
end

"""
    close(logger::StepLogger) -> Nothing

Close the optional CSV log file if one was opened. Idempotent. Called from
`run!`'s `finally` block alongside the I/O writer close.
"""
function Base.close(logger::StepLogger)
    if logger.csv_io !== nothing
        close(logger.csv_io)
        logger.csv_io = nothing
    end
    return nothing
end

"""
    on_step!(logger::StepLogger, sim, metrics) -> Nothing

Append a `StepRecord` from the metrics namedtuple. Optionally tail-writes
the record to the CSV log file and, if a `ProgressMeter.Progress` is
attached, advances the bar with average values in `showvalues`.
"""
function on_step!(
    logger::StepLogger{T},
    sim,
    metrics::NamedTuple
) where {T<:AbstractFloat}
    record = StepRecord{T}(
        metrics.step,
        T(metrics.time),
        T(metrics.dt),
        metrics.solver_iterations,
        T(metrics.solver_residual),
        metrics.solver_converged,
        Float64(metrics.mobility_wall_clock_seconds),
        Float64(metrics.total_wall_clock_seconds)
    )
    push!(logger.records, record)
    logger.sum_solver_iterations += record.solver_iterations
    logger.unconverged_steps += !record.solver_converged
    logger.sum_mobility_wall_clock_seconds += record.mobility_wall_clock_seconds
    logger.sum_total_wall_clock_seconds += record.total_wall_clock_seconds
    if logger.log_csv_path !== nothing
        io = _ensure_csv_open!(logger)
        _write_csv_row!(io, record)
    end
    if logger.progress !== nothing
        n_records = length(logger.records)
        iterations_avg = logger.sum_solver_iterations / n_records
        mobility_avg = logger.sum_mobility_wall_clock_seconds / n_records
        ProgressMeter.next!(
            logger.progress;
            showvalues = [
                (:time, record.time),
                (:solver_iterations_avg, round(iterations_avg; digits = 2)),
                (:unconverged_steps, logger.unconverged_steps),
                (:mobility_secs_avg, round(mobility_avg; digits = 4)),
                (:dt, record.dt)
            ]
        )
    end
    return nothing
end

"""
    RunSummary{T}

Roll-up of a logger's records: totals, averages, the number of steps whose solve
missed its tolerance, and integrator/mobility metadata.
"""
struct RunSummary{T<:AbstractFloat}
    n_steps::Int
    unconverged_steps::Int
    total_wall_clock_seconds::Float64
    total_mobility_wall_clock_seconds::Float64
    average_solver_iterations::Float64
    average_mobility_wall_clock_seconds::Float64
    final_time::T
    integrator_name::String
    mobility_name::String
end

"""
    summarise(logger::StepLogger) -> RunSummary

Aggregate the logger's records. Empty logs return zero totals/averages.
"""
function summarise(logger::StepLogger{T}) where {T<:AbstractFloat}
    n_steps = length(logger.records)
    if n_steps == 0
        return RunSummary{T}(
            0, 0, 0.0, 0.0, 0.0, 0.0, zero(T),
            logger.integrator_name, logger.mobility_name
        )
    end
    total_wall = logger.sum_total_wall_clock_seconds
    total_mob  = logger.sum_mobility_wall_clock_seconds
    avg_iters  = logger.sum_solver_iterations / n_steps
    avg_mob    = total_mob / n_steps
    final_time = logger.records[end].time
    return RunSummary{T}(
        n_steps, logger.unconverged_steps, total_wall, total_mob, avg_iters, avg_mob,
        final_time,
        logger.integrator_name, logger.mobility_name
    )
end

function Base.show(io::IO, summary::RunSummary)
    println(io, "RunSummary:")
    println(io, "  integrator                    = ", summary.integrator_name)
    println(io, "  mobility                      = ", summary.mobility_name)
    println(io, "  steps                         = ", summary.n_steps)
    println(io, "  unconverged steps             = ", summary.unconverged_steps)
    println(io, "  final time                    = ", summary.final_time)
    println(io, "  total wall-clock (s)          = ", summary.total_wall_clock_seconds)
    println(io, "  total mobility (s)            = ", summary.total_mobility_wall_clock_seconds)
    println(io, "  avg solver iterations         = ", summary.average_solver_iterations)
    println(io, "  avg mobility wall-clock (s)   = ", summary.average_mobility_wall_clock_seconds)
    return nothing
end
