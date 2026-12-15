"""
    run!(sim::Simulation, t_end; show_progress = true) -> Nothing

Drive the simulation from `sim.time[]` to `t_end` using `sim.dt` as the
timestep and `sim.solver_config` as the GMRES settings. Hooks for I/O,
logging, and the optional terminal progress bar are wired into the per-step
path via `on_step!`.

`sim.solver_config` is the only source of solver settings, so the settings the
run records are the ones every solve used — specs/interface/simulation_builder.md
§run! Driver.

`show_progress = true` prints a `ProgressMeter` bar to stderr showing the
current step, total steps, average step time, ETA, and rolling averages of
GMRES iterations and mobility wall-clock seconds. Disable for scripts and
tests.
"""
function run!(
    sim::Simulation{T}, t_end::Real; show_progress::Bool = true,
) where {T<:AbstractFloat}
    sim.dt > zero(T) || throw(ArgumentError(
        "Simulation `dt` is zero. Set it via the grouped `Simulation` " *
        "constructor (TimeConfig.dt) or pass it through the legacy " *
        "constructor's `dt = ...` kwarg."
    ))
    dt = sim.dt
    t_target = T(t_end)
    sim.time[] >= t_target && return nothing

    n_steps_total = ceil(Int, (t_target - sim.time[]) / dt)

    solver = sim.solver_config
    gmres_kwargs = (
        reltol = solver.gmres_reltol,
        abstol = solver.gmres_abstol,
        maxiter = solver.gmres_maxiter,
        restart = solver.gmres_restart,
    )

    progress = if show_progress
        ProgressMeter.Progress(
            n_steps_total;
            desc = "simulation: ",
            dt = 0.5,
            showspeed = true
        )
    else
        nothing
    end
    progress_attached_to_logger =
        progress !== nothing && sim.logger !== nothing
    if progress_attached_to_logger
        sim.logger.progress = progress
    end

    # Pre-loop priming solve: fills the workspace (phase_velocity_u,
    # assembled_generalised_forces, assembled_phase_velocities, blob_forces,
    # blob_velocities) at the initial simulation_time
    # so that (a) the first `advance_timestep!`'s state advance has a valid
    # phase velocity to consume, and (b) the initial recorded frame is a
    # consistent (state, Q) snapshot at t = sim.time[] rather than holding
    # uninitialised buffers — specs/solver/simulation_loop.md §Initial Frame.
    _solve_saddle!(sim, sim.time[]; gmres_kwargs...)

    if sim.io !== nothing
        _save_run_start_prescriptions(sim, dt, t_target)
        _start_launch!(sim.io, sim, t_target)
    end

    failure = nothing
    try
        while sim.time[] < t_target - dt / 2
            advance_timestep!(sim, dt; gmres_kwargs...)
            # Drive a transient progress bar when the logger is absent (the
            # logger's own on_step! advances it otherwise).
            if progress !== nothing && !progress_attached_to_logger
                ProgressMeter.next!(progress)
            end
        end
        if sim.time[] < t_target
            dt_last = t_target - sim.time[]
            if sim.integrator isa AdamsBashforth2Integrator
                # Variable dt invalidates AB2's stored history. Drop to Euler
                # bootstrap for the truncated final step.
                restart_history!(sim.integrator)
            end
            advance_timestep!(sim, dt_last; gmres_kwargs...)
            if progress !== nothing && !progress_attached_to_logger
                ProgressMeter.next!(progress)
            end
        end
    catch exception
        failure = exception
        rethrow()
    finally
        if progress !== nothing
            ProgressMeter.finish!(progress)
        end
        if sim.logger !== nothing
            summary = summarise(sim.logger)
            println(summary)
            if sim.io !== nothing
                _write_summary_toml(sim.io.run_directory, summary)
            end
            close(sim.logger)
        end
        if sim.io !== nothing
            # The final frame, or the failure, and the run's status.
            _finish_launch!(sim.io, sim, failure)
            close(sim.io)
        end
    end
    return nothing
end

function _save_run_start_prescriptions(
    sim::Simulation{T}, dt::T, t_target::T
) where {T<:AbstractFloat}
    prescriptions_dir = joinpath(sim.io.run_directory, "prescriptions")
    mkpath(prescriptions_dir)
    time_axis = range(sim.time[], t_target; step = dt)
    for (i, body) in enumerate(sim.workspace.bodies)
        path = joinpath(prescriptions_dir, "body_$(i).h5")
        save_prescriptions(path, body, time_axis)
    end
    return nothing
end

function _write_summary_toml(run_directory::AbstractString, summary::RunSummary)
    open(joinpath(run_directory, "summary.toml"), "w") do io
        TOML.print(io, Dict(
            "n_steps" => summary.n_steps,
            "final_time" => Float64(summary.final_time),
            "total_wall_clock_seconds" => summary.total_wall_clock_seconds,
            "total_mobility_wall_clock_seconds" =>
                summary.total_mobility_wall_clock_seconds,
            "average_gmres_iterations" => summary.average_gmres_iterations,
            "average_mobility_wall_clock_seconds" =>
                summary.average_mobility_wall_clock_seconds,
            "integrator" => summary.integrator_name,
            "mobility" => summary.mobility_name
        ))
    end
    return nothing
end
