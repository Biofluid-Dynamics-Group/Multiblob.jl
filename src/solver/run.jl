"""
    run!(sim::Simulation, t_end; show_progress = true) -> Nothing

Drive the simulation from `sim.time[]` to `t_end` in steps of `sim.dt`, with the
GMRES settings of `sim.solver_config` and of nothing else, so the settings the
run records are the ones every solve used — specs/interface/simulation_builder.md
§run! Driver.

The steps are counted before the first one: `dt = (t_end - sim.time[]) / n`
takes exactly `n` steps, a `t_end` off that grid ends with one shorter step, and
each step's end time is computed from the count, so round-off does not
accumulate. With I/O attached, the launch is recorded first and the run file is
closed however `run!` ends; a failed run is marked failed and its error rethrown.

`show_progress = true` prints a `ProgressMeter` bar to stderr showing the
current step, total steps, average step time, ETA, and rolling averages of
GMRES iterations and mobility wall-clock seconds. Disable for scripts and
tests.
"""
function run!(
    sim::Simulation{T}, t_end::Real; show_progress::Bool = true,
) where {T<:AbstractFloat}
    progress = nothing
    failure = nothing
    try
        t_target = T(t_end)
        sim.io === nothing || _start_launch!(sim.io, t_target)
        sim.dt > zero(T) || throw(ArgumentError(
            "Simulation `dt` is zero. Set it via the grouped `Simulation` " *
            "constructor (TimeConfig.dt) or pass it through the legacy " *
            "constructor's `dt = ...` kwarg."
        ))
        dt = sim.dt
        start = sim.time[]
        full_steps, shortened = _count_steps(start, t_target, dt)

        solver = sim.solver_config
        gmres_kwargs = (
            reltol = solver.gmres_reltol,
            abstol = solver.gmres_abstol,
            maxiter = solver.gmres_maxiter,
            restart = solver.gmres_restart,
        )

        if show_progress
            progress = ProgressMeter.Progress(
                full_steps + shortened; desc = "simulation: ", dt = 0.5, showspeed = true,
            )
            # A logger's on_step! advances the bar; without one, the loop does.
            sim.logger === nothing || (sim.logger.progress = progress)
        end
        tick_progress = progress !== nothing && sim.logger === nothing

        # The first step's state advance needs a phase velocity, and the initial
        # frame a consistent (state, Q) — specs/solver/simulation_loop.md
        # §Initial Frame.
        _solve_saddle!(sim, start; gmres_kwargs...)
        # A resumed run holds both already, its last frame being this state.
        if sim.io !== nothing && !_holds_step(sim.io, sim.step_counter[])
            _save_run_start_prescriptions(
                sim, range(start; step = dt, length = full_steps + 1),
            )
            _write_first_frame!(sim.io, sim)
        end

        for step in 1:full_steps
            time_after = (step == full_steps && !shortened) ? t_target : start + step * dt
            _advance_timestep!(sim, dt, time_after; gmres_kwargs...)
            tick_progress && ProgressMeter.next!(progress)
        end
        if shortened
            # AB2's history assumes a constant dt: the shortened step is an Euler
            # step, and leaves no history that no longer matches dt.
            restart_history!(sim.integrator)
            _advance_timestep!(sim, t_target - sim.time[], t_target; gmres_kwargs...)
            restart_history!(sim.integrator)
            tick_progress && ProgressMeter.next!(progress)
        end
    catch exception
        failure = exception
        rethrow()
    finally
        _end_run!(sim, progress, failure)
    end
    return nothing
end

"""
    _count_steps(start, t_end, dt) -> (full_steps, shortened)

The steps `run!` takes from `start` to `t_end`: `full_steps` steps of `dt`, then
one shorter step if `shortened`. A remainder within round-off of the step grid,
`max(1e-8, 4 eps(T) (|start| + |t_end|) / dt)` of a step, is no step, so an end
time on the grid is reached in full steps whatever the float type —
specs/interface/simulation_builder.md §run! Driver.
"""
function _count_steps(start::T, t_end::T, dt::T) where {T<:AbstractFloat}
    tolerance = max(1e-8, 4 * eps(T) * (abs(start) + abs(t_end)) / dt)
    full_steps = max(0, floor(Int, (t_end - start) / dt + tolerance))
    remainder = t_end - start - full_steps * dt
    return full_steps, remainder > tolerance * dt
end

"""
    _end_run!(sim, progress, failure) -> Nothing

The end of `run!`, whether it failed (`failure` is the error) or not: finish the
progress meter, print the logger's summary and close the logger, then end the
launch and close the run file. When the run failed, an error here is logged
rather than thrown, so it never hides the one that ended the run.
"""
function _end_run!(sim::Simulation, progress, failure)
    try
        try
            progress === nothing || ProgressMeter.finish!(progress)
            if sim.logger !== nothing
                println(summarise(sim.logger))
                close(sim.logger)
            end
        finally
            sim.io === nothing || _finish_launch!(sim.io, sim, failure)
        end
    catch error
        failure === nothing && rethrow()
        @error(
            "Ending the run failed as well; the error that ended it follows.",
            exception = (error, catch_backtrace()),
        )
    end
    return nothing
end

function _save_run_start_prescriptions(sim::Simulation, time_axis::AbstractRange)
    prescriptions_dir = joinpath(sim.io.run_directory, "prescriptions")
    mkpath(prescriptions_dir)
    for (i, body) in enumerate(sim.workspace.bodies)
        path = joinpath(prescriptions_dir, "body_$(i).h5")
        save_prescriptions(path, body, time_axis)
    end
    return nothing
end
