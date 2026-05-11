"""
    _write_prescribed_into_local_buffer!(
        buffer::AbstractVector{T},
        body,
        simulation_time
    ) -> Nothing

Zero `buffer` and copy the body's prescribed phase-velocity entries into the
slots flagged by `prescribed_phase_mask(body)`. Used by `advance_timestep!`
at both RHS assembly (k-type contribution) and post-solve state advance
(prescribed-DOF merge before `step!`).
"""
function _write_prescribed_into_local_buffer!(
    buffer::AbstractVector{T},
    body,
    simulation_time
) where {T<:AbstractFloat}
    fill!(buffer, zero(T))
    mask = prescribed_phase_mask(body)
    prescribed_values = prescribed_phase_vel_values(body, simulation_time)
    for j in 1:phase_dof_count(body)
        if mask[j]
            buffer[j] = prescribed_values[j]
        end
    end
    return nothing
end

"""
    advance_timestep!(
        sim::Simulation{T},
        dt::T;
        reltol::T = T(1e-6),
        abstol::T = zero(T),
        maxiter::Int = 200,
        restart::Int = 50
    ) -> Nothing

Advance the simulation by one timestep `dt`.

Implements the material→spatial→material cycle — specs/solver/simulation_loop.md:
  1. Build spatial blob configuration from body-owned state.
  2. Assemble RHS b = [K_k·ψ̇_k ; -Q_u] (theory/saddle-point/resistance_mobility.md §3).
     Prescribed data is evaluated at `simulation_time = sim.time[]` (start-of-step
     value).
  3. Solve the saddle-point system via GMRES (warm-start from previous solve_vector).
  4. Extract solution: Λ and ψ̇_u.
  5. Advance each body's state via the time integrator.
  6. Broadcast a metrics namedtuple to `sim.io` and `sim.logger` (no-op when
     these are `Nothing`) — specs/solver/logging.md.
  7. Advance `sim.time[]` by `dt`.
"""
function advance_timestep!(
    sim::Simulation{T},
    dt::T;
    reltol::T = T(1e-6),
    abstol::T = zero(T),
    maxiter::Int = 200,
    restart::Int = 50
) where {T<:AbstractFloat}
    ws = sim.workspace
    saddle = sim.saddle
    integrator = sim.integrator
    N3 = 3 * ws.n_blobs

    # Time at the start of the step — prescribed data is evaluated here, then
    # held constant across the solve under the explicit-Euler convention.
    simulation_time = sim.time[]

    # Reset per-step mobility accumulator (logged at end of step).
    ws.mobility_wall_clock_ns[] = zero(UInt64)
    step_start_ns = time_ns()

    # Step 1: write current spatial blob positions
    for i in eachindex(ws.bodies)
        write_blob_positions!(ws.blob_positions, ws.bodies[i], ws.body_blob_ranges[i])
    end

    # Step 2: assemble RHS b = [K_k·ψ̇_k ; -Q_u]
    fill!(ws.rhs, zero(T))
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]

        # k-type contribution to upper block: K_k·ψ̇_k
        _write_prescribed_into_local_buffer!(
            ws.local_phase_velocity, body, simulation_time
        )
        apply_kinematics!(
            @view(ws.rhs[packed_blob_range(ws)]),
            body,
            ws.local_phase_velocity,
            ws.body_blob_ranges[i]
        )

        # u-type contribution to lower block: -Q_u
        generalised_forces = prescribed_generalised_forces(body, simulation_time)
        unknown_local = ws.body_unknown_local_dof_indices[i]
        packed_start = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            ws.rhs[N3 + packed_start + k - 1] = -generalised_forces[local_dof]
        end
    end

    # Step 3: solve via GMRES with convergence history (warm-start: solve_vector
    # holds previous solution). `log=true` returns a history object whose
    # `iters` and tail residual feed the logger.
    _, history = gmres!(
        ws.solve_vector, saddle, ws.rhs;
        reltol=reltol, abstol=abstol, maxiter=maxiter, restart=restart, log=true
    )
    gmres_iterations = history.iters
    residual_history = history.data[:resnorm]
    gmres_residual = isempty(residual_history) ? T(NaN) : T(last(residual_history))

    # Step 4: extract Λ and ψ̇_u from solution
    copyto!(ws.blob_forces, @view ws.solve_vector[packed_blob_range(ws)])
    copyto!(ws.phase_velocity_u, @view ws.solve_vector[packed_unknown_range(ws)])

    # Step 5: advance each body's state. Reconstruct the full local phase
    # velocity by merging the k-type (prescribed) entries with the u-type
    # (solved) entries; the prescribed-write also zeros the buffer, so stale
    # tail entries from a larger `max_phase_dof` cannot leak in.
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        _write_prescribed_into_local_buffer!(
            ws.local_phase_velocity, body, simulation_time
        )
        unknown_local = ws.body_unknown_local_dof_indices[i]
        packed_start = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            ws.local_phase_velocity[local_dof] = ws.phase_velocity_u[packed_start + k - 1]
        end

        step!(integrator, body, i, ws.local_phase_velocity, dt)
    end

    # Step 6: broadcast metrics to optional callbacks. The advance happens
    # *after* the step counter has been bumped, so `metrics.step` is the
    # 1-indexed step that just completed.
    sim.step_counter[] += 1
    metrics = (;
        step = sim.step_counter[],
        time = sim.time[] + dt,
        dt = dt,
        gmres_iterations = gmres_iterations,
        gmres_residual = gmres_residual,
        mobility_wall_clock_seconds = ws.mobility_wall_clock_ns[] * 1e-9,
        total_wall_clock_seconds = (time_ns() - step_start_ns) * 1e-9
    )

    # Step 7: advance simulation time *before* dispatching callbacks so that
    # `sim.time[]` reflects the post-step value (matches metrics.time and the
    # frame written by I/O).
    sim.time[] = simulation_time + dt

    on_step!(sim.logger, sim, metrics)
    on_step!(sim.io, sim, metrics)

    return nothing
end
