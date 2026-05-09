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
     Prescribed data is evaluated at `t = sim.time[]` (start-of-step value).
  3. Solve the saddle-point system via GMRES (warm-start from previous solve_vector).
  4. Extract solution: Λ and ψ̇_u.
  5. Advance each body's state via the time integrator.
  6. Advance `sim.time[]` by `dt`.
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
    t = sim.time[]

    # Step 1: write current spatial blob positions
    for i in eachindex(ws.bodies)
        write_blob_positions!(ws.blob_positions, ws.bodies[i], ws.body_blob_ranges[i])
    end

    # Step 2: assemble RHS b = [K_k·ψ̇_k ; -Q_u]
    fill!(ws.rhs, zero(T))
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        mask = prescribed_phase_mask(body)
        n_phase = phase_dof_count(body)

        # k-type contribution to upper block: K_k·ψ̇_k
        fill!(ws.local_phase_velocity, zero(T))
        pv = prescribed_phase_vel_values(body, t)
        for j in 1:n_phase
            if mask[j]
                ws.local_phase_velocity[j] = pv[j]
            end
        end
        apply_kinematics!(
            @view(ws.rhs[packed_blob_range(ws)]),
            body,
            ws.local_phase_velocity,
            ws.body_blob_ranges[i]
        )

        # u-type contribution to lower block: -Q_u
        gf = prescribed_generalised_forces(body, t)
        unknown_local = ws.body_unknown_local_dof_indices[i]
        packed_start = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            ws.rhs[N3 + packed_start + k - 1] = -gf[local_dof]
        end
    end

    # Step 3: solve via GMRES (warm-start: solve_vector holds previous solution)
    gmres!(
        ws.solve_vector, saddle, ws.rhs;
        reltol=reltol, abstol=abstol, maxiter=maxiter, restart=restart
    )

    # Step 4: extract Λ and ψ̇_u from solution
    copyto!(ws.blob_forces, @view ws.solve_vector[packed_blob_range(ws)])
    copyto!(ws.phase_velocity_u, @view ws.solve_vector[packed_unknown_range(ws)])

    # Step 5: advance each body's state
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        mask = prescribed_phase_mask(body)
        n_phase = phase_dof_count(body)

        # Reconstruct full local phase velocity:
        # merge k-type (prescribed) + u-type (solved).
        # Zero the full buffer first — prevents stale tail entries
        # when n_phase < max_phase_dof.
        fill!(ws.local_phase_velocity, zero(T))
        pv = prescribed_phase_vel_values(body, t)
        for j in 1:n_phase
            if mask[j]
                ws.local_phase_velocity[j] = pv[j]
            end
        end
        unknown_local = ws.body_unknown_local_dof_indices[i]
        packed_start  = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            ws.local_phase_velocity[local_dof] = ws.phase_velocity_u[packed_start + k - 1]
        end

        step!(integrator, body, ws.local_phase_velocity, dt)
    end

    # Step 6: advance simulation time
    sim.time[] = t + dt

    return nothing
end
