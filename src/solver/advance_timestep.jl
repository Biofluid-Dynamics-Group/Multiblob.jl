"""
    _write_prescribed_velocities!(
        local_phase_velocity::AbstractVector{T},
        body,
        simulation_time::T
    ) -> Nothing

Zero `local_phase_velocity` and write each k-type (`PrescribedPhaseVelocity`)
DOF's evaluated source value into its local slot. u-type slots are left at zero
so stale tail entries from a larger `max_phase_dof` scratch buffer cannot leak
in. Used by `advance_timestep!` at both RHS assembly (k-type contribution to
K_k ψ̇_k) and post-solve state advance (k-type reseed before merging with
solved ψ̇_u) — specs/solver/simulation_loop.md.
"""
@inline function _write_prescribed_velocities!(
    local_phase_velocity::AbstractVector{T},
    body,
    simulation_time::T
) where {T<:AbstractFloat}
    fill!(local_phase_velocity, zero(T))
    axis_state = prescription_axis_state_vector(body)
    _write_prescribed_velocities_unrolled!(
        local_phase_velocity, prescriptions(body), axis_state, simulation_time
    )
    return nothing
end

"""
    _write_prescribed_velocities_unrolled!(
        local_phase_velocity, prescriptions_tuple, axis_state, simulation_time
    ) -> Nothing

Hand-unrolled walk over the prescription tuple. The recursion on `Val{j}`
fully unrolls under `@inline` (the StaticArrays.jl idiom) — emits a flat
straight-line sequence with no `do`-block closure to heap-allocate, and each
`isa` dispatch on the concrete tuple element resolves at compile time —
specs/data-handling/prescriptions.md §Hot-Path Contract.
"""
@inline function _write_prescribed_velocities_unrolled!(
    local_phase_velocity::AbstractVector,
    prescriptions_tuple::Tuple,
    axis_state,
    simulation_time
)
    return _write_prescribed_velocity_step!(
        local_phase_velocity, prescriptions_tuple, axis_state, simulation_time,
        Val(length(prescriptions_tuple))
    )
end

@inline function _write_prescribed_velocity_step!(
    ::AbstractVector, ::Tuple, _, _, ::Val{0}
)
    return nothing
end

@inline function _write_prescribed_velocity_step!(
    local_phase_velocity::AbstractVector,
    prescriptions_tuple::Tuple,
    axis_state,
    simulation_time,
    ::Val{j}
) where {j}
    prescription = prescriptions_tuple[j]
    if prescription isa PrescribedPhaseVelocity
        local_phase_velocity[j] =
            evaluate(prescription.source, axis_state, simulation_time)
    end
    return _write_prescribed_velocity_step!(
        local_phase_velocity, prescriptions_tuple, axis_state, simulation_time,
        Val(j - 1)
    )
end

"""
    _write_prescribed_generalised_forces!(
        rhs, assembled_q, body_phase_offset, body, simulation_time,
        rhs_index_by_local_dof
    ) -> Nothing

Walk the prescription tuple in compile-time-unrolled order; for each u-type
DOF perform two stores:

1. write `-Q_j` into `rhs` at the precomputed absolute index supplied by
   `rhs_index_by_local_dof` (populated at workspace construction; sentinel 0
   for k-type slots which the walker skips),
2. write `+Q_j` into `assembled_q` at `body_phase_offset + j` so the
   post-solve assembled-Q vector carries the u-type rows without re-evaluating
   the source — specs/data-handling/prescriptions.md §Reaction-Force Recovery.

Unrolling is via the same Val-recursive idiom as
`_write_prescribed_velocities_unrolled!` so the runtime tuple lookup
`prescriptions_tuple[j]` is replaced by compile-time access on each
unrolled iteration — eliminates the union-typed dispatch that would
otherwise force boxed allocations for heterogeneous source kinds.
"""
@inline function _write_prescribed_generalised_forces!(
    rhs::AbstractVector{T},
    assembled_q::AbstractVector{T},
    body_phase_offset::Int,
    body,
    simulation_time::T,
    rhs_index_by_local_dof::AbstractVector{Int}
) where {T<:AbstractFloat}
    axis_state = prescription_axis_state_vector(body)
    prescriptions_tuple = prescriptions(body)
    _write_prescribed_force_step!(
        rhs, assembled_q, body_phase_offset, prescriptions_tuple,
        axis_state, simulation_time, rhs_index_by_local_dof,
        Val(length(prescriptions_tuple))
    )
    return nothing
end

@inline function _write_prescribed_force_step!(
    ::AbstractVector, ::AbstractVector, ::Int, ::Tuple, _, _,
    ::AbstractVector{Int}, ::Val{0}
)
    return nothing
end

@inline function _write_prescribed_force_step!(
    rhs::AbstractVector,
    assembled_q::AbstractVector,
    body_phase_offset::Int,
    prescriptions_tuple::Tuple,
    axis_state,
    simulation_time,
    rhs_index_by_local_dof::AbstractVector{Int},
    ::Val{j}
) where {j}
    prescription = prescriptions_tuple[j]
    if prescription isa PrescribedGeneralisedForce
        value = evaluate(prescription.source, axis_state, simulation_time)
        rhs[rhs_index_by_local_dof[j]] = -value
        assembled_q[body_phase_offset + j] = value
    end
    return _write_prescribed_force_step!(
        rhs, assembled_q, body_phase_offset, prescriptions_tuple,
        axis_state, simulation_time, rhs_index_by_local_dof, Val(j - 1)
    )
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

    # Step 2: assemble RHS b = [K_k·ψ̇_k ; -Q_u]. Also zero the assembled-Q
    # buffer so stale k-type entries from the previous step cannot leak; the
    # u-type slots are overwritten by the force walker, k-type slots are
    # filled by the post-solve adjoint at step 4½ below.
    fill!(ws.rhs, zero(T))
    fill!(ws.assembled_generalised_forces, zero(T))
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]

        # k-type contribution to upper block: K_k·ψ̇_k
        _write_prescribed_velocities!(
            ws.local_phase_velocity, body, simulation_time
        )
        apply_kinematics!(
            @view(ws.rhs[packed_blob_range(ws)]),
            body,
            ws.local_phase_velocity,
            ws.body_blob_ranges[i]
        )

        # u-type contribution to lower block: -Q_u (cached u-type values land
        # in `assembled_generalised_forces` at the same time, one walk).
        _write_prescribed_generalised_forces!(
            ws.rhs,
            ws.assembled_generalised_forces,
            first(ws.body_phase_ranges[i]) - 1,
            body,
            simulation_time,
            ws.body_force_rhs_indices[i]
        )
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

    # Step 4½: reaction-force recovery on k-type DOFs. The body's adjoint
    # accumulates K_k^T·Λ into a scratch buffer; we then scatter the negated
    # values into the k-type slots of `assembled_generalised_forces` to get
    # Q_k = -K_k^T·Λ. The u-type slots already hold the cached prescription
    # values written at step 2 and are left untouched — specs/data-handling/
    # prescriptions.md §Reaction-Force Recovery.
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        known_local = ws.body_known_local_dof_indices[i]
        isempty(known_local) && continue
        fill!(ws.local_generalised_force, zero(T))
        apply_adjoint_kinematics!(
            ws.local_generalised_force,
            body,
            ws.blob_forces,
            ws.body_blob_ranges[i],
            known_local
        )
        phase_offset = first(ws.body_phase_ranges[i]) - 1
        for local_dof in known_local
            ws.assembled_generalised_forces[phase_offset + local_dof] =
                -ws.local_generalised_force[local_dof]
        end
    end

    # Step 5: advance each body's state. Reconstruct the full local phase
    # velocity by merging the k-type (prescribed) entries with the u-type
    # (solved) entries; `_write_prescribed_velocities!` also zeros the buffer,
    # so stale tail entries from a larger `max_phase_dof` cannot leak in.
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        _write_prescribed_velocities!(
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
