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
    _write_phase_velocity!(
        destination, ws, body_index, body, simulation_time
    ) -> Nothing

Write the full local phase velocity ψ̇ of body `body_index` into `destination`:
k-type DOFs evaluated from their prescriptions at `simulation_time`, u-type DOFs
copied from the last solve's `ws.phase_velocity_u`. This is the one place a
body's ψ̇ is assembled; the state advance and the recorded ψ̇ and Kψ̇ both use
it, so they cannot disagree — specs/solver/simulation_loop.md.
"""
@inline function _write_phase_velocity!(
    destination::AbstractVector{T},
    ws,
    body_index::Int,
    body,
    simulation_time::T,
) where {T<:AbstractFloat}
    _write_prescribed_velocities!(destination, body, simulation_time)
    unknown_local = ws.body_unknown_local_dof_indices[body_index]
    packed_start = ws.body_unknown_packed_start[body_index]
    for (k, local_dof) in enumerate(unknown_local)
        destination[local_dof] = ws.phase_velocity_u[packed_start + k - 1]
    end
    return nothing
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
    _solve_saddle!(sim::Simulation{T}, simulation_time::T;
        reltol, abstol, maxiter, restart) -> (; gmres_iterations, gmres_residual)

Steps 1–5 of the per-timestep flow at the given `simulation_time` against the
current body-owned state — specs/solver/simulation_loop.md:
  1. Build the spatial blob configuration from each body's persistent state.
  2. Assemble the RHS `b = [K_k·ψ̇_k ; -Q_u]` with prescribed data evaluated
     at `simulation_time` and write the u-type values into
     `ws.assembled_generalised_forces`. On u-type rows Q_u is the total
     Q_active,u + Q_elastic,u: each body's elastic generalised force
     (`add_elastic_generalised_force!`, no-op for bodies without elastic
     energy) is subtracted from the RHS lower block after the prescription
     walk — specs/solver/simulation_loop.md §3.
  3. Solve the saddle-point system via GMRES (warm-start from the previous
     `solve_vector`).
  4. Extract Λ into `ws.blob_forces` and ψ̇_u into `ws.phase_velocity_u`.
  5. Recover the unknown *active* generalised forces
     Q_active,k = K_k^T·Λ - Q_elastic,k into the k-type slots of
     `ws.assembled_generalised_forces` via `apply_adjoint_kinematics!` on each
     body's `body_known_local_dof_indices` subset —
     specs/solver/simulation_loop.md §6 (stored Q is uniformly active-only).
  6. Record the solution's phase velocity ψ̇ in
     `ws.assembled_phase_velocities` and the blob velocities it produces,
     U = Kψ̇, in `ws.blob_velocities` — specs/solver/simulation_loop.md §7.

Does **not** advance body state, and does **not** modify `sim.time[]`. The
state advance is `_advance_state!`; the two are kept separate so the per-step
write order in `advance_timestep!` can pair a state advance with the next
solve and a frame write that reflects a consistent `(state, Q)` snapshot at a
single `simulation_time`.
"""
function _solve_saddle!(
    sim::Simulation{T}, simulation_time::T;
    reltol::T = T(1e-6),
    abstol::T = zero(T),
    maxiter::Int = 200,
    restart::Int = 50,
) where {T<:AbstractFloat}
    ws = sim.workspace
    saddle = sim.saddle

    for i in eachindex(ws.bodies)
        write_blob_positions!(
            ws.blob_positions, ws.bodies[i], ws.body_blob_ranges[i],
        )
    end

    fill!(ws.rhs, zero(T))
    fill!(ws.assembled_generalised_forces, zero(T))
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        _write_prescribed_velocities!(
            ws.local_phase_velocity, body, simulation_time,
        )
        apply_kinematics!(
            @view(ws.rhs[packed_blob_range(ws)]),
            body,
            ws.local_phase_velocity,
            ws.body_blob_ranges[i],
        )
        _write_prescribed_generalised_forces!(
            ws.rhs,
            ws.assembled_generalised_forces,
            first(ws.body_phase_ranges[i]) - 1,
            body,
            simulation_time,
            ws.body_force_rhs_indices[i],
        )
        # Elastic contribution to the u-type RHS rows: Q_u = Q_active,u +
        # Q_elastic,u, so each u-type slot receives -Q_elastic on top of the
        # -Q_active written by the prescription walk above (which assigns, so
        # order matters). The rhs-index table's 0 sentinel skips k-type slots.
        # `assembled_generalised_forces` is NOT touched: stored Q is the
        # active part only — specs/solver/simulation_loop.md §3, §6.
        fill!(ws.local_elastic_generalised_force, zero(T))
        add_elastic_generalised_force!(ws.local_elastic_generalised_force, body)
        rhs_index_by_local_dof = ws.body_force_rhs_indices[i]
        for j in 1:phase_dof_count(body)
            rhs_index = rhs_index_by_local_dof[j]
            if rhs_index != 0
                ws.rhs[rhs_index] -= ws.local_elastic_generalised_force[j]
            end
        end
    end

    _, history = gmres!(
        ws.solve_vector, saddle, ws.rhs;
        reltol = reltol, abstol = abstol, maxiter = maxiter,
        restart = restart, log = true,
    )
    gmres_iterations = history.iters
    residual_history = history.data[:resnorm]
    gmres_residual = isempty(residual_history) ? T(NaN) :
        T(last(residual_history))

    copyto!(ws.blob_forces, @view ws.solve_vector[packed_blob_range(ws)])
    copyto!(ws.phase_velocity_u, @view ws.solve_vector[packed_unknown_range(ws)])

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
            known_local,
        )
        # Stored Q is the *active* part on k-type rows too:
        # Q_active,k = K_kᵀΛ - Q_elastic,k. The elastic term re-evaluates at
        # the same (unchanged within the step) body state —
        # specs/solver/simulation_loop.md §6.
        fill!(ws.local_elastic_generalised_force, zero(T))
        add_elastic_generalised_force!(ws.local_elastic_generalised_force, body)
        phase_offset = first(ws.body_phase_ranges[i]) - 1
        for local_dof in known_local
            ws.assembled_generalised_forces[phase_offset + local_dof] =
                ws.local_generalised_force[local_dof] -
                ws.local_elastic_generalised_force[local_dof]
        end
    end

    # The blob velocities are Kψ̇ of the solution, not the operator's upper
    # block, which at convergence carries only the prescribed part K_k·ψ̇_k.
    fill!(ws.blob_velocities, zero(T))
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        phase_velocity = @view ws.assembled_phase_velocities[ws.body_phase_ranges[i]]
        _write_phase_velocity!(phase_velocity, ws, i, body, simulation_time)
        apply_kinematics!(
            ws.blob_velocities, body, phase_velocity, ws.body_blob_ranges[i],
        )
    end

    return (
        gmres_iterations = gmres_iterations,
        gmres_residual = gmres_residual,
    )
end

"""
    _advance_state!(sim::Simulation{T}, dt::T, time_after::T) -> Nothing

Advance each body's persistent state by `dt` using the phase velocity left in
the workspace by the **previous** `_solve_saddle!` call — specs/solver/
simulation_loop.md. Reconstructs each body's merged local phase velocity with
`_write_phase_velocity!` (prescribed k-type velocities re-evaluated at
`simulation_time = sim.time[]`, pre-advance, merged with the solved u-type
entries cached in `ws.phase_velocity_u`), then calls the time integrator's
`step!`. Finally sets the clock to `time_after`, the time the step ends at.

Re-evaluating the k-type prescriptions, rather than reading the recorded
`ws.assembled_phase_velocities`, keeps the first step of a caller that drives
`advance_timestep!` without a priming solve on its prescribed velocities; after
a solve at the same state and time the two agree exactly.

The pre-advance `simulation_time` is the time at which the previous solve was
performed, so the velocity used here is `ψ̇` at that time — correct for
explicit Euler and for the "current step" slot of multistep integrators like
AB2.
"""
function _advance_state!(
    sim::Simulation{T}, dt::T, time_after::T,
) where {T<:AbstractFloat}
    ws = sim.workspace
    integrator = sim.integrator
    simulation_time = sim.time[]

    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        _write_phase_velocity!(ws.local_phase_velocity, ws, i, body, simulation_time)
        step!(integrator, body, i, ws.local_phase_velocity, dt)
    end

    sim.time[] = time_after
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

Per-step order — specs/solver/simulation_loop.md:
  1. Advance body-owned state by `dt` using the phase velocity from the
     previous solve (in `ws.phase_velocity_u` + prescribed k-type values at
     `simulation_time` = pre-advance). Tick `sim.time[]` by `dt`.
  2. At the new state and new `sim.time[]`, build the spatial configuration,
     assemble the RHS, solve the saddle-point system, recover the active
     generalised forces Q, and record ψ̇ and the blob velocities Kψ̇. The
     workspace then holds `(state, Q, ψ̇)` consistent at the new
     `simulation_time`.
  3. Dispatch metrics to logger and I/O. A frame written by I/O at this point
     reflects a single consistent snapshot at `sim.time[]`.

The pre-loop priming solve in `run!` ensures the workspace's
`phase_velocity_u` is valid at the first step — without it the initial
`_advance_state!` would use uninitialised data.
"""
function advance_timestep!(
    sim::Simulation{T},
    dt::T;
    reltol::T = T(1e-6),
    abstol::T = zero(T),
    maxiter::Int = 200,
    restart::Int = 50
) where {T<:AbstractFloat}
    return _advance_timestep!(
        sim, dt, sim.time[] + dt;
        reltol = reltol, abstol = abstol, maxiter = maxiter, restart = restart,
    )
end

"""
    _advance_timestep!(sim, dt, time_after; reltol, abstol, maxiter, restart) -> Nothing

`advance_timestep!` with the step ending at `time_after` rather than at
`sim.time[] + dt`: `run!` passes the time computed from its step count, so
round-off does not accumulate over a run — specs/interface/simulation_builder.md
§run! Driver.
"""
function _advance_timestep!(
    sim::Simulation{T}, dt::T, time_after::T;
    reltol::T, abstol::T, maxiter::Int, restart::Int,
) where {T<:AbstractFloat}
    ws = sim.workspace

    ws.mobility_wall_clock_ns[] = zero(UInt64)
    step_start_ns = time_ns()

    _advance_state!(sim, dt, time_after)

    solve_metrics = _solve_saddle!(
        sim, sim.time[];
        reltol = reltol, abstol = abstol, maxiter = maxiter, restart = restart,
    )

    sim.step_counter[] += 1
    metrics = (;
        step = sim.step_counter[],
        time = sim.time[],
        dt = dt,
        gmres_iterations = solve_metrics.gmres_iterations,
        gmres_residual = solve_metrics.gmres_residual,
        mobility_wall_clock_seconds = ws.mobility_wall_clock_ns[] * 1e-9,
        total_wall_clock_seconds = (time_ns() - step_start_ns) * 1e-9,
    )

    on_step!(sim.logger, sim, metrics)
    on_step!(sim.io, sim, metrics)

    return nothing
end
