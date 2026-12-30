"""
    SystemWorkspace{T<:AbstractFloat, Bodies, KinematicMatrix}

Global arrays, solver buffers, and structural indexing for one timestep solve.
Owns all simulation-owned data as defined in specs/solver/simulation_loop.md.

`Bodies` is the concrete type of the body tuple (e.g. `Tuple{RigidBody{T,...}}`)
and `KinematicMatrix` that of the grand kinematic matrix, stored as type parameters
to satisfy the no-abstract-field-type constraint.
"""
struct SystemWorkspace{
    T<:AbstractFloat, Bodies, KinematicMatrix<:GrandKinematicMatrix{T},
}
    bodies::Bodies
    blob_positions::Vector{T}    # length 3N — current spatial configuration
    # 3N × d_u — the columns K_u of the unknown phase velocities at that configuration.
    # Shares `body_blob_ranges` and `body_unknown_packed_start`.
    grand_kinematic_matrix::KinematicMatrix
    blob_forces::Vector{T}       # length 3N — solved Λ (blob forces)
    # length 3N — the blob velocities Kψ̇ of the last solve (equal to MΛ up to
    # the solver tolerance). Written after the solve, never used as scratch.
    blob_velocities::Vector{T}
    phase_velocity_u::Vector{T}  # length d_u — solved ψ̇_u (unknown phase velocities)
    # length 3N + d_u — right-hand side of saddle-point system
    rhs::Vector{T}
    # length 3N + d_u — warm-start initial guess and solution
    solve_vector::Vector{T}
    # scratch (max phase DOF count) — one body's phase velocity during kinematic
    # map applications
    local_phase_velocity::Vector{T}
    # scratch (max phase DOF count) — one body's K^T·Λ during adjoint map applications
    local_generalised_force::Vector{T}
    # scratch (max phase DOF count) — one body's Q_elastic during RHS assembly
    # and post-solve recovery — specs/solver/simulation_loop.md §3, §6
    local_elastic_generalised_force::Vector{T}
    body_blob_ranges::Vector{UnitRange{Int}}
    body_phase_ranges::Vector{UnitRange{Int}}
    # Per body: local DOF indices that are u-type (force prescribed, velocity unknown)
    body_unknown_local_dof_indices::Vector{Vector{Int}}
    # Per body: local DOF indices that are k-type (velocity prescribed, force solved).
    # Populated alongside `body_unknown_local_dof_indices`; consumed during
    # generalised-force recovery via `apply_adjoint_kinematics!` on the k-type
    # subset to compute Q_active,k = K_kᵀΛ - Q_elastic,k —
    # specs/solver/simulation_loop.md §6.
    body_known_local_dof_indices::Vector{Vector{Int}}
    # Per body: length-d vector where entry j is the absolute index into `rhs` at
    # which the body's local DOF j's u-type prescription writes its value (or 0
    # for k-type slots, which are never read). Precomputed so the unrolled forces
    # helper can look up the slot in O(1) at compile-time-known j —
    # advance_timestep.jl §_write_prescribed_generalised_forces!.
    body_force_rhs_indices::Vector{Vector{Int}}
    # Per body: start offset in the packed ψ̇_u vector
    body_unknown_packed_start::Vector{Int}
    n_blobs::Int
    n_unknown_dofs::Int          # d_u
    # Total local phase DOF count across bodies — d_total = Σ_i d_i. Sizes the
    # assembled generalised-force buffer and the `:generalised_forces` I/O dataset.
    total_phase_dof_count::Int
    # Assembled active generalised-force vector (length `total_phase_dof_count`).
    # Filled each step: u-type slots written by
    # `_write_prescribed_generalised_forces!` at RHS assembly (the un-negated
    # prescription value); k-type slots written after the solve as
    # Q_active,k = K_kᵀΛ - Q_elastic,k — specs/solver/simulation_loop.md §6.
    # Read once per output frame by the I/O writer —
    # specs/data-handling/prescriptions.md §Reaction-Force Recovery.
    assembled_generalised_forces::Vector{T}
    # Assembled phase velocity ψ̇ of the last solve (length
    # `total_phase_dof_count`, same rows as `assembled_generalised_forces`):
    # k-type slots the prescribed values, u-type slots the solved ones.
    assembled_phase_velocities::Vector{T}
end

"""
    packed_blob_range(ws::SystemWorkspace) -> UnitRange{Int}

Range of blob-force entries (Λ block) in the packed solve vector `[Λ; ψ̇_u]`.
"""
packed_blob_range(ws::SystemWorkspace) = 1 : 3 * ws.n_blobs

"""
    packed_unknown_range(ws::SystemWorkspace) -> UnitRange{Int}

Range of unknown-phase-velocity entries (ψ̇_u block) in the packed solve vector `[Λ; ψ̇_u]`.
"""
packed_unknown_range(ws::SystemWorkspace) =
    3 * ws.n_blobs + 1 : 3 * ws.n_blobs + ws.n_unknown_dofs

"""
    SystemWorkspace(bodies::Tuple, ::Type{T}=Float64) -> SystemWorkspace{T,...}

Construct a workspace for the given body tuple. Allocates all global arrays and
computes structural indexing metadata — specs/solver/simulation_loop.md §Setup.

`bodies` must be a `Tuple` of concrete body types (not `Vector{AbstractBody}`).
"""
function SystemWorkspace(bodies::Tuple, ::Type{T}=Float64) where {T<:AbstractFloat}
    n_bodies = length(bodies)

    # Build blob and phase ranges
    body_blob_ranges = Vector{UnitRange{Int}}(undef, n_bodies)
    body_phase_ranges = Vector{UnitRange{Int}}(undef, n_bodies)
    blob_offset = 0
    phase_offset = 0
    for i in 1:n_bodies
        body = bodies[i]
        n_body_blobs = blob_count(body)
        n_phase = phase_dof_count(body)
        body_blob_ranges[i] = blob_offset  + 1 : blob_offset  + n_body_blobs
        body_phase_ranges[i] = phase_offset + 1 : phase_offset + n_phase
        blob_offset += n_body_blobs
        phase_offset += n_phase
    end
    n_blobs = blob_offset

    # Identify u-type (force prescribed) and k-type (velocity prescribed) DOFs
    # per body by inspecting the prescription tuple's tag types.
    body_unknown_local_dof_indices = Vector{Vector{Int}}(undef, n_bodies)
    body_known_local_dof_indices = Vector{Vector{Int}}(undef, n_bodies)
    body_unknown_packed_start = Vector{Int}(undef, n_bodies)
    packed_offset = 0
    max_phase_dof = 0
    for i in 1:n_bodies
        body = bodies[i]
        prescriptions_tuple = prescriptions(body)
        n_phase = phase_dof_count(body)
        unknown_local = [
            j for j in 1:n_phase
            if prescriptions_tuple[j] isa PrescribedGeneralisedForce
        ]
        known_local = [
            j for j in 1:n_phase
            if prescriptions_tuple[j] isa PrescribedPhaseVelocity
        ]
        body_unknown_local_dof_indices[i] = unknown_local
        body_known_local_dof_indices[i] = known_local
        body_unknown_packed_start[i] = packed_offset + 1
        packed_offset += length(unknown_local)
        max_phase_dof = max(max_phase_dof, n_phase)
    end
    n_unknown_dofs = packed_offset

    # rhs index for each body's u-type DOFs, in local-DOF order. Computed once
    # `n_blobs` and `body_unknown_packed_start` are known so the unrolled walker
    # in `_write_prescribed_generalised_forces!` reads a precomputed offset
    # rather than recomputing per call.
    n3 = 3 * n_blobs
    body_force_rhs_indices = Vector{Vector{Int}}(undef, n_bodies)
    for i in 1:n_bodies
        body = bodies[i]
        n_phase = phase_dof_count(body)
        index_table = zeros(Int, n_phase)
        unknown_local = body_unknown_local_dof_indices[i]
        packed_start = body_unknown_packed_start[i]
        for (k, j) in enumerate(unknown_local)
            index_table[j] = n3 + packed_start + k - 1
        end
        body_force_rhs_indices[i] = index_table
    end

    n_solve = 3 * n_blobs + n_unknown_dofs
    total_phase_dof_count = phase_offset
    grand_kinematic_matrix = GrandKinematicMatrix{T}(
        body_blob_ranges, body_unknown_packed_start, n_blobs, n_unknown_dofs,
    )

    return SystemWorkspace{T, typeof(bodies), typeof(grand_kinematic_matrix)}(
        bodies,
        zeros(T, 3 * n_blobs),     # blob_positions
        grand_kinematic_matrix,
        zeros(T, 3 * n_blobs),     # blob_forces
        zeros(T, 3 * n_blobs),     # blob_velocities (Kψ̇)
        zeros(T, n_unknown_dofs),  # phase_velocity_u
        zeros(T, n_solve),         # rhs
        zeros(T, n_solve),         # solve_vector (warm-start initial guess)
        zeros(T, max_phase_dof),   # local_phase_velocity
        zeros(T, max_phase_dof),   # local_generalised_force
        zeros(T, max_phase_dof),   # local_elastic_generalised_force
        body_blob_ranges,
        body_phase_ranges,
        body_unknown_local_dof_indices,
        body_known_local_dof_indices,
        body_force_rhs_indices,
        body_unknown_packed_start,
        n_blobs,
        n_unknown_dofs,
        total_phase_dof_count,
        zeros(T, total_phase_dof_count),  # assembled_generalised_forces
        zeros(T, total_phase_dof_count),  # assembled_phase_velocities
    )
end

"""
    update_configuration!(ws::SystemWorkspace) -> Nothing

Write the blob positions and the grand kinematic matrix of the bodies' present state.
Called once per solve, which reads both — specs/solver/simulation_loop.md §2.

Each stored column is the blob velocity of its body when that phase velocity is one
and the others are zero — specs/solver/saddle_point_operator.md §Grand Kinematic Matrix.
"""
function update_configuration!(ws::SystemWorkspace{T}) where {T<:AbstractFloat}
    phase_velocity = ws.local_phase_velocity
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        write_blob_positions!(ws.blob_positions, body, ws.body_blob_ranges[i])
        block = ws.grand_kinematic_matrix.blocks[i]
        fill!(block, zero(T))  # `apply_kinematics!` adds to what is there
        fill!(phase_velocity, zero(T))
        for (column, local_dof) in enumerate(ws.body_unknown_local_dof_indices[i])
            phase_velocity[local_dof] = one(T)
            apply_kinematics!(
                view(block, :, column), body, phase_velocity, 1:blob_count(body),
            )
            phase_velocity[local_dof] = zero(T)
        end
    end
    return nothing
end
