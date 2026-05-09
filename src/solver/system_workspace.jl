"""
    SystemWorkspace{T<:AbstractFloat, Bodies}

Global arrays, solver buffers, and structural indexing for one timestep solve.
Owns all simulation-owned data as defined in specs/solver/simulation_loop.md.

`Bodies` is the concrete type of the body tuple (e.g. `Tuple{RigidBody{T,...}}`),
stored as a type parameter to satisfy the no-abstract-field-type constraint.
"""
struct SystemWorkspace{T<:AbstractFloat, Bodies}
    bodies::Bodies
    blob_positions::Vector{T}           # length 3N — current spatial configuration
    blob_forces::Vector{T}              # length 3N — solved Λ (blob forces)
    blob_velocities::Vector{T}          # length 3N — scratch for mobility action
    phase_velocity_u::Vector{T}         # length d_u — solved ψ̇_u (unknown phase velocities)
    rhs::Vector{T}                      # length 3N + d_u — right-hand side of saddle-point system
    solve_vector::Vector{T}             # length 3N + d_u — warm-start initial guess and solution
    local_phase_velocity::Vector{T}     # scratch (max phase DOF count) — one body's phase velocity during kinematic map applications
    local_generalised_force::Vector{T}  # scratch (max phase DOF count) — one body's K^T·Λ during adjoint map applications
    body_blob_ranges::Vector{UnitRange{Int}}
    body_phase_ranges::Vector{UnitRange{Int}}
    # Per body: local DOF indices that are u-type (force prescribed, velocity unknown)
    body_unknown_local_dof_indices::Vector{Vector{Int}}
    # Per body: start offset in the packed ψ̇_u vector
    body_unknown_packed_start::Vector{Int}
    n_blobs::Int
    n_unknown_dofs::Int                 # d_u
end

"""
    SystemWorkspace(bodies::Tuple, ::Type{T}=Float64) -> SystemWorkspace{T,...}

Construct a workspace for the given body tuple. Allocates all global arrays and
computes structural indexing metadata — specs/solver/simulation_loop.md §Setup.

`bodies` must be a `Tuple` of concrete body types (not `Vector{AbstractBody}`).
"""
function SystemWorkspace(bodies::Tuple, ::Type{T}=Float64) where {T<:AbstractFloat}
    n_bodies = length(bodies)

    # Build blob and phase ranges
    body_blob_ranges  = Vector{UnitRange{Int}}(undef, n_bodies)
    body_phase_ranges = Vector{UnitRange{Int}}(undef, n_bodies)
    blob_offset  = 0
    phase_offset = 0
    for i in 1:n_bodies
        b = bodies[i]
        nb = blob_count(b)
        np = phase_dof_count(b)
        body_blob_ranges[i]  = blob_offset  + 1 : blob_offset  + nb
        body_phase_ranges[i] = phase_offset + 1 : phase_offset + np
        blob_offset  += nb
        phase_offset += np
    end
    n_blobs = blob_offset

    # Identify u-type DOFs (prescribed force, unknown velocity) per body
    body_unknown_local_dof_indices = Vector{Vector{Int}}(undef, n_bodies)
    body_unknown_packed_start      = Vector{Int}(undef, n_bodies)
    packed_offset = 0
    max_phase_dof = 0
    for i in 1:n_bodies
        b    = bodies[i]
        mask = prescribed_phase_mask(b)
        np   = phase_dof_count(b)
        unknown_local = [j for j in 1:np if !mask[j]]
        body_unknown_local_dof_indices[i] = unknown_local
        body_unknown_packed_start[i]      = packed_offset + 1
        packed_offset += length(unknown_local)
        max_phase_dof  = max(max_phase_dof, np)
    end
    n_unknown_dofs = packed_offset

    n_solve = 3 * n_blobs + n_unknown_dofs

    return SystemWorkspace{T, typeof(bodies)}(
        bodies,
        zeros(T, 3 * n_blobs),     # blob_positions
        zeros(T, 3 * n_blobs),     # blob_forces
        zeros(T, 3 * n_blobs),     # blob_velocities
        zeros(T, n_unknown_dofs),  # phase_velocity_u
        zeros(T, n_solve),         # rhs
        zeros(T, n_solve),         # solve_vector (warm-start initial guess)
        zeros(T, max_phase_dof),   # local_phase_velocity
        zeros(T, max_phase_dof),   # local_generalised_force
        body_blob_ranges,
        body_phase_ranges,
        body_unknown_local_dof_indices,
        body_unknown_packed_start,
        n_blobs,
        n_unknown_dofs
    )
end
