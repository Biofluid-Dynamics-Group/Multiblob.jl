"""
    SaddlePointSystem{T<:AbstractFloat, WS<:SystemWorkspace, M<:AbstractMobility}

Matrix-free saddle-point operator for the constrained multiblob solve.
Acts on the packed unknown vector
[Λ (3N); ψ̇_u (d_u)] — specs/solver/saddle_point_operator.md.

Implements the LinearAlgebra.mul! interface required by IterativeSolvers.jl.
"""
struct SaddlePointSystem{T<:AbstractFloat, WS<:SystemWorkspace, M<:AbstractMobility}
    workspace::WS
    mobility::M
    total_size::Int  # = 3N + d_u
end

"""
    SaddlePointSystem(workspace::SystemWorkspace{T}, mobility::AbstractMobility)

Convenience constructor: derive `total_size = 3 * n_blobs + n_unknown_dofs` from the
workspace metadata. Used at simulation setup so the operator is built once and reused
across all timesteps — specs/solver/saddle_point_operator.md §Structural Metadata.
"""
function SaddlePointSystem(
    workspace::SystemWorkspace{T}, mobility::AbstractMobility
) where {T<:AbstractFloat}
    total_size = 3 * workspace.n_blobs + workspace.n_unknown_dofs
    return SaddlePointSystem{T, typeof(workspace), typeof(mobility)}(
        workspace, mobility, total_size
    )
end

Base.size(A::SaddlePointSystem) = (A.total_size, A.total_size)
Base.size(A::SaddlePointSystem, ::Integer) = A.total_size
Base.eltype(::Type{SaddlePointSystem{T,WS,M}}) where {T,WS,M} = T

function LinearAlgebra.mul!(
    y::AbstractVector, A::SaddlePointSystem, x::AbstractVector
)
    apply_saddle_point!(y, A, x)
    return y
end

"""
    apply_saddle_point!(y, A::SaddlePointSystem, x) -> Nothing

Apply the matrix-free saddle-point operator: y ← A·x.

Notation (theory/saddle-point/resistance_mobility.md §3):
  u-DOFs: force Q_u prescribed, velocity ψ̇_u unknown.
  k-DOFs: velocity ψ̇_k prescribed, force Q_k unknown.

Input  x = [Λ (3N); ψ̇_u (d_u)]
Output y = [M·Λ - K_u·ψ̇_u ;  -K_u^T·Λ]

The per-body block actions walk the body tuple with the same Val-recursive
idiom as `_write_prescribed_force_step!` (advance_timestep.jl): a runtime
`ws.bodies[i]` load from a *heterogeneous* body tuple is union-typed and
boxes per iteration, which is measurable allocation inside the GMRES hot
loop (mixed rigid + dumbbell populations). Compile-time indices keep every
body access concretely typed — specs/bodies/bead_spring_dumbbell.md
§Performance Notes.
"""
function apply_saddle_point!(
    y::AbstractVector,
    A::SaddlePointSystem{T},
    x::AbstractVector
) where {T<:AbstractFloat}
    ws = A.workspace
    N3 = 3 * ws.n_blobs

    # Unpack Λ into workspace buffer; zero lower block of output
    copyto!(ws.blob_forces, @view x[packed_blob_range(ws)])
    fill!(@view(y[packed_unknown_range(ws)]), zero(T))

    # Upper block step 1: M·Λ, written straight into the output's upper block
    # (overwrites). The operator keeps no velocity buffer of its own, so no
    # workspace array ever holds a Krylov-vector image between steps.
    # Instrumented for logging — specs/solver/logging.md §Mobility
    # instrumentation.
    upper_block = @view y[packed_blob_range(ws)]
    mobility_start_ns = time_ns()
    apply_mobility!(upper_block, A.mobility, ws.blob_positions, ws.blob_forces)
    ws.mobility_wall_clock_ns[] += time_ns() - mobility_start_ns

    # Upper block step 2: accumulate -K_u·ψ̇_u (apply_kinematics! accumulates,
    # so passing negated ψ̇_u_local gives M·Λ - K_u·ψ̇_u)
    _accumulate_unknown_kinematics!(upper_block, ws, x, N3, Val(length(ws.bodies)))

    # Lower block: -K_u^T·Λ. The selective adjoint computes only the entries
    # indexed by `unknown_local`, so no per-blob work is wasted on prescribed-DOF
    # rows that are about to be discarded.
    _accumulate_unknown_adjoint!(y, ws, N3, Val(length(ws.bodies)))

    return nothing
end

@inline function _accumulate_unknown_kinematics!(
    ::AbstractVector, ::SystemWorkspace, ::AbstractVector, ::Int, ::Val{0}
)
    return nothing
end

@inline function _accumulate_unknown_kinematics!(
    upper_block::AbstractVector,
    ws::SystemWorkspace{T},
    x::AbstractVector,
    N3::Int,
    ::Val{I},
) where {T<:AbstractFloat,I}
    body = ws.bodies[I]  # compile-time index: concretely typed body access
    fill!(ws.local_phase_velocity, zero(T))
    unknown_local = ws.body_unknown_local_dof_indices[I]
    packed_start = ws.body_unknown_packed_start[I]
    for (k, local_dof) in enumerate(unknown_local)
        ws.local_phase_velocity[local_dof] = -x[N3 + packed_start + k - 1]
    end
    apply_kinematics!(
        upper_block, body, ws.local_phase_velocity, ws.body_blob_ranges[I]
    )
    return _accumulate_unknown_kinematics!(upper_block, ws, x, N3, Val(I - 1))
end

@inline function _accumulate_unknown_adjoint!(
    ::AbstractVector, ::SystemWorkspace, ::Int, ::Val{0}
)
    return nothing
end

@inline function _accumulate_unknown_adjoint!(
    y::AbstractVector,
    ws::SystemWorkspace{T},
    N3::Int,
    ::Val{I},
) where {T<:AbstractFloat,I}
    body = ws.bodies[I]  # compile-time index: concretely typed body access
    unknown_local = ws.body_unknown_local_dof_indices[I]
    fill!(ws.local_generalised_force, zero(T))
    apply_adjoint_kinematics!(
        ws.local_generalised_force, body, ws.blob_forces,
        ws.body_blob_ranges[I], unknown_local
    )
    packed_start = ws.body_unknown_packed_start[I]
    for (k, local_dof) in enumerate(unknown_local)
        y[N3 + packed_start + k - 1] -= ws.local_generalised_force[local_dof]
    end
    return _accumulate_unknown_adjoint!(y, ws, N3, Val(I - 1))
end
