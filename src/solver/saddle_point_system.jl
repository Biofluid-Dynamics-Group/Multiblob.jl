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

    # Upper block step 1: M·Λ → blob_velocities (overwrites). Instrumented for
    # logging — specs/solver/logging.md §Mobility instrumentation.
    mobility_start_ns = time_ns()
    apply_mobility!(ws.blob_velocities, A.mobility, ws.blob_positions, ws.blob_forces)
    ws.mobility_wall_clock_ns[] += time_ns() - mobility_start_ns

    # Upper block step 2: accumulate -K_u·ψ̇_u into blob_velocities
    # (apply_kinematics! accumulates, so passing negated ψ̇_u_local gives M·Λ - K_u·ψ̇_u)
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        fill!(ws.local_phase_velocity, zero(T))
        unknown_local = ws.body_unknown_local_dof_indices[i]
        packed_start = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            ws.local_phase_velocity[local_dof] = -x[N3 + packed_start + k - 1]
        end
        apply_kinematics!(
            ws.blob_velocities, body, ws.local_phase_velocity, ws.body_blob_ranges[i]
        )
    end

    copyto!(@view(y[packed_blob_range(ws)]), ws.blob_velocities)

    # Lower block: -K_u^T·Λ. The selective adjoint computes only the entries
    # indexed by `unknown_local`, so no per-blob work is wasted on prescribed-DOF
    # rows that are about to be discarded.
    for i in eachindex(ws.bodies)
        body = ws.bodies[i]
        unknown_local = ws.body_unknown_local_dof_indices[i]
        fill!(ws.local_generalised_force, zero(T))
        apply_adjoint_kinematics!(
            ws.local_generalised_force, body, ws.blob_forces,
            ws.body_blob_ranges[i], unknown_local
        )
        packed_start = ws.body_unknown_packed_start[i]
        for (k, local_dof) in enumerate(unknown_local)
            y[N3 + packed_start + k - 1] -= ws.local_generalised_force[local_dof]
        end
    end

    return nothing
end
