"""
    saddle_point_system(workspace, mobility, mobility_wall_clock_ns) -> LinearOperator

The matrix A of the saddle-point system, which acts on [Λ; ψ̇_u]:

    A = [  M    -K_u ]
        [ -K_uᵀ   0  ]

Every product reads the blob positions and the grand kinematic matrix that
`workspace` holds at that moment, and adds the time it spends in the mobility to
`mobility_wall_clock_ns` — specs/solver/saddle_point_operator.md §The Operator.
"""
function saddle_point_system(
    workspace::SystemWorkspace{T},
    mobility::AbstractMobility,
    mobility_wall_clock_ns::Base.RefValue{UInt64},
) where {T<:AbstractFloat}
    blob_positions = workspace.blob_positions
    K = workspace.grand_kinematic_matrix
    blob_rows = packed_blob_range(workspace)
    phase_rows = packed_unknown_range(workspace)
    on_gpu = runs_on_gpu(mobility)
    # -K_u·ψ̇_u, while the GPU writes M·Λ into the output
    kinematic_velocities = zeros(T, on_gpu ? size(K, 1) : 0)

    function timed_mobility!(blob_velocities, blob_forces)
        start_ns = time_ns()
        apply_mobility!(blob_velocities, mobility, blob_positions, blob_forces)
        mobility_wall_clock_ns[] += time_ns() - start_ns
        return nothing
    end

    function product!(y, x)
        blob_velocities, generalised_forces = view(y, blob_rows), view(y, phase_rows)
        blob_forces, phase_velocities = view(x, blob_rows), view(x, phase_rows)
        if on_gpu
            # The CPU would wait for the GPU: it does the K work meanwhile. The
            # mobility stays in this task — §Order of the work.
            kinematics = Threads.@spawn begin
                mul!(kinematic_velocities, K, phase_velocities, -1, false)
                mul!(generalised_forces, K', blob_forces, -1, false)
            end
            timed_mobility!(blob_velocities, blob_forces)
            wait(kinematics)
            blob_velocities .+= kinematic_velocities
        else
            timed_mobility!(blob_velocities, blob_forces)
            mul!(blob_velocities, K, phase_velocities, -1, true)
            mul!(generalised_forces, K', blob_forces, -1, false)
        end
        return nothing
    end

    n = sum(size(K))
    return LinearOperator{T,Vector{T}}(n, n, true, true, product!)
end
