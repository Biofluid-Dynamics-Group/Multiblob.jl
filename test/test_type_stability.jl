using StaticArrays
using Test

using ConstrainedMultiblob

# Type stability of the matrix-free saddle-point hot path.
#
# `@inferred` errors if the call's inferred return type does not match the actual
# returned value's type — i.e., if any inner dispatch site is dynamic. The
# saddle-point operator is the inner loop of GMRES, so any type instability here
# would surface as repeated allocations / dynamic dispatch in profiles.
#
# This test covers, in one shot:
#   - SystemWorkspace tuple parameter (Bodies::Tuple) — specs/solver/simulation_loop.md
#     §Setup §Type stability of the bundle.
#   - RigidBody callable type parameters (PrescribedVelocityFn, PrescribedForcesFn) —
#     specs/bodies/rigid_body.md §Prescribed Data §Type stability of callable fields.
#   - SaddlePointSystem mobility parameter — specs/solver/saddle_point_operator.md.

@testset "Type stability of apply_saddle_point!" begin
    for T in (Float32, Float64)
        @testset "Element type $T" begin
            num_blobs = 12
            sphere_radius = T(0.6) * sqrt(T(num_blobs))
            body = RigidSphere(
                num_blobs, sphere_radius,
                SVector{3,T}(0, 0, 0), Orientation{T}(),
                SVector{6,Bool}(false, false, false, false, false, false),
                SVector{6,T}(0, 0, 0, 0, 0, 0),
                SVector{6,T}(1, 0, 0, 0, 0, 0)
            )
            workspace = SystemWorkspace((body,), T)
            sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())

            # Seed spatial blob positions: apply_saddle_point! reads
            # workspace.blob_positions but does not write them.
            for i in eachindex(workspace.bodies)
                write_blob_positions!(
                    workspace.blob_positions, workspace.bodies[i],
                    workspace.body_blob_ranges[i]
                )
            end

            total_size = 3 * workspace.n_blobs + workspace.n_unknown_dofs
            x = zeros(T, total_size)
            y = zeros(T, total_size)
            x[1] = one(T)  # non-trivial input so all branches exercise

            result = @inferred apply_saddle_point!(y, sim.saddle, x)
            @test result === nothing
        end
    end
end
