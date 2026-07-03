using StaticArrays
using Test

using Multiblob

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
#   - RigidBody prescription tuple type parameter — specs/bodies/rigid_body.md
#     §Type Stability; ensures the per-DOF prescription dispatch in
#     advance_timestep! fully specialises.
#   - SaddlePointSystem mobility parameter — specs/solver/saddle_point_operator.md.

@testset "Type stability of apply_saddle_point!" begin
    for T in (Float32, Float64), mobility in (RPYMobility{T}(), RPBMobility{T}())
        @testset "Element type $T, $(nameof(typeof(mobility)))" begin
            num_blobs = 12
            sphere_radius = T(0.6) * sqrt(T(num_blobs))
            zero_source = ConstantSource(zero(T))
            prescriptions_tuple = (
                PrescribedGeneralisedForce(ConstantSource(one(T))),
                PrescribedGeneralisedForce(zero_source),
                PrescribedGeneralisedForce(zero_source),
                PrescribedGeneralisedForce(zero_source),
                PrescribedGeneralisedForce(zero_source),
                PrescribedGeneralisedForce(zero_source),
            )
            # Centre height keeps every blob strictly above z = a = 1 so the
            # config is valid for the half-space RPB kernel too —
            # specs/mobility/half_space_rpb.md §Preconditions.
            body = RigidSphere(
                num_blobs, sphere_radius,
                SVector{3,T}(0, 0, sphere_radius + T(1.5)), Orientation{T}(),
                prescriptions_tuple
            )
            workspace = SystemWorkspace((body,), T)
            sim = Simulation(workspace, mobility, ExplicitEulerIntegrator())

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
