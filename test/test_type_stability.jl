using StaticArrays
using Test

using Multiblob

# Type stability of the matrix-free saddle-point hot path.
#
# `@inferred` errors if the call's inferred return type does not match the actual
# returned value's type — i.e., if any inner dispatch site is dynamic. The
# saddle-point operator is the inner loop of the iterative solve, so any type
# instability here would surface as repeated allocations / dynamic dispatch in
# profiles.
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

# Cilium hot-path actions must be type-stable and allocation-free —
# specs/bodies/fourier_cilium.md §Performance Notes. Beat evaluation unrolls over
# the static coefficient tables and returns SVector{3} blocks; the node loop
# mirrors the rigid body's reference-blob loop.
@testset "Type stability and allocations of Cilium hot path" begin
    for T in (Float32, Float64)
        beat = fulford_blake_beat(T)
        body = Cilium(
            beat, T(10), SVector{3,T}(0, 0, 0), SVector{3,T}(0, 0, 1),
            SVector{3,T}(1, 0, 0), 8; initial_phase = T(0.7),
        )
        n = blob_count(body)
        assigned = 1:n
        positions = zeros(T, 3n)
        velocities = zeros(T, 3n)
        forces = T.(collect(1:3n))
        phase_velocity = T[0.9]
        generalised_force = zeros(T, 1)
        selected = [1]

        @test (@inferred prescription_axis_state_vector(body)) isa SVector{1,T}
        @test (@inferred write_blob_positions!(positions, body, assigned)) === nothing
        @test (@inferred apply_kinematics!(velocities, body, phase_velocity, assigned)) ===
            nothing
        @test (@inferred apply_adjoint_kinematics!(
            generalised_force, body, forces, assigned, selected,
        )) === nothing

        # Warm up before measuring so compilation is not charged to @allocated.
        write_blob_positions!(positions, body, assigned)
        apply_kinematics!(velocities, body, phase_velocity, assigned)
        apply_adjoint_kinematics!(generalised_force, body, forces, assigned, selected)
        prescription_axis_state_vector(body)
        @test (@allocated write_blob_positions!(positions, body, assigned)) == 0
        @test (@allocated apply_kinematics!(velocities, body, phase_velocity, assigned)) == 0
        @test (@allocated apply_adjoint_kinematics!(
            generalised_force, body, forces, assigned, selected,
        )) == 0
        # Measured inside a function: at testset scope Julia 1.11 boxes the
        # returned SVector, and @allocated charges that box to the call.
        axis_bytes() = @allocated prescription_axis_state_vector(body)
        axis_bytes()
        @test axis_bytes() == 0
    end
end
