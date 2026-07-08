using LinearAlgebra
using StaticArrays
using Test

using Multiblob

# Local helper: build a length-6 prescription tuple with a constant
# `PrescribedGeneralisedForce` on every DOF. Mirrors the pre-refactor
# pattern of passing `(mask = all-false, vel_values, force_values)`.
function _force_free_prescriptions(::Type{T}) where {T<:AbstractFloat}
    zero_source = ConstantSource(zero(T))
    return ntuple(_ -> PrescribedGeneralisedForce(zero_source), Val(6))
end

@testset "RigidBody" begin

    @testset "RigidSphere construction" begin
        T = Float32
        num_blobs = 10
        sphere_radius = T(2)

        body = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            _force_free_prescriptions(T)
        )

        @test blob_count(body) == num_blobs
        @test phase_dof_count(body) == 6
        for α in 1:num_blobs
            @test isapprox(norm(body.reference_blobs[α]), sphere_radius; atol=T(1e-5))
        end
    end

    @testset "Geometry" begin
        T = Float32
        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]

        # Identity body at origin: spatial positions equal reference blobs
        body_identity = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            _force_free_prescriptions(T)
        )
        positions = zeros(T, 6)
        write_blob_positions!(positions, body_identity, 1:2)
        @test isapprox(positions[1:3], T[1, 0, 0]; atol=T(1e-6))
        @test isapprox(positions[4:6], T[0, 1, 0]; atol=T(1e-6))

        # Translated body: spatial positions = centre_position + reference_blobs[α]
        body_translated = RigidBody(
            SVector{3,T}(1, 2, 3), Orientation{T}(), reference_blobs,
            _force_free_prescriptions(T)
        )
        positions_translated = zeros(T, 6)
        write_blob_positions!(positions_translated, body_translated, 1:2)
        @test isapprox(positions_translated[1:3], T[2, 2, 3]; atol=T(1e-6))
        @test isapprox(positions_translated[4:6], T[1, 3, 3]; atol=T(1e-6))

        # Rotated body: 90° around z-axis maps [1,0,0] → [0,1,0]
        rotation_z90 = Orientation(SVector{3,T}(0, 0, 1), T(π / 2))
        body_rotated = RigidBody(
            SVector{3,T}(0, 0, 0), rotation_z90, [SVector{3,T}(1, 0, 0)],
            _force_free_prescriptions(T)
        )
        positions_rotated = zeros(T, 3)
        write_blob_positions!(positions_rotated, body_rotated, 1:1)
        @test isapprox(positions_rotated[1], T(0); atol=T(1e-6))
        @test isapprox(positions_rotated[2], T(1); atol=T(1e-6))
        @test isapprox(positions_rotated[3], T(0); atol=T(1e-6))
    end

    @testset "Kinematics" begin
        T = Float32

        # Two blobs: one on x-axis, one on y-axis; identity orientation at origin
        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]
        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            _force_free_prescriptions(T)
        )

        # Pure translation: every blob velocity equals the translational velocity
        phase_velocity_trans = T[2, 3, 4, 0, 0, 0]
        blob_velocities_trans = zeros(T, 6)
        apply_kinematics!(blob_velocities_trans, body, phase_velocity_trans, 1:2)
        @test isapprox(blob_velocities_trans[1:3], T[2, 3, 4]; atol=T(1e-6))
        @test isapprox(blob_velocities_trans[4:6], T[2, 3, 4]; atol=T(1e-6))

        # Pure rotation about z-axis with blob on z-axis: velocity is zero
        # cross(ω_z * ẑ, R * ẑ) = 0
        body_zblob = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), [SVector{3,T}(0, 0, 1)],
            _force_free_prescriptions(T)
        )
        phase_velocity_rot = T[0, 0, 0, 0, 0, 1]
        blob_velocities_zblob = zeros(T, 3)
        apply_kinematics!(blob_velocities_zblob, body_zblob, phase_velocity_rot, 1:1)
        @test isapprox(blob_velocities_zblob, zeros(T, 3); atol=T(1e-6))

        # Adjoint is transpose of kinematics: ⟨λ, Kψ⟩ = ⟨Kᵀλ, ψ⟩
        phase_velocity_adj = T[1, 2, 3, 0.1, 0.2, 0.3]
        blob_forces = T[0.5, 0.3, 0.2, 0.4, 0.1, 0.6]
        blob_velocities_adj = zeros(T, 6)
        generalised_force = zeros(T, 6)
        apply_kinematics!(blob_velocities_adj, body, phase_velocity_adj, 1:2)
        apply_adjoint_kinematics!(
            generalised_force, body, blob_forces, 1:2, [1, 2, 3, 4, 5, 6]
        )
        @test isapprox(
            dot(blob_forces, blob_velocities_adj),
            dot(generalised_force, phase_velocity_adj);
            atol=T(1e-5)
        )
    end

    @testset "Prescribed data" begin
        T = Float32
        vel_values = SVector{6,T}(1, 2, 3, 4, 5, 6)
        force_values = SVector{6,T}(7, 8, 9, 10, 11, 12)
        # Mask was originally (true, false, false, false, false, false) — DOF 1
        # is k-type (velocity prescribed), DOFs 2-6 are u-type (force prescribed).
        # Per-DOF tuple: DOF j carries the value at index j of the corresponding
        # source vector (matches the pre-refactor evaluator semantics, which
        # indexed both vectors by local DOF regardless of mask).
        prescriptions_tuple = (
            PrescribedPhaseVelocity(ConstantSource(vel_values[1])),
            PrescribedGeneralisedForce(ConstantSource(force_values[2])),
            PrescribedGeneralisedForce(ConstantSource(force_values[3])),
            PrescribedGeneralisedForce(ConstantSource(force_values[4])),
            PrescribedGeneralisedForce(ConstantSource(force_values[5])),
            PrescribedGeneralisedForce(ConstantSource(force_values[6])),
        )

        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )

        body_prescriptions = prescriptions(body)
        @test length(body_prescriptions) == 6
        @test body_prescriptions[1] isa PrescribedPhaseVelocity{ConstantSource{T}}
        for j in 2:6
            @test body_prescriptions[j] isa PrescribedGeneralisedForce{ConstantSource{T}}
        end

        axis_state = prescription_axis_state_vector(body)
        @test axis_state isa SVector{0,T}
        @test prescription_axis_bounds(body) == ()

        @test evaluate(body_prescriptions[1].source, axis_state, zero(T)) == vel_values[1]
        for j in 2:6
            @test evaluate(body_prescriptions[j].source, axis_state, zero(T)) ==
                force_values[j]
        end

        params = body_parameters(body)
        @test params["kind"] == "RigidSphere"
        @test params["num_blobs"] == 5
        @test params["radius"] == T(1)
        @test params["seeding"] == "fibonacci"
    end

    @testset "Selective adjoint kinematics" begin
        # apply_adjoint_kinematics! takes the unknown-DOF index set so that only
        # the entries the solver consumes are computed — specs/bodies/body.md
        # §Adjoint kinematics.
        T = Float32

        # Two blobs on the x- and y-axes with non-trivial blob forces:
        # net force = (0.9, 0.4, 0.8); net torque about origin = (0, 0, ?).
        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]
        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            _force_free_prescriptions(T)
        )
        blob_forces = T[0.5, 0.3, 0.2, 0.4, 0.1, 0.6]

        # Reference: full 5-arg call computes both force (1:3) and torque (4:6).
        full = zeros(T, 6)
        apply_adjoint_kinematics!(full, body, blob_forces, 1:2, [1, 2, 3, 4, 5, 6])

        # Selective: only torque DOFs requested. Entries 1:3 must remain zero;
        # entries 4:6 must equal the full-call torque.
        torque_only = zeros(T, 6)
        apply_adjoint_kinematics!(torque_only, body, blob_forces, 1:2, [4, 5, 6])
        @test isapprox(torque_only[1:3], zeros(T, 3); atol=T(1e-6))
        @test isapprox(torque_only[4:6], full[4:6]; atol=T(1e-6))

        # Selective: only force DOFs requested. Entries 4:6 must remain zero.
        force_only = zeros(T, 6)
        apply_adjoint_kinematics!(force_only, body, blob_forces, 1:2, [1, 2, 3])
        @test isapprox(force_only[1:3], full[1:3]; atol=T(1e-6))
        @test isapprox(force_only[4:6], zeros(T, 3); atol=T(1e-6))

        # Empty unknown set: early return; output untouched.
        empty_call = zeros(T, 6)
        apply_adjoint_kinematics!(empty_call, body, blob_forces, 1:2, Int[])
        @test isapprox(empty_call, zeros(T, 6); atol=T(1e-6))
    end

    @testset "Time-dependent prescribed data" begin
        T = Float32

        # Time-dependent prescriptions: each per-DOF source is an
        # `AnalyticSource` receiving `(axis_state, simulation_time)` —
        # specs/data-handling/prescriptions.md §AnalyticSource.
        velocity_source = AnalyticSource((axes, time) -> time)
        force_source = AnalyticSource((axes, time) -> T(2) * time)
        zero_source = ConstantSource(zero(T))

        # Match original semantics: DOFs 1-3 were k-type with vel_values[j] = (t,0,0)
        # so DOF 1 → t, DOFs 2-3 → 0. DOFs 4-6 were u-type with
        # force_values[j] = (0, 2t, 0) → DOF 5 evaluates to 2t, the rest 0.
        prescriptions_tuple = (
            PrescribedPhaseVelocity(velocity_source),
            PrescribedPhaseVelocity(zero_source),
            PrescribedPhaseVelocity(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(force_source),
            PrescribedGeneralisedForce(zero_source),
        )

        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            [SVector{3,T}(1, 0, 0)],
            prescriptions_tuple
        )

        body_prescriptions = prescriptions(body)
        axis_state = prescription_axis_state_vector(body)

        @test evaluate(body_prescriptions[1].source, axis_state, T(2.5)) == T(2.5)
        @test evaluate(body_prescriptions[5].source, axis_state, T(1.5)) == T(3.0)
    end

    @testset "Elastic generalised force default no-op" begin
        # A body without elastic energy hits the no-op default on
        # `AbstractBody` and contributes nothing — specs/bodies/body.md
        # §Elastic generalised force.
        T = Float32
        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            _force_free_prescriptions(T)
        )

        generalised_force = T[1, 2, 3, 4, 5, 6]
        result = add_elastic_generalised_force!(generalised_force, body)
        @test result === nothing
        @test generalised_force == T[1, 2, 3, 4, 5, 6]

        # Hot-path contract: the default must be allocation-free.
        add_elastic_generalised_force!(generalised_force, body)  # warmup
        @test (@allocated add_elastic_generalised_force!(
            generalised_force, body,
        )) == 0
    end

    @testset "State update" begin
        T = Float32
        dt = T(0.5)

        # Pure translation: centre_position advances by dt * translational_velocity
        body_trans = RigidSphere(
            5, T(1),
            SVector{3,T}(1, 0, 0), Orientation{T}(),
            _force_free_prescriptions(T)
        )
        phase_velocity_trans = T[2, 4, 0, 0, 0, 0]
        update_state!(body_trans, phase_velocity_trans, dt)
        @test isapprox(body_trans.centre_position, SVector{3,T}(2, 2, 0); atol=T(1e-6))
        @test isapprox(
            body_trans.orientation.q0^2 +
            dot(body_trans.orientation.qv, body_trans.orientation.qv),
            one(T); atol=T(1e-6)
        )

        # Pure rotation: centre_position unchanged; quaternion norm preserved
        body_rot = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            _force_free_prescriptions(T)
        )
        phase_velocity_rot = T[0, 0, 0, 0, 0, 1]
        update_state!(body_rot, phase_velocity_rot, dt)
        @test isapprox(body_rot.centre_position, SVector{3,T}(0, 0, 0); atol=T(1e-6))
        @test isapprox(
            body_rot.orientation.q0^2 +
            dot(body_rot.orientation.qv, body_rot.orientation.qv),
            one(T); atol=T(1e-6)
        )
    end

end
