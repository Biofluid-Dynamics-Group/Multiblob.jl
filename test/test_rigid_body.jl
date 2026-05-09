using LinearAlgebra
using StaticArrays
using Test

using ConstrainedMultiblob

@testset "RigidBody" begin

    @testset "RigidSphere construction" begin
        T = Float32
        num_blobs = 10
        sphere_radius = T(2)
        mask = SVector{6,Bool}(false, false, false, false, false, false)
        vel_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        force_values = SVector{6,T}(1, 0, 0, 0, 0, 0)

        body = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            mask, vel_values, force_values
        )

        @test blob_count(body) == num_blobs
        @test phase_dof_count(body) == 6
        for α in 1:num_blobs
            @test isapprox(norm(body.reference_blobs[α]), sphere_radius; atol=T(1e-5))
        end
    end

    @testset "Geometry" begin
        T = Float32
        mask = SVector{6,Bool}(false, false, false, false, false, false)
        vel_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        force_values = SVector{6,T}(0, 0, 0, 0, 0, 0)

        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]

        # Identity body at origin: spatial positions equal reference blobs
        body_identity = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            mask, Returns(vel_values), Returns(force_values)
        )
        positions = zeros(T, 6)
        write_blob_positions!(positions, body_identity, 1:2)
        @test isapprox(positions[1:3], T[1, 0, 0]; atol=T(1e-6))
        @test isapprox(positions[4:6], T[0, 1, 0]; atol=T(1e-6))

        # Translated body: spatial positions = center_position + reference_blobs[α]
        body_translated = RigidBody(
            SVector{3,T}(1, 2, 3), Orientation{T}(), reference_blobs,
            mask, Returns(vel_values), Returns(force_values)
        )
        positions_translated = zeros(T, 6)
        write_blob_positions!(positions_translated, body_translated, 1:2)
        @test isapprox(positions_translated[1:3], T[2, 2, 3]; atol=T(1e-6))
        @test isapprox(positions_translated[4:6], T[1, 3, 3]; atol=T(1e-6))

        # Rotated body: 90° around z-axis maps [1,0,0] → [0,1,0]
        rotation_z90 = Orientation(SVector{3,T}(0, 0, 1), T(π / 2))
        body_rotated = RigidBody(
            SVector{3,T}(0, 0, 0), rotation_z90, [SVector{3,T}(1, 0, 0)],
            mask, Returns(vel_values), Returns(force_values)
        )
        positions_rotated = zeros(T, 3)
        write_blob_positions!(positions_rotated, body_rotated, 1:1)
        @test isapprox(positions_rotated[1], T(0); atol=T(1e-6))
        @test isapprox(positions_rotated[2], T(1); atol=T(1e-6))
        @test isapprox(positions_rotated[3], T(0); atol=T(1e-6))
    end

    @testset "Kinematics" begin
        T = Float32
        mask = SVector{6,Bool}(false, false, false, false, false, false)
        vel_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        force_values = SVector{6,T}(0, 0, 0, 0, 0, 0)

        # Two blobs: one on x-axis, one on y-axis; identity orientation at origin
        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]
        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            mask, Returns(vel_values), Returns(force_values)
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
            mask, Returns(vel_values), Returns(force_values)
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
        mask = SVector{6,Bool}(true, false, false, false, false, false)
        vel_values = SVector{6,T}(1, 2, 3, 4, 5, 6)
        force_values = SVector{6,T}(7, 8, 9, 10, 11, 12)

        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            mask, vel_values, force_values
        )

        @test prescribed_phase_mask(body) == mask
        @test prescribed_phase_vel_values(body, zero(T)) == vel_values
        @test prescribed_generalised_forces(body, zero(T)) == force_values
    end

    @testset "Selective adjoint kinematics" begin
        # apply_adjoint_kinematics! takes the unknown-DOF index set so that only
        # the entries the solver consumes are computed — specs/bodies/body.md
        # §Adjoint kinematics.
        T = Float32
        mask = SVector{6,Bool}(false, false, false, false, false, false)
        vel_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        force_values = SVector{6,T}(0, 0, 0, 0, 0, 0)

        # Two blobs on the x- and y-axes with non-trivial blob forces:
        # net force = (0.9, 0.4, 0.8); net torque about origin = (0, 0, ?).
        reference_blobs = [SVector{3,T}(1, 0, 0), SVector{3,T}(0, 1, 0)]
        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(), reference_blobs,
            mask, Returns(vel_values), Returns(force_values)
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
        mask = SVector{6,Bool}(false, false, false, false, false, false)

        # Time-dependent prescriptions: callable receives (body, t) and may use
        # both arguments. specs/bodies/rigid_body.md §Prescribed Data.
        velocity_fn = (body, t) -> SVector{6,T}(t, 0, 0, 0, 0, 0)
        force_fn    = (body, t) -> SVector{6,T}(0, 2 * t, 0, 0, 0, 0)

        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            [SVector{3,T}(1, 0, 0)],
            mask, velocity_fn, force_fn
        )

        @test prescribed_phase_vel_values(body, T(2.5)) ==
            SVector{6,T}(2.5, 0, 0, 0, 0, 0)
        @test prescribed_generalised_forces(body, T(1.5)) ==
            SVector{6,T}(0, 3.0, 0, 0, 0, 0)
    end

    @testset "State update" begin
        T = Float32
        mask = SVector{6,Bool}(false, false, false, false, false, false)
        vel_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        force_values = SVector{6,T}(0, 0, 0, 0, 0, 0)
        dt = T(0.5)

        # Pure translation: center_position advances by dt * translational_velocity
        body_trans = RigidSphere(
            5, T(1),
            SVector{3,T}(1, 0, 0), Orientation{T}(),
            mask, vel_values, force_values
        )
        phase_velocity_trans = T[2, 4, 0, 0, 0, 0]
        update_state!(body_trans, phase_velocity_trans, dt)
        @test isapprox(body_trans.center_position, SVector{3,T}(2, 2, 0); atol=T(1e-6))
        @test isapprox(
            body_trans.orientation.q0^2 +
            dot(body_trans.orientation.qv, body_trans.orientation.qv),
            one(T); atol=T(1e-6)
        )

        # Pure rotation: center_position unchanged; quaternion norm preserved
        body_rot = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            mask, vel_values, force_values
        )
        phase_velocity_rot = T[0, 0, 0, 0, 0, 1]
        update_state!(body_rot, phase_velocity_rot, dt)
        @test isapprox(body_rot.center_position, SVector{3,T}(0, 0, 0); atol=T(1e-6))
        @test isapprox(
            body_rot.orientation.q0^2 +
            dot(body_rot.orientation.qv, body_rot.orientation.qv),
            one(T); atol=T(1e-6)
        )
    end

end
