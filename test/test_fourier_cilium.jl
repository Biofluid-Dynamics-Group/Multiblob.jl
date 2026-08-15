using LinearAlgebra
using StaticArrays
using Test

using Multiblob

# Fourier-type-beat cilium: a prescribed-shape body parametrised by a scalar
# phase, attached to a surface. Contracts under test:
#   specs/bodies/fourier_cilium.md (type, attachment, maps, packing, axis)
#   theory/cilia/fourier_beat_cilium.md (motion function, kinematics)

@testset "Cilium" begin

    @testset "Construction and validation" begin
        T = Float64
        beat = fulford_blake_beat(T)
        L = T(10)
        base = SVector{3,T}(0, 0, 0)
        normal = SVector{3,T}(0, 0, 1)
        stroke = SVector{3,T}(1, 0, 0)
        num_blobs = 8

        body = Cilium(beat, L, base, normal, stroke, num_blobs)
        @test body isa Cilium
        @test blob_count(body) == num_blobs          # base node skipped
        @test phase_dof_count(body) == 1
        @test length(body.node_coordinates) == num_blobs
        @test issorted(body.node_coordinates)
        @test all(0 .< body.node_coordinates .<= 1)
        @test body.node_coordinates[end] ≈ T(1) atol = 1e-10

        # Default prescription: a single u-type zero (passive cilium).
        @test prescriptions(body) isa NTuple{1,AbstractPrescription}
        @test prescriptions(body)[1] isa PrescribedGeneralisedForce

        # Validation.
        @test_throws ArgumentError Cilium(beat, T(-1), base, normal, stroke, num_blobs)
        @test_throws ArgumentError Cilium(beat, L, base, normal, stroke, 0)
        @test_throws ArgumentError Cilium(
            beat, L, base, SVector{3,T}(0, 0, 0), stroke, num_blobs,
        )
        # stroke parallel to normal ⇒ no in-plane stroke axis.
        @test_throws ArgumentError Cilium(
            beat, L, base, normal, SVector{3,T}(0, 0, 2), num_blobs,
        )
    end

    @testset "Geometry (write_blob_positions!)" begin
        T = Float64
        beat = fulford_blake_beat(T)
        L = T(10)
        base = SVector{3,T}(0, 0, 0)
        normal = SVector{3,T}(0, 0, 1)
        stroke = SVector{3,T}(1, 0, 0)
        num_blobs = 8
        body = Cilium(beat, L, base, normal, stroke, num_blobs; initial_phase = T(0))

        positions = zeros(T, 3 * num_blobs)
        write_blob_positions!(positions, body, 1:num_blobs)

        # Attachment R = [x̂ | ẑ | x̂×ẑ] maps a body-frame (a, b, 0) to (a, 0, b),
        # so xⁿ = base + L (ξ̂₁, 0, ξ̂₂). The tip node (s̃ = 1) at ψ = 0 uses
        # ξ̂(1, 0) = (-0.5035, 0.8195, 0) — theory §1 tables + §2 attachment.
        tip = positions[3 * num_blobs - 2 : 3 * num_blobs]
        @test tip ≈ [L * (-0.5035), T(0), L * T(0.8195)] atol = 1e-10

        # Every retained node matches the motion function directly.
        for (α, s̃) in enumerate(body.node_coordinates)
            expected = base +
                L * rotate(body.orientation, beat_reference_position(beat, s̃, body.phase))
            @test positions[3α - 2 : 3α] ≈ expected atol = 1e-12
        end

        # The base point x₀ is a geometric anchor, not a blob.
        @test all(positions[1:3] .!= base) || body.node_coordinates[1] > 0
    end

    @testset "Kinematic / adjoint consistency" begin
        T = Float64
        beat = fulford_blake_beat(T)
        L = T(7)
        base = SVector{3,T}(0.5, -1, 2)
        normal = normalize(SVector{3,T}(0.2, 0.1, 1))
        stroke = SVector{3,T}(1, 0.3, 0)
        num_blobs = 6
        body = Cilium(beat, L, base, normal, stroke, num_blobs; initial_phase = T(1.1))
        n3 = 3 * num_blobs

        # Kᵀ identity: ⟨K ψ̇, λ⟩ = ψ̇ (Kᵀ λ) — theory/constrained_multiblob_method.md §1.
        ψ̇ = T(0.7)
        blob_velocities = zeros(T, n3)
        apply_kinematics!(blob_velocities, body, [ψ̇], 1:num_blobs)

        λ = T.(collect(range(-1, 1; length = n3)))
        Q = zeros(T, 1)
        apply_adjoint_kinematics!(Q, body, λ, 1:num_blobs, [1])
        @test dot(blob_velocities, λ) ≈ ψ̇ * Q[1] atol = 1e-12

        # Empty selected DOFs ⇒ no work, no accumulation.
        Q2 = zeros(T, 1)
        apply_adjoint_kinematics!(Q2, body, λ, 1:num_blobs, Int[])
        @test Q2[1] == zero(T)

        # apply_kinematics! (ψ̇ = 1) is the phase derivative of the positions.
        h = T(1e-6)
        body_plus = Cilium(beat, L, base, normal, stroke, num_blobs; initial_phase = T(1.1) + h)
        body_minus = Cilium(beat, L, base, normal, stroke, num_blobs; initial_phase = T(1.1) - h)
        pos_plus = zeros(T, n3); pos_minus = zeros(T, n3)
        write_blob_positions!(pos_plus, body_plus, 1:num_blobs)
        write_blob_positions!(pos_minus, body_minus, 1:num_blobs)
        velocity_unit = zeros(T, n3)
        apply_kinematics!(velocity_unit, body, [one(T)], 1:num_blobs)
        @test velocity_unit ≈ (pos_plus - pos_minus) / (2h) atol = 1e-6
    end

    @testset "Phase state, axis, and update" begin
        T = Float64
        beat = fulford_blake_beat(T)
        body = Cilium(
            beat, T(10), SVector{3,T}(0, 0, 0), SVector{3,T}(0, 0, 1),
            SVector{3,T}(1, 0, 0), 5; initial_phase = T(3π),
        )

        # Phase state packs the single unwrapped phase.
        @test phase_state_count(body) == 1
        buffer = zeros(T, 4)
        new_offset = pack_phase_state!(buffer, body, 1)
        @test new_offset == 2
        @test buffer[2] == T(3π)                       # unwrapped

        # Prescription axis wraps to [0, 2π).
        axis = prescription_axis_state_vector(body)
        @test axis isa SVector{1,T}
        @test axis[1] ≈ mod2pi(T(3π)) atol = 1e-12
        @test 0 <= axis[1] < 2π
        @test prescription_axis_bounds(body) == ((zero(T), T(2π)),)
        @test eltype(body) == T

        # update_state! advances the phase on the flat manifold.
        update_state!(body, [T(2)], T(0.5))
        @test body.phase ≈ T(3π) + T(1) atol = 1e-14

        # No elastic energy: the AbstractBody no-op default leaves Q untouched.
        q = zeros(T, 1)
        add_elastic_generalised_force!(q, body)
        @test q[1] == zero(T)
    end

    @testset "Single precision" begin
        T = Float32
        beat = fulford_blake_beat(T)
        body = Cilium(
            beat, T(10), SVector{3,T}(0, 0, 0), SVector{3,T}(0, 0, 1),
            SVector{3,T}(1, 0, 0), 5,
        )
        @test blob_count(body) == 5
        @test eltype(body) == T
        positions = zeros(T, 15)
        write_blob_positions!(positions, body, 1:5)
        @test eltype(positions) == T
    end
end
