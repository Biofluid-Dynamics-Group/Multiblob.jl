using LinearAlgebra
using StaticArrays
using Test

using Multiblob

@testset "Orientation" begin
    @testset "Constructors" begin
        T = Float32
        orientation_identity = Orientation{T}()
        @test orientation_identity.q0 == one(T)
        @test orientation_identity.qv == SVector{3,T}(0, 0, 0)
        @test isapprox(
            orientation_identity.q0^2 +
            dot(orientation_identity.qv, orientation_identity.qv),
            one(T);
            atol=eps(T)
        )

        orientation_from_quaternion = Orientation(T(2), @SVector [T(0), T(0), T(0)])
        @test isapprox(
            orientation_from_quaternion.q0^2 +
            dot(orientation_from_quaternion.qv, orientation_from_quaternion.qv),
            one(T);
            atol=eps(T)
        )

        axis_unit_x = @SVector [one(T), zero(T), zero(T)]
        angle = T(0.5)
        orientation_axis_angle = Orientation(axis_unit_x, angle)
        @test isapprox(orientation_axis_angle.q0, cos(angle / 2); atol=eps(T))
        @test isapprox(
            orientation_axis_angle.qv, sin(angle / 2) .* axis_unit_x; atol=eps(T)
        )

        q0 = T(0.6)
        qv = @SVector [T(0.8), zero(T), zero(T)]
        orientation_unit = Multiblob.orientation_from_unit_quaternion(q0, qv)
        @test orientation_unit.q0 == q0
        @test orientation_unit.qv == qv
        @test isapprox(
            orientation_unit.q0^2 +
            dot(orientation_unit.qv, orientation_unit.qv),
            one(T);
            atol=eps(T)
        )
    end

    @testset "Algebra" begin
        T = Float32
        axis_unit_z = @SVector [zero(T), zero(T), one(T)]
        angle = T(pi / 2)
        orientation_quarter_turn = Orientation(axis_unit_z, angle)

        vector_x = @SVector [one(T), zero(T), zero(T)]
        rotated_vector = rotate(orientation_quarter_turn, vector_x)
        @test isapprox(rotated_vector, @SVector [zero(T), one(T), zero(T)]; atol=T(1e-6))

        orientation_inverse = inv(orientation_quarter_turn)
        orientation_identity = orientation_inverse * orientation_quarter_turn
        @test isapprox(
            orientation_identity.q0^2 +
            dot(orientation_identity.qv, orientation_identity.qv),
            one(T);
            atol=T(1e-6)
        )
        @test isapprox(orientation_identity.qv, SVector{3,T}(0, 0, 0); atol=T(1e-6))
    end

    @testset "Exponential map" begin
        T = Float32
        rotation_increment = @SVector [T(1e-6), zero(T), zero(T)]
        orientation_increment = orientation_exp(rotation_increment)
        @test isapprox(
            orientation_increment.q0^2 +
            dot(orientation_increment.qv, orientation_increment.qv),
            one(T);
            atol=T(1e-6)
        )
        @test isapprox(orientation_increment.qv, T(0.5) .* rotation_increment; atol=T(1e-6))

        dexp_inv = orientation_dexp_inv(rotation_increment)
        @test size(dexp_inv) == (3, 3)
        identity_3 = @SMatrix [
            one(T) zero(T) zero(T);
            zero(T) one(T) zero(T);
            zero(T) zero(T) one(T)
        ]
        @test isapprox(dexp_inv, identity_3; atol=T(1e-6))
    end

    @testset "Large-angle exponential map" begin
        T = Float64
        axis = SVector{3,T}(1, 0, 0)
        large_angles = (T(π) / 4, T(π) / 2, T(π), 2 * T(π) - T(1e-4))
        for angle in large_angles
            u = angle * axis
            q_exp = orientation_exp(u)
            q_axis_angle = Orientation(axis, angle)
            @test is_unit_quaternion(q_exp)
            @test isapprox(q_exp.q0, q_axis_angle.q0; atol=T(1e-12))
            @test isapprox(q_exp.qv, q_axis_angle.qv; atol=T(1e-12))
        end

        # Compose vs reuse axis: exp along a non-aligned axis must still match the
        # axis-angle constructor.
        oblique_axis = normalize(SVector{3,T}(1, 1, 1))
        for angle in large_angles
            u = angle * oblique_axis
            q_exp = orientation_exp(u)
            q_axis_angle = Orientation(oblique_axis, angle)
            @test is_unit_quaternion(q_exp)
            @test isapprox(q_exp.q0, q_axis_angle.q0; atol=T(1e-12))
            @test isapprox(q_exp.qv, q_axis_angle.qv; atol=T(1e-12))
        end
    end

    @testset "dexp_inv round-trip identity" begin
        T = Float64
        identity_3 = SMatrix{3,3,T}(1.0I)
        # Analytic left-trivialized dexp on SO(3) — convention matches
        # `q_new = exp(dt ω) * q_old` used in update_state!.
        function dexp_analytic(u::SVector{3,T}) where {T<:AbstractFloat}
            angle_sq = dot(u, u)
            angle_sq == zero(T) && return SMatrix{3,3,T}(1.0I)
            angle = sqrt(angle_sq)
            coeff_1 = (1 - cos(angle)) / angle_sq
            coeff_2 = (angle - sin(angle)) / (angle * angle_sq)
            skew_u = @SMatrix [
                zero(T) -u[3] u[2];
                u[3] zero(T) -u[1];
                -u[2] u[1] zero(T)
            ]
            return SMatrix{3,3,T}(1.0I) + coeff_1 * skew_u + coeff_2 * (skew_u * skew_u)
        end

        large_angles = (T(π) / 4, T(π) / 2, T(π), 2 * T(π) - T(1e-3))
        oblique_axis = normalize(SVector{3,T}(1, 2, -1))
        for angle in large_angles
            u = angle * oblique_axis
            product = orientation_dexp_inv(u) * dexp_analytic(u)
            @test isapprox(product, identity_3; atol=T(1e-12))
        end
    end

    @testset "Long-run norm preservation" begin
        T = Float64
        # 10⁴ explicit-Euler-style updates with random angular velocity must
        # preserve the unit-norm invariant by construction
        # (specs/foundations/orientation.md §State Validity).
        rng_axis = normalize(SVector{3,T}(0.3, -0.7, 0.5))
        angular_velocity = T(1.7) * rng_axis
        dt = T(1e-3)
        q = Orientation{T}()
        n_steps = 10_000
        for _ in 1:n_steps
            q = orientation_exp(dt * angular_velocity) * q
        end
        norm_residual = abs(q.q0^2 + dot(q.qv, q.qv) - one(T))
        @test norm_residual < T(1e-12)
        @test is_unit_quaternion(q, T(1e-12))
    end

    @testset "is_unit_quaternion" begin
        T = Float64
        @test is_unit_quaternion(Orientation{T}())
        @test is_unit_quaternion(orientation_exp(SVector{3,T}(0.7, -0.2, 1.3)))
        # Non-unit quaternion via the no-normalize backdoor.
        non_unit = Multiblob.orientation_from_unit_quaternion(
            T(1.1), SVector{3,T}(0, 0, 0)
        )
        @test !is_unit_quaternion(non_unit)
        # Tolerance behaviour: a quaternion with norm error 1e-6 passes a
        # 1e-4 tolerance and fails a 1e-9 one.
        slightly_off = Multiblob.orientation_from_unit_quaternion(
            sqrt(one(T) + T(1e-6)), SVector{3,T}(0, 0, 0)
        )
        @test is_unit_quaternion(slightly_off, T(1e-4))
        @test !is_unit_quaternion(slightly_off, T(1e-9))
    end

    @testset "orientation_from_frame" begin
        T = Float64
        e1 = SVector{3,T}(1, 0, 0)
        e2 = SVector{3,T}(0, 1, 0)
        e3 = SVector{3,T}(0, 0, 1)

        # Identity frame → identity rotation.
        q_identity = Multiblob.orientation_from_frame(SMatrix{3,3,T}(1.0I))
        @test is_unit_quaternion(q_identity)
        @test rotate(q_identity, e1) ≈ e1 atol = 1e-12

        # A frame's columns are the images of the body basis vectors:
        # rotate(q, eᵢ) = frame[:, i]. Rotations chosen to exercise all four
        # Shepperd branches (trace > 0, then each diagonal-dominant case).
        rotations = (
            Orientation(SVector{3,T}(0, 0, 1), T(0.3)),          # trace > 0
            Orientation(SVector{3,T}(1, 0, 0), T(π)),            # r11 dominant
            Orientation(SVector{3,T}(0, 1, 0), T(π)),            # r22 dominant
            Orientation(SVector{3,T}(0, 0, 1), T(π)),            # r33 dominant
            Orientation(normalize(SVector{3,T}(1, 2, -1)), T(2.1)),
        )
        for q in rotations
            frame = hcat(rotate(q, e1), rotate(q, e2), rotate(q, e3))
            q_frame = Multiblob.orientation_from_frame(frame)
            @test is_unit_quaternion(q_frame)
            for v in (e1, e2, e3, normalize(SVector{3,T}(1, 1, 1)))
                @test rotate(q_frame, v) ≈ rotate(q, v) atol = 1e-12
            end
        end

        # Cilium attachment convention: columns [t̂ | n̂ | t̂×n̂] map X₁ → t̂,
        # X₂ → n̂ — specs/bodies/fourier_cilium.md §Constructor.
        t̂ = SVector{3,T}(1, 0, 0)
        n̂ = SVector{3,T}(0, 0, 1)
        q_attach = Multiblob.orientation_from_frame(hcat(t̂, n̂, cross(t̂, n̂)))
        @test rotate(q_attach, e1) ≈ t̂ atol = 1e-12
        @test rotate(q_attach, e2) ≈ n̂ atol = 1e-12
    end
end
