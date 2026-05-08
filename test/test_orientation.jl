using LinearAlgebra
using StaticArrays
using Test

using ConstrainedMultiBlob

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
        orientation_unit = ConstrainedMultiBlob.orientation_from_unit_quaternion(q0, qv)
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
end
