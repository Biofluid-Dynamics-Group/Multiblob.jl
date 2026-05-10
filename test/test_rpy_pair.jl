using LinearAlgebra
using StaticArrays
using Test

using ConstrainedMultiblob

# Two-blob RPY mobility kernel — theory/mobility/rpy.md §2.
# Flat-array layout: blob α at indices 1:3, blob β at indices 4:6.
# Force on β has both a parallel-to-r̂ component (probes I + r̂⊗r̂ together) and
# a perpendicular component (probes I alone). Perpendicular separation is along
# x̂ so r̂ = [1, 0, 0]; with f_β = [1, 1, 0] the analytic prediction is
#   M^αβ · f_β = c_I [1, 1, 0] + c_R [1, 0, 0]
# where c_I = coefficient of I and c_R = coefficient of r̂⊗r̂.

function apply_pair_mobility(::Type{T}, separation::T) where {T<:AbstractFloat}
    positions = T[0, 0, 0, separation, 0, 0]
    forces = T[0, 0, 0, 1, 1, 0]
    velocities = zeros(T, 6)
    apply_mobility!(velocities, RPYMobility{T}(), positions, forces)
    return velocities
end

@testset "RPY pair kernel" begin
    T = Float64
    self_coeff = T(1) / (6 * T(π))

    @testset "Overlapping (r < 2a)" begin
        r = T(1)
        velocities = apply_pair_mobility(T, r)

        # M^αβ from theory/mobility/rpy.md §2.2 (r < 2a):
        #   (1/6π) [(1 - 9r/32) I + (3r/32) r̂⊗r̂]
        c_I = self_coeff * (1 - 9r / 32)
        c_R = self_coeff * (3r / 32)
        @test isapprox(velocities[1], c_I + c_R; atol=T(1e-12))
        @test isapprox(velocities[2], c_I; atol=T(1e-12))
        @test isapprox(velocities[3], zero(T); atol=T(1e-12))

        # Self-term for v_β: M^ββ · f_β = (1/6π) f_β.
        @test isapprox(velocities[4], self_coeff; atol=T(1e-12))
        @test isapprox(velocities[5], self_coeff; atol=T(1e-12))
        @test isapprox(velocities[6], zero(T); atol=T(1e-12))
    end

    @testset "Boundary continuity (r = 2a)" begin
        r = T(2)
        velocities = apply_pair_mobility(T, r)

        # Far-field formula at r = 2a; the overlapping formula must give the same
        # value (continuity of the RPY kernel — theory/mobility/rpy.md §2.2).
        far_coeff = T(1) / (8 * T(π) * r)
        far_c_I = far_coeff * (1 + T(2) / (3 * r^2))
        far_c_R = far_coeff * (1 - T(2) / r^2)

        over_c_I = self_coeff * (1 - 9r / 32)
        over_c_R = self_coeff * (3r / 32)

        @test isapprox(far_c_I, over_c_I; atol=T(1e-12))
        @test isapprox(far_c_R, over_c_R; atol=T(1e-12))
        @test isapprox(velocities[1], far_c_I + far_c_R; atol=T(1e-12))
        @test isapprox(velocities[2], far_c_I; atol=T(1e-12))
        @test isapprox(velocities[3], zero(T); atol=T(1e-12))
    end

    @testset "Far-field (r ≫ 2a)" begin
        r = T(10)
        velocities = apply_pair_mobility(T, r)

        # M^αβ from theory/mobility/rpy.md §2.2 (r ≥ 2a):
        #   (1/8πr) [(1 + 2/(3r²)) I + (1 - 2/r²) r̂⊗r̂]
        far_coeff = T(1) / (8 * T(π) * r)
        c_I = far_coeff * (1 + T(2) / (3 * r^2))
        c_R = far_coeff * (1 - T(2) / r^2)
        @test isapprox(velocities[1], c_I + c_R; atol=T(1e-12))
        @test isapprox(velocities[2], c_I; atol=T(1e-12))
        @test isapprox(velocities[3], zero(T); atol=T(1e-12))

        @test isapprox(velocities[4], self_coeff; atol=T(1e-12))
    end

    @testset "Coincident blobs (r = 0)" begin
        # c2 path is guarded against r = 0 — overlapping branch must reduce to
        # the self-mobility contribution (only (1/6π) I term survives).
        velocities = apply_pair_mobility(T, zero(T))
        @test isapprox(velocities[1], self_coeff; atol=T(1e-12))
        @test isapprox(velocities[2], self_coeff; atol=T(1e-12))
        @test isapprox(velocities[3], zero(T); atol=T(1e-12))
    end
end
