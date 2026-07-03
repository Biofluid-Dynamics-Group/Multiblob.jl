using LinearAlgebra
using Test

using Multiblob

# RPB mobility kernel correctness — theory/mobility/rpb.md §1–3,
# specs/mobility/half_space_rpb.md. Nondimensional units a = μ = 1; the wall
# is the no-slip plane z = 0. Flat-array layout: blob α at indices 3α-2:3α.

function apply_rpb(positions::Vector{T}, forces::Vector{T}) where {T<:AbstractFloat}
    velocities = zeros(T, length(positions))
    apply_mobility!(velocities, RPBMobility{T}(), positions, forces)
    return velocities
end

function apply_rpy(positions::Vector{T}, forces::Vector{T}) where {T<:AbstractFloat}
    velocities = zeros(T, length(positions))
    apply_mobility!(velocities, RPYMobility{T}(), positions, forces)
    return velocities
end

# Dense 3N×3N mobility matrix assembled column-by-column from the matrix-free
# action; small N only. Used for the symmetry / PSD structural checks
# (theory/mobility/rpb.md §3).
function dense_rpb(positions::Vector{T}) where {T<:AbstractFloat}
    n = length(positions)
    M = zeros(T, n, n)
    forces = zeros(T, n)
    velocities = zeros(T, n)
    for j in 1:n
        fill!(forces, zero(T))
        forces[j] = one(T)
        apply_mobility!(velocities, RPBMobility{T}(), positions, forces)
        M[:, j] .= velocities
    end
    return M
end

@testset "RPB pair kernel" begin
    T = Float64
    self_coeff = T(1) / (6 * T(π))

    @testset "Self-mobility wall correction (theory §2.1)" begin
        h = T(1.5)
        positions = T[0, 0, h]
        # Nondimensional coefficients — specs/mobility/half_space_rpb.md
        # §Nondimensionalisation:
        #   μ_∥ = (1/6π)(1 − 9/(16h) + 1/(8h³))
        #   μ_⊥ = (1/6π)(1 − 9/(8h)  + 1/(2h³))
        mu_par = self_coeff * (1 - 9 / (16h) + 1 / (8h^3))
        mu_perp = self_coeff * (1 - 9 / (8h) + 1 / (2h^3))

        v_x = apply_rpb(positions, T[1, 0, 0])
        @test isapprox(v_x[1], mu_par; atol = T(1e-14))
        @test isapprox(v_x[2], zero(T); atol = T(1e-14))
        @test isapprox(v_x[3], zero(T); atol = T(1e-14))

        v_z = apply_rpb(positions, T[0, 0, 1])
        @test isapprox(v_z[3], mu_perp; atol = T(1e-14))
        @test isapprox(v_z[1], zero(T); atol = T(1e-14))

        # Wall-induced anisotropy: both mobilities lie below the free-space
        # value and the perpendicular one is smaller (drag toward the wall
        # exceeds drag along it).
        @test mu_perp < mu_par < self_coeff
        @test v_z[3] < v_x[1] < self_coeff
    end

    @testset "Far-from-wall RPY limit (theory §3.4 — canonical regression)" begin
        forces = T[0.2, -0.4, 1.0, 1.0, 0.5, -0.3]
        pair_positions(z) = T[0, 0, z, 1.5, 0.5, z + 1]

        # Wall corrections decay like 1/z at fixed relative separation, so the
        # deviation from free-space RPY must roughly halve when z doubles.
        err(z) = maximum(abs.(
            apply_rpb(pair_positions(z), forces) .-
            apply_rpy(pair_positions(z), forces)
        ))
        e100, e200 = err(T(100)), err(T(200))
        @test e100 < T(1e-3)
        @test e200 < T(0.6) * e100
    end

    @testset "Symmetry and positive semidefiniteness (theory §3.1, §3.5)" begin
        # Four blobs strictly inside the half-space (z > a = 1), with both
        # overlapping (r < 2) and far-field (r ≥ 2) pairs represented.
        positions = T[
            0.0, 0.0, 1.5,
            1.0, 0.5, 2.2,
            0.4, 1.2, 1.8,
            3.5, -2.0, 4.0,
        ]
        M = dense_rpb(positions)
        @test isapprox(M, M'; atol = T(1e-14))
        @test eigmin(Symmetric(M)) >= -T(1e-14)
    end

    @testset "Translational invariance in the xy plane (theory §3.3)" begin
        positions = T[0.0, 0.0, 1.5, 1.0, 0.5, 2.2]
        shifted = copy(positions)
        shifted[1:3:end] .+= T(5.3)
        shifted[2:3:end] .-= T(2.7)
        forces = T[0.2, -0.4, 1.0, 1.0, 0.5, -0.3]
        @test isapprox(
            apply_rpb(positions, forces), apply_rpb(shifted, forces);
            rtol = T(1e-12),
        )
    end

    @testset "Continuity at r = 2a" begin
        # Only the free-space RPY part switches branch at r = 2; the image
        # contribution is smooth there (image distance always exceeds 2a).
        h = T(3)
        ε = T(1e-9)
        forces = T[0, 0, 0, 1, 1, 1]
        v_minus = apply_rpb(T[0, 0, h, 2 - ε, 0, h], forces)
        v_plus = apply_rpb(T[0, 0, h, 2 + ε, 0, h], forces)
        @test isapprox(v_minus, v_plus; atol = T(1e-7))
    end

    @testset "Coincident blobs stay finite" begin
        # r = 0 exercises the guarded overlapping-RPY branch; the image
        # separation is 2h > 0 so the wall terms are regular.
        velocities = apply_rpb(T[0, 0, 2, 0, 0, 2], T[1, 1, 1, 1, 1, 1])
        @test all(isfinite, velocities)
    end

    @testset "Zero allocation and type stability" begin
        for S in (Float32, Float64)
            positions = S[0.0, 0.0, 1.5, 1.0, 0.5, 2.2, 3.5, -2.0, 4.0]
            forces = S[0.2, -0.4, 1.0, 1.0, 0.5, -0.3, 0.1, 0.2, 0.3]
            velocities = zeros(S, 9)
            mobility = RPBMobility{S}()
            count_bytes() = @allocated apply_mobility!(
                velocities, mobility, positions, forces,
            )
            count_bytes()  # warmup / compile
            @test count_bytes() == 0
            @inferred apply_mobility!(velocities, mobility, positions, forces)
        end
    end
end
