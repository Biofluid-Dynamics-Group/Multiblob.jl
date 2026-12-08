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

# Independent reference for the wall image part of the RPB cross block,
# theory/mobility/rpb.md §1 at a = μ = 1. The a⁰ and a² terms use the compact
# image-tensor form T′ + T″/6, algebraically equal to the note's G, D, S and S,3
# terms; D,3,3 is a fourth-order central difference of D in x₃. Neither path
# shares the kernel's algebra.
function reference_image_velocity(
    x::Vector{T}, y::Vector{T}, f::Vector{T},
) where {T<:AbstractFloat}
    P = Diagonal(T[1, 1, -1])
    e3 = T[0, 0, 1]
    R = x - P * y
    Rs = P * R
    r = norm(R)
    R3 = R[3]
    T_base = -(I + R * R' / r^2) / (8π * r) -
             x[3] * y[3] / (4π * r^3) * (P - 3 * R * Rs' / r^2) +
             y[3] / (4π * r^3) * (R * e3' + e3 * Rs')
    T_laplacian = (
        -4I + 6 / r^2 * (R * R' + Rs * Rs') + 12 * R3^2 / r^2 * P -
        60 * R3^2 / r^4 * R * Rs' + 12 * R3 / r^2 * (e3 * Rs' - R * e3')
    ) / (8π * r^3)
    dipole(z) = (I / norm(z)^3 - 3 * z * z' / norm(z)^5) * P / (8π)
    δ = T(1e-3)
    e = T[0, 0, δ]
    dipole_d33 = (
        -dipole(R + 2e) + 16 * dipole(R + e) - 30 * dipole(R) +
        16 * dipole(R - e) - dipole(R - 2e)
    ) / (12 * δ^2)
    return (T_base + T_laplacian / 6 - 2 * dipole_d33 / 9) * f
end

# Literal transcription of the wall image part of theory/mobility/rpb.md §0–§1 at
# a = μ = 1: every printed term of ΔD_RPY and ΔS_RPY, including the D,3 terms the
# note says cancel. D, S, S,3 and D,3,3 are the printed closed forms; D,3 is a
# central difference of D in x₃, because the note does not print it.
function transcribed_image_velocity(
    x::Vector{T}, y::Vector{T}, f::Vector{T},
) where {T<:AbstractFloat}
    P = Diagonal(T[1, 1, -1])
    e3 = T[0, 0, 1]
    c = 1 / (8π)
    D(z) = c * (I / norm(z)^3 - 3 * z * z' / norm(z)^5) * P
    S(z) = z[3] * D(z) + c / norm(z)^3 * (z * e3' - e3 * z') * P
    S3(z) = c * (
        (1 / norm(z)^3 - 3 * z[3]^2 / norm(z)^5) * I +
        (-3 / norm(z)^5 + 15 * z[3]^2 / norm(z)^7) * z * z' -
        6 * z[3] / norm(z)^5 * z * e3'
    ) * P
    D33(z) = c * (
        (-3 / norm(z)^5 + 15 * z[3]^2 / norm(z)^7) * I -
        6 / norm(z)^5 * e3 * e3' +
        30 * z[3] / norm(z)^7 * (z * e3' + e3 * z') +
        (15 / norm(z)^7 - 105 * z[3]^2 / norm(z)^9) * z * z'
    ) * P
    δ = T[0, 0, 1e-4]
    D3(z) = (D(z + δ) - D(z - δ)) / (2 * δ[3])
    R = x - P * y
    y3 = y[3]
    ΔD = 2 * y3^2 * D(R) + 2 / 3 * D(R) + 4 * y3 / 3 * D3(R)
    ΔS = -2 * y3 * S(R) - 4 * y3 / 3 * D3(R) - 2 / 3 * S3(R) - 2 / 9 * D33(R)
    # −G_RPY(x − Py): the RPY pair kernel at the image point, tested in
    # test_rpy_pair.jl
    image_stokeslet = -apply_rpy(vcat(x, P * y), vcat(zeros(T, 3), f))[1:3]
    return image_stokeslet + (ΔD + ΔS) * f
end

@testset "RPB pair kernel" begin
    T = Float64
    self_coeff = T(1) / (6 * T(π))

    @testset "Self-mobility wall correction (theory §2.1)" begin
        h = T(1.5)
        positions = T[0, 0, h]
        # Nondimensional coefficients — specs/mobility/half_space_rpb.md
        # §Nondimensionalisation:
        #   μ_∥ = (1/6π)(1 − 9/(16h) + 1/(8h³) − 1/(16h⁵))
        #   μ_⊥ = (1/6π)(1 − 9/(8h)  + 1/(2h³) − 1/(8h⁵))
        mu_par = self_coeff * (1 - 9 / (16h) + 1 / (8h^3) - 1 / (16h^5))
        mu_perp = self_coeff * (1 - 9 / (8h) + 1 / (2h^3) - 1 / (8h^5))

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

    # (x^α, x^β) pairs inside the half-space: overlapping (r < 2) and far-field
    # (r ≥ 2) in free space, at and away from the wall, and a vertically aligned
    # pair. The cross block M^αβ f is blob α's velocity under a force on β.
    image_pairs = (
        (T[0, 0, 1], T[0.5, 0.3, 1.2]),
        (T[0, 0, 1], T[2.5, 0, 1]),
        (T[0, 0, 1.5], T[1, 0.5, 2.2]),
        (T[0, 0, 2], T[-3, 1, 1.1]),
        (T[0.3, -0.2, 1.1], T[0.3, -0.2, 3]),
        (T[0, 0, 4], T[1, 2, 1]),
    )
    function cross_block_error(image_velocity)
        worst = zero(T)
        for (x, y) in image_pairs, j in 1:3
            f = zeros(T, 3)
            f[j] = one(T)
            positions = vcat(x, y)
            forces = vcat(zeros(T, 3), f)
            kernel = apply_rpb(positions, forces)[1:3]
            free_space = apply_rpy(positions, forces)[1:3]
            reference = free_space + image_velocity(x, y, f)
            worst = max(worst, maximum(abs.(kernel - reference)))
        end
        return worst
    end

    @testset "Cross block against an independent image reference (theory §1)" begin
        @test cross_block_error(reference_image_velocity) < T(1e-9)
    end

    @testset "Cross block against the note as printed (theory §0–§1)" begin
        # The ±(4a²y₃/3)D,3 terms of ΔD_RPY and ΔS_RPY cancel only if the
        # note's signs are right; this pins the note as printed to the code.
        @test cross_block_error(transcribed_image_velocity) < T(1e-12)
    end

    @testset "Self block is the limit of the cross block (theory §2.1)" begin
        # The self and cross blocks are coded separately; as x^β → x^α the
        # cross block must approach the self block.
        ε = T(1e-6)
        for h in T[1, 1.5, 3], j in 1:3
            f = zeros(T, 3)
            f[j] = one(T)
            self_block = apply_rpb(T[0, 0, h], f)
            forces = vcat(zeros(T, 3), f)
            cross_block = apply_rpb(T[0, 0, h, ε, 0, h], forces)[1:3]
            @test isapprox(cross_block, self_block; atol = T(1e-7))
        end
    end

    @testset "Lorentz near-wall limit (independent regression)" begin
        # A6.3. Independent check that the RPB self-mobility reproduces the
        # classical Lorentz sphere–wall drag corrections — a physics validation,
        # not a transcription of the kernel's own formula (contrast the §2.1
        # testset, which checks the kernel against the same expression it
        # computes). Every wall correction here is obtained from kernel *output*
        # and compared against textbook closed forms.
        #
        # Nondimensional a = 1, so x ≡ a/h = 1/h; free-space self-mobility is
        # μ₀ = 1/(6π). Classical results for a single sphere at height h above a
        # plane wall (drag = force per unit velocity, γ₀ = 6π the free value):
        #
        #   parallel:       γ_∥/γ₀ = [1 − (9/16)x + (1/8)x³ − (45/256)x⁴
        #                              − (1/16)x⁵ + O(x⁶)]⁻¹
        #     — Faxén (1922); Goldman, Cox & Brenner, Chem. Eng. Sci. 22 (1967);
        #       Happel & Brenner, Low Reynolds Number Hydrodynamics, §7.
        #   perpendicular:  γ_⊥/γ₀ = [1 − (9/8)x + (1/2)x³ + O(x⁴)]⁻¹
        #     — Lorentz (1907); Brenner, Chem. Eng. Sci. 16 (1961).
        #
        # The RPB self-mobility is derived by a different route (image
        # singularities + finite-size Laplacian, theory/mobility/rpb.md §2.1),
        # so agreement with these reflection series is a genuine physics check,
        # not an algebraic identity.
        μ₀ = self_coeff
        mu_par(h) = apply_rpb(T[0, 0, h], T[1, 0, 0])[1]
        mu_perp(h) = apply_rpb(T[0, 0, h], T[0, 0, 1])[3]

        # Fractional slowdown δ(h) = 1 − μ/μ₀. Leading order: δ_∥ = (9/16)/h,
        # δ_⊥ = (9/8)/h, so h·δ → the Lorentz coefficient as h → ∞.
        δ_par(h) = 1 - mu_par(h) / μ₀
        δ_perp(h) = 1 - mu_perp(h) / μ₀

        # (A) Leading Lorentz coefficients recovered from kernel output; the
        #     residual falls ≈4× per doubling of h (second order in 1/h).
        res_par(h) = abs(h * δ_par(h) - T(9) / 16)
        res_perp(h) = abs(h * δ_perp(h) - T(9) / 8)
        for h in T[10, 20, 40]
            @test isapprox(h * δ_par(h), T(9) / 16; atol = T(2) / h^2)
            @test isapprox(h * δ_perp(h), T(9) / 8; atol = T(2) / h^2)
        end
        @test res_par(T(20)) < T(0.3) * res_par(T(10))
        @test res_perp(T(20)) < T(0.3) * res_perp(T(10))

        # (B) Exact 2:1 leading ratio (perpendicular slowdown is twice the
        #     parallel one — the Lorentz reflection structure).
        @test isapprox(δ_perp(T(40)) / δ_par(T(40)), T(2); atol = T(1e-2))

        # (C) Kernel drag (= 1/μ for a single blob) matches the full closed-form
        #     Faxén parallel series to O(x⁴): the RPB self-mobility agrees with
        #     the reflection series through the x³ term, and the O(x⁴) residual
        #     falls ≈16× per doubling of h.
        γ₀ = 1 / μ₀
        drag_kernel(h) = 1 / mu_par(h)
        function drag_faxen(h)
            x = 1 / h
            bracket = 1 - T(9) / 16 * x + x^3 / 8 - T(45) / 256 * x^4 - x^5 / 16
            return γ₀ / bracket
        end
        gap(h) = abs(drag_kernel(h) - drag_faxen(h))
        for h in T[10, 20, 40]
            @test isapprox(drag_kernel(h), drag_faxen(h); rtol = T(5) / h^4)
        end
        @test gap(T(20)) < T(0.1) * gap(T(10))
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

        # Near-wall cluster: a 3×3 patch of overlapping blobs 1.2 apart at
        # heights 1 to 1.4, where the wall terms are largest.
        cluster = T[]
        for i in 0:2, j in 0:2
            append!(cluster, T[1.2i, 1.2j, 1 + 0.2 * ((i + j) % 3)])
        end
        M_wall = dense_rpb(cluster)
        @test isapprox(M_wall, M_wall'; atol = T(1e-14))
        @test eigmin(Symmetric(M_wall)) >= -T(1e-14)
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
