using LinearAlgebra
using StaticArrays
using QuadGK
using Test

using Multiblob

# Fourier-type beat: dimensionless body-frame shape ξ̂(s̃, ψ) as a truncated
# Fourier series in ψ with polynomial-in-s̃ coefficients, plus its analytic
# phase/arclength gradients and the equal-arclength node solve.
#   specs/bodies/fourier_cilium.md §FourierTypeBeat
#   theory/cilia/fourier_beat_cilium.md §1, §3, §4

@testset "FourierTypeBeat" begin

    @testset "Shape evaluation" begin
        T = Float64
        beat = fulford_blake_beat(T)

        # Base s̃ = 0 is a fixed point of the beat for every phase (theory §1):
        # the polynomial sum starts at m = 1, so ξ̂(0, ψ) = 0.
        for ψ in (T(0), T(0.7), T(2.1), T(2π))
            @test beat_reference_position(beat, T(0), ψ) ≈ SVector{3,T}(0, 0, 0) atol =
                1e-14
        end

        # The beat lies in the body-frame X₁–X₂ plane: third component ≡ 0.
        for (s̃, ψ) in ((T(0.3), T(1.1)), (T(1), T(0)), (T(0.8), T(4.0)))
            @test beat_reference_position(beat, s̃, ψ)[3] == zero(T)
            @test beat_phase_gradient(beat, s̃, ψ)[3] == zero(T)
            @test beat_arclength_gradient(beat, s̃, ψ)[3] == zero(T)
        end

        # Reproduced write-up value: at ψ = 0 every cos(nψ) = 1 and sin(nψ) = 0,
        # so ξ̂(1, 0) = (Σ A⁽¹⁾, Σ A⁽²⁾, 0) summed over all (m, n) — theory §1
        # Fulford & Blake tables.
        @test beat_reference_position(beat, T(1), T(0)) ≈
            SVector{3,T}(-0.5035, 0.8195, 0) atol = 1e-12

        # Reproduced write-up value: at ψ = 0, ∂ξ̂/∂ψ = Σ n·B⁽ⁱ⁾ s̃ᵐ (theory §3);
        # at s̃ = 1 the first component is Σ n·B⁽¹⁾ₘₙ = 0.319.
        @test beat_phase_gradient(beat, T(1), T(0))[1] ≈ T(0.319) atol = 1e-12
    end

    @testset "Analytic gradients vs finite differences" begin
        T = Float64
        beat = fulford_blake_beat(T)
        h = T(1e-6)

        for (s̃, ψ) in ((T(0.35), T(1.3)), (T(0.7), T(4.2)), (T(0.9), T(0.4)))
            phase_fd = (
                beat_reference_position(beat, s̃, ψ + h) -
                beat_reference_position(beat, s̃, ψ - h)
            ) / (2h)
            @test beat_phase_gradient(beat, s̃, ψ) ≈ phase_fd atol = 1e-8

            arclength_fd = (
                beat_reference_position(beat, s̃ + h, ψ) -
                beat_reference_position(beat, s̃ - h, ψ)
            ) / (2h)
            @test beat_arclength_gradient(beat, s̃, ψ) ≈ arclength_fd atol = 1e-8
        end
    end

    @testset "Equal-arclength nodes" begin
        T = Float64
        beat = fulford_blake_beat(T)
        num_blobs = 10
        nodes = equal_arclength_nodes(beat, T(0), num_blobs)

        @test length(nodes) == num_blobs
        @test issorted(nodes)
        @test all(0 .< nodes .<= 1)
        @test nodes[end] ≈ T(1) atol = 1e-10        # tip at f = 1

        # Equal-arclength: cumulative arclength at node k is k/num_blobs of the
        # total, at the reference phase — theory §4.
        integrand(s) = norm(beat_arclength_gradient(beat, s, T(0)))
        total, _ = quadgk(integrand, T(0), T(1))
        for k in 1:num_blobs
            partial, _ = quadgk(integrand, T(0), nodes[k])
            @test partial / total ≈ k / num_blobs atol = 1e-8
        end

        # Phase-averaged dimensionless filament length L̄/L ≈ 0.9747 (theory §4).
        mean_length, _ = quadgk(T(0), T(2π)) do ψ
            len, _ = quadgk(s -> norm(beat_arclength_gradient(beat, s, ψ)), T(0), T(1))
            len
        end
        mean_length /= T(2π)
        @test mean_length ≈ T(0.9747) atol = 1e-3
    end

    @testset "Type stability and allocations" begin
        T = Float64
        beat = fulford_blake_beat(T)
        s̃ = T(0.55)
        ψ = T(1.7)

        @test (@inferred beat_reference_position(beat, s̃, ψ)) isa SVector{3,T}
        @test (@inferred beat_phase_gradient(beat, s̃, ψ)) isa SVector{3,T}
        @test (@inferred beat_arclength_gradient(beat, s̃, ψ)) isa SVector{3,T}

        # Measure inside a function: at testset scope Julia 1.11 boxes the
        # returned SVector, and @allocated charges that box to the call.
        count_bytes(f) = @allocated f(beat, s̃, ψ)
        for f in (beat_reference_position, beat_phase_gradient, beat_arclength_gradient)
            count_bytes(f)                     # warm up before measuring
            @test count_bytes(f) == 0
        end
    end

    @testset "Single precision" begin
        T = Float32
        beat = fulford_blake_beat(T)
        @test beat_reference_position(beat, T(1), T(0)) isa SVector{3,T}
        @test beat_reference_position(beat, T(1), T(0)) ≈
            SVector{3,T}(-0.5035, 0.8195, 0) atol = 1e-4
        nodes = equal_arclength_nodes(beat, T(0), 6)
        @test eltype(nodes) == T
        @test issorted(nodes)
    end
end
