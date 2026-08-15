"""
    FourierTypeBeat{M0, N1, T<:AbstractFloat, L}

Dimensionless body-frame cilium beat: the shape `ξ̂(s̃, ψ)` as a truncated
Fourier series in the scalar phase `ψ` with polynomial-in-`s̃` coefficients —
specs/bodies/fourier_cilium.md §FourierTypeBeat,
theory/cilia/fourier_beat_cilium.md §1.

Fields are the four coefficient tables `A⁽¹⁾, B⁽¹⁾, A⁽²⁾, B⁽²⁾`, stored as
static matrices with rows `m = 1..M₀` and columns `n = 0..N₀` (so column `j`
carries order `n = j - 1`). `N1 = N₀ + 1` is the column count; `L = M0 * N1` is
the StaticArrays length parameter, carried explicitly so the field type is fully
concrete and derived automatically by the constructor.

The beat owns only the shape; attachment, discretisation, and solver coupling
live on the `Cilium` body — specs/bodies/fourier_cilium.md §Module Split.
Construct from four `SMatrix{M0, N1, T}` tables of matching shape via the
default constructor `FourierTypeBeat(A¹, B¹, A², B²)`; `L = M0 * N1` is inferred.
"""
struct FourierTypeBeat{M0, N1, T<:AbstractFloat, L}
    A¹::SMatrix{M0, N1, T, L}
    B¹::SMatrix{M0, N1, T, L}
    A²::SMatrix{M0, N1, T, L}
    B²::SMatrix{M0, N1, T, L}
end

"""
    beat_reference_position(beat, s̃, ψ) -> SVector{3, T}

Dimensionless body-frame position `ξ̂(s̃, ψ)` (theory/cilia/fourier_beat_cilium.md
§1): `ξ̂ᵢ = Σₘ Σₙ s̃ᵐ (A⁽ⁱ⁾ₘₙ cos(nψ) + B⁽ⁱ⁾ₘₙ sin(nψ))`, `i = 1, 2`; the third
component is identically zero (the beat lies in the X₁-X₂ plane). Allocation-free:
the double sum unrolls over the static coefficient tables.
"""
function beat_reference_position(
    beat::FourierTypeBeat{M0, N1, T}, s̃::Real, ψ::Real,
) where {M0, N1, T}
    s = T(s̃)
    p = T(ψ)
    ξ₁ = zero(T)
    ξ₂ = zero(T)
    s_power = one(T)                       # becomes s̃ᵐ inside the loop
    for m in 1:M0
        s_power *= s
        for j in 1:N1
            n = j - 1
            c = cos(n * p)
            sn = sin(n * p)
            @inbounds ξ₁ += s_power * (beat.A¹[m, j] * c + beat.B¹[m, j] * sn)
            @inbounds ξ₂ += s_power * (beat.A²[m, j] * c + beat.B²[m, j] * sn)
        end
    end
    return SVector{3, T}(ξ₁, ξ₂, zero(T))
end

"""
    beat_phase_gradient(beat, s̃, ψ) -> SVector{3, T}

Analytic phase derivative `∂ξ̂/∂ψ` (theory/cilia/fourier_beat_cilium.md §3):
`∂ξ̂ᵢ/∂ψ = Σₘ Σₙ s̃ᵐ n (B⁽ⁱ⁾ₘₙ cos(nψ) − A⁽ⁱ⁾ₘₙ sin(nψ))`. Third component zero;
allocation-free.
"""
function beat_phase_gradient(
    beat::FourierTypeBeat{M0, N1, T}, s̃::Real, ψ::Real,
) where {M0, N1, T}
    s = T(s̃)
    p = T(ψ)
    g₁ = zero(T)
    g₂ = zero(T)
    s_power = one(T)                       # becomes s̃ᵐ inside the loop
    for m in 1:M0
        s_power *= s
        for j in 1:N1
            n = j - 1
            c = cos(n * p)
            sn = sin(n * p)
            @inbounds g₁ += s_power * n * (beat.B¹[m, j] * c - beat.A¹[m, j] * sn)
            @inbounds g₂ += s_power * n * (beat.B²[m, j] * c - beat.A²[m, j] * sn)
        end
    end
    return SVector{3, T}(g₁, g₂, zero(T))
end

"""
    beat_arclength_gradient(beat, s̃, ψ) -> SVector{3, T}

Analytic material-coordinate derivative `∂ξ̂/∂s̃`
(theory/cilia/fourier_beat_cilium.md §4):
`∂ξ̂ᵢ/∂s̃ = Σₘ Σₙ m s̃ᵐ⁻¹ (A⁽ⁱ⁾ₘₙ cos(nψ) + B⁽ⁱ⁾ₘₙ sin(nψ))`. Third component
zero; allocation-free. Its norm is the local arclength density used by the node
solve.
"""
function beat_arclength_gradient(
    beat::FourierTypeBeat{M0, N1, T}, s̃::Real, ψ::Real,
) where {M0, N1, T}
    s = T(s̃)
    p = T(ψ)
    g₁ = zero(T)
    g₂ = zero(T)
    s_power = one(T)                       # s̃ᵐ⁻¹ (starts at s̃⁰ = 1 for m = 1)
    for m in 1:M0
        for j in 1:N1
            n = j - 1
            c = cos(n * p)
            sn = sin(n * p)
            @inbounds g₁ += m * s_power * (beat.A¹[m, j] * c + beat.B¹[m, j] * sn)
            @inbounds g₂ += m * s_power * (beat.A²[m, j] * c + beat.B²[m, j] * sn)
        end
        s_power *= s
    end
    return SVector{3, T}(g₁, g₂, zero(T))
end

# Fulford & Blake beat coefficient tables (theory/cilia/fourier_beat_cilium.md
# §The Fulford & Blake beat). Rows m = 1..3, columns n = 0..3. Module-scope
# constants so the transcription lives in exactly one place. The n = 0 column of
# each B table is zero because sin(0) = 0.
const _FB_A1 = @SMatrix [
    -0.327    0.393   -0.097    0.079;
     0.3935  -1.516    0.032   -0.302;
     0.101    0.716   -0.118    0.142
]
const _FB_A2 = @SMatrix [
     0.9475  -0.018    0.158    0.01;
    -0.276   -0.126   -0.341    0.035;
     0.048    0.263    0.186   -0.067
]
const _FB_B1 = @SMatrix [
     0.0      0.284    0.006   -0.059;
     0.0      1.045    0.317    0.226;
     0.0     -1.017   -0.276   -0.196
]
const _FB_B2 = @SMatrix [
     0.0      0.192   -0.05     0.012;
     0.0     -0.499    0.423    0.138;
     0.0      0.339   -0.327   -0.114
]

"""
    fulford_blake_beat(::Type{T} = Float64) -> FourierTypeBeat{3, 4, T, 12}

The Fulford & Blake cilium beat: `M₀ = N₀ = 3` (`N1 = 4`) with the coefficient
tables of theory/cilia/fourier_beat_cilium.md §The Fulford & Blake beat —
specs/bodies/fourier_cilium.md §Fulford & Blake constructor.
"""
function fulford_blake_beat(::Type{T} = Float64) where {T<:AbstractFloat}
    return FourierTypeBeat(
        SMatrix{3, 4, T}(_FB_A1),
        SMatrix{3, 4, T}(_FB_B1),
        SMatrix{3, 4, T}(_FB_A2),
        SMatrix{3, 4, T}(_FB_B2),
    )
end

"""
    equal_arclength_nodes(beat, reference_phase, num_blobs) -> Vector{T}

Solve the equal-arclength condition once at `reference_phase` and return the
fixed material coordinates `s̃ₖ = s̃_{fₖ}(ψ_ref)` for the length fractions
`fₖ = k / num_blobs`, `k = 1..num_blobs` — theory/cilia/fourier_beat_cilium.md
§4, specs/bodies/fourier_cilium.md §Arclength nodes. The base fraction `f = 0`
is skipped, so the result has length `num_blobs`, is strictly increasing, and
ends at `s̃ = 1` (the tip).

Shape-only and beat-layer: it depends only on `beat_arclength_gradient` (the
length scale `L` cancels), so the `Cilium` body stays beat-agnostic. The
cumulative arclength integral uses adaptive Gauss–Kronrod quadrature
(`QuadGK.jl`); each fraction is inverted by Newton iteration (the integrand is
the exact derivative) guarded by bisection. Runs once at construction, not on
any hot path.
"""
function equal_arclength_nodes(
    beat::FourierTypeBeat{M0, N1, T}, reference_phase::Real, num_blobs::Integer,
) where {M0, N1, T}
    num_blobs >= 1 ||
        throw(ArgumentError("num_blobs must be ≥ 1; got $num_blobs"))
    ψ_ref = T(reference_phase)
    integrand(s) = norm(beat_arclength_gradient(beat, s, ψ_ref))
    total_length, _ = quadgk(integrand, zero(T), one(T))
    nodes = Vector{T}(undef, num_blobs)
    for k in 1:num_blobs
        target = (T(k) / T(num_blobs)) * total_length
        nodes[k] = _invert_cumulative_arclength(integrand, target, total_length, T)
    end
    return nodes
end

# Find s̃ ∈ [0, 1] with ∫₀^s̃ integrand = target, given the total ∫₀¹ = total.
# The integrand is strictly positive, so the cumulative arclength is strictly
# increasing: Newton (derivative = integrand) converges, and a maintained
# bracket [lo, hi] guarantees progress when a Newton step leaves it.
function _invert_cumulative_arclength(
    integrand, target::T, total_length::T, ::Type{T},
) where {T<:AbstractFloat}
    lo = zero(T)
    hi = one(T)
    s = clamp(target / total_length, lo, hi)
    tolerance = sqrt(eps(T)) * total_length
    for _ in 1:100
        partial, _ = quadgk(integrand, zero(T), s)
        residual = partial - target
        abs(residual) <= tolerance && break
        if residual > zero(T)
            hi = s
        else
            lo = s
        end
        derivative = integrand(s)
        candidate = derivative > zero(T) ? s - residual / derivative : (lo + hi) / 2
        s = (lo < candidate < hi) ? candidate : (lo + hi) / 2
    end
    return s
end

"""
    beat_parameters(beat) -> Dict{String, Any}

TOML-compatible descriptor of the beat for `body_parameters` —
specs/bodies/fourier_cilium.md §Beat parameters. Records the beat kind, the
truncation orders `M₀, N₀`, and the four coefficient tables (flattened) so that
prescription reuse is gated on the actual beat, not just its truncation.
"""
function beat_parameters(beat::FourierTypeBeat{M0, N1, T}) where {M0, N1, T}
    return Dict{String, Any}(
        "beat" => "fourier_type",
        "M0" => M0,
        "N0" => N1 - 1,
        "A1" => collect(vec(beat.A¹)),
        "B1" => collect(vec(beat.B¹)),
        "A2" => collect(vec(beat.A²)),
        "B2" => collect(vec(beat.B²)),
    )
end
