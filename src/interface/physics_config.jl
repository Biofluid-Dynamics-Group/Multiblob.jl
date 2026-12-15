"""
    PhysicsConfig{Bodies,DomainT,MobilityT}

Plain-data physics configuration — the bodies, the domain and the mobility
operator.

Maps the README "Future usage" steps 1 (domain), 3 (number/type of solids),
4 (initial conditions, folded into body construction), and 7 (mobility
solver). The preconditioner (step 8) is deferred to the backlog —
specs/interface/simulation_builder.md.

The domain is kept so the run file can record it; it is `nothing` when the
deprecated `mobility` keyword chose the mobility directly.
"""
struct PhysicsConfig{
    Bodies<:Tuple, DomainT<:Union{AbstractDomain,Nothing}, MobilityT<:AbstractMobility,
}
    bodies::Bodies
    domain::DomainT
    mobility::MobilityT
end

# Extract the floating-point element type from a non-empty tuple of bodies.
# `eltype(body)` is a derived interface view with a default on `AbstractBody`
# (the element type of `prescription_axis_state_vector`), so any conforming
# body resolves here without per-body-type registration —
# specs/bodies/body.md §Element type.
_body_eltype(::Tuple{}) = error(
    "PhysicsConfig requires at least one body; got an empty tuple.",
)
_body_eltype(bodies::Tuple) = eltype(first(bodies))

# Dispatch table — `domain` is the high-level knob, mobility is the
# implementation. New domains extend this table without touching the
# public API — specs/interface/simulation_builder.md §PhysicsConfig.
_mobility_for(::FreeSpace, ::Type{T}) where {T<:AbstractFloat} = RPYMobility{T}()
_mobility_for(::HalfSpace, ::Type{T}) where {T<:AbstractFloat} = RPBMobility{T}()

"""
    PhysicsConfig(; bodies, domain=FreeSpace(), mobility=nothing) -> PhysicsConfig

Keyword-style constructor. Two paths populate the mobility field:

- **`domain` (recommended)** — high-level selector. `FreeSpace()` →
  `RPYMobility{T}`; `HalfSpace()` → `RPBMobility{T}`. `T` is extracted
  from the bodies.
- **`mobility` (deprecated)** — explicit `AbstractMobility` instance,
  retained as an escape hatch for kernels not yet wired through a
  domain. Emits a deprecation warning (`Base.depwarn`); prefer adding an
  `AbstractDomain` subtype + `_mobility_for` method for a custom kernel
  (A6.6 is the landing example). Subject to removal once no kernel needs
  it.

`domain` and `mobility` are mutually exclusive; passing both raises an
`ErrorException`. The default `domain=FreeSpace()` preserves the
zero-parameter ergonomics of the original API.
"""
function PhysicsConfig(;
    bodies::Tuple,
    domain::Union{AbstractDomain, Nothing} = nothing,
    mobility::Union{AbstractMobility, Nothing} = nothing,
)
    if domain !== nothing && mobility !== nothing
        error("Pass either `domain` or `mobility`, not both.")
    end
    if mobility !== nothing
        Base.depwarn(
            "The `mobility` keyword to `PhysicsConfig` is deprecated; select " *
            "the hydrodynamic domain instead (`domain = FreeSpace()` / " *
            "`HalfSpace()`), or add an `AbstractDomain` subtype + " *
            "`_mobility_for` method for a custom kernel.",
            :PhysicsConfig,
        )
        return PhysicsConfig{typeof(bodies), Nothing, typeof(mobility)}(
            bodies, nothing, mobility,
        )
    end
    chosen_domain = something(domain, FreeSpace())
    chosen_mobility = _mobility_for(chosen_domain, _body_eltype(bodies))
    return PhysicsConfig{typeof(bodies), typeof(chosen_domain), typeof(chosen_mobility)}(
        bodies, chosen_domain, chosen_mobility,
    )
end
