"""
    PhysicsConfig{Bodies,MobilityT}

Plain-data physics configuration — bodies and the mobility operator.

Maps the README "Future usage" steps 1 (domain), 3 (number/type of solids),
4 (initial conditions, folded into body construction), and 7 (mobility
solver). The preconditioner (step 8) is deferred to the backlog —
specs/interface/simulation_builder.md.
"""
struct PhysicsConfig{Bodies<:Tuple, MobilityT<:AbstractMobility}
    bodies::Bodies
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
    actual_mobility = if mobility !== nothing
        Base.depwarn(
            "The `mobility` keyword to `PhysicsConfig` is deprecated; select " *
            "the hydrodynamic domain instead (`domain = FreeSpace()` / " *
            "`HalfSpace()`), or add an `AbstractDomain` subtype + " *
            "`_mobility_for` method for a custom kernel.",
            :PhysicsConfig,
        )
        mobility
    else
        T = _body_eltype(bodies)
        _mobility_for(something(domain, FreeSpace()), T)
    end
    return PhysicsConfig{typeof(bodies), typeof(actual_mobility)}(
        bodies, actual_mobility,
    )
end
