raw"""
    AbstractDomain

User-facing selector for the hydrodynamic domain. Each subtype maps to a
concrete `AbstractMobility` whose Green's function is appropriate for the
domain — specs/interface/simulation_builder.md §PhysicsConfig.

The mapping is performed by `_mobility_for(domain, T)`, dispatched at
`PhysicsConfig` construction. This is the single supported path for
mobility selection: a custom kernel is added by defining a new
`AbstractDomain` subtype and its `_mobility_for` method, not by naming a
mobility type directly. The `mobility` constructor keyword is deprecated
(see `PhysicsConfig`) and kept only until no unwired kernel needs it.
"""
abstract type AbstractDomain end

"""
    parameters(domain::AbstractDomain) -> Dict{String, Any}

The domain's `"name"` and where its walls are, for the run file —
specs/interface/simulation_builder.md §PhysicsConfig. A domain is physics, so it
reports a name rather than a method. This default records a domain that reports
nothing by its type name.
"""
parameters(domain::AbstractDomain) =
    Dict{String,Any}("name" => string(nameof(typeof(domain))))

raw"""
    FreeSpace <: AbstractDomain

Unbounded $\mathbb{R}^3$ Stokes flow. Dispatches to `RPYMobility{T}` —
theory/mobility/rpy.md.
"""
struct FreeSpace <: AbstractDomain end

parameters(::FreeSpace) = Dict{String,Any}("name" => "free space")

raw"""
    HalfSpace <: AbstractDomain

Wall-bounded half-space $\mathbb{R} \times \mathbb{R} \times [0, \infty)$
with a no-slip plane at $z = 0$. Dispatches to `RPBMobility{T}` —
theory/mobility/rpb.md.

The wall position is fixed by the type; no parameter is exposed. A
future use case requiring a movable wall would add a parameterised
subtype rather than mutating this one.
"""
struct HalfSpace <: AbstractDomain end

# The wall is recorded even though it cannot be moved: the run file must say
# where it is to a reader who does not know Multiblob's convention.
parameters(::HalfSpace) = Dict{String,Any}(
    "name" => "half space", "wall" => "no-slip plane at z = 0; fluid in z > 0",
)
