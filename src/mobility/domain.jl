raw"""
    AbstractDomain

User-facing selector for the hydrodynamic domain. Each subtype maps to a
concrete `AbstractMobility` whose Green's function is appropriate for the
domain — specs/interface/simulation_builder.md §PhysicsConfig.

The mapping is performed by `_mobility_for(domain, T)`, dispatched at
`PhysicsConfig` construction. Users never name mobility types directly
under this path; the `mobility` constructor keyword remains as an escape
hatch for custom kernels.
"""
abstract type AbstractDomain end

raw"""
    FreeSpace <: AbstractDomain

Unbounded $\mathbb{R}^3$ Stokes flow. Dispatches to `RPYMobility{T}` —
theory/mobility/rpy.md.
"""
struct FreeSpace <: AbstractDomain end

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
