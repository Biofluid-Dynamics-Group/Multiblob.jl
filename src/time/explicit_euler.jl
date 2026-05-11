"""
    AbstractTimeIntegrator

Abstract time integrator interface.
"""
abstract type AbstractTimeIntegrator end

"""
    ExplicitEulerIntegrator <: AbstractTimeIntegrator

Explicit (forward) Euler time integrator — specs/time/explicit_euler.md.
Stateless: all integration logic is in `update_state!` on the body.
"""
struct ExplicitEulerIntegrator <: AbstractTimeIntegrator end

"""
    step!(
        ::ExplicitEulerIntegrator,
        body::AbstractBody,
        phase_velocity::AbstractVector,
        dt::Real
    ) -> Nothing

Advance `body` state by one explicit Euler step using the recovered `phase_velocity`.
Delegates to `update_state!(body, phase_velocity, dt)` — specs/time/explicit_euler.md.
"""
function step!(
    ::ExplicitEulerIntegrator,
    body::AbstractBody,
    phase_velocity::AbstractVector,
    dt::Real
)
    update_state!(body, phase_velocity, dt)
    return nothing
end

"""
    step!(
        integrator::ExplicitEulerIntegrator,
        body::AbstractBody,
        body_index::Integer,
        phase_velocity::AbstractVector,
        dt::Real
    ) -> Nothing

Indexed overload used by the per-step path. `body_index` is the body's slot
in the simulation's body tuple; explicit Euler is stateless and ignores it.
This method exists so multistep integrators (e.g. `AdamsBashforth2Integrator`)
can share a single call site in `advance_timestep!` —
specs/time/adams_bashforth_2.md §Extensibility.
"""
function step!(
    integrator::ExplicitEulerIntegrator,
    body::AbstractBody,
    ::Integer,
    phase_velocity::AbstractVector,
    dt::Real
)
    return step!(integrator, body, phase_velocity, dt)
end
