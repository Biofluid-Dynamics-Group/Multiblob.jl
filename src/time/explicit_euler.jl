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
