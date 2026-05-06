"""
    AbstractTimeIntegrator

Abstract time integrator interface.
"""
abstract type AbstractTimeIntegrator end

"""
    ExplicitEulerIntegrator <: AbstractTimeIntegrator

Placeholder explicit Euler time integrator.
"""
struct ExplicitEulerIntegrator <: AbstractTimeIntegrator
end

"""
    step!(
        integrator::ExplicitEulerIntegrator,
        body::AbstractBody,
        phase_velocity::AbstractVector,
        dt::Real
    ) -> Nothing

Update `body` state by one explicit Euler step.
"""
function step! end
