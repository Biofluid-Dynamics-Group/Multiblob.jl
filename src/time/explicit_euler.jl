"""
    AbstractTimeIntegrator

Abstract time integrator interface.
"""
abstract type AbstractTimeIntegrator end

"""
    parameters(integrator::AbstractTimeIntegrator) -> Dict{String, Any}

The integrator's `"method"` and every setting that changes the result, for the
run file — specs/data-handling/io.md §Settings. This default records an
integrator that reports nothing by its type name.
"""
parameters(integrator::AbstractTimeIntegrator) =
    Dict{String,Any}("method" => string(nameof(typeof(integrator))))

"""
    restore_history!(integrator, body_index, previous_phase_velocity) -> Nothing

Give a resumed run's integrator the history it would hold had the run not
stopped: `previous_phase_velocity` is body `body_index`'s phase velocity one full
step before its current state, one value per phase DOF. Resume calls it only when
the run file holds that value — specs/time/adams_bashforth_2.md §History at
Resume. Integrators without history, such as explicit Euler, ignore it.
"""
restore_history!(::AbstractTimeIntegrator, ::Integer, ::AbstractVector) = nothing

"""
    restart_history!(integrator) -> Nothing

Forget the integrator's history, so that each body's next step starts it again
from one step. `run!` calls it before and after a step shorter than `dt` —
specs/interface/simulation_builder.md §run! Driver. Integrators without history,
such as explicit Euler, ignore it.
"""
restart_history!(::AbstractTimeIntegrator) = nothing

"""
    ExplicitEulerIntegrator <: AbstractTimeIntegrator

Explicit (forward) Euler time integrator — specs/time/explicit_euler.md.
Stateless: all integration logic is in `update_state!` on the body.
"""
struct ExplicitEulerIntegrator <: AbstractTimeIntegrator end

parameters(::ExplicitEulerIntegrator) = Dict{String,Any}("method" => "explicit Euler")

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
