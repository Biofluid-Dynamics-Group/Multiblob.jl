"""
    AdamsBashforth2Integrator{T,HistoryStorage} <: AbstractTimeIntegrator

Second-order explicit Adams-Bashforth time integrator —
specs/time/adams_bashforth_2.md.

Owns one history slot per body: the previous step's local phase velocity. The
re-centring of theory/quaternions/quaternion_time_integration.md §2.2 collapses
the dexpinv to the identity at every step, so the integrator stores only the
previous-step phase velocity and forms the AB2-blended velocity
`(3/2) ψ̇^n - (1/2) ψ̇^(n-1)` in a preallocated scratch buffer. The body's
`update_state!` is then called with that blended velocity — AB2 reduces to
"explicit Euler with the blended phase velocity" (see Re-centring Derivation
in the spec).

Fields:
- previous_phase_velocity: per-body history of the previous-step phase velocity.
- effective_phase_velocity: per-body scratch buffer for the blended velocity.
- steps_taken: counter; the first call (steps_taken == 0) bootstraps as Euler.

`HistoryStorage` is the concrete container type for the per-body history;
defaulting to `Vector{Vector{T}}` keeps storage variable-sized across
heterogeneous bodies while remaining type-stable inside `step!` (the inner
buffer type is `Vector{T}`).
"""
mutable struct AdamsBashforth2Integrator{
    T<:AbstractFloat, HistoryStorage
} <: AbstractTimeIntegrator
    previous_phase_velocity::HistoryStorage
    effective_phase_velocity::HistoryStorage
    steps_taken::Int
end

"""
    AdamsBashforth2Integrator(bodies::Tuple, ::Type{T}=Float64)
        -> AdamsBashforth2Integrator{T,Vector{Vector{T}}}

Construct an AB2 integrator sized for `bodies`. Each body gets two
preallocated `Vector{T}` buffers (history + effective-velocity scratch),
each of length `phase_dof_count(body)`. `steps_taken` starts at zero so the
first call to `step!` bootstraps as explicit Euler.
"""
function AdamsBashforth2Integrator(
    bodies::Tuple, ::Type{T}=Float64
) where {T<:AbstractFloat}
    previous_phase_velocity = [zeros(T, phase_dof_count(body)) for body in bodies]
    effective_phase_velocity = [zeros(T, phase_dof_count(body)) for body in bodies]
    return AdamsBashforth2Integrator{T,Vector{Vector{T}}}(
        previous_phase_velocity, effective_phase_velocity, 0
    )
end

"""
    restart_history!(integrator::AdamsBashforth2Integrator) -> Nothing

Reset the bootstrap counter so the next `step!` call uses explicit Euler. Use
this when the timestep size changes (the AB2 (3/2, -1/2) coefficients assume
constant dt).
"""
function restart_history!(integrator::AdamsBashforth2Integrator)
    integrator.steps_taken = 0
    return nothing
end

"""
    step!(
        integrator::AdamsBashforth2Integrator,
        body::AbstractBody,
        body_index::Integer,
        phase_velocity::AbstractVector,
        dt::Real
    ) -> Nothing

Advance `body` by one AB2 step.

On the bootstrap call (`integrator.steps_taken == 0`) this is explicit Euler:
`update_state!(body, phase_velocity, dt)`. On subsequent calls the integrator
forms the AB2-blended phase velocity
`(3/2) * phase_velocity - (1/2) * previous_phase_velocity[body_index]`
in `effective_phase_velocity[body_index]` and calls
`update_state!(body, effective, dt)`. The current `phase_velocity` is then
copied into `previous_phase_velocity[body_index]` so the next call has
access to it as the "(n-1)" history slot.
"""
function step!(
    integrator::AdamsBashforth2Integrator{T},
    body::AbstractBody,
    body_index::Integer,
    phase_velocity::AbstractVector,
    dt::Real
) where {T<:AbstractFloat}
    previous = integrator.previous_phase_velocity[body_index]
    n_dofs = length(previous)
    if integrator.steps_taken == 0
        update_state!(body, phase_velocity, dt)
    else
        effective = integrator.effective_phase_velocity[body_index]
        @views @. effective = T(3//2) * phase_velocity[1:n_dofs] - T(1//2) * previous
        update_state!(body, effective, dt)
    end
    @views previous .= phase_velocity[1:n_dofs]
    integrator.steps_taken += 1
    return nothing
end
