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
- has_history: per-body flag; a body whose flag is `false` bootstraps as Euler.
  It is per body because `step!` runs once per body per timestep, so a shared
  counter would let only the first body bootstrap.

`HistoryStorage` is the concrete container type for the per-body history;
defaulting to `Vector{Vector{T}}` keeps storage variable-sized across
heterogeneous bodies while remaining type-stable inside `step!` (the inner
buffer type is `Vector{T}`).
"""
struct AdamsBashforth2Integrator{
    T<:AbstractFloat, HistoryStorage
} <: AbstractTimeIntegrator
    previous_phase_velocity::HistoryStorage
    effective_phase_velocity::HistoryStorage
    has_history::Vector{Bool}
end

"""
    AdamsBashforth2Integrator(bodies::Tuple, ::Type{T}=Float64)
        -> AdamsBashforth2Integrator{T,Vector{Vector{T}}}

Construct an AB2 integrator sized for `bodies`. Each body gets two
preallocated `Vector{T}` buffers (history + effective-velocity scratch),
each of length `phase_dof_count(body)`. No body has a history yet, so each
body's first `step!` bootstraps as explicit Euler.
"""
function AdamsBashforth2Integrator(
    bodies::Tuple, ::Type{T}=Float64
) where {T<:AbstractFloat}
    previous_phase_velocity = [zeros(T, phase_dof_count(body)) for body in bodies]
    effective_phase_velocity = [zeros(T, phase_dof_count(body)) for body in bodies]
    return AdamsBashforth2Integrator{T,Vector{Vector{T}}}(
        previous_phase_velocity, effective_phase_velocity, fill(false, length(bodies))
    )
end

parameters(::AdamsBashforth2Integrator) = Dict{String,Any}("method" => "Adams-Bashforth 2")

"""
    restart_history!(integrator::AdamsBashforth2Integrator) -> Nothing

Discard every body's history so each body's next `step!` uses explicit Euler.
Use this when the timestep size changes (the AB2 (3/2, -1/2) coefficients
assume constant dt).
"""
function restart_history!(integrator::AdamsBashforth2Integrator)
    fill!(integrator.has_history, false)
    return nothing
end

"""
    restore_history!(
        integrator::AdamsBashforth2Integrator, body_index, previous_phase_velocity,
    ) -> Nothing

Copy `previous_phase_velocity` into body `body_index`'s history slot and mark the
body as having history, so that its next `step!` blends with it instead of
bootstrapping as Euler — specs/time/adams_bashforth_2.md §History at Resume.

Throws `DimensionMismatch` unless there is exactly one value per phase DOF of the
body: a single value would otherwise broadcast silently over every slot.
"""
function restore_history!(
    integrator::AdamsBashforth2Integrator,
    body_index::Integer,
    previous_phase_velocity::AbstractVector,
)
    previous = integrator.previous_phase_velocity[body_index]
    length(previous_phase_velocity) == length(previous) || throw(DimensionMismatch(
        "body $body_index has $(length(previous)) phase DOFs, but " *
        "$(length(previous_phase_velocity)) previous phase velocities were given",
    ))
    previous .= previous_phase_velocity
    integrator.has_history[body_index] = true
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

On the body's bootstrap call (no history yet, or none since
`restart_history!`) this is explicit Euler:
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
    if integrator.has_history[body_index]
        effective = integrator.effective_phase_velocity[body_index]
        @views @. effective = T(3//2) * phase_velocity[1:n_dofs] - T(1//2) * previous
        update_state!(body, effective, dt)
    else
        update_state!(body, phase_velocity, dt)
    end
    @views previous .= phase_velocity[1:n_dofs]
    integrator.has_history[body_index] = true
    return nothing
end
