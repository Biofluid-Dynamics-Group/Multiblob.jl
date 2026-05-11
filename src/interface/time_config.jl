"""
    TimeConfig{IntegratorT,T}

Plain-data time configuration — integrator, timestep, initial time.

Maps the README "Future usage" step 9 (integration scheme) and step 10
(timestep size). The output-stride / fields portion of step 10 lives on
`IOConfig`.
"""
struct TimeConfig{IntegratorT<:AbstractTimeIntegrator, T<:AbstractFloat}
    integrator::IntegratorT
    dt::T
    initial_time::T
end

"""
    TimeConfig(integrator, dt; initial_time = zero(typeof(dt))) -> TimeConfig

Keyword-style constructor that picks `T` from the timestep type.
"""
function TimeConfig(
    integrator::AbstractTimeIntegrator, dt::T;
    initial_time::T = zero(T)
) where {T<:AbstractFloat}
    return TimeConfig{typeof(integrator), T}(integrator, dt, initial_time)
end
