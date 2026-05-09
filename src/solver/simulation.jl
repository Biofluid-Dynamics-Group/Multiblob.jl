"""
    Simulation{T<:AbstractFloat, WS, Mob, Saddle, Integ}

Top-level simulation bundle: owns the workspace, mobility operator, saddle-point
operator, time integrator, and current simulation time.

This struct is the deep-module interface to the per-timestep cycle —
specs/solver/simulation_loop.md. Callers construct it once at setup; the
saddle-point operator is built once and reused. Per-step API:
`advance_timestep!(sim, dt; ...)`.

Type parameters
- `T<:AbstractFloat` element type for global arrays and time.
- `WS<:SystemWorkspace` concrete workspace type (carries the `Bodies` tuple type).
- `Mob<:AbstractMobility` concrete mobility type.
- `Saddle<:SaddlePointSystem` concrete saddle-point operator type.
- `Integ<:AbstractTimeIntegrator` concrete integrator type.

All five parameters are required for type-stable dispatch through every per-step
call site.
"""
struct Simulation{
    T<:AbstractFloat,
    WS<:SystemWorkspace,
    Mob<:AbstractMobility,
    Saddle<:SaddlePointSystem,
    Integ<:AbstractTimeIntegrator
}
    workspace::WS
    mobility::Mob
    saddle::Saddle
    integrator::Integ
    time::Base.RefValue{T}
end

"""
    Simulation(
        workspace::SystemWorkspace{T}, mobility::AbstractMobility,
        integrator::AbstractTimeIntegrator;
        initial_time::T = zero(T)
    ) -> Simulation

Construct a simulation around an already-built workspace.

Builds the saddle-point operator once via `SaddlePointSystem(workspace, mobility)`
and stores the simulation time as a `RefValue` so it can be advanced in place.
"""
function Simulation(
    workspace::SystemWorkspace{T},
    mobility::AbstractMobility,
    integrator::AbstractTimeIntegrator;
    initial_time::T = zero(T)
) where {T<:AbstractFloat}
    saddle = SaddlePointSystem(workspace, mobility)
    return Simulation{
        T, typeof(workspace), typeof(mobility), typeof(saddle), typeof(integrator)
    }(
        workspace, mobility, saddle, integrator, Base.RefValue{T}(initial_time)
    )
end
