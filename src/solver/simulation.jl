"""
    Simulation{T<:AbstractFloat, WS, Mob, System, Solver, Integ, IO_T, LoggerT}

Top-level simulation bundle: owns the workspace, mobility operator,
saddle-point operator and its solver, time integrator, optional I/O writer,
optional step logger, planned timestep size, and current simulation time.

This struct is the deep-module interface to the per-timestep cycle —
specs/solver/simulation_loop.md. Callers construct it once at setup; the
saddle-point operator is built once and reused. Per-step API:
`advance_timestep!(sim, dt)`. Top-level driver: `run!(sim, t_end; ...)`.

Type parameters
- `T<:AbstractFloat` element type for global arrays and time.
- `WS<:SystemWorkspace` concrete workspace type (carries the `Bodies` tuple type).
- `Mob<:AbstractMobility` concrete mobility type.
- `System<:LinearOperator{T}` concrete type of the saddle-point operator.
- `Solver<:SaddlePointSolver` concrete solver type; holds the `SolverConfig`.
- `Integ<:AbstractTimeIntegrator` concrete integrator type.
- `IO_T` concrete I/O writer type (`Nothing` if no I/O is attached).
- `LoggerT` concrete logger type (`Nothing` if no logger is attached).

All parameters are required for type-stable dispatch through every per-step call
site.
"""
struct Simulation{
    T<:AbstractFloat,
    WS<:SystemWorkspace,
    Mob<:AbstractMobility,
    System<:LinearOperator{T},
    Solver<:SaddlePointSolver{T},
    Integ<:AbstractTimeIntegrator,
    IO_T,
    LoggerT
}
    workspace::WS
    mobility::Mob
    system::System
    solver::Solver
    integrator::Integ
    io::IO_T
    logger::LoggerT
    dt::T
    time::Base.RefValue{T}
    step_counter::Base.RefValue{Int}
    # Time spent in the mobility since the last step began —
    # specs/solver/logging.md §Mobility Instrumentation
    mobility_wall_clock_ns::Base.RefValue{UInt64}
end

"""
    Simulation(
        workspace::SystemWorkspace{T}, mobility::AbstractMobility,
        integrator::AbstractTimeIntegrator;
        initial_time::T = zero(T),
        io = nothing,
        logger = nothing,
        solver_config::SolverConfig{T} = SolverConfig{T}(),
        dt::T = zero(T)
    ) -> Simulation

Construct a simulation around an already-built workspace.

Builds the saddle-point operator and its solver once, and stores the simulation
time as a `RefValue` so it can be advanced in place. The optional `io` and
`logger` callbacks default to `nothing` (no-op step hooks). `dt = 0` is the
legacy default for tests that drive `advance_timestep!` directly; `run!` refuses
it. `solver_config` is the only source of solver settings.
"""
function Simulation(
    workspace::SystemWorkspace{T},
    mobility::AbstractMobility,
    integrator::AbstractTimeIntegrator;
    initial_time::T = zero(T),
    io = nothing,
    logger = nothing,
    solver_config::SolverConfig{T} = SolverConfig{T}(),
    dt::T = zero(T)
) where {T<:AbstractFloat}
    # Domain guard, once per construction (both constructor paths funnel
    # through here) — specs/mobility/half_space_rpb.md §Validation.
    _validate_initial_blob_positions!(workspace, mobility)
    mobility_wall_clock_ns = Base.RefValue{UInt64}(0)
    system = saddle_point_system(workspace, mobility, mobility_wall_clock_ns)
    solver = SaddlePointSolver(solver_config, size(system, 1))
    return Simulation{
        T,
        typeof(workspace), typeof(mobility), typeof(system), typeof(solver),
        typeof(integrator), typeof(io), typeof(logger)
    }(
        workspace, mobility, system, solver, integrator, io, logger, dt,
        Base.RefValue{T}(initial_time),
        Base.RefValue{Int}(0),
        mobility_wall_clock_ns,
    )
end

"""
    Simulation(
        physics::PhysicsConfig,
        solver::SolverConfig{T},
        time_config::TimeConfig{<:AbstractTimeIntegrator,T},
        io_config::Union{Nothing,IOConfig} = nothing;
        log::Bool = io_config !== nothing
    ) -> Simulation

Grouped-config constructor — specs/interface/simulation_builder.md.

Builds the workspace from `physics.bodies`, opens the I/O writer if
`io_config` is supplied, instantiates a `StepLogger` if `log == true`, and
caches `solver` and `time_config.dt` on the simulation so `run!` does not
need to re-thread them. Names a logger from the integrator and mobility
type names automatically. With `existing = :resume` and a run file holding a
frame, the simulation continues from that file's last frame.
"""
function Simulation(
    physics::PhysicsConfig,
    solver::SolverConfig{T},
    time_config::TimeConfig{<:AbstractTimeIntegrator, T},
    io_config::Union{Nothing,IOConfig} = nothing;
    log::Bool = io_config !== nothing
) where {T<:AbstractFloat}
    workspace = SystemWorkspace(physics.bodies, T)
    # Validate before the writer creates the run directory and opens the store,
    # so a rejected configuration leaves nothing on disk. The inner constructor
    # repeats the check for the positional path; it is idempotent and O(N).
    _validate_initial_blob_positions!(workspace, physics.mobility)
    writer = io_config === nothing ? nothing :
        SimulationWriter(io_config, physics, solver, time_config, workspace)
    logger = if log
        StepLogger{T}(
            integrator_name = string(typeof(time_config.integrator).name.name),
            mobility_name = string(typeof(physics.mobility).name.name)
        )
    else
        nothing
    end
    sim = Simulation(
        workspace, physics.mobility, time_config.integrator;
        initial_time = time_config.initial_time,
        io = writer,
        logger = logger,
        solver_config = solver,
        dt = time_config.dt
    )
    # A resumed run continues from its last frame — specs/data-handling/io.md §Resume.
    writer === nothing || _resume!(sim)
    return sim
end
