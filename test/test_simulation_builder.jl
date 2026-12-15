using Test
using HDF5
using StaticArrays
using TOML
using Multiblob

# Tests for the grouped-config builder API and `run!` —
# specs/interface/simulation_builder.md.

function _builder_test_bodies(::Type{T}) where {T<:AbstractFloat}
    num_blobs = 12
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = (
        PrescribedGeneralisedForce(ConstantSource(one(T))),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
    )
    body = RigidSphere(
        num_blobs, sphere_radius,
        SVector{3,T}(0, 0, 0), Orientation{T}(),
        prescriptions_tuple
    )
    return (body,)
end

@testset "PhysicsConfig domain= dispatch" begin
    # specs/interface/simulation_builder.md §PhysicsConfig.
    @testset "FreeSpace → RPYMobility{T}" begin
        T = Float64
        bodies = _builder_test_bodies(T)
        physics = PhysicsConfig(bodies = bodies, domain = FreeSpace())
        @test physics.mobility isa RPYMobility{T}
    end

    @testset "HalfSpace → RPBMobility{T}" begin
        T = Float64
        bodies = _builder_test_bodies(T)
        physics = PhysicsConfig(bodies = bodies, domain = HalfSpace())
        @test physics.mobility isa RPBMobility{T}
    end

    @testset "Default (no kwargs) → FreeSpace → RPYMobility{T}" begin
        T = Float64
        bodies = _builder_test_bodies(T)
        physics = PhysicsConfig(bodies = bodies)
        @test physics.mobility isa RPYMobility{T}
    end

    @testset "Float32 bodies → Float32 mobility" begin
        T = Float32
        bodies = _builder_test_bodies(T)
        physics = PhysicsConfig(bodies = bodies, domain = HalfSpace())
        @test physics.mobility isa RPBMobility{T}
    end

    @testset "domain and mobility together → error" begin
        T = Float64
        bodies = _builder_test_bodies(T)
        @test_throws ErrorException PhysicsConfig(
            bodies = bodies,
            domain = FreeSpace(),
            mobility = RPYMobility{T}(),
        )
    end

    @testset "mobility= is deprecated but still works (escape hatch)" begin
        # A6.7: the mobility keyword is soft-deprecated in favour of `domain`.
        # It stays functional (custom kernels not yet wired to a domain) but
        # emits a deprecation warning — specs/interface/simulation_builder.md
        # §PhysicsConfig.
        T = Float64
        bodies = _builder_test_bodies(T)
        physics = @test_deprecated PhysicsConfig(
            bodies = bodies, mobility = RPYMobility{T}(),
        )
        @test physics.mobility isa RPYMobility{T}
    end

    @testset "Keeps the domain for the run file" begin
        # specs/interface/simulation_builder.md §PhysicsConfig.
        T = Float64
        bodies = _builder_test_bodies(T)
        @test PhysicsConfig(bodies = bodies, domain = HalfSpace()).domain === HalfSpace()
        @test PhysicsConfig(bodies = bodies).domain === FreeSpace()
        physics = @test_deprecated PhysicsConfig(
            bodies = bodies, mobility = RPYMobility{T}(),
        )
        @test physics.domain === nothing
    end

    @testset "Type-stable dispatch (regression guard)" begin
        # Mobility selection must fold to a concrete type so PhysicsConfig
        # stays type-stable through the simulation builder. See CLAUDE.md
        # §Conventions on strict type stability.
        T = Float64
        bodies = _builder_test_bodies(T)
        @test (@inferred PhysicsConfig(
            bodies = bodies, domain = HalfSpace(),
        )) isa PhysicsConfig
        @test (@inferred PhysicsConfig(
            bodies = bodies, domain = FreeSpace(),
        )) isa PhysicsConfig
    end
end

@testset "Simulation grouped-config constructor" begin
    T = Float64
    bodies = _builder_test_bodies(T)
    physics = PhysicsConfig(bodies = bodies, domain = FreeSpace())
    solver = SolverConfig{T}(gmres_reltol = T(1e-6), gmres_maxiter = 200)
    time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.01))

    @testset "Without I/O" begin
        sim = Simulation(physics, solver, time_config)
        @test sim.dt == T(0.01)
        @test sim.io === nothing
        @test sim.logger === nothing
        @test sim.solver_config === solver
        @test sim.time[] == zero(T)
    end

    @testset "With I/O attaches writer and logger" begin
        base_directory = mktempdir()
        io_config = IOConfig("builder_run"; output_directory = base_directory)
        sim = Simulation(physics, solver, time_config, io_config)
        @test sim.io isa SimulationWriter
        @test sim.logger isa StepLogger{T}
        @test sim.logger.integrator_name == "ExplicitEulerIntegrator"
        @test sim.logger.mobility_name == "RPYMobility"
        close(sim.io)
    end
end

@testset "run!" begin
    T = Float64
    bodies = _builder_test_bodies(T)
    physics = PhysicsConfig(bodies = bodies, domain = FreeSpace())
    solver = SolverConfig{T}(gmres_reltol = T(1e-6), gmres_maxiter = 200)

    @testset "Drives advance_timestep! to t_end and emits HDF5 + metadata + summary" begin
        base_directory = mktempdir()
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig("run_e2e"; output_directory = base_directory, stride = 2)
        sim = Simulation(physics, solver, time_config, io_config)

        t_end = T(0.005)
        run!(sim, t_end; show_progress = false)

        # Five steps with stride 2: frames at the start (step 0), on the stride
        # (steps 2 and 4) and at the end (step 5) — specs/data-handling/io.md
        # §Frames and time.
        run_directory = joinpath(base_directory, "run_e2e")
        @test isfile(joinpath(run_directory, "simulation.vtkhdf"))
        HDF5.h5open(joinpath(run_directory, "simulation.vtkhdf")) do file
            @test read(file["step"]) == [0, 2, 4, 5]
            # 12 blobs from `_builder_test_bodies`, at four blob frames.
            @test size(reshape(read(file["blobs/positions"]), 3, 12, :)) == (3, 12, 4)
        end
        @test isfile(joinpath(base_directory, "run_e2e", "metadata.toml"))
        # CSV logging is opt-in and not enabled here, so the file must be absent.
        @test !isfile(joinpath(run_directory, "log.csv"))

        @test isfile(joinpath(base_directory, "run_e2e", "summary.toml"))
        summary_data = TOML.parsefile(
            joinpath(base_directory, "run_e2e", "summary.toml")
        )
        @test summary_data["n_steps"] == 5
        @test summary_data["integrator"] == "ExplicitEulerIntegrator"
        @test summary_data["mobility"] == "RPYMobility"
        @test summary_data["final_time"] ≈ Float64(t_end) atol = 1e-9

        @test sim.time[] ≈ t_end
    end

    @testset "Refuses to run without dt set" begin
        # Legacy positional constructor leaves dt = 0; run! should error
        # rather than silently doing nothing.
        bodies_isolated = _builder_test_bodies(T)
        workspace = SystemWorkspace(bodies_isolated, T)
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())
        @test_throws ArgumentError run!(sim, T(0.1); show_progress = false)
    end

    @testset "AB2 history restarts on truncated last step" begin
        base_directory = mktempdir()
        time_config = TimeConfig(
            AdamsBashforth2Integrator(_builder_test_bodies(T), T), T(0.01)
        )
        physics_local = PhysicsConfig(
            bodies = _builder_test_bodies(T), domain = FreeSpace()
        )
        sim = Simulation(physics_local, solver, time_config)
        # 0.025 isn't an integer multiple of 0.01 → triggers truncated last step.
        run!(sim, T(0.025); show_progress = false)
        @test sim.time[] ≈ T(0.025)
    end

    @testset "Takes its solver settings from SolverConfig only" begin
        # The run file records the SolverConfig's report as the settings the run
        # used, so `run!` accepts no others — specs/interface/simulation_builder.md
        # §run! Driver.
        sim = Simulation(physics, solver, TimeConfig(ExplicitEulerIntegrator(), T(0.01)))
        @test_throws MethodError run!(sim, T(0.01); show_progress = false, reltol = T(1e-3))
    end

    @testset "A low-level simulation runs on the default SolverConfig" begin
        workspace = SystemWorkspace(_builder_test_bodies(T), T)
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator(); dt = T(0.01),
        )
        @test sim.solver_config == SolverConfig{T}()
        run!(sim, T(0.02); show_progress = false)
        @test sim.time[] ≈ T(0.02)
    end
end
