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
    solver = SolverConfig{T}(relative_tolerance = T(1e-6), max_iterations = 200)
    time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.01))

    @testset "Without I/O" begin
        sim = Simulation(physics, solver, time_config)
        @test sim.dt == T(0.01)
        @test sim.io === nothing
        @test sim.logger === nothing
        @test sim.solver.settings === solver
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
    solver = SolverConfig{T}(relative_tolerance = T(1e-6), max_iterations = 200)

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

        # A copy of the run summary in the run file — specs/data-handling/io.md
        # §Run Directory.
        summary = TOML.parsefile(joinpath(run_directory, "summary.toml"))
        @test summary["status"] == "completed"
        @test summary["steps"] == 5
        @test summary["frames"] == 4
        @test summary["final_time"] == Float64(t_end)

        @test sim.time[] == t_end
    end

    @testset "Counts its steps before the first one" begin
        # Summing 2π/60 sixty times falls 4e-15 short of 2π, which used to add a
        # 61st step of 4e-15. Counted, the run takes 60 steps and its clock
        # ends on t_end — specs/interface/simulation_builder.md §run! Driver.
        sim = Simulation(
            PhysicsConfig(bodies = _builder_test_bodies(T), domain = FreeSpace()),
            solver, TimeConfig(ExplicitEulerIntegrator(), T(2π) / 60),
        )
        run!(sim, T(2π); show_progress = false)
        @test sim.step_counter[] == 60
        @test sim.time[] == T(2π)
    end

    @testset "Counts Float32 steps alike" begin
        # Float32 round-off is far above 1e-8 of a step: with 2π/19, 19 steps
        # fall 1.4e-6 of a step short of 2π, which a fixed 1e-8 tolerance would
        # take as a 20th step.
        F = Float32
        sim = Simulation(
            PhysicsConfig(bodies = _builder_test_bodies(F), domain = FreeSpace()),
            SolverConfig{F}(), TimeConfig(ExplicitEulerIntegrator(), F(2π) / 19),
        )
        run!(sim, F(2π); show_progress = false)
        @test sim.step_counter[] == 19
        @test sim.time[] == F(2π)
    end

    @testset "A t_end at or before the start takes no steps" begin
        mktempdir() do directory
            sim = Simulation(
                PhysicsConfig(bodies = _builder_test_bodies(T), domain = FreeSpace()),
                solver, TimeConfig(ExplicitEulerIntegrator(), T(0.01)),
                IOConfig("no_steps"; output_directory = directory);
                log = false,
            )
            run!(sim, zero(T); show_progress = false)
            @test sim.step_counter[] == 0
            @test !HDF5.isopen(sim.io.file)
            h5open(joinpath(directory, "no_steps", "simulation.vtkhdf")) do file
                @test read(file["step"]) == [0]
                @test read(HDF5.attributes(file["run"])["status"]) == "completed"
            end
        end
        # Never a step backwards in time.
        sim = Simulation(
            PhysicsConfig(bodies = _builder_test_bodies(T), domain = FreeSpace()),
            solver, TimeConfig(ExplicitEulerIntegrator(), T(0.01)),
        )
        run!(sim, T(-0.015); show_progress = false)
        @test sim.step_counter[] == 0
        @test sim.time[] == 0
    end

    @testset "Refuses to run without dt set" begin
        # Legacy positional constructor leaves dt = 0; run! should error
        # rather than silently doing nothing.
        bodies_isolated = _builder_test_bodies(T)
        workspace = SystemWorkspace(bodies_isolated, T)
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())
        @test_throws ArgumentError run!(sim, T(0.1); show_progress = false)
    end

    @testset "AB2 restarts its history around the shortened last step" begin
        # With V_x(t) = t prescribed, x is the integrator's sum: an Euler step
        # (V(0) = 0), an AB2 step (0.01 (1.5 V(0.01) - 0.5 V(0)) = 1.5e-4) and,
        # 0.025 being off the 0.01 grid, a 0.005 step that must be Euler again
        # (0.005 V(0.02) = 1e-4; AB2 would add 1.25e-4), after which no
        # history is left.
        zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
        body = RigidSphere(
            12, T(0.6) * sqrt(T(12)), SVector{3,T}(0, 0, 0), Orientation{T}(),
            (
                PrescribedPhaseVelocity(AnalyticSource((axes, time) -> time)),
                zero_force, zero_force, zero_force, zero_force, zero_force,
            ),
        )
        integrator = AdamsBashforth2Integrator((body,), T)
        sim = Simulation(
            PhysicsConfig(bodies = (body,), domain = FreeSpace()), solver,
            TimeConfig(integrator, T(0.01)),
        )
        run!(sim, T(0.025); show_progress = false)
        @test sim.step_counter[] == 3
        @test sim.time[] == T(0.025)
        @test body.centre_position[1] ≈ T(2.5e-4) rtol = 1e-12
        @test !any(integrator.has_history)
    end

    @testset "Takes its solver settings from SolverConfig only" begin
        # The run file records the SolverConfig's report as the settings the run
        # used, so `run!` accepts no others — specs/interface/simulation_builder.md
        # §run! Driver.
        sim = Simulation(physics, solver, TimeConfig(ExplicitEulerIntegrator(), T(0.01)))
        @test_throws MethodError run!(
            sim, T(0.01); show_progress = false, relative_tolerance = T(1e-3),
        )
    end

    @testset "A low-level simulation runs on the default SolverConfig" begin
        workspace = SystemWorkspace(_builder_test_bodies(T), T)
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator(); dt = T(0.01),
        )
        @test sim.solver.settings == SolverConfig{T}()
        run!(sim, T(0.02); show_progress = false)
        @test sim.time[] ≈ T(0.02)
    end
end
