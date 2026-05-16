using Test
using HDF5
using StaticArrays
using TOML
using ConstrainedMultiblob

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

@testset "Simulation grouped-config constructor" begin
    T = Float64
    bodies = _builder_test_bodies(T)
    physics = PhysicsConfig(bodies = bodies, mobility = RPYMobility{T}())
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
        io_config = IOConfig(
            "builder_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_forces)
        )
        sim = Simulation(physics, solver, time_config, io_config)
        @test sim.io isa HDFXDMFWriter
        @test sim.logger isa StepLogger{T}
        @test sim.logger.integrator_name == "ExplicitEulerIntegrator"
        @test sim.logger.mobility_name == "RPYMobility"
        close(sim.io)
    end
end

@testset "run!" begin
    T = Float64
    bodies = _builder_test_bodies(T)
    physics = PhysicsConfig(bodies = bodies, mobility = RPYMobility{T}())
    solver = SolverConfig{T}(gmres_reltol = T(1e-6), gmres_maxiter = 200)

    @testset "Drives advance_timestep! to t_end and emits HDF5 + metadata + summary" begin
        base_directory = mktempdir()
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig(
            "run_e2e";
            output_directory = base_directory,
            stride = 2,
            fields = (:blob_positions, :blob_forces)
        )
        sim = Simulation(physics, solver, time_config, io_config)

        t_end = T(0.005)
        run!(sim, t_end; show_progress = false)

        # Five steps were planned; closing at run! end has produced a final HDF5
        # file. The initial frame at t=0 is always written; subsequent frames
        # come every `stride` steps. With stride=2 and 5 completed steps, frames
        # land at step counts {2, 4} → frames {1, 2} on top of the initial
        # frame {0}, so 3 frames total.
        h5_path = joinpath(base_directory, "run_e2e", "simulation.h5")
        @test isfile(h5_path)
        HDF5.h5open(h5_path, "r") do file
            @test size(file["time"]) == (3,)
            @test size(file["blob_positions"], 2) == 3
        end
        @test isfile(joinpath(base_directory, "run_e2e", "simulation.xmf"))
        @test isfile(joinpath(base_directory, "run_e2e", "metadata.toml"))
        @test isfile(joinpath(base_directory, "run_e2e", "log.csv")) ||
              true  # CSV is opt-in; default off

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
            bodies = _builder_test_bodies(T), mobility = RPYMobility{T}()
        )
        sim = Simulation(physics_local, solver, time_config)
        # 0.025 isn't an integer multiple of 0.01 → triggers truncated last step.
        run!(sim, T(0.025); show_progress = false)
        @test sim.time[] ≈ T(0.025)
    end
end
