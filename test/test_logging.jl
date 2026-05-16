using Test
using StaticArrays
using LinearAlgebra
using ConstrainedMultiblob

# Tests for the observability layer — specs/solver/logging.md.

function _build_logging_test_workspace(::Type{T}) where {T<:AbstractFloat}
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
    workspace = SystemWorkspace((body,), T)
    return body, workspace
end

@testset "Mobility instrumentation" begin
    T = Float64

    @testset "Workspace exposes initial-zero mobility wall-clock accumulator" begin
        _, workspace = _build_logging_test_workspace(T)
        @test workspace.mobility_wall_clock_ns[] == 0
    end

    @testset "apply_saddle_point! records mobility wall-clock" begin
        _, workspace = _build_logging_test_workspace(T)
        saddle = SaddlePointSystem(workspace, RPYMobility{T}())
        x = zeros(T, size(saddle, 1))
        y = zeros(T, size(saddle, 1))
        x[1] = T(1)

        before_ns = workspace.mobility_wall_clock_ns[]
        mul!(y, saddle, x)
        after_ns = workspace.mobility_wall_clock_ns[]

        @test after_ns >= before_ns
    end
end

@testset "StepLogger" begin
    T = Float64

    @testset "Default no-op logger leaves Simulation untouched" begin
        _, workspace = _build_logging_test_workspace(T)
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())
        @test sim.logger === nothing
        # Should run without errors.
        advance_timestep!(sim, T(0.001); reltol=T(1e-6), maxiter=500)
        @test sim.step_counter[] == 1
    end

    @testset "Attached logger captures one record per advance_timestep!" begin
        _, workspace = _build_logging_test_workspace(T)
        logger = StepLogger{T}(integrator_name="ExplicitEuler", mobility_name="RPY")
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            logger=logger
        )
        for _ in 1:3
            advance_timestep!(sim, T(0.001); reltol=T(1e-6), maxiter=500)
        end
        @test length(logger.records) == 3
        for (i, record) in enumerate(logger.records)
            @test record.step == i
            @test record.dt ≈ T(0.001)
            @test record.gmres_iterations >= 1
            @test record.mobility_wall_clock_seconds >= 0
            @test record.total_wall_clock_seconds >= record.mobility_wall_clock_seconds
        end
    end

    @testset "Run summary aggregates the records" begin
        _, workspace = _build_logging_test_workspace(T)
        logger = StepLogger{T}(integrator_name="ExplicitEuler", mobility_name="RPY")
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            logger=logger
        )
        for _ in 1:5
            advance_timestep!(sim, T(0.001); reltol=T(1e-6), maxiter=500)
        end
        summary = summarise(logger)
        @test summary.n_steps == 5
        @test summary.integrator_name == "ExplicitEuler"
        @test summary.mobility_name == "RPY"
        @test summary.average_gmres_iterations > 0
        @test summary.final_time ≈ T(0.005)
    end

    @testset "Empty logger summary is zero" begin
        logger = StepLogger{T}()
        summary = summarise(logger)
        @test summary.n_steps == 0
        @test summary.total_wall_clock_seconds == 0
    end

    @testset "log_csv_path produces a parseable CSV with header + one row per step" begin
        base_directory = mktempdir()
        csv_path = joinpath(base_directory, "log.csv")
        logger = StepLogger{T}(log_csv_path = csv_path)
        _, workspace = _build_logging_test_workspace(T)
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            logger = logger
        )
        n_steps = 3
        for _ in 1:n_steps
            advance_timestep!(sim, T(0.001); reltol=T(1e-6), maxiter=500)
        end
        close(logger)

        @test isfile(csv_path)
        lines = readlines(csv_path)
        @test length(lines) == n_steps + 1
        @test lines[1] ==
            "step,time,dt,gmres_iterations,gmres_residual," *
            "mobility_wall_clock_seconds,total_wall_clock_seconds"
        for (i, line) in enumerate(lines[2:end])
            fields = split(line, ",")
            @test length(fields) == 7
            @test parse(Int, fields[1]) == i
        end
    end
end
