using LinearAlgebra
using StaticArrays
using Test

using Multiblob

# The saddle-point solver: when it stops, what it starts from, and how it reports
# a failure — specs/solver/saddle_point_solver.md.

# A mobility whose products are not numbers, as two coincident blobs would give.
struct _NaNMobility <: AbstractMobility end
Multiblob.apply_mobility!(velocities, ::_NaNMobility, _positions, _forces) =
    fill!(velocities, NaN)

# Two free spheres, the first one pulled along x with `force`.
function _solver_test_simulation(
    ::Type{T}; force = one(T), mobility = RPYMobility{T}(), logger = nothing, settings...,
) where {T<:AbstractFloat}
    bodies = ntuple(2) do index
        applied = index == 1 ? T(force) : zero(T)
        RigidSphere(
            12, T(0.6) * sqrt(T(12)), SVector{3,T}(6 * index, 0, 0), Orientation{T}(),
            ntuple(Val(6)) do j
                PrescribedGeneralisedForce(ConstantSource(j == 1 ? applied : zero(T)))
            end,
        )
    end
    return Simulation(
        SystemWorkspace(bodies, T), mobility, ExplicitEulerIntegrator();
        logger, solver_config = SolverConfig{T}(; settings...),
    )
end

# The matrix A, column by column, at the simulation's present configuration.
function _dense_system(sim)
    T = eltype(sim.workspace.rhs)
    n = length(sim.workspace.rhs)
    matrix = zeros(T, n, n)
    unit = zeros(T, n)
    for j in 1:n
        unit[j] = one(T)
        mul!(view(matrix, :, j), sim.system, unit)
        unit[j] = zero(T)
    end
    return matrix
end

_residual_norm(sim) =
    norm(sim.workspace.rhs - _dense_system(sim) * sim.workspace.solve_vector)

@testset "Saddle-point solver" begin
    T = Float64

    @testset "The relative tolerance is relative to the starting residual" begin
        for tolerance in (T(1e-3), T(1e-5))
            logger = StepLogger{T}()
            sim = _solver_test_simulation(T; logger, relative_tolerance = tolerance)
            # The first solve starts from zero, so its starting residual is b.
            advance_timestep!(sim, zero(T))
            starting_residual = norm(sim.workspace.rhs)
            # dt = 0: the second solve is the first one again, started from its answer.
            advance_timestep!(sim, zero(T))
            for record in logger.records
                @test record.solver_converged
                @test record.solver_iterations > 0
                @test record.solver_residual <= tolerance * starting_residual
                starting_residual = record.solver_residual
            end
            # The reported residual is the true one.
            @test _residual_norm(sim) ≈ starting_residual rtol = 1e-4
        end
    end

    @testset "The absolute tolerance stops the solve on its own" begin
        logger = StepLogger{T}()
        sim = _solver_test_simulation(
            T; logger, relative_tolerance = zero(T), absolute_tolerance = T(1e-4),
        )
        advance_timestep!(sim, zero(T))
        # dt = 0: the starting guess of the second solve already meets it.
        advance_timestep!(sim, zero(T))
        first_solve, second_solve = logger.records
        @test first_solve.solver_converged && second_solve.solver_converged
        # It stops there, and not at some tighter target.
        @test 1e-7 < first_solve.solver_residual <= 1e-4
        @test second_solve.solver_iterations == 0
    end

    @testset "A tighter tolerance gives more accurate velocities" begin
        reference = _solver_test_simulation(T; relative_tolerance = T(1e-12))
        advance_timestep!(reference, zero(T))
        errors = map((T(1e-3), T(1e-6), T(1e-9))) do tolerance
            sim = _solver_test_simulation(T; relative_tolerance = tolerance)
            advance_timestep!(sim, zero(T))
            norm(sim.workspace.blob_velocities - reference.workspace.blob_velocities)
        end
        @test errors[1] > errors[2] > errors[3]
    end

    @testset "Bodies at rest cost no iteration" begin
        logger = StepLogger{T}()
        sim = _solver_test_simulation(T; force = 0, logger)
        advance_timestep!(sim, zero(T))
        record = only(logger.records)
        @test all(iszero, sim.workspace.solve_vector)
        @test record.solver_converged
        @test record.solver_iterations == 0
        @test record.solver_residual == 0
    end

    @testset "Works in single precision" begin
        logger = StepLogger{Float32}()
        sim = _solver_test_simulation(Float32; logger, relative_tolerance = 1f-5)
        advance_timestep!(sim, 0f0)
        @test only(logger.records).solver_converged
        @test _residual_norm(sim) <= 2f-5 * norm(sim.workspace.rhs)
    end

    @testset "Missing the tolerance warns, continues and is counted" begin
        logger = StepLogger{T}()
        sim = _solver_test_simulation(T; logger, max_iterations = 2)
        logs, _ = Test.collect_test_logs() do
            for _ in 1:3
                advance_timestep!(sim, zero(T))
            end
        end
        @test length(logs) == 3
        @test all(log -> occursin("missed its tolerance", log.message), logs)
        # What the warning compares with the relative tolerance: how far the solve
        # brought the residual down from where it started.
        residuals = [norm(sim.workspace.rhs); [r.solver_residual for r in logger.records]]
        for (i, log) in enumerate(logs)
            @test log.kwargs[:relative_residual] ≈ residuals[i + 1] / residuals[i] rtol =
                1e-6
        end
        @test sim.step_counter[] == 3
        @test !any(record -> record.solver_converged, logger.records)
        @test all(record -> record.solver_iterations == 2, logger.records)
        summary = summarise(logger)
        @test summary.unconverged_steps == 3
        @test occursin(r"unconverged steps\s+= 3", sprint(show, summary))
    end

    @testset "A converged solve does not warn" begin
        sim = _solver_test_simulation(T; logger = StepLogger{T}())
        @test_logs advance_timestep!(sim, zero(T))
        @test summarise(sim.logger).unconverged_steps == 0
    end

    @testset "A residual that is not a number is a failure" begin
        logger = StepLogger{T}()
        sim = _solver_test_simulation(T; logger, mobility = _NaNMobility())
        @test_logs (:warn, r"missed its tolerance") advance_timestep!(sim, zero(T))
        @test !only(logger.records).solver_converged
    end

    @testset "Solver settings come from SolverConfig only" begin
        sim = _solver_test_simulation(T)
        @test_throws MethodError advance_timestep!(sim, zero(T); reltol = T(1e-3))
        @test_throws MethodError advance_timestep!(
            sim, zero(T); relative_tolerance = T(1e-3),
        )
    end

    @testset "A solve allocates nothing" begin
        sim = _solver_test_simulation(T)
        ws = sim.workspace
        advance_timestep!(sim, zero(T))
        function solve_bytes()
            fill!(ws.solve_vector, zero(T))
            return @allocated Multiblob.solve!(
                ws.solve_vector, sim.solver, sim.system, ws.rhs,
            )
        end
        solve_bytes()
        @test solve_bytes() == 0
        @test (@inferred Multiblob.solve!(
            ws.solve_vector, sim.solver, sim.system, ws.rhs,
        )).converged
    end
end
