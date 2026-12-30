using Test
using Multiblob
using Multiblob: parameters
using StaticArrays

# Settings reports for the run file: every domain, mobility, solver configuration
# and time integrator reports what it is and every setting that changes the
# result — specs/data-handling/io.md §Settings.

# Components that implement no report of their own, as a user's might not.
struct _UnreportedDomain <: AbstractDomain end
struct _UnreportedMobility <: AbstractMobility end
struct _UnreportedIntegrator <: AbstractTimeIntegrator end

function _settings_test_body(::Type{T}) where {T<:AbstractFloat}
    return RigidBody(
        SVector{3,T}(0, 0, 0),
        Orientation{T}(),
        [SVector{3,T}(1, 0, 0)],
        ntuple(_ -> PrescribedGeneralisedForce(ConstantSource(zero(T))), Val(6)),
    )
end

@testset "Settings reports" begin
    @testset "Domains report their name and walls" begin
        # specs/interface/simulation_builder.md §PhysicsConfig
        @test parameters(FreeSpace()) == Dict{String,Any}("name" => "free space")
        @test parameters(HalfSpace()) == Dict{String,Any}(
            "name" => "half space",
            "wall" => "no-slip plane at z = 0; fluid in z > 0",
        )
    end

    @testset "Mobilities report their kernel and blob radius" begin
        # specs/mobility/free_space_rpy.md, specs/mobility/half_space_rpb.md
        # §Reported Settings
        for T in (Float64, Float32)
            @test parameters(RPYMobility{T}()) == Dict{String,Any}(
                "method" => "Rotne-Prager-Yamakawa", "blob_radius" => 1,
            )
            @test parameters(RPBMobility{T}()) == Dict{String,Any}(
                "method" => "Rotne-Prager-Blake", "blob_radius" => 1,
            )
        end
    end

    @testset "The solver configuration reports its method and settings" begin
        # specs/interface/simulation_builder.md §SolverConfig
        solver = SolverConfig{Float64}(
            relative_tolerance = 1e-8, absolute_tolerance = 1e-12, max_iterations = 300,
            restart = 40,
        )
        @test parameters(solver) == Dict{String,Any}(
            "method" => "GMRES",
            "preconditioner" => "none",
            "relative_tolerance" => 1e-8,
            "absolute_tolerance" => 1e-12,
            "max_iterations" => 300,
            "restart" => 40,
        )
    end

    @testset "Integrators report their method" begin
        # specs/time/explicit_euler.md, specs/time/adams_bashforth_2.md
        @test parameters(ExplicitEulerIntegrator()) ==
            Dict{String,Any}("method" => "explicit Euler")
        integrator = AdamsBashforth2Integrator((_settings_test_body(Float64),))
        @test parameters(integrator) ==
            Dict{String,Any}("method" => "Adams-Bashforth 2")
    end

    @testset "A component without a report is recorded by its type name" begin
        @test parameters(_UnreportedDomain()) ==
            Dict{String,Any}("name" => "_UnreportedDomain")
        @test parameters(_UnreportedMobility()) ==
            Dict{String,Any}("method" => "_UnreportedMobility")
        @test parameters(_UnreportedIntegrator()) ==
            Dict{String,Any}("method" => "_UnreportedIntegrator")
    end

    @testset "Every report is a Dict{String, Any}" begin
        components = (
            FreeSpace(), HalfSpace(), _UnreportedDomain(),
            RPYMobility{Float64}(), RPBMobility{Float64}(), _UnreportedMobility(),
            SolverConfig{Float64}(),
            ExplicitEulerIntegrator(),
            AdamsBashforth2Integrator((_settings_test_body(Float64),)),
            _UnreportedIntegrator(),
        )
        for component in components
            @test parameters(component) isa Dict{String,Any}
        end
    end
end
