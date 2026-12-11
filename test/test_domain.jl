using StaticArrays
using Test
using Multiblob

# Domain types — specs/interface/simulation_builder.md §Configuration Structs.
# Half-space validation and end-to-end behaviour —
# specs/mobility/half_space_rpb.md §Validation.

function _domain_test_bodies(::Type{T}, centre_height::T) where {T<:AbstractFloat}
    num_blobs = 12
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = (
        PrescribedGeneralisedForce(ConstantSource(one(T))),  # unit force along x
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
    )
    body = RigidSphere(
        num_blobs, sphere_radius,
        SVector{3,T}(0, 0, centre_height), Orientation{T}(),
        prescriptions_tuple,
    )
    return (body,)
end

# Sphere radius used by `_domain_test_bodies`; a centre height of
# `_test_sphere_radius(T) + 1.5` keeps every blob strictly above z = a = 1.
_test_sphere_radius(::Type{T}) where {T} = T(0.6) * sqrt(T(12))

@testset "AbstractDomain types" begin
    @testset "FreeSpace constructs" begin
        d = FreeSpace()
        @test d isa AbstractDomain
        @test d isa FreeSpace
    end

    @testset "HalfSpace constructs" begin
        d = HalfSpace()
        @test d isa AbstractDomain
        @test d isa HalfSpace
    end

    @testset "HalfSpace is a singleton — no parameter exposed" begin
        # The wall is fixed at z = 0; HalfSpace carries no field —
        # specs/mobility/half_space_rpb.md.
        @test fieldcount(HalfSpace) == 0
    end
end

@testset "Half-space initial-condition validation" begin
    # specs/mobility/half_space_rpb.md §Validation: with an RPB mobility,
    # every initial blob must satisfy z ≥ a = 1 at Simulation construction.
    T = Float64
    solver = SolverConfig{T}(gmres_reltol = T(1e-6), gmres_maxiter = 200)
    time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.01))

    @testset "Blob below z = a rejected with informative ArgumentError" begin
        # Sphere centred on the wall: blobs straddle z = 0.
        bodies = _domain_test_bodies(T, zero(T))
        physics = PhysicsConfig(bodies = bodies, domain = HalfSpace())
        @test_throws ArgumentError Simulation(physics, solver, time_config)
        err = try
            Simulation(physics, solver, time_config)
            nothing
        catch e
            e
        end
        message = sprint(showerror, err)
        @test occursin("body 1", message)
        @test occursin("blob", message)
        @test occursin("z", message)
    end

    @testset "Legacy positional constructor validates too" begin
        bodies = _domain_test_bodies(T, zero(T))
        workspace = SystemWorkspace(bodies, T)
        @test_throws ArgumentError Simulation(
            workspace, RPBMobility{T}(), ExplicitEulerIntegrator(),
        )
    end

    @testset "A rejected configuration leaves nothing on disk" begin
        # The check runs before the writer opens, so a failed construction
        # creates no run directory and leaves no open store behind. A valid
        # configuration with the same I/O still opens its store.
        base_directory = mktempdir()
        io_config(name) = IOConfig(
            name; output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        below_wall = PhysicsConfig(
            bodies = _domain_test_bodies(T, zero(T)), domain = HalfSpace(),
        )
        @test_throws ArgumentError Simulation(
            below_wall, solver, time_config, io_config("below_wall"),
        )
        @test !isdir(joinpath(base_directory, "below_wall"))

        above_wall = PhysicsConfig(
            bodies = _domain_test_bodies(T, _test_sphere_radius(T) + T(1.5)),
            domain = HalfSpace(),
        )
        sim = Simulation(above_wall, solver, time_config, io_config("above_wall"))
        @test isfile(joinpath(base_directory, "above_wall", "simulation.vtkhdf"))
        close(sim.io)
    end

    @testset "Valid half-space configuration constructs" begin
        bodies = _domain_test_bodies(T, _test_sphere_radius(T) + T(1.5))
        physics = PhysicsConfig(bodies = bodies, domain = HalfSpace())
        sim = Simulation(physics, solver, time_config)
        @test sim isa Simulation
    end

    @testset "FreeSpace never validates blob heights" begin
        bodies = _domain_test_bodies(T, zero(T))
        physics = PhysicsConfig(bodies = bodies, domain = FreeSpace())
        sim = Simulation(physics, solver, time_config)
        @test sim isa Simulation
    end
end

@testset "Half-space end-to-end: wall increases drag" begin
    # A sphere dragged parallel to the wall moves slower than in free space
    # (image system opposes the motion — theory/mobility/rpb.md §2.1: both
    # near-wall mobilities lie below the free-space value).
    T = Float64
    centre_height = _test_sphere_radius(T) + T(1.5)
    solver = SolverConfig{T}(gmres_reltol = T(1e-8), gmres_maxiter = 500)
    time_config = TimeConfig(ExplicitEulerIntegrator(), T(1e-3))

    function drag_velocity_x(domain)
        bodies = _domain_test_bodies(T, centre_height)
        physics = PhysicsConfig(bodies = bodies, domain = domain)
        sim = Simulation(physics, solver, time_config)
        # Zero-dt step solves the instantaneous mobility problem — the
        # pattern of test_stokes_drag.jl.
        advance_timestep!(sim, zero(T); reltol = T(1e-8), maxiter = 500)
        return sim.workspace.phase_velocity_u[1]
    end

    v_free = drag_velocity_x(FreeSpace())
    v_half = drag_velocity_x(HalfSpace())
    @test v_half > 0
    @test v_half < v_free

    @testset "Short run! through the time loop stays finite and advances" begin
        bodies = _domain_test_bodies(T, centre_height)
        physics = PhysicsConfig(bodies = bodies, domain = HalfSpace())
        sim = Simulation(physics, solver, time_config)
        run!(sim, T(5e-3); show_progress = false)
        @test sim.time[] ≈ T(5e-3)
        @test all(isfinite, sim.workspace.blob_positions)
        # Unit x-force → positive x-displacement of the body centre.
        @test sim.workspace.bodies[1].centre_position[1] > 0
        @test is_unit_quaternion(sim.workspace.bodies[1].orientation, T(1e-10))
    end
end
