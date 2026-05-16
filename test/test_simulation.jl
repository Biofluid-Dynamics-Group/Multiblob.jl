using LinearAlgebra
using StaticArrays
using Test

using ConstrainedMultiblob

# Simulation struct: owns workspace, mobility, saddle-point operator, integrator,
# and simulation time. specs/solver/simulation_loop.md.

@testset "Simulation" begin

    @testset "Time tracking" begin
        T = Float32
        num_blobs = 12
        sphere_radius = T(0.6) * sqrt(T(num_blobs))
        zero_source = ConstantSource(zero(T))
        applied_force_x = ConstantSource(one(T))
        prescriptions_tuple = (
            PrescribedGeneralisedForce(applied_force_x),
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
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())

        @test sim.time[] == zero(T)

        advance_timestep!(sim, T(0.1); reltol=T(1e-6), maxiter=500)
        @test sim.time[] ≈ T(0.1)

        advance_timestep!(sim, T(0.2); reltol=T(1e-6), maxiter=500)
        @test sim.time[] ≈ T(0.3)
    end

    @testset "Initial time" begin
        T = Float32
        num_blobs = 12
        sphere_radius = T(0.6) * sqrt(T(num_blobs))
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = ntuple(
            _ -> PrescribedGeneralisedForce(zero_source), Val(6)
        )
        body = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        workspace = SystemWorkspace((body,), T)
        sim = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            initial_time=T(2.5)
        )
        @test sim.time[] == T(2.5)
    end

    @testset "Time-dependent prescribed force" begin
        # Linearly time-varying applied force F_x(t) = t. With dt = 0 we hold the
        # body state fixed across the solve so the recovered translational velocity
        # is the steady-state Stokes mobility times F_x at the start of the step.
        T = Float32
        num_blobs = 12
        sphere_radius = T(0.6) * sqrt(T(num_blobs))
        zero_source = ConstantSource(zero(T))
        force_x_source = AnalyticSource((axes, time) -> time)
        prescriptions_tuple = (
            PrescribedGeneralisedForce(force_x_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )

        body = RigidBody(
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            ConstrainedMultiblob._fibonacci_sphere(num_blobs, sphere_radius),
            prescriptions_tuple
        )
        workspace = SystemWorkspace((body,), T)

        # At t = 0: applied force is zero, recovered velocity is zero.
        sim_zero = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            initial_time=zero(T)
        )
        advance_timestep!(sim_zero, zero(T); reltol=T(1e-6), maxiter=500)
        @test isapprox(workspace.phase_velocity_u[1], zero(T); atol=T(1e-5))

        # At t = 2: applied force is 2, recovered velocity ≈ 2 / (6πR) (Stokes mobility).
        # Same 25% tolerance as test_stokes_drag.jl at num_blobs = 12.
        sim_two = Simulation(
            workspace, RPYMobility{T}(), ExplicitEulerIntegrator();
            initial_time=T(2)
        )
        advance_timestep!(sim_two, zero(T); reltol=T(1e-6), maxiter=500)
        expected_velocity = T(2) / (T(6π) * sphere_radius)
        @test isapprox(workspace.phase_velocity_u[1], expected_velocity; rtol=T(0.25))
    end

end
