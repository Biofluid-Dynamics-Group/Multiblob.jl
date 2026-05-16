using Test
using ConstrainedMultiblob
using StaticArrays

# Stokes drag benchmarks for a rigid multiblob
# sphere — specs/validation/stokes_drag_benchmarks.md.
# Pure mobility problem: prescribe generalised force/torque, solve for translational/angular
# velocity.
# Nondimensional units (a = 1, μ = 1) — specs/foundations/nondimensionalisation.md.

# Maximal-density Fibonacci-sphere radius: blobs sit just at non-overlap (d_nn ≥ 2a = 2).
const r_factor = 0.6

function build_sphere_workspace(
    ::Type{T}, num_blobs::Int, prescribed_force_values::SVector{6,T}
) where {T<:AbstractFloat}
    sphere_radius = T(r_factor) * sqrt(T(num_blobs))
    prescriptions_tuple = ntuple(
        j -> PrescribedGeneralisedForce(ConstantSource(prescribed_force_values[j])),
        Val(6)
    )
    body = RigidSphere(
        num_blobs,
        sphere_radius,
        SVector{3,T}(0, 0, 0),
        Orientation{T}(),
        prescriptions_tuple
    )
    workspace = SystemWorkspace((body,), T)
    return body, workspace, sphere_radius
end

function relative_error(measured, theory)
    return abs(measured - theory) / abs(theory)
end

@testset "Stokes drag" begin
    T = Float32
    refinement_levels = (12, 42, 162, 642)
    convergence_dir = joinpath(@__DIR__, "convergence")
    isdir(convergence_dir) || mkdir(convergence_dir)

    translational_errors = Float64[]
    rotational_errors = Float64[]
    radii = Float64[]

    @testset "Benchmark A: translational drag" begin
        for num_blobs in refinement_levels
            prescribed_force_values = SVector{6,T}(1, 0, 0, 0, 0, 0)
            _, workspace, sphere_radius = build_sphere_workspace(
                T, num_blobs, prescribed_force_values
            )
            sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())

            advance_timestep!(sim, zero(T); reltol=T(1e-6), maxiter=500, restart=50)

            measured_velocity_x = workspace.phase_velocity_u[1]
            theory_translational = T(1) / (T(6π) * sphere_radius)
            error_translational = relative_error(measured_velocity_x, theory_translational)
            push!(translational_errors, Float64(error_translational))
            push!(radii, Float64(sphere_radius))

            # Coarse acceptance: translational mobility within 25% of Stokes law at
            # coarsest level.
            @test error_translational < T(0.25)
        end
        # Convergence: error must not increase as num_blobs grows.
        for i in 2:length(refinement_levels)
            @test translational_errors[i] <= translational_errors[i - 1]
        end
    end

    @testset "Benchmark B: rotational drag" begin
        for num_blobs in refinement_levels
            prescribed_force_values = SVector{6,T}(0, 0, 0, 0, 0, 1)
            _, workspace, sphere_radius = build_sphere_workspace(
                T, num_blobs, prescribed_force_values
            )
            sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())

            advance_timestep!(sim, zero(T); reltol=T(1e-6), maxiter=500, restart=50)

            measured_angular_velocity_z = workspace.phase_velocity_u[6]
            theory_rotational = T(1) / (T(8π) * sphere_radius^3)
            error_rotational = relative_error(
                measured_angular_velocity_z, theory_rotational
            )
            push!(rotational_errors, Float64(error_rotational))

            # Rotational mobility scales as 1/R^3, so it is more sensitive to
            # coarse discretisations than translational mobility. The meaningful
            # acceptance is monotone convergence; the absolute bound here is loose.
            @test error_rotational < T(0.5)
        end
        for i in 2:length(refinement_levels)
            @test rotational_errors[i] <= rotational_errors[i - 1]
        end
    end

    # Write convergence data for inspection / plotting (not a test artefact).
    open(joinpath(convergence_dir, "stokes_drag.csv"), "w") do io
        println(io, "num_blobs,sphere_radius,error_translational,error_rotational")
        for (i, num_blobs) in enumerate(refinement_levels)
            println(
                io,
                "$num_blobs,$(radii[i]),$(translational_errors[i]),$(rotational_errors[i])"
            )
        end
    end

    @testset "Multi-step quaternion norm preservation" begin
        # Float64 here — Float32 cannot resolve a 1e-10 norm-residual budget.
        T_long = Float64
        for n_steps in (10, 100)
            prescribed_force_values = SVector{6,T_long}(0, 0, 0, 0, 0, 1)
            _, workspace, _ = build_sphere_workspace(T_long, 42, prescribed_force_values)
            sim = Simulation(
                workspace, RPYMobility{T_long}(), ExplicitEulerIntegrator()
            )
            dt = T_long(1e-3)
            for _ in 1:n_steps
                advance_timestep!(sim, dt; reltol=T_long(1e-8), maxiter=500, restart=50)
            end
            @test is_unit_quaternion(workspace.bodies[1].orientation, T_long(1e-10))
        end
    end
end
