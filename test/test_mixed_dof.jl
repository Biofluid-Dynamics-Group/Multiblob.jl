using LinearAlgebra
using StaticArrays
using Test

using ConstrainedMultiblob

# Mixed-DOF rigid sphere: translation prescribed, rotation free, zero applied torque.
#
# Saddle-point structure:
#   [M    -K_u][Λ ]   [K_k·ψ̇_k]
#   [-K_u^T  0][ψ̇_u] = [-Q_u   ]
#
# With ψ̇_k = (v_x, 0, 0), Q_u = (0,0,0):
#   - K_u^T·Λ = 0   ⇒ net torque from blob forces vanishes ⇒ recovered ω = 0
#     by axisymmetry of the Fibonacci blob distribution.
#   - sum(Λ) is the body→fluid traction integral that produces a uniform velocity
#     field on the sphere. Stokes drag: sum(Λ_x) = 6πμR·v_x.
#
# This case is the smallest one that exercises:
#   - non-empty K_k·ψ̇_k upper-block contribution,
#   - the selective `apply_adjoint_kinematics!` with `unknown_local_dofs = [4,5,6]`
#     (only torque entries computed; force entries discarded).
#
# specs/validation/stokes_drag_benchmarks.md, specs/bodies/body.md §Adjoint kinematics.

@testset "Mixed-DOF Stokes drag" begin
    T = Float32
    num_blobs = 42
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    v_x = T(1)

    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = (
        PrescribedPhaseVelocity(ConstantSource(v_x)),  # prescribed v_x
        PrescribedPhaseVelocity(zero_source),  # prescribed v_y = 0
        PrescribedPhaseVelocity(zero_source),  # prescribed v_z = 0
        PrescribedGeneralisedForce(zero_source),  # free rotation, no torque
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
    advance_timestep!(sim, zero(T); reltol=T(1e-7), maxiter=500)

    # Recovered angular velocity ≈ 0 (axisymmetric problem, no torque applied).
    ω_x, ω_y, ω_z =
        workspace.phase_velocity_u[1],
        workspace.phase_velocity_u[2],
        workspace.phase_velocity_u[3]
    @test isapprox(ω_x, zero(T); atol=T(1e-3))
    @test isapprox(ω_y, zero(T); atol=T(1e-3))
    @test isapprox(ω_z, zero(T); atol=T(1e-3))

    # Summed Λ_x equals Stokes drag 6πμR·v_x. Tolerance matches the 42-blob
    # translational error in test_stokes_drag.jl (≈ 10%).
    Λ = workspace.blob_forces
    sum_Λ_x = sum(Λ[3α - 2] for α in 1:num_blobs)
    sum_Λ_y = sum(Λ[3α - 1] for α in 1:num_blobs)
    sum_Λ_z = sum(Λ[3α    ] for α in 1:num_blobs)
    expected_drag_x = T(6π) * sphere_radius * v_x
    @test isapprox(sum_Λ_x, expected_drag_x; rtol=T(0.15))
    @test isapprox(sum_Λ_y, zero(T); atol=T(0.05) * expected_drag_x)
    @test isapprox(sum_Λ_z, zero(T); atol=T(0.05) * expected_drag_x)

    # Reaction-force recovery: Q_k = -K_k^T·Λ for the k-type DOFs (1, 2, 3),
    # i.e. the *applied* force the prescribed-velocity DOFs would need to feel
    # to drive the kinematics. By Newton's third law on the body→fluid pair,
    # this equals -sum(Λ) on each translation axis. Q_u entries (4, 5, 6) come
    # from the prescription cache and are zero by construction here.
    Q = workspace.assembled_generalised_forces
    @test isapprox(Q[1], -sum_Λ_x; rtol=T(1e-4))
    @test isapprox(Q[2], -sum_Λ_y; rtol=T(1e-4), atol=T(1e-6) * expected_drag_x)
    @test isapprox(Q[3], -sum_Λ_z; rtol=T(1e-4), atol=T(1e-6) * expected_drag_x)
    @test Q[4] == zero(T)
    @test Q[5] == zero(T)
    @test Q[6] == zero(T)
end
