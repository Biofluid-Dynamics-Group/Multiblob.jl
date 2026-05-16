using Test
using LinearAlgebra
using StaticArrays
using ConstrainedMultiblob

# Multi-body regression tests — closes the test gap noted in PLAN.md Step 5.
#
# The per-body zero-fill at src/solver/advance_timestep.jl prevents stale tail
# entries from leaking between bodies; the indexing partition built by
# `SystemWorkspace` keeps each body's blobs and DOFs in disjoint contiguous
# ranges. These tests exercise both invariants end-to-end.

const _MULTI_BODY_R_FACTOR = 0.6

function _make_sphere(
    ::Type{T}, num_blobs::Integer, sphere_radius::T,
    centre::SVector{3,T},
    prescribed_force_values::SVector{6,T}
) where {T<:AbstractFloat}
    prescriptions_tuple = ntuple(
        j -> PrescribedGeneralisedForce(ConstantSource(prescribed_force_values[j])),
        Val(6)
    )
    return RigidSphere(
        num_blobs, sphere_radius,
        centre, Orientation{T}(),
        prescriptions_tuple
    )
end

@testset "Multi-body" begin
    T = Float32
    num_blobs = 42
    sphere_radius = T(_MULTI_BODY_R_FACTOR) * sqrt(T(num_blobs))

    @testset "Far-apart spheres reproduce single-body Stokes drag" begin
        # RPY cross-mobility decays as a/r at large separation. Push the
        # spheres to 10⁴ radii apart so the coupling is well below the test
        # tolerance: each body's solved velocity should then match the
        # single-body multiblob Stokes drag to <0.1%.
        far_separation = T(10_000) * sphere_radius
        prescribed_force_values = SVector{6,T}(1, 0, 0, 0, 0, 0)
        sphere_a = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), prescribed_force_values
        )
        sphere_b = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(far_separation, 0, 0), prescribed_force_values
        )
        workspace_pair = SystemWorkspace((sphere_a, sphere_b), T)
        sim_pair = Simulation(
            workspace_pair, RPYMobility{T}(), ExplicitEulerIntegrator()
        )
        advance_timestep!(sim_pair, zero(T); reltol=T(1e-6), maxiter=500)
        velocity_a_x = workspace_pair.phase_velocity_u[1]   # body a, v_x
        # Body b's u-DOF block starts after body a's 6 DOFs.
        velocity_b_x = workspace_pair.phase_velocity_u[7]

        # Single-body reference under identical conditions.
        sphere_solo = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), prescribed_force_values
        )
        workspace_solo = SystemWorkspace((sphere_solo,), T)
        sim_solo = Simulation(
            workspace_solo, RPYMobility{T}(), ExplicitEulerIntegrator()
        )
        advance_timestep!(sim_solo, zero(T); reltol=T(1e-6), maxiter=500)
        velocity_solo_x = workspace_solo.phase_velocity_u[1]

        # 0.5% tolerance: cross-mobility at 10⁴ radii is far below this.
        @test isapprox(velocity_a_x, velocity_solo_x; rtol=T(5e-3))
        @test isapprox(velocity_b_x, velocity_solo_x; rtol=T(5e-3))
    end

    @testset "Near-pair mirror symmetry under particle swap" begin
        # Two spheres at ±d separated along x, prescribed force +F on the left
        # body and -F on the right body. By the (x → -x) reflection symmetry,
        # the solved velocities must satisfy v_a = -v_b for x-direction (and
        # equal for y/z components, which are zero here).
        separation = T(3) * sphere_radius
        prescribed_force_left  = SVector{6,T}(1, 0, 0, 0, 0, 0)
        prescribed_force_right = SVector{6,T}(-1, 0, 0, 0, 0, 0)

        sphere_left = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(-separation, 0, 0), prescribed_force_left
        )
        sphere_right = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(separation, 0, 0), prescribed_force_right
        )
        workspace = SystemWorkspace((sphere_left, sphere_right), T)
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())
        advance_timestep!(sim, zero(T); reltol=T(1e-6), maxiter=500)

        velocity_left_x  = workspace.phase_velocity_u[1]
        velocity_right_x = workspace.phase_velocity_u[7]
        @test isapprox(velocity_left_x, -velocity_right_x; rtol=T(1e-3))
    end

    @testset "Per-body partition: solved forces obey per-body force balance" begin
        # Body 1 carries a prescribed unit force; body 2 has zero prescribed
        # force. Force balance fixes the *sum* of each body's solved blob
        # forces independently of any inter-body coupling: body 1's blob
        # forces in x must sum to +1, body 2's must sum to 0. Anything else
        # would indicate leakage between the per-body blob ranges.
        prescribed_force_active = SVector{6,T}(1, 0, 0, 0, 0, 0)
        prescribed_force_quiet  = SVector{6,T}(0, 0, 0, 0, 0, 0)
        active = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), prescribed_force_active
        )
        quiet = _make_sphere(
            T, num_blobs, sphere_radius,
            SVector{3,T}(5 * sphere_radius, 0, 0), prescribed_force_quiet
        )
        workspace = SystemWorkspace((active, quiet), T)
        sim = Simulation(workspace, RPYMobility{T}(), ExplicitEulerIntegrator())
        advance_timestep!(sim, zero(T); reltol=T(1e-6), maxiter=500)

        # Disjoint contiguous blob ranges (a partition).
        @test workspace.body_blob_ranges[1] == 1:num_blobs
        @test workspace.body_blob_ranges[2] == (num_blobs + 1):(2 * num_blobs)

        function blob_force_x_sum(workspace, blob_range)
            return sum(
                workspace.blob_forces[3 * (k - 1) + 1] for k in blob_range
            )
        end
        sum_active = blob_force_x_sum(workspace, workspace.body_blob_ranges[1])
        sum_quiet  = blob_force_x_sum(workspace, workspace.body_blob_ranges[2])

        @test isapprox(sum_active, T(1); atol=T(1e-3))
        @test isapprox(sum_quiet, T(0); atol=T(1e-3))
    end
end
