using Test
using Multiblob
using Multiblob: restore_history!
using StaticArrays

# Tests for AdamsBashforth2Integrator — specs/time/adams_bashforth_2.md.
#
# Strategy: drive `step!` directly on a `RigidBody` (no solver). This isolates
# integrator correctness from the saddle-point system. Convergence against
# analytic Stokes drag follows in the integration test below.

function _make_rigid_body(::Type{T}) where {T<:AbstractFloat}
    # A trivial single-blob body: geometry is irrelevant for `update_state!`.
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = ntuple(
        _ -> PrescribedGeneralisedForce(zero_source), Val(6)
    )
    return RigidBody(
        SVector{3,T}(0, 0, 0),
        Orientation{T}(),
        [SVector{3,T}(1, 0, 0)],
        prescriptions_tuple
    )
end

@testset "AdamsBashforth2Integrator" begin
    T = Float64

    @testset "Bootstrap step matches explicit Euler" begin
        body_euler = _make_rigid_body(T)
        body_ab2 = _make_rigid_body(T)

        integrator_euler = ExplicitEulerIntegrator()
        integrator_ab2 = AdamsBashforth2Integrator((body_ab2,), T)

        phase_velocity = T[0.5, 0.2, -0.1, 0.0, 0.0, 0.3]
        dt = T(0.1)

        step!(integrator_euler, body_euler, 1, phase_velocity, dt)
        step!(integrator_ab2, body_ab2, 1, phase_velocity, dt)

        @test body_euler.centre_position ≈ body_ab2.centre_position
        @test body_euler.orientation.q0 ≈ body_ab2.orientation.q0
        @test body_euler.orientation.qv ≈ body_ab2.orientation.qv
    end

    @testset "Second step uses (3/2, -1/2) blending of phase velocity" begin
        body_ab2 = _make_rigid_body(T)
        body_reference = _make_rigid_body(T)

        integrator_ab2 = AdamsBashforth2Integrator((body_ab2,), T)
        dt = T(0.1)

        phase_velocity_step_0 = T[0.5, 0.0, 0.0, 0.0, 0.0, 0.3]
        phase_velocity_step_1 = T[1.2, -0.4, 0.1, 0.2, 0.0, 0.5]

        # Drive AB2: first call bootstraps as Euler, second call should apply
        # the (3/2, -1/2) blend.
        step!(integrator_ab2, body_ab2, 1, phase_velocity_step_0, dt)
        step!(integrator_ab2, body_ab2, 1, phase_velocity_step_1, dt)

        # Reference path: explicit Euler with the manually-blended velocity on
        # step 2. Bit-identical to AB2's expected behaviour per the
        # Re-centring Derivation in specs/time/adams_bashforth_2.md.
        update_state!(body_reference, phase_velocity_step_0, dt)
        blended = T(3//2) .* phase_velocity_step_1 .- T(1//2) .* phase_velocity_step_0
        update_state!(body_reference, blended, dt)

        @test body_ab2.centre_position ≈ body_reference.centre_position
        @test body_ab2.orientation.q0 ≈ body_reference.orientation.q0
        @test body_ab2.orientation.qv ≈ body_reference.orientation.qv
    end

    @testset "Every body bootstraps as Euler, also after restart_history!" begin
        # One integrator advances all bodies, one `step!` call per body per
        # timestep, so each body's first step (and its first step after a
        # restart) must be the Euler step — specs/time/adams_bashforth_2.md
        # §Startup.
        bodies = (_make_rigid_body(T), _make_rigid_body(T))
        references = (_make_rigid_body(T), _make_rigid_body(T))
        integrator = AdamsBashforth2Integrator(bodies, T)
        dt = T(0.1)

        function euler_step_everywhere!(velocities)
            for index in 1:2
                step!(integrator, bodies[index], index, velocities[index], dt)
                update_state!(references[index], velocities[index], dt)
            end
        end
        function matches_reference(index)
            body, reference = bodies[index], references[index]
            return body.centre_position == reference.centre_position &&
                body.orientation.q0 == reference.orientation.q0 &&
                body.orientation.qv == reference.orientation.qv
        end

        euler_step_everywhere!((
            T[0.5, 0.2, -0.1, 0.0, 0.0, 0.3], T[-0.3, 0.4, 0.2, 0.1, 0.0, -0.2],
        ))
        @test matches_reference(1)
        @test matches_reference(2)

        restart_history!(integrator)
        euler_step_everywhere!((
            T[0.1, -0.6, 0.3, 0.2, 0.1, 0.0], T[0.7, 0.0, -0.5, 0.0, 0.3, 0.1],
        ))
        @test matches_reference(1)
        @test matches_reference(2)
    end

    # specs/time/adams_bashforth_2.md §History at Resume
    @testset "A resumed body steps bitwise as in an uninterrupted run" begin
        dt = T(0.1)
        velocity_1 = T[0.5, 0.2, -0.1, 0.0, 0.0, 0.3]
        velocity_2 = T[1.2, -0.4, 0.1, 0.2, 0.0, 0.5]

        uninterrupted_body = _make_rigid_body(T)
        uninterrupted = AdamsBashforth2Integrator((uninterrupted_body,), T)
        step!(uninterrupted, uninterrupted_body, 1, velocity_1, dt)

        # A resumed run: the body at the state after the first step (the AB2
        # bootstrap is exactly this Euler update) and a fresh integrator.
        resumed_body = _make_rigid_body(T)
        update_state!(resumed_body, velocity_1, dt)
        resumed = AdamsBashforth2Integrator((resumed_body,), T)
        history = copy(velocity_1)
        restore_history!(resumed, 1, history)
        fill!(history, NaN)  # the integrator must keep its own copy

        step!(uninterrupted, uninterrupted_body, 1, velocity_2, dt)
        step!(resumed, resumed_body, 1, velocity_2, dt)
        @test resumed_body.centre_position == uninterrupted_body.centre_position
        @test resumed_body.orientation.q0 == uninterrupted_body.orientation.q0
        @test resumed_body.orientation.qv == uninterrupted_body.orientation.qv
    end

    @testset "restore_history! gives history to its body only" begin
        bodies = (_make_rigid_body(T), _make_rigid_body(T))
        euler_reference = _make_rigid_body(T)
        blended_reference = _make_rigid_body(T)
        integrator = AdamsBashforth2Integrator(bodies, T)
        dt = T(0.1)
        previous = T[0.3, 0.0, 0.1, -0.2, 0.0, 0.4]
        velocity = T[0.5, 0.2, -0.1, 0.0, 0.0, 0.3]

        restore_history!(integrator, 2, previous)
        step!(integrator, bodies[1], 1, velocity, dt)
        step!(integrator, bodies[2], 2, velocity, dt)

        update_state!(euler_reference, velocity, dt)
        update_state!(
            blended_reference, T(3//2) .* velocity .- T(1//2) .* previous, dt,
        )
        @test bodies[1].centre_position == euler_reference.centre_position
        @test bodies[1].orientation.qv == euler_reference.orientation.qv
        @test bodies[2].centre_position == blended_reference.centre_position
        @test bodies[2].orientation.qv == blended_reference.orientation.qv
    end

    @testset "restore_history! wants one value per phase DOF" begin
        integrator = AdamsBashforth2Integrator((_make_rigid_body(T),), T)
        # One value would otherwise broadcast silently over all six slots.
        @test_throws DimensionMismatch restore_history!(integrator, 1, T[0.5])
        @test_throws DimensionMismatch restore_history!(integrator, 1, zeros(T, 7))
    end

    @testset "restore_history! and restart_history! are no-ops without history" begin
        @test restore_history!(ExplicitEulerIntegrator(), 1, zeros(T, 6)) === nothing
        @test restart_history!(ExplicitEulerIntegrator()) === nothing
    end

    @testset "O(dt^2) convergence on time-varying Stokes drag" begin
        # Linearly time-varying force F_x(t) = t produces v(t) = M_blob * t and
        # x(t) = M_blob * t^2 / 2 (translational mobility of an isotropic sphere
        # is direction-invariant and decoupled from rotation, so the trajectory
        # is pure x-translation). AB2 is exact for quadratic trajectories
        # except on the bootstrap step, so the global error is O(dt^2) coming
        # entirely from the first Euler step. Halving dt should quarter the
        # error.
        T_long = Float64
        num_blobs = 162
        sphere_radius = T_long(0.6) * sqrt(T_long(num_blobs))

        zero_source = ConstantSource(zero(T_long))
        force_x_source = AnalyticSource((axes, time) -> time)
        prescriptions_tuple_x = (
            PrescribedGeneralisedForce(force_x_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )

        function build_body()
            return RigidBody(
                SVector{3,T_long}(0, 0, 0),
                Orientation{T_long}(),
                Multiblob._fibonacci_sphere(num_blobs, sphere_radius),
                prescriptions_tuple_x
            )
        end

        # Calibrate the multiblob mobility M_blob from a steady solve at t = 1
        # (dt = 0 holds state fixed; recovered phase velocity is M_blob * F).
        body_calibration = build_body()
        workspace_calibration = SystemWorkspace((body_calibration,), T_long)
        sim_calibration = Simulation(
            workspace_calibration,
            RPYMobility{T_long}(),
            ExplicitEulerIntegrator();
            initial_time = T_long(1),
            solver_config = SolverConfig{T_long}(relative_tolerance = 1e-10),
        )
        advance_timestep!(sim_calibration, zero(T_long))
        mobility_translational = workspace_calibration.phase_velocity_u[1]

        function final_x_under_ab2(dt::T_long, n_steps::Int)
            body = build_body()
            workspace = SystemWorkspace((body,), T_long)
            sim = Simulation(
                workspace,
                RPYMobility{T_long}(),
                AdamsBashforth2Integrator((body,), T_long);
                solver_config = SolverConfig{T_long}(relative_tolerance = 1e-10),
            )
            for _ in 1:n_steps
                advance_timestep!(sim, dt)
            end
            return body.centre_position[1]
        end

        T_end = T_long(0.1)
        dt_coarse = T_long(0.01)
        n_steps_coarse = round(Int, T_end / dt_coarse)

        x_coarse = final_x_under_ab2(dt_coarse, n_steps_coarse)
        x_fine   = final_x_under_ab2(dt_coarse / 2, 2 * n_steps_coarse)

        x_exact = mobility_translational * T_end^2 / 2
        error_coarse = abs(x_coarse - x_exact)
        error_fine   = abs(x_fine - x_exact)

        # AB2 is second-order: halving dt should reduce the error by ~4. Allow
        # 30% slack on either side to absorb solver tolerance noise.
        ratio = error_coarse / error_fine
        @test 4 / 1.3 < ratio < 4 * 1.3
    end

    @testset "O(dt^2) convergence on time-varying rotational drag" begin
        # Linearly time-varying torque τ_z(t) = t produces ω_z(t) = M_rot * t.
        # For an isotropic sphere, rotational mobility decouples z-axis torque
        # from translational and from x/y rotational DOF, so the trajectory is
        # pure rotation about z by angle θ(T) = M_rot * T^2 / 2. AB2 is exact
        # for quadratic trajectories except on bootstrap; halving dt quarters
        # the error.
        T_long = Float64
        num_blobs = 162
        sphere_radius = T_long(0.6) * sqrt(T_long(num_blobs))

        zero_source = ConstantSource(zero(T_long))
        torque_z_source = AnalyticSource((axes, time) -> time)
        prescriptions_tuple_z = (
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(torque_z_source),
        )

        function build_body()
            return RigidBody(
                SVector{3,T_long}(0, 0, 0),
                Orientation{T_long}(),
                Multiblob._fibonacci_sphere(num_blobs, sphere_radius),
                prescriptions_tuple_z
            )
        end

        # Calibrate rotational mobility from a steady solve at τ = (0,0,0,0,0,1).
        body_calibration = build_body()
        workspace_calibration = SystemWorkspace((body_calibration,), T_long)
        sim_calibration = Simulation(
            workspace_calibration,
            RPYMobility{T_long}(),
            ExplicitEulerIntegrator();
            initial_time = T_long(1),
            solver_config = SolverConfig{T_long}(relative_tolerance = 1e-10),
        )
        advance_timestep!(sim_calibration, zero(T_long))
        mobility_rotational = workspace_calibration.phase_velocity_u[6]

        function final_orientation_under_ab2(dt::T_long, n_steps::Int)
            body = build_body()
            workspace = SystemWorkspace((body,), T_long)
            sim = Simulation(
                workspace,
                RPYMobility{T_long}(),
                AdamsBashforth2Integrator((body,), T_long);
                solver_config = SolverConfig{T_long}(relative_tolerance = 1e-10),
            )
            for _ in 1:n_steps
                advance_timestep!(sim, dt)
            end
            return body.orientation
        end

        function angle_about_z(orientation)
            return T_long(2) * atan(orientation.qv[3], orientation.q0)
        end

        T_end = T_long(0.1)
        dt_coarse = T_long(0.01)
        n_steps_coarse = round(Int, T_end / dt_coarse)

        orientation_coarse = final_orientation_under_ab2(dt_coarse, n_steps_coarse)
        orientation_fine   = final_orientation_under_ab2(
            dt_coarse / 2, 2 * n_steps_coarse
        )
        theta_coarse = angle_about_z(orientation_coarse)
        theta_fine   = angle_about_z(orientation_fine)

        theta_exact = mobility_rotational * T_end^2 / 2
        error_coarse = abs(theta_coarse - theta_exact)
        error_fine   = abs(theta_fine - theta_exact)

        ratio = error_coarse / error_fine
        @test 4 / 1.3 < ratio < 4 * 1.3
    end
end
