using Test
using HDF5
using StaticArrays
using Multiblob

# End-to-end regression: a calibration run with prescribed phase
# velocity → extract_prescriptions → load_prescriptions → emergent run
# whose prescription tuple is the loaded forces. Asserts blob
# trajectories and recorded generalised forces both match within the
# regime-appropriate tolerance.

@testset "Calibration → emergent round-trip" begin
    T = Float64
    num_blobs = 12
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    dt = T(0.001)
    t_end = T(0.005)
    T_period = t_end

    # Sinusoid on DOF 1, zero on the other five. Constant Q would not
    # discriminate a one-dt frame skew between calibration and
    # emergent — sin(t) does, since Q(t) ≠ Q(t - dt).
    analytic = AnalyticSource((_, t) -> sin(T(2π) * t / T_period))
    zero_src = ConstantSource(zero(T))
    prescriptions_calibration = (
        PrescribedPhaseVelocity(analytic),
        PrescribedPhaseVelocity(zero_src),
        PrescribedPhaseVelocity(zero_src),
        PrescribedPhaseVelocity(zero_src),
        PrescribedPhaseVelocity(zero_src),
        PrescribedPhaseVelocity(zero_src),
    )

    mktempdir() do base_directory
        body_cal = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_calibration,
        )
        solver = SolverConfig{T}(relative_tolerance = T(1e-10), max_iterations = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
        physics_cal = PhysicsConfig(
            bodies = (body_cal,), domain = FreeSpace(),
        )
        io_cal = IOConfig("calibration"; output_directory = base_directory)
        sim_cal = Simulation(physics_cal, solver, time_config, io_cal)
        run!(sim_cal, t_end; show_progress = false)
        run_dir_cal = joinpath(base_directory, "calibration")

        params = body_parameters(body_cal)
        measured_path = extract_prescriptions(run_dir_cal, 1, params)
        @test measured_path ==
            joinpath(base_directory, "calibration", "prescriptions_measured", "body_1.h5")
        loaded = load_prescriptions(measured_path, params)

        @test loaded isa NTuple{6, PrescribedGeneralisedForce}
        @test all(p -> p.source isa TabulatedSource{1, Tuple{TimeAxis}}, loaded)

        body_emg = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            loaded,
        )
        physics_emg = PhysicsConfig(
            bodies = (body_emg,), domain = FreeSpace(),
        )
        io_emg = IOConfig("emergent"; output_directory = base_directory)
        sim_emg = Simulation(physics_emg, solver, time_config, io_emg)
        run!(sim_emg, t_end; show_progress = false)
        run_dir_emg = joinpath(base_directory, "emergent")

        recorded(run_dir) = h5open(joinpath(run_dir, "simulation.vtkhdf")) do file
            (
                reshape(read(file["blobs/positions"]), 3, num_blobs, :),
                read(file["bodies/body_1/generalised_forces"])[:, 1, :],
            )
        end
        blob_cal, q_cal = recorded(run_dir_cal)
        blob_emg, q_emg = recorded(run_dir_emg)

        @test size(blob_cal) == size(blob_emg)
        @test size(q_cal) == size(q_emg)

        # Trajectory match is bounded by accumulated solver residual
        # over N steps, not the Float64 floating-point noise floor:
        # per-step velocity error ~ relative_tolerance = 1e-10, position
        # error ~ N*dt*v_err ≈ 5e-12. The 1e-10 atol and 1e-7 rtol
        # scale to the solver's per-step floor (matches the precedent at
        # test_frame_consistency.jl:72 for the same Q-residual regime).
        @test isapprox(blob_emg, blob_cal; atol = T(1e-10), rtol = T(1e-7))

        # Emergent's recorded Q at frame k = TabulatedSource of the
        # calibration's Q evaluated at the same knot times. At-knot
        # cubic-spline reconstruction accumulates a few ULP from the
        # tridiagonal coefficient solve; the 1e-12 atol leaves margin
        # over the strict Float64 1e-14 noise floor. rtol stays at the
        # policy baseline.
        @test isapprox(q_emg, q_cal; atol = T(1e-12), rtol = sqrt(eps(T)))
    end
end
