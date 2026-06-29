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
        solver = SolverConfig{T}(gmres_reltol = T(1e-10), gmres_maxiter = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
        physics_cal = PhysicsConfig(
            bodies = (body_cal,), mobility = RPYMobility{T}(),
        )
        io_cal = IOConfig(
            "calibration";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :generalised_forces),
        )
        sim_cal = Simulation(physics_cal, solver, time_config, io_cal)
        run!(sim_cal, t_end; show_progress = false)
        sim_h5_cal = joinpath(base_directory, "calibration", "simulation.h5")

        params = body_parameters(body_cal)
        extract_prescriptions(sim_h5_cal, 1, params)
        measured_path = joinpath(
            base_directory, "calibration",
            "prescriptions_measured", "body_1.h5",
        )
        loaded = load_prescriptions(measured_path, params)

        @test loaded isa NTuple{6, PrescribedGeneralisedForce}
        @test all(p -> p.source isa TabulatedSource{1, Tuple{TimeAxis}}, loaded)

        body_emg = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            loaded,
        )
        physics_emg = PhysicsConfig(
            bodies = (body_emg,), mobility = RPYMobility{T}(),
        )
        io_emg = IOConfig(
            "emergent";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :generalised_forces),
        )
        sim_emg = Simulation(physics_emg, solver, time_config, io_emg)
        run!(sim_emg, t_end; show_progress = false)
        sim_h5_emg = joinpath(base_directory, "emergent", "simulation.h5")

        # `blob_positions` is a group of per-frame `(3, n_blobs)` datasets;
        # stack them into `(3, n_blobs, n_frames)` for comparison.
        function read_blob_positions(f)
            group = f["blob_positions"]
            frames = sort(keys(group))
            first_frame = read(group[frames[1]])
            stacked = Array{T,3}(undef, size(first_frame)..., length(frames))
            for (k, name) in enumerate(frames)
                stacked[:, :, k] = read(group[name])
            end
            stacked
        end
        blob_cal, q_cal = HDF5.h5open(sim_h5_cal, "r") do f
            (read_blob_positions(f), read(f["generalised_forces"]))
        end
        blob_emg, q_emg = HDF5.h5open(sim_h5_emg, "r") do f
            (read_blob_positions(f), read(f["generalised_forces"]))
        end

        @test size(blob_cal) == size(blob_emg)
        @test size(q_cal) == size(q_emg)

        # Trajectory match is bounded by accumulated GMRES residual
        # over N steps, not the Float64 floating-point noise floor:
        # per-step velocity error ~ gmres_reltol = 1e-10, position
        # error ~ N*dt*v_err ≈ 5e-12. The 1e-10 atol and 1e-7 rtol
        # scale to the GMRES per-step floor (matches the precedent at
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
