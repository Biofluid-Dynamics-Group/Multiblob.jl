using Test
using HDF5
using StaticArrays
using Multiblob

# End-to-end regression for a single Fulford & Blake cilium on a plane: a
# calibration run prescribes the phase velocity ψ̇ = ω over one period and
# records the driving force; extract_prescriptions recovers it as a periodic
# Q(ψ) over the phase axis; the emergent run prescribes Q(ψ) and recovers the
# same beat — theory/cilia/fourier_beat_cilium.md §6,
# specs/bodies/fourier_cilium.md §Phase-Axis Calibration Support.
#
# This is the first exerciser of the PhaseStateAxis calibration path and of the
# cilium against the half-space RPB kernel (the z ≥ a wall guard).

@testset "Cilium calibration → emergent on a plane" begin
    T = Float64
    beat = fulford_blake_beat(T)
    filament_length = T(20)         # with num_blobs = 8, every node clears z ≥ a
    num_blobs = 8
    ω = T(1)
    num_steps = 40
    dt = T(2π) / num_steps
    t_end = T(2π)                   # exactly one beat period

    make_cilium(prescriptions) = Cilium(
        beat, filament_length,
        SVector{3,T}(0, 0, 0),      # base on the wall (z = 0)
        SVector{3,T}(0, 0, 1),      # surface normal ẑ
        SVector{3,T}(1, 0, 0),      # stroke direction x̂
        num_blobs;
        reference_phase = zero(T), initial_phase = zero(T),
        prescriptions = prescriptions,
    )

    solver = SolverConfig{T}(gmres_reltol = T(1e-10), gmres_maxiter = 400)
    time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
    fields = (:blob_positions, :phase_state, :generalised_forces)

    mktempdir() do base_directory
        # Calibration: k-type ψ̇ = ω, on the half-space wall.
        body_cal = make_cilium((PrescribedPhaseVelocity(ConstantSource(ω)),))
        sim_cal = Simulation(
            PhysicsConfig(bodies = (body_cal,), domain = HalfSpace()),
            solver, time_config,
            IOConfig(
                "calibration"; output_directory = base_directory,
                stride = 1, fields = fields,
            ),
        )
        run!(sim_cal, t_end; show_progress = false)
        sim_h5_cal = joinpath(base_directory, "calibration", "simulation.h5")

        params = body_parameters(body_cal)
        extract_prescriptions(sim_h5_cal, 1, params; axes = (PhaseStateAxis{1}(),))
        measured_path = joinpath(
            base_directory, "calibration",
            "prescriptions_measured", "body_1.h5",
        )
        loaded = load_prescriptions(measured_path, params)

        @test loaded isa NTuple{1, PrescribedGeneralisedForce}
        @test loaded[1].source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}

        # Emergent: u-type Q(ψ). The phase velocity is now solved from the
        # dynamics and should reproduce the calibrated beat.
        body_emg = make_cilium(loaded)
        sim_emg = Simulation(
            PhysicsConfig(bodies = (body_emg,), domain = HalfSpace()),
            solver, time_config,
            IOConfig(
                "emergent"; output_directory = base_directory,
                stride = 1, fields = fields,
            ),
        )
        run!(sim_emg, t_end; show_progress = false)
        sim_h5_emg = joinpath(base_directory, "emergent", "simulation.h5")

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
        pos_cal, phase_cal, q_cal = HDF5.h5open(sim_h5_cal, "r") do f
            (read_blob_positions(f), read(f["phase_state"]), read(f["generalised_forces"]))
        end
        pos_emg, phase_emg, q_emg = HDF5.h5open(sim_h5_emg, "r") do f
            (read_blob_positions(f), read(f["phase_state"]), read(f["generalised_forces"]))
        end

        @test size(pos_cal) == size(pos_emg)
        @test size(q_cal) == size(q_emg)

        # The emergent phase completes one full period, tracking ω t.
        @test phase_cal[1, end] ≈ T(2π) atol = 1e-10
        @test phase_emg[1, end] ≈ T(2π) atol = 1e-6

        # The beat is reproduced: emergent blob trajectories match the
        # calibration within the accumulated GMRES-residual + phase-tracking
        # floor (observed ~1e-9 on O(20) positions; atol leaves margin).
        @test isapprox(pos_emg, pos_cal; atol = T(1e-6))

        # The recovered driving force matches too. Q reaches O(10⁴), so the
        # ~1e-6 absolute residual is a ~1e-10 relative match; rtol carries the
        # assertion with a loose atol floor.
        @test isapprox(q_emg, q_cal; atol = T(1e-3), rtol = T(1e-6))
    end
end
