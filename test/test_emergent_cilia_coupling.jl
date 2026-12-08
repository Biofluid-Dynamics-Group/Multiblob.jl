using Test
using StaticArrays
using Multiblob

# Regression for the emergent multi-cilium mechanism: three cilia driven by one
# measured Q(ψ) coordinate through the shared mobility, rather than holding the
# phase offsets they started with — theory/cilia/fourier_beat_cilium.md §6,
# specs/examples/emergent_cilia.md §Why coordination is emergent.
#
# Under u-type driving the coupled system is A(ψ) ψ̇ = Q(ψ) with
# A_mn = Kₘᵀ M⁻¹ Kₙ. The off-diagonal blocks are the hydrodynamic coupling, so
# ψ̇ₘ ≠ ω and the phase differences acquire their own dynamics. The control run
# below is the same row under k-type ψ̇ = ω, where those differences are
# constant by construction — it is what makes the emergent result a measurement
# of coupling rather than of integration drift.
#
# This test pins the mechanism, not the attractor: the coordinated state takes
# tens of periods to settle and the evidence for it lives in the tutorial
# figures (specs/examples/emergent_cilia.md §Acceptance Criteria).

@testset "Emergent coordination of three cilia on a plane" begin
    T = Float64
    beat = fulford_blake_beat(T)
    filament_length = T(20)         # with num_blobs = 8, every node clears z ≥ a
    num_blobs = 8
    n_cilia = 3
    spacing = filament_length / 2   # blob separation is a constant 10 ≫ 2a
    ω = T(1)
    num_steps = 60
    dt = T(2π) / num_steps
    # Three periods: long enough for the coupling to move the phase differences
    # by a large fraction of a cycle, short enough to stay off the suite's
    # critical path.
    n_periods = 3

    make_cilium(index, initial_phase, prescriptions) = Cilium(
        beat, filament_length,
        SVector{3,T}(0, spacing * (index - 1), 0),  # bases along ŷ, on the wall
        SVector{3,T}(0, 0, 1),                      # surface normal ẑ
        SVector{3,T}(1, 0, 0),                      # stroke x̂ ⊥ placement axis
        num_blobs;
        reference_phase = zero(T), initial_phase = initial_phase,
        prescriptions = prescriptions,
    )

    solver = SolverConfig{T}(gmres_reltol = T(1e-10), gmres_maxiter = 400)
    time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
    # Not the mirror-symmetric ψ₁ = ψ₃ subspace, which is invariant under the
    # dynamics and would understate the coupling.
    initial_phases = (zero(T), T(2π / 3), T(4π / 3))

    function run_row(directory, name, bodies, t_end)
        simulation = Simulation(
            PhysicsConfig(bodies = bodies, domain = HalfSpace()),
            solver, time_config,
            IOConfig(
                name;
                output_directory = directory, stride = 1,
                fields = (:phase_state,), overwrite = true,
            ),
        )
        run!(simulation, t_end; show_progress = false)
        return SimulationRun(joinpath(directory, name)) do run
            [read_phase_state(run; body = i)[1, :] for i in 1:length(bodies)]
        end
    end

    mktempdir() do base_directory
        # Calibration: one isolated cilium, k-type ψ̇ = ω over one period.
        calibration_body = make_cilium(
            1, zero(T), (PrescribedPhaseVelocity(ConstantSource(ω)),),
        )
        calibration = Simulation(
            PhysicsConfig(bodies = (calibration_body,), domain = HalfSpace()),
            solver, time_config,
            IOConfig(
                "calibration";
                output_directory = base_directory, stride = 1,
                fields = (:phase_state, :generalised_forces), overwrite = true,
            ),
        )
        run!(calibration, T(2π) / ω; show_progress = false)

        calibration_directory = joinpath(base_directory, "calibration")
        parameters = body_parameters(calibration_body)
        extract_prescriptions(
            calibration_directory, 1, parameters; axes = (PhaseStateAxis{1}(),),
        )
        measured = load_prescriptions(
            joinpath(calibration_directory, "prescriptions_measured", "body_1.h5"),
            parameters,
        )
        @test measured isa NTuple{1, PrescribedGeneralisedForce}
        @test measured[1].source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}

        t_end = T(2π) * n_periods / ω

        # Control: the same row, but every phase rate prescribed at ω. The
        # phases are then independent accumulations of the same dt·ω, so their
        # differences are constant to rounding — this is multi_cilium_io's
        # kinematic travelling wave, and the baseline the emergent run breaks.
        control_bodies = ntuple(n_cilia) do index
            make_cilium(
                index, initial_phases[index],
                (PrescribedPhaseVelocity(ConstantSource(ω)),),
            )
        end
        control = run_row(base_directory, "control", control_bodies, t_end)
        control_drift = maximum(
            maximum(abs.((control[i] .- control[1]) .- (initial_phases[i])))
            for i in 2:n_cilia
        )
        # ~180 steps of repeated addition on phases of order 2π: the accumulated
        # rounding is O(n · eps · ψ) ≈ 1e-13.
        @test control_drift < T(1e-10)

        # Emergent: identical row, identical initial phases, one shared measured
        # Q(ψ) on every cilium. Only the prescription kind differs.
        emergent_bodies = ntuple(n_cilia) do index
            make_cilium(index, initial_phases[index], measured)
        end
        emergent = run_row(base_directory, "emergent", emergent_bodies, t_end)
        emergent_shift = maximum(
            abs((emergent[i][end] - emergent[1][end]) - initial_phases[i])
            for i in 2:n_cilia
        )
        # Measured: over three periods the neighbour lag moves by ≈ 0.98 rad and
        # the end-to-end lag by ≈ 0.78 rad. Assert half of the smaller — still
        # nine orders of magnitude above the control's noise floor, so this
        # cannot pass on drift.
        @test emergent_shift > T(0.5)

        # The differences must move by the cilia re-timing each other, not by
        # one of them stalling or reversing. Bound the three-period mean rate
        # rather than pin it: this window is the violent part of the transient,
        # where the measured means are 0.988, 0.936, 0.946 and the per-period
        # rates span 0.922–1.004. (The ≈ 0.996 settled rate quoted in
        # specs/examples/emergent_cilia.md is a 60-period average, reached only
        # after the row coordinates — it is not the right scale here.)
        for i in 1:n_cilia
            mean_rate = (emergent[i][end] - emergent[i][1]) / (ω * t_end)
            @test T(0.90) < mean_rate < T(1.05)
        end

        # Tuning check: the same measured Q(ψ) on a *single* cilium reproduces
        # ψ(t) = ω t, so a failure above is coupling and not a mis-tuned law.
        # Tolerance follows test_cilium_calibration_emergent.jl, scaled by the
        # three-period horizon.
        solo = run_row(
            base_directory, "solo",
            (make_cilium(1, zero(T), measured),), t_end,
        )
        @test isapprox(solo[1][end], ω * t_end; atol = T(1e-5))
    end
end
