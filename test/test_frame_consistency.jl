using Test
using HDF5
using StaticArrays
using Multiblob

# Every recorded frame at time t holds a consistent (state,
# generalised_forces) snapshot at simulation_time = t —
# specs/solver/simulation_loop.md.

@testset "Frame consistency" begin
    T = Float64
    num_blobs = 12
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    # All six DOFs prescribed phase velocity: v_x = 1 (uniform
    # translation along x), other DOFs zero. In Stokes flow on an
    # unbounded domain the reaction force on a rigid sphere
    # translating uniformly is state-independent (Stokes drag depends
    # only on velocity, not position/orientation), and the inter-blob
    # geometry is invariant under rigid translation — so the recorded
    # Q vector is identically the same constant across every frame.
    prescriptions_tuple = (
        PrescribedPhaseVelocity(ConstantSource(one(T))),
        PrescribedPhaseVelocity(ConstantSource(zero(T))),
        PrescribedPhaseVelocity(ConstantSource(zero(T))),
        PrescribedPhaseVelocity(ConstantSource(zero(T))),
        PrescribedPhaseVelocity(ConstantSource(zero(T))),
        PrescribedPhaseVelocity(ConstantSource(zero(T))),
    )
    body = RigidSphere(
        num_blobs, sphere_radius,
        SVector{3,T}(0, 0, 0), Orientation{T}(),
        prescriptions_tuple,
    )
    base_directory = mktempdir()
    physics = PhysicsConfig(bodies = (body,), domain = FreeSpace())
    solver = SolverConfig{T}(relative_tolerance = T(1e-10), max_iterations = 200)
    time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
    io_config = IOConfig("frame_consistency"; output_directory = base_directory)
    sim = Simulation(physics, solver, time_config, io_config)
    run!(sim, T(0.005); show_progress = false)

    run_file = joinpath(base_directory, "frame_consistency", "simulation.vtkhdf")
    times, q_all = h5open(run_file) do file
        read(file["time"]), read(file["bodies/body_1/generalised_forces"])[:, 1, :]
    end

    # 5 steps with t_end = 5·dt → initial frame + 5 in-loop frames = 6.
    @test length(times) == 6
    @test size(q_all) == (6, 6)

    # Frame 1 (recorded time = 0) holds Q evaluated at t = 0 — the
    # pre-loop priming solve fills the workspace before the initial
    # write. Under the broken pre-fix behaviour this value was zero
    # because the workspace's assembled_generalised_forces had never
    # been written; the regression guard is precisely that it is
    # non-zero now.
    @test q_all[1, 1] != zero(T)

    # Q is approximately constant across every frame: uniform Stokes
    # translation has state-independent drag, so frame-to-frame
    # variation is bounded only by the residual of each independent
    # solve. Tolerance comment: the floating-point noise floor 1e-14
    # is unreachable because each frame's Q comes from its own
    # solve converged to relative_tolerance; their per-frame
    # disagreement is bounded by ~relative_tolerance times the Q magnitude.
    for k in 2:size(q_all, 2)
        @test isapprox(q_all[1, k], q_all[1, 1]; rtol = T(1e-7))
    end
end
