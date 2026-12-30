# I/O write benchmark — specs/data-handling/io.md §Batches, §Chunking.
#
# What writing costs: the writer's time per frame (the copies into memory and
# the batch writes they share), the file size against the data written, and the
# share of a real run spent writing.
#
# Run: julia --project=. benchmark/io_write.jl

using Multiblob
using StaticArrays
using Printf

const T = Float64

function spheres(n_bodies::Int, blobs_per_body::Int; force_z = zero(T))
    zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
    prescriptions_tuple = ntuple(
        j -> j == 3 ? PrescribedGeneralisedForce(ConstantSource(force_z)) : zero_force,
        Val(6),
    )
    return ntuple(n_bodies) do index
        RigidSphere(
            blobs_per_body, T(0.6) * sqrt(T(blobs_per_body)),
            SVector{3,T}(4 * (index - 1), 0, 0), Orientation{T}(), prescriptions_tuple,
        )
    end
end

simulation(bodies, directory, name) = Simulation(
    PhysicsConfig(bodies = bodies, domain = FreeSpace()),
    SolverConfig{T}(relative_tolerance = T(1e-8), max_iterations = 400),
    TimeConfig(ExplicitEulerIntegrator(), T(0.01)),
    IOConfig(name; output_directory = directory);
    log = false,
)

step_metrics(step) = (;
    step, time = T(0.01) * step, dt = T(0.01), solver_iterations = 10,
    solver_residual = T(1e-9), solver_converged = true,
    mobility_wall_clock_seconds = 0.0, total_wall_clock_seconds = 0.0,
)

"""
Mean writer seconds per frame over `n_frames` frames, every part written at
every step, and the run file's size in bytes. Frames come from `on_step!`
without solves, so the time is the writer's alone.
"""
function measure_write(bodies, n_frames::Int)
    directory = mktempdir()
    sim = simulation(bodies, directory, "bench")
    writer = sim.io
    for step in 1:5                                   # compile, warm the chunk cache
        on_step!(writer, sim, step_metrics(step))
    end
    flush(writer)
    started_ns = writer.write_wall_clock_ns
    for step in 6:(n_frames + 5)
        on_step!(writer, sim, step_metrics(step))
    end
    flush(writer)
    seconds = (writer.write_wall_clock_ns - started_ns) * 1e-9 / n_frames
    close(writer)
    return seconds, filesize(joinpath(directory, "bench", "simulation.vtkhdf"))
end

# Per frame: blob positions, velocities and forces; phase state, phase
# velocities and generalised forces; time, step and six diagnostics; blob time.
function payload_bytes(bodies, n_frames::Int)
    n_blobs = sum(blob_count, bodies)
    values = 9 * n_blobs + sum(phase_state_count, bodies) + 2 * sum(phase_dof_count, bodies)
    return n_frames * (values * sizeof(T) + 9 * 8)
end

println("Writer cost per frame and file overhead\n")
@printf(
    "%-24s %12s %12s %12s %10s\n",
    "configuration", "µs/frame", "file (KiB)", "data (KiB)", "overhead",
)
for (n_bodies, blobs_per_body, n_frames) in (
    (2, 12, 400),        # the dumbbell and sphere examples' scale
    (4, 50, 400),        # a small cilium array
    (16, 50, 400),       # a multi-cilium array
    (64, 50, 200),       # scale-out
)
    bodies = spheres(n_bodies, blobs_per_body)
    seconds, bytes = measure_write(bodies, n_frames)
    payload = payload_bytes(bodies, n_frames + 5)
    @printf(
        "%-24s %12.1f %12.1f %12.1f %9.2fx\n",
        "$(n_bodies) bodies × $(blobs_per_body) blobs",
        seconds * 1e6, bytes / 1024, payload / 1024, bytes / payload,
    )
end

# Writing must stay a small fraction of a step. A real run solves the
# saddle-point system once per step; compare against that.
println("\nShare of a full run spent writing\n")
for (n_bodies, blobs_per_body) in ((4, 50), (16, 50))
    bodies = spheres(n_bodies, blobs_per_body; force_z = one(T))
    sim = simulation(bodies, mktempdir(), "run")
    started_ns = time_ns()
    run!(sim, T(0.2); show_progress = false)
    total_seconds = (time_ns() - started_ns) * 1e-9
    write_seconds = sim.io.write_wall_clock_ns * 1e-9
    @printf(
        "%-24s writing %7.4f s of %7.4f s  → %5.2f%%\n",
        "$(n_bodies) bodies × $(blobs_per_body) blobs",
        write_seconds, total_seconds, 100 * write_seconds / total_seconds,
    )
end
