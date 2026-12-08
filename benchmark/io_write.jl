# I/O write benchmark — specs/data-handling/io.md §Performance.
#
# Answers two questions the specification leaves to measurement:
#
#   1. What fraction of a step is spent writing? The requirement is that I/O
#      never becomes the bottleneck, including for the blob counts a
#      multi-cilium array reaches.
#   2. What per-chunk byte target should `_CHUNK_BYTES_TARGET` hold? Chunks
#      must fit libhdf5's 1 MB chunk cache, but an over-deep chunk also wastes
#      file space: HDF5 allocates whole chunks, so a run shorter than one
#      chunk pays for the unused remainder.
#
# Run: julia --project=. benchmark/io_write.jl

using Multiblob
using StaticArrays
using Printf

const T = Float64

function build_workspace(n_bodies::Int, blobs_per_body::Int)
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = ntuple(
        _ -> PrescribedGeneralisedForce(zero_source), Val(6),
    )
    bodies = ntuple(n_bodies) do index
        RigidSphere(
            blobs_per_body, T(0.6) * sqrt(T(blobs_per_body)),
            SVector{3,T}(4 * (index - 1), 0, 0), Orientation{T}(),
            prescriptions_tuple,
        )
    end
    return SystemWorkspace(bodies, T)
end

"Median seconds per `write_frame!`, and the resulting file size in bytes."
function measure_write(workspace, n_frames::Int)
    directory = mktempdir()
    config = IOConfig(
        "bench";
        output_directory = directory, stride = 1,
        fields = (
            :blob_positions, :blob_velocities, :blob_forces,
            :phase_state, :generalised_forces,
        ),
        overwrite = true,
    )
    writer = SimulationWriter(config, workspace)
    for frame in 1:5                      # warm up JIT and the chunk cache
        write_frame!(writer, T(frame))
    end
    samples = Float64[]
    for frame in 6:n_frames
        start = time_ns()
        write_frame!(writer, T(frame))
        push!(samples, (time_ns() - start) * 1e-9)
    end
    close(writer)
    path = joinpath(directory, "bench", "simulation.vtkhdf")
    return (sort(samples)[length(samples) ÷ 2 + 1], filesize(path), path)
end

function payload_bytes(workspace, n_frames::Int)
    per_frame = 3 * workspace.n_blobs * 3 +                 # positions/velocities/forces
        sum(phase_state_count(b) for b in workspace.bodies) +
        workspace.total_phase_dof_count + 1
    return per_frame * n_frames * sizeof(T)
end

println("Write cost and file overhead\n")
@printf("%-28s %12s %12s %10s %10s\n",
        "configuration", "µs/frame", "file (KiB)", "payload", "overhead")
for (n_bodies, blobs_per_body, n_frames) in (
    (2, 12, 400),        # the dumbbell/sphere examples' scale
    (4, 50, 400),        # a small cilium array
    (16, 50, 400),       # a multi-cilium array
    (64, 50, 200),       # scale-out
)
    workspace = build_workspace(n_bodies, blobs_per_body)
    seconds, bytes, _ = measure_write(workspace, n_frames)
    payload = payload_bytes(workspace, n_frames)
    @printf("%-28s %12.1f %12.1f %10.1f %9.2fx\n",
            "$(n_bodies) bodies × $(blobs_per_body) blobs",
            seconds * 1e6, bytes / 1024, payload / 1024, bytes / payload)
end

# The headline number: writing must stay a small fraction of a step. A step
# costs at least one mobility application plus a GMRES solve; compare against
# the cheapest realistic step by timing a real run.
println("\nI/O fraction of a full run\n")
for (n_bodies, blobs_per_body) in ((4, 50), (16, 50))
    directory = mktempdir()
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = ntuple(
        j -> PrescribedGeneralisedForce(
            j == 3 ? ConstantSource(one(T)) : zero_source,
        ),
        Val(6),
    )
    bodies = ntuple(n_bodies) do index
        RigidSphere(
            blobs_per_body, T(0.6) * sqrt(T(blobs_per_body)),
            SVector{3,T}(4 * (index - 1), 0, 0), Orientation{T}(),
            prescriptions_tuple,
        )
    end
    simulation = Simulation(
        PhysicsConfig(bodies = bodies, domain = FreeSpace()),
        SolverConfig{T}(gmres_reltol = T(1e-8), gmres_maxiter = 400),
        TimeConfig(ExplicitEulerIntegrator(), T(0.01)),
        IOConfig(
            "fraction";
            output_directory = directory, stride = 1,
            fields = (
                :blob_positions, :blob_velocities, :blob_forces,
                :phase_state, :generalised_forces,
            ),
            overwrite = true,
        ),
    )
    started = time_ns()
    run!(simulation, T(0.2); show_progress = false)
    total_seconds = (time_ns() - started) * 1e-9
    write_seconds = simulation.io.write_wall_clock_ns * 1e-9
    @printf("%-28s write %7.4f s of %7.4f s total  → %5.2f%%\n",
            "$(n_bodies) bodies × $(blobs_per_body) blobs",
            write_seconds, total_seconds, 100 * write_seconds / total_seconds)
end
