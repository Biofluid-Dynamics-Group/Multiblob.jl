# # Tutorial: Multi-cilium I/O and visualisation
#
# This tutorial is about **getting data out** of a simulation with many bodies.
# It runs a row of four cilia on a wall, each started a quarter-cycle behind its
# neighbour so the row sweeps as a travelling wave, and then shows what the run
# file holds and how to read it: per body and by name, by replaying saved states,
# from other languages, and in ParaView with each cilium selectable and coloured
# by its phase.
#
# The cilia here are *prescribed*, not emergent — each phase advances at a
# rate `ψ̇ = ω`, so the initial phase offsets are simply carried
# along. That is deliberate: the subject is the I/O layer, and a prescribed
# beat gives a known answer to check the reading against. Emergent
# metachronal coordination, where the offsets are produced by hydrodynamics
# rather than imposed, is the subject of the `emergent_cilia` tutorial.
#
# For background see
# [`specs/data-handling/io.md`](../../specs/data-handling/io.md) and
# [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md).

using Multiblob
using StaticArrays
using HDF5
using CairoMakie

const repo_root = normpath(joinpath(@__DIR__, "..", ".."))
const output_directory = joinpath(repo_root, "data", "examples", "multi_cilium_io")
const figures_directory = joinpath(output_directory, "figures")
mkpath(figures_directory)

# ## 1. A row of cilia
#
# Four cilia sit along `y`, spaced far enough apart that they never touch,
# each attached to the wall `z = 0` with its stroke in the `x`–`z` plane. The
# geometry is the one validated in the tuning tutorial: `filament_length = 20`
# over `num_blobs = 8` keeps every node clear of the wall (`z ≥ a = 1`) across
# the cycle (specs/bodies/fourier_cilium.md §Wall Clearance).

const T = Float64
const beat = fulford_blake_beat(T)

const n_cilia = 4
const filament_length = T(20)
const num_blobs = 8
const spacing = T(30)
const ω = T(1)

# Each cilium starts a quarter-cycle behind its neighbour. With a common phase
# rate this offset is preserved exactly, so the row shows a travelling wave
# whose wavelength is the full row.

initial_phase(index) = T(2π) * (index - 1) / n_cilia

const cilia = ntuple(n_cilia) do index
    Cilium(
        beat, filament_length,
        SVector{3,T}(0, spacing * (index - 1), 0),   # base, along y
        SVector{3,T}(0, 0, 1),                       # surface normal
        SVector{3,T}(1, 0, 0),                       # stroke direction
        num_blobs;
        reference_phase = zero(T),
        initial_phase = initial_phase(index),
        prescriptions = (PrescribedPhaseVelocity(ConstantSource(ω)),),
    )
end

# ## 2. The run
#
# The cilia beat near a wall, so the half-space domain (`HalfSpace()` → the RPB
# wall mobility) applies. The run lasts one beat period.
#
# The run file records everything unless told to leave a part out; what we
# choose is how often. Every step is a *frame*: the time, and each body's phase
# state, phase velocity and generalised force. Every fifth step is also a *blob
# frame*: the blob positions, velocities and forces. `blob_stride` thins out the
# large per-blob fields while the phases keep their full resolution.

const num_steps = 60
const time_step = T(2π) / (ω * num_steps)
const t_end = T(2π) / ω

simulation = Simulation(
    PhysicsConfig(bodies = cilia, domain = HalfSpace()),
    SolverConfig{T}(relative_tolerance = sqrt(eps(T)), max_iterations = 400),
    TimeConfig(ExplicitEulerIntegrator(), time_step),
    IOConfig(
        "row";
        output_directory = output_directory, blob_stride = 5, existing = :replace,
    ),
)
run!(simulation, t_end; show_progress = true)

const run_file = joinpath(output_directory, "row", "simulation.vtkhdf")

# ## 3. What the run file says about itself
#
# Reading the run file needs no Multiblob: it is HDF5, and the names, roles and
# settings in it are plain values. Each body is its own group, `body_1` to
# `body_4`, in the order the bodies were given to `PhysicsConfig`; a group's
# arrays have one column per member. Each degree of freedom records whether its
# velocity or its force was prescribed. (Makie also exports a function named
# `attributes`, hence `HDF5.attributes`.)

h5open(run_file) do file
    bodies = file["bodies"]
    for (index, name) in enumerate(read(bodies["body_group"]))
        group = bodies[name]
        description = HDF5.attributes(group)
        println(
            "body $(index): /bodies/$(name), a ", read(description["body_type"]),
            " with state rows ", read(description["phase_state_names"]),
            "; prescribed: ", vec(read(group["dof_prescription"])),
        )
    end
    integrator = HDF5.attributes(file["numerics/time_integrator"])
    println(
        "integrated with ", read(integrator["method"]), ", dt = ",
        round(read(integrator["dt"]); digits = 4), "; status: ",
        read(HDF5.attributes(file["run"])["status"]),
    )
end

# ## 4. Reading the phases
#
# `phase_state` has shape `(state rows, members, frames)`. A cilium's only state
# row is its phase, stored unwrapped, so differences and rates stay smooth.

const times, phases = h5open(run_file) do file
    (
        read(file["time"]),
        [read(file["bodies/body_$(i)/phase_state"])[1, 1, :] for i in 1:n_cilia],
    )
end

# The prescribed rate makes the answer predictable, which is the point of
# checking it: each phase must be its own offset plus `ω t`.

for index in 1:n_cilia
    expected = initial_phase(index) .+ ω .* times
    @assert maximum(abs.(phases[index] .- expected)) < 1e-8
end
println("all $(n_cilia) phase series match ψ_i(t) = ψ_i(0) + ω t")

# ## 5. Replay: the tips at every frame
#
# Blob positions were stored at every fifth step only, but the phase state is
# enough to recompute them. `load_frame!` puts a frame's state back into body
# objects — here the cilia themselves, which the run has finished with — and
# each body then computes its blobs from that state, as the solver did. This
# works for anything a body computes from its state, without having stored it.

const blob_positions = blob_series(run_file, :positions)   # (3, n_blobs, blob frames)
const blob_times = h5open(file -> read(file["blobs/time"]), run_file)
const blob_first = h5open(run_file) do file
    [only(read(file["bodies/body_$(i)/blob_first"])) for i in 1:n_cilia]
end

const tips = [zeros(T, 3, length(times)) for _ in 1:n_cilia]
let positions = zeros(T, 3 * num_blobs)
    h5open(run_file) do file
        for frame in eachindex(times)
            load_frame!(cilia, file, frame)
            for (index, cilium) in enumerate(cilia)
                write_blob_positions!(positions, cilium, 1:blob_count(cilium))
                tips[index][:, frame] = positions[(end - 2):end]
            end
        end
    end
end

# Where blob fields were stored, the replayed tips must equal them exactly: the
# state is restored bit for bit, and the computation is the solver's own.

for (blob_frame, t) in enumerate(blob_times)
    frame = findfirst(==(t), times)
    for index in 1:n_cilia
        tip_blob = blob_first[index] + blob_count(cilia[index]) - 1
        @assert tips[index][:, frame] == blob_positions[:, tip_blob, blob_frame]
    end
end
println(
    "replayed tips equal the stored positions at all $(length(blob_times)) blob ",
    "frames, and fill in the $(length(times) - length(blob_times)) frames between",
)

# ## 6. The travelling wave
#
# Plotting each cilium's phase and tip height against time shows the quarter-
# cycle offsets directly: the four curves are the same curve, shifted.

wave_figure = Figure(size = (900, 640))
phase_axis = Axis(
    wave_figure[1, 1];
    xlabel = L"t", ylabel = L"\psi_i / 2\pi",
    title = "phase of each cilium",
)
tip_axis = Axis(
    wave_figure[2, 1];
    xlabel = L"t", ylabel = L"z_{\mathrm{tip}}",
    title = "tip height (replayed) — the same beat, quarter-cycle apart",
)
for index in 1:n_cilia
    colour = get(cgrad(:batlowK), (index - 1) / max(n_cilia - 1, 1))
    lines!(
        phase_axis, times, mod2pi.(phases[index]) ./ T(2π);
        color = colour, linewidth = 2, label = "cilium $(index)",
    )
    lines!(tip_axis, times, tips[index][3, :]; color = colour, linewidth = 2)
end
axislegend(phase_axis; position = :lt, framevisible = false)
save(joinpath(figures_directory, "travelling_wave.png"), wave_figure)

# The row seen from the side at one stored blob frame, each filament drawn from
# its base: the wave is visible as the shape difference along `y`.

const snapshot_frame = length(blob_times) ÷ 3
snapshot_figure = Figure(size = (900, 420))
snapshot_axis = Axis(
    snapshot_figure[1, 1];
    xlabel = L"x", ylabel = L"z",
    title = "the row at t = $(round(blob_times[snapshot_frame]; digits = 2)), " *
        "projected onto the beat plane",
    aspect = DataAspect(),
)
hlines!(snapshot_axis, [zero(T)]; color = (:black, 0.4), linestyle = :dash)
for index in 1:n_cilia
    blobs = blob_first[index]:(blob_first[index] + blob_count(cilia[index]) - 1)
    colour = get(cgrad(:batlowK), (index - 1) / max(n_cilia - 1, 1))
    lines!(
        snapshot_axis,
        vcat(zero(T), blob_positions[1, blobs, snapshot_frame]),
        vcat(zero(T), blob_positions[3, blobs, snapshot_frame]);
        color = colour, linewidth = 2.5, label = "cilium $(index)",
    )
end
axislegend(snapshot_axis; position = :rt, framevisible = false)
save(joinpath(figures_directory, "row_snapshot.png"), snapshot_figure)

# ## 7. What writing cost
#
# Every frame records, over the steps since the previous one, the time spent
# stepping and the time spent in the writer, so the cost of output is measured
# in every run.

h5open(run_file) do file
    diagnostics = file["diagnostics"]
    writing = sum(read(diagnostics["write_seconds"]))
    stepping = sum(read(diagnostics["step_seconds"]))
    println(
        "writing took $(round(100 * writing / (writing + stepping); digits = 2))% ",
        "of the run",
    )
end

# ## 8. Other languages
#
# The same paths read the same data in Python and MATLAB. Python's `h5py` sees
# every shape reversed, so one cilium's phase is `[:, 0, 0]`:
#
# ```python
# import h5py
# with h5py.File("row/simulation.vtkhdf", "r") as f:
#     t = f["time"][:]
#     psi = f["bodies/body_1/phase_state"][:, 0, 0]
# ```
#
# MATLAB sees the shapes as Julia does:
#
# ```matlab
# t   = h5read(file, '/time');
# psi = squeeze(h5read(file, '/bodies/body_1/phase_state'));
# ```
#
# `read_and_plot.py` and `read_and_plot.m`, next to this tutorial, read this run
# file that way, check the quarter-cycle offsets, and plot each cilium's phase
# and stored tip height. See
# [`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Reading.

# ## 9. In ParaView
#
# Open `row/simulation.vtkhdf`. The whole time series is in that one file — no
# descriptor, no per-frame files — with one ParaView step per blob frame. Then:
#
# - **Mask by cilium.** Apply a `Threshold` filter on `body_index`, with lower
#   and upper limits both set to the cilium you want, `1` to `4` in the order
#   the bodies were given to `PhysicsConfig`.
# - **See the blobs at their true size.** Set the representation to
#   `Point Gaussian` with `Gaussian Radius = 1` and `Shader Preset = Sphere`;
#   two blobs `2a` apart then render as touching spheres.
# - **Colour by phase.** Colour by `phase`, each blob's cilium phase wrapped to
#   `[0, 2π)`, with a *cyclic* colour map over `[0, 2π]`: a sequential map would
#   show a false jump at the wrap.
# - **Colour by the flow.** `velocities` and `forces` are point vectors; colour
#   by magnitude or by component.
#
# ParaView on Windows cannot open an HDF5 file on a WSL path; it fails with a
# `REQUEST_DATA_OBJECT` error that looks like a malformed file. Copy the run
# directory to a Windows disk first. See
# [`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Viewing in
# ParaView.
