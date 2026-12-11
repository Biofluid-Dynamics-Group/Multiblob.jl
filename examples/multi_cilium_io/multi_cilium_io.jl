# # Tutorial: Multi-cilium I/O and visualisation
#
# This tutorial is about **getting data out** of a simulation with many bodies.
# It runs a row of four cilia on a wall, each started at a different phase so
# the row sweeps as a travelling wave, and then shows the two things you do
# with the result: read it back per body for analysis, and open it in ParaView
# with each cilium individually selectable.
#
# The cilia here are *prescribed*, not emergent — each phase advances at a
# rate `ψ̇ = ω`, so the initial phase offsets are simply carried
# along. That is deliberate: the subject is the I/O layer, and a prescribed
# beat gives a known answer to check the readers against. Emergent
# metachronal coordination, where the offsets are produced by hydrodynamics
# rather than imposed, is the subject of the `emergent_cilia` tutorial.
#
# For background see
# [`specs/data-handling/io.md`](../../specs/data-handling/io.md) and
# [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md).

using Multiblob
using StaticArrays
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
# wall mobility) applies. One full beat period, and every field the writer
# offers but the `blob_phase` colouring aid, which the emergent-cilia tutorial
# demonstrates — this is the I/O tutorial, so we store the lot.

const num_steps = 60
const time_step = T(2π) / (ω * num_steps)
const t_end = T(2π) / ω

simulation = Simulation(
    PhysicsConfig(bodies = cilia, domain = HalfSpace()),
    SolverConfig{T}(gmres_reltol = sqrt(eps(T)), gmres_maxiter = 400),
    TimeConfig(ExplicitEulerIntegrator(), time_step),
    IOConfig(
        "row";
        output_directory = output_directory, stride = 1,
        fields = (
            :blob_positions, :blob_velocities, :blob_forces,
            :phase_state, :phase_velocities, :generalised_forces,
        ),
        overwrite = true,
    ),
)
run!(simulation, t_end; show_progress = true)

const run_directory = joinpath(output_directory, "row")

# ## 3. Reading it back, one body at a time
#
# The run records where each body's data lives, so a reader asks for a body
# rather than computing row offsets. `body_records` lists what is in the file.

SimulationRun(run_directory) do run
    println("bodies in $(basename(run_directory)):")
    for (index, record) in enumerate(body_records(run))
        println(
            "  body $(index): $(record.kind), blobs $(record.blob_range), ",
            "phase rows $(record.phase_state_rows), ",
            "Q rows $(record.generalised_force_rows)",
        )
    end
end

# The phase of each cilium, and the tip of each filament, come out per body.
# A `Cilium` packs a single scalar — its unwrapped phase `ψ` — so its phase
# block is one row (specs/bodies/fourier_cilium.md §Phase State).

const times, phases, tips = SimulationRun(run_directory) do run
    phase_rows = [read_phase_state(run; body = i)[1, :] for i in 1:n_cilia]
    tip_rows = [read_blob_field(run, :positions; body = i)[:, end, :] for i in 1:n_cilia]
    (read_time(run), phase_rows, tip_rows)
end

# The prescribed rate makes the answer predictable, which is the point of
# checking it: each phase must be its own offset plus `ω t`.

for index in 1:n_cilia
    expected = initial_phase(index) .+ ω .* times
    @assert maximum(abs.(phases[index] .- expected)) < 1e-8
end
println("all $(n_cilia) phase series match ψ_i(t) = ψ_i(0) + ω t")

# ## 4. The travelling wave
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
    title = "tip height — the same beat, quarter-cycle apart",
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

# The row seen from the side, at one instant, with each filament drawn from its
# base: the wave is visible as the shape difference along `y`.

snapshot_figure = Figure(size = (900, 420))
snapshot_axis = Axis(
    snapshot_figure[1, 1];
    xlabel = L"x", ylabel = L"z",
    title = "the row at $(round(times[end ÷ 3]; digits = 2)) — projected onto the beat plane",
    aspect = DataAspect(),
)
hlines!(snapshot_axis, [zero(T)]; color = (:black, 0.4), linestyle = :dash)
const snapshot_frame = length(times) ÷ 3
SimulationRun(run_directory) do run
    for index in 1:n_cilia
        positions = read_blob_field(run, :positions; body = index)
        colour = get(cgrad(:batlowK), (index - 1) / max(n_cilia - 1, 1))
        lines!(
            snapshot_axis,
            vcat(zero(T), positions[1, :, snapshot_frame]),
            vcat(zero(T), positions[3, :, snapshot_frame]);
            color = colour, linewidth = 2.5, label = "cilium $(index)",
        )
    end
end
axislegend(snapshot_axis; position = :rt, framevisible = false)
save(joinpath(figures_directory, "row_snapshot.png"), snapshot_figure)

# ## 5. A plain-array copy for other tools
#
# The run is already an HDF5 file, but its point coordinates are laid out the
# way ParaView wants them — one long run of frames. `export_hdf5` writes a
# second file with conventional `(3, n_blobs, n_frames)` arrays, for numpy or
# MATLAB.

const export_path = export_hdf5(run_directory)
println("plain-array export: $(export_path)")

# ## 6. In ParaView
#
# Open `row/simulation.vtkhdf`. The whole time series is in that one file — no
# `.pvd`, no per-frame files. Then:
#
# - **Mask by cilium.** Apply a `Threshold` filter on `body_id`, with lower and
#   upper limits both set to the cilium you want. `body_id` is `1…4` here, in
#   the order the bodies were passed to `PhysicsConfig`.
# - **See the blobs at their true size.** Apply a `Glyph` filter with
#   `Glyph Type = Sphere`, `Radius = 1`, `Scale Array = No scale array`,
#   `Scale Factor = 1`. All four settings are non-default and all four matter:
#   ParaView's sphere source defaults to radius `0.5`, and it picks a Scale
#   Factor from the data bounds unless told otherwise.
# - **Colour by the flow.** `blob_velocities` and `blob_forces` are point
#   vectors; colour by magnitude or by component.
#
# See [`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Viewing in
# ParaView. If ParaView fails to open the file with a
# `REQUEST_DATA_OBJECT` error, the run is probably on a network or WSL path —
# copy it to a local disk first; that error is HDF5 file locking, not a
# malformed file.
