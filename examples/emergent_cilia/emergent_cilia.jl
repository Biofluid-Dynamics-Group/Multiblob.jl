# # Tutorial: Emergent coordination of three cilia on a plane
#
# Three cilia stand side by side on a no-slip wall. They start out of phase.
# Nothing in this tutorial ever tells them what phase to be at — each is driven
# by the *same* scalar law `Q(ψ)`, tuned once from a single isolated cilium, and
# each reads that law at its own phase. The only thing connecting them is the
# fluid.
#
# That is enough. The phases evolve, the row settles into a metachronal wave,
# and it settles into the *same* wave from two different starting
# configurations — so the coordinated state is selected by the dynamics rather
# than imposed by us.
#
# The contrast worth holding in mind is
# [`multi_cilium_io/`](../multi_cilium_io/), where four cilia also sweep as a
# travelling wave — but there every phase rate is prescribed, so the offsets are
# simply carried along. Here they are solved for.
#
# Background: [`theory/cilia/fourier_beat_cilium.md`](../../../theory/cilia/fourier_beat_cilium.md)
# §6 for the driving law, and [`tuning/`](../tuning/) for the single-cilium loop
# this builds on.

using Multiblob
using StaticArrays
using HDF5
using CairoMakie

const repo_root = normpath(joinpath(@__DIR__, "..", ".."))
const output_directory = joinpath(repo_root, "data", "examples", "emergent_cilia")
const figure_directory = joinpath(output_directory, "figures")
mkpath(figure_directory)

# ## 1. The row
#
# The beat owns only the dimensionless body-frame shape; the `Cilium` body
# attaches it to the wall, discretises it, and couples it to the solver.

const T = Float64
const beat = fulford_blake_beat(T)

# `filament_length = 20` with `num_blobs = 8` is the wall-clearance-validated
# pair: every node clears `z ≥ a = 1` across the whole cycle
# (specs/bodies/fourier_cilium.md §Wall Clearance).
#
# The three bases sit on the wall along `ŷ`, while the stroke direction is `x̂`
# and the surface normal `ẑ`. The beat's third shape component is identically
# zero, so each cilium stays in its own `y = y₀` plane: the stroke is
# **perpendicular to the axis the cilia are placed along**, the side-by-side
# configuration.
#
# Spacing is `L/2 = 10`. Because the cilia never leave their own planes, the
# separation between blobs of different cilia is a constant `10`, far outside
# the `2a = 2` overlap limit however the beat is posed — so the spacing can be
# closed up for coupling strength without any risk to the multiblob
# approximation. Coupling is what sets how long coordination takes, and at
# `L/2` the row settles inside a tutorial-sized run.

const filament_length = T(20)
const num_blobs = 8
const n_cilia = 3
const spacing = filament_length / 2
const surface_normal = SVector{3,T}(0, 0, 1)
const stroke_direction = SVector{3,T}(1, 0, 0)

base_position(index) = SVector{3,T}(0, spacing * (index - 1), 0)

make_cilium(index, initial_phase, prescriptions) = Cilium(
    beat, filament_length, base_position(index), surface_normal,
    stroke_direction, num_blobs;
    reference_phase = zero(T), initial_phase = initial_phase,
    prescriptions = prescriptions,
)

# One beat period is `2π / ω`. Sixty steps per period resolves the coupled
# dynamics: refining to 120 and 240 steps moves the phase differences by about
# `0.002` of a cycle, so what follows is the physics and not the integrator.

const ω = T(1)
const steps_per_period = 60
const time_step = T(2π) / (ω * steps_per_period)
const solver = SolverConfig{T}(relative_tolerance = sqrt(eps(T)), max_iterations = 400)
const time_config = TimeConfig(ExplicitEulerIntegrator(), time_step)

# ## 2. Tuning `Q(ψ)` from one cilium
#
# The driving law is measured exactly as in [`tuning/`](../tuning/), from a
# *single* cilium on the same wall: prescribe the phase DOF (k-type) at a
# constant rate `ψ̇ = ω`, run one period, and record the generalised force that
# sustains it.

const calibration_body = make_cilium(
    1, zero(T), (PrescribedPhaseVelocity(ConstantSource(ω)),),
)
calibration_simulation = Simulation(
    PhysicsConfig(bodies = (calibration_body,), domain = HalfSpace()),
    solver, time_config,
    IOConfig("calibration"; output_directory = output_directory, existing = :replace),
)
run!(calibration_simulation, T(2π) / ω; show_progress = true)
const calibration_directory = joinpath(output_directory, "calibration")

# Since `ψ` advanced linearly, `Q` can be re-expressed as a periodic function of
# the phase rather than of time. `extract_prescriptions` writes it to a
# prescriptions file and returns the file's path.

const calibration_parameters = body_parameters(calibration_body)
const measured_prescriptions = load_prescriptions(
    extract_prescriptions(
        calibration_directory, 1, calibration_parameters;
        axes = (PhaseStateAxis{1}(),),
    ),
    calibration_parameters,
)

# ### One law, three cilia
#
# `measured_prescriptions` is now attached, unchanged, to all three cilia. This
# is the modelling assumption of identical, load-independent cilia: theory §6
# writes one scalar law `Q(ψ)` and has each cilium `m` read it at its *own*
# phase `ψₘ`. The cilia differ only in where they stand and what phase they are
# at.
#
# Note that the record is **loaded once**, against the calibration body's own
# parameter dictionary, and the resulting tuple is then reused. `body_parameters`
# includes `base_position`, so `load_prescriptions` gates on position — but it
# gates on *load*, not on *attach*. Reusing the record across translated cilia is
# correct rather than evasive: the half-space is homogeneous in `x` and `y`, so
# sliding a cilium along the wall cannot change the force its own beat requires.

# ## 3. Three cilia, out of phase
#
# Each run differs from the others *only* in its initial phases. The two chosen
# sets straddle the coordinated state — the first starts more spread out than it,
# the second more bunched — so that reaching the same place from both is
# evidence and not repetition.
#
# Neither set may satisfy `ψ₁ = ψ₃`: the row is mirror symmetric about the
# middle cilium, so that subspace is invariant under the dynamics and would give
# a symmetry-protected answer rather than the attractor.

const n_periods = 60
const initial_phase_sets = (
    splay = (zero(T), T(2π / 3), T(4π / 3)),
    offset = (zero(T), T(0.9), T(1.6)),
)

# `stride = 4` keeps 15 frames per beat — smooth enough for a ParaView movie —
# and leaving out what this tutorial does not read holds the run file near a
# megabyte. A cilium's `phase` is a circle variable, so the run file also gives
# ParaView a `phase` array to colour by: every blob carries its own cilium's
# wrapped phase, and coordination is the moment the three colours stop
# differing.

function run_emergent(name, initial_phases)
    cilia = ntuple(n_cilia) do index
        make_cilium(index, initial_phases[index], measured_prescriptions)
    end
    simulation = Simulation(
        PhysicsConfig(bodies = cilia, domain = HalfSpace()),
        solver, time_config,
        IOConfig(
            name;
            output_directory = output_directory, stride = 4, existing = :replace,
            exclude = (
                :phase_velocities, :generalised_forces, :blob_velocities, :blob_forces,
            ),
        ),
    )
    run!(simulation, T(2π) * n_periods / ω; show_progress = true)
    return joinpath(output_directory, name)
end

const run_directories = (
    splay = run_emergent("emergent_splay", initial_phase_sets.splay),
    offset = run_emergent("emergent_offset", initial_phase_sets.offset),
)

# ## 4. Reading the phases back
#
# Each cilium's group holds its phase state, `(state rows, members, frames)`. The
# phase is stored **unwrapped**, so a difference of two cilia's phases is a
# smooth function of time with no branch cuts to undo.

function read_phases(run_directory)
    return h5open(joinpath(run_directory, "simulation.vtkhdf")) do file
        times = read(file["time"])
        phases = [read(file["bodies/body_$(i)/phase_state"])[1, 1, :] for i in 1:n_cilia]
        (times, phases)
    end
end

const results = map(read_phases, run_directories)

phase_differences(phases) = (
    (phases[2] .- phases[1]) ./ T(2π), (phases[3] .- phases[1]) ./ T(2π)
)

const differences = map(result -> phase_differences(result[2]), results)

# The coordinated state is a narrow band rather than an exact fixed point: a
# small residual modulation survives. We read the band off the last third of the
# run, pooling both runs.

const settled_from = T(2π) * (n_periods - 20)

function settled_band(component)
    lows = T[]
    highs = T[]
    for (key, result) in pairs(results)
        window = result[1] .>= settled_from
        values = differences[key][component][window]
        push!(lows, minimum(values))
        push!(highs, maximum(values))
    end
    return minimum(lows), maximum(highs)
end

const bands = (settled_band(1), settled_band(2))

for (key, result) in pairs(results)
    window = result[1] .>= settled_from
    d21, d31 = differences[key]
    println(
        "$(rpad(key, 7)) start (Δψ₂₁, Δψ₃₁)/2π = ",
        "($(round(d21[1]; digits = 4)), $(round(d31[1]; digits = 4)))",
        "   settled mean = ",
        "($(round(sum(d21[window]) / count(window); digits = 4)), ",
        "$(round(sum(d31[window]) / count(window); digits = 4)))",
    )
end

# The cilia also run slightly slow. An isolated cilium driven by this `Q(ψ)`
# turns at exactly `ω`; three of them, once coordinated, turn at about `0.993 ω`,
# because each now drags against its neighbours' flow as well as the wall. That
# deficit survives time-step refinement, so it is viscous load and not
# integration error.

const mean_rate = let (times, phases) = results.splay
    (phases[1][end] - phases[1][1]) / (ω * (times[end] - times[1]))
end
println("mean phase rate of cilium 1, in units of ω: ", round(mean_rate; digits = 5))

# ## 5. The coordination figures
#
# The first figure is the result: both runs' phase differences against time,
# with the settled band shaded. The two runs enter the band from opposite sides.

const run_colours = (splay = :firebrick, offset = :steelblue)
const difference_labels = ("Δψ₂₁ / 2π", "Δψ₃₁ / 2π")

let figure = Figure(size = (900, 380))
    for component in 1:2
        axis = Axis(
            figure[1, component];
            xlabel = "t / 2π  (beat periods)",
            ylabel = difference_labels[component],
            title = component == 1 ? "neighbour lag" : "end-to-end lag",
        )
        hspan!(
            axis, bands[component]...;
            color = (:grey, 0.25),
        )
        for (key, result) in pairs(results)
            lines!(
                axis, result[1] ./ T(2π), differences[key][component];
                color = run_colours[key], label = string(key),
            )
        end
        component == 1 && axislegend(axis; position = :rt, framevisible = false)
    end
    Label(
        figure[0, :],
        "three cilia, one measured Q(ψ): phase differences settle into a " *
        "shared band";
        fontsize = 15,
    )
    save(joinpath(figure_directory, "phase_differences.png"), figure)
    figure
end

# The same two trajectories in the plane of phase differences. Both spiral into
# the same region from different starting points — the picture of an attractor.

let figure = Figure(size = (520, 480))
    axis = Axis(
        figure[1, 1];
        xlabel = difference_labels[1], ylabel = difference_labels[2],
        title = "phase-difference plane",
    )
    poly!(
        axis,
        Point2f[
            (bands[1][1], bands[2][1]), (bands[1][2], bands[2][1]),
            (bands[1][2], bands[2][2]), (bands[1][1], bands[2][2]),
        ];
        color = (:grey, 0.25),
    )
    for (key, result) in pairs(results)
        d21, d31 = differences[key]
        lines!(axis, d21, d31; color = run_colours[key], label = string(key))
        scatter!(
            axis, [d21[1]], [d31[1]];
            color = run_colours[key], marker = :circle, markersize = 12,
        )
    end
    axislegend(axis; position = :lt, framevisible = false)
    save(joinpath(figure_directory, "phase_plane.png"), figure)
    figure
end

# Finally the row itself, in the beat plane, early and late in the splay run.
# The blobs start at the first node above the base — the base blob is skipped
# (it would sit inside the wall and contribute no coupling) — so each filament is
# drawn from its base position through its blobs. `blob_series` gives the blob
# positions as `(3, blobs, blob frames)`, and each body's group says which blobs
# are its own.

const splay_file = joinpath(run_directories.splay, "simulation.vtkhdf")
const snapshot_positions = let positions = blob_series(splay_file, :positions)
    h5open(splay_file) do file
        map(1:n_cilia) do index
            group = file["bodies/body_$(index)"]
            first_blob = only(read(group["blob_first"]))
            positions[:, first_blob:(first_blob + only(read(group["blob_count"])) - 1), :]
        end
    end
end
const snapshot_times = h5open(file -> read(file["blobs/time"]), splay_file)

# `batlowK` is the categorical colourmap; sampling `n_cilia + 2` levels and
# dropping the extremes avoids the near-white and near-black ends, which do not
# read as a series.
const cilium_colours =
    cgrad(:batlowK, n_cilia + 2; categorical = true)[2:(n_cilia + 1)]

let figure = Figure(size = (900, 380))
    frames = (1, length(snapshot_times))
    titles = ("t = 0  (imposed splay)", "t = 60 × 2π  (coordinated)")
    axes = map(enumerate(frames)) do (panel, frame)
        axis = Axis(
            figure[1, panel];
            xlabel = "x / a", ylabel = "z / a", title = titles[panel],
            aspect = DataAspect(),
        )
        hlines!(axis, [zero(T)]; color = (:black, 0.4), linestyle = :dash)
        for index in 1:n_cilia
            base = base_position(index)
            blobs = snapshot_positions[index][:, :, frame]
            x = vcat(base[1], blobs[1, :])
            z = vcat(base[3], blobs[3, :])
            lines!(
                axis, x, z;
                color = cilium_colours[index], label = "cilium $index",
            )
            scatter!(axis, x, z; color = cilium_colours[index], markersize = 7)
        end
        axis
    end
    linkaxes!(axes...)
    axislegend(axes[1]; position = :lt, framevisible = false)
    Label(
        figure[0, :],
        "the row in the beat plane (cilia overlap in projection; they are " *
        "separated along y)";
        fontsize = 15,
    )
    save(joinpath(figure_directory, "coordination_snapshots.png"), figure)
    figure
end

# ## 6. In ParaView
#
# Open `emergent_splay/simulation.vtkhdf`. The whole time series is in that one
# file.
#
# - **Blobs at their true size.** Set the representation to `Point Gaussian`
#   with `Gaussian Radius = 1` and `Shader Preset = Sphere`.
# - **Colour by phase.** Colour by `phase` and rescale the range to `[0, 2π]`.
#   Use a **cyclic** colourmap — ParaView ships `hsv`; for publication import
#   Crameri's `vikO`. A sequential map would put a false discontinuity at the
#   wrap, where the physics is continuous. This is what turns the movie into the
#   result: three colours drifting apart and together early on, then holding a
#   fixed stagger.
# - **Mask by cilium.** `Threshold` on `body_index`, lower and upper both set to
#   the cilium you want (`1`–`3`, in the order they were passed to
#   `PhysicsConfig`).
#
# The wall has no geometry in the run file — `HalfSpace()` is a domain selector,
# and the no-slip plane enters through the RPB image system without ever being
# discretised. Add it as `Sources → Plane` at `z = 0`, Surface representation,
# grey, opacity around `0.4`. The extents below cover the swept volume with a
# small margin.

let padding = T(5)
    all_positions = reduce(hcat, (reshape(p, 3, :) for p in snapshot_positions))
    x_low, x_high = extrema(all_positions[1, :])
    y_low, y_high = extrema(all_positions[2, :])
    println("ParaView Plane source, covering the swept volume:")
    println("  Origin  ", round.((x_low - padding, y_low - padding, 0); digits = 1))
    println("  Point1  ", round.((x_high + padding, y_low - padding, 0); digits = 1))
    println("  Point2  ", round.((x_low - padding, y_high + padding, 0); digits = 1))
end

# ParaView on Windows cannot open an HDF5 file on a WSL path; it fails with a
# `REQUEST_DATA_OBJECT` error that looks like a malformed file. Copy the run
# directory to a Windows disk first
# ([`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Viewing in
# ParaView).
