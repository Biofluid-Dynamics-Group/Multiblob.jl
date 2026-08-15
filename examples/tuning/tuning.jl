# # Tutorial: Tuning the Fulford & Blake beat
#
# This tutorial tunes a **cilium** — a prescribed-shape filament attached to a
# wall, whose body-frame shape is the Fulford & Blake beat. A first
# (*calibration*) simulation drives the beat at a constant phase rate
# `ψ̇ = ω` and records the generalised force `Q` that sustains it. Because the
# phase `ψ` advances linearly, `Q` is recorded as a function of the **phase**,
# `Q(ψ)`. A second (*emergent*) simulation prescribes `Q(ψ)` and lets the phase
# velocity be solved from the dynamics, recovering the same beat. The tuned
# `Q(ψ)` is the intrinsic driving law of the cilium — the law that a whole
# carpet of cilia would each read at its own emergent phase.
#
# The tutorial presupposes familiarity with the constrained-multiblob method
# and the Fourier-beat cilium. For background see
# [`theory/cilia/fourier_beat_cilium.md`](../../../theory/cilia/fourier_beat_cilium.md).

using Multiblob
using StaticArrays
using HDF5
using CairoMakie

# All data in this tutorial is written to `data/examples/tuning/`.

const repo_root = normpath(joinpath(@__DIR__, "..", ".."))
const output_directory = joinpath(repo_root, "data", "examples", "tuning")

# ## 1. The beat and the cilium
#
# We choose double precision and build the Fulford & Blake beat. The beat owns
# only the dimensionless body-frame shape `ξ̂(s̃, ψ)`; the `Cilium` body attaches
# it to the wall, discretises it, and couples it to the solver.

const T = Float64
const beat = fulford_blake_beat(T)

# The cilium attaches at the origin on the no-slip wall `z = 0`, with its
# surface normal along `ẑ` and its stroke direction along `x̂` — so the beat
# sweeps in the `x`–`z` plane. `filament_length` and `num_blobs` are chosen so
# that every blob clears the wall (`z ≥ a = 1`) across the whole cycle and the
# node spacing stays near `2a` (specs/bodies/fourier_cilium.md §Wall Clearance).

const filament_length = T(20)
const num_blobs = 8
const base_position = SVector{3,T}(0, 0, 0)
const surface_normal = SVector{3,T}(0, 0, 1)
const stroke_direction = SVector{3,T}(1, 0, 0)

# The cilium exposes a single phase degree of freedom `ψ̇`. For the calibration
# run we prescribe it (k-type) at a constant rate `ω`, using a `ConstantSource`.

const ω = T(1)
const calibration_prescriptions = (PrescribedPhaseVelocity(ConstantSource(ω)),)

make_cilium(prescriptions) = Cilium(
    beat, filament_length, base_position, surface_normal, stroke_direction,
    num_blobs;
    reference_phase = zero(T), initial_phase = zero(T),
    prescriptions = prescriptions,
)

# ## 2. The calibration run
#
# The cilium beats on a plane, so we select the wall-bounded half-space domain
# (`HalfSpace()` → the RPB wall mobility). We run for exactly one beat period
# `t_end = 2π / ω`, taking `num_steps` steps, and record the blob positions,
# the phase state `ψ(t)`, and the generalised force `Q`.

const num_steps = 60
const time_step = T(2π) / (ω * num_steps)
const t_end = T(2π) / ω

calibration_body = make_cilium(calibration_prescriptions)
solver = SolverConfig{T}(gmres_reltol = sqrt(eps(T)), gmres_maxiter = 400)
time_config = TimeConfig(ExplicitEulerIntegrator(), time_step)
io_calibration = IOConfig(
    "calibration";
    output_directory = output_directory, stride = 1,
    fields = (:blob_positions, :phase_state, :generalised_forces),
    overwrite = true,
)
calibration_simulation = Simulation(
    PhysicsConfig(bodies = (calibration_body,), domain = HalfSpace()),
    solver, time_config, io_calibration,
)
run!(calibration_simulation, t_end; show_progress = true)
const calibration_path = joinpath(
    output_directory, "calibration", "simulation.h5",
)

# ## 3. Extracting the driving force over the phase
#
# `extract_prescriptions` with `axes = (PhaseStateAxis{1}(),)` reads the
# recorded phase sweep and the recorded `Q`, and writes a **periodic** `Q(ψ)`
# `TabulatedSource` — the driving law keyed on the intrinsic phase rather than
# on wall-clock time (specs/bodies/fourier_cilium.md §Phase-Axis Calibration
# Support).

const body_parameters_dict = body_parameters(calibration_body)
extract_prescriptions(
    calibration_path, 1, body_parameters_dict; axes = (PhaseStateAxis{1}(),),
)
const measured_path = joinpath(
    output_directory, "calibration", "prescriptions_measured", "body_1.h5",
)
const loaded_prescriptions = load_prescriptions(measured_path, body_parameters_dict)
@assert loaded_prescriptions isa NTuple{1, PrescribedGeneralisedForce}

# ## 4. The forcing over the phase
#
# The tuned output is the generalised force `Q(ψ)` — the single scalar that
# drives the beat. We evaluate the recovered periodic source on a fine phase
# grid and overlay the values recorded during calibration.

recorded_phase, recorded_force = HDF5.h5open(calibration_path, "r") do file
    (read(file["phase_state"]), read(file["generalised_forces"]))
end

const phase_grid = range(zero(T), T(2π); length = 400)
const driving_law = loaded_prescriptions[1].source
const sampled_force = [evaluate(driving_law, SVector{1,T}(ψ), zero(T)) for ψ in phase_grid]

const figures_directory = joinpath(output_directory, "figures")
mkpath(figures_directory)

force_figure = Figure(size = (900, 500))
force_axis = Axis(
    force_figure[1, 1];
    xlabel = L"\psi", ylabel = L"Q(\psi)",
    title = "driving generalised force over the beat phase",
)
lines!(force_axis, phase_grid, sampled_force; label = "recovered Q(ψ)")
scatter!(
    force_axis, mod2pi.(recorded_phase[1, :]), recorded_force[1, :];
    color = :black, markersize = 6, label = "calibration samples",
)
axislegend(force_axis; position = :lt)
save(joinpath(figures_directory, "driving_force.png"), force_figure)

# ## 5. The emergent run
#
# We build a fresh cilium with the same geometry but driven by the prescribed
# `Q(ψ)` (u-type). The phase velocity is now solved from the dynamics. For a
# single cilium this reproduces the calibrated beat.

emergent_body = make_cilium(loaded_prescriptions)
io_emergent = IOConfig(
    "emergent";
    output_directory = output_directory, stride = 1,
    fields = (:blob_positions, :phase_state, :generalised_forces),
    overwrite = true,
)
emergent_simulation = Simulation(
    PhysicsConfig(bodies = (emergent_body,), domain = HalfSpace()),
    solver, time_config, io_emergent,
)
run!(emergent_simulation, t_end; show_progress = true)
const emergent_path = joinpath(output_directory, "emergent", "simulation.h5")

# ## 6. Visualising the beating cilium
#
# We read the blob positions and draw the filament in the `x`–`z` plane at
# several phases across one cycle, coloured by phase. The base point (the
# attachment on the wall) is prepended to each filament.

function read_blob_positions(path)
    HDF5.h5open(path, "r") do file
        group = file["blob_positions"]
        frames = sort(keys(group))
        positions = Array{T,3}(undef, 3, num_blobs, length(frames))
        for (frame_index, frame_name) in enumerate(frames)
            positions[:, :, frame_index] = read(group[frame_name])
        end
        positions
    end
end

const emergent_positions = read_blob_positions(emergent_path)
const emergent_phase = HDF5.h5open(emergent_path, "r") do file
    read(file["phase_state"])
end
const n_frames = size(emergent_positions, 3)

beat_figure = Figure(size = (600, 700))
beat_axis = Axis(
    beat_figure[1, 1];
    xlabel = L"x", ylabel = L"z",
    title = "the beating cilium over one cycle",
    aspect = DataAspect(),
)
hlines!(beat_axis, [zero(T)]; color = (:black, 0.4), linestyle = :dash)  # the wall
const shown_frames = round.(Int, range(1, n_frames; length = 16))
for frame_index in shown_frames
    x = vcat(base_position[1], emergent_positions[1, :, frame_index])
    z = vcat(base_position[3], emergent_positions[3, :, frame_index])
    phase_fraction = mod2pi(emergent_phase[1, frame_index]) / T(2π)
    lines!(
        beat_axis, x, z;
        color = get(cgrad(:viridis), phase_fraction), linewidth = 2,
    )
end
Colorbar(
    beat_figure[1, 2];
    colormap = :viridis, limits = (0, 1), label = L"\psi / 2\pi",
)
save(joinpath(figures_directory, "beating_cilium.png"), beat_figure)

# ## 7. Equivalence of calibration and emergent
#
# The emergent beat should match the calibrated one. We compare the filament
# tip trajectory (the last blob) in `x` and `z` over time.

const calibration_positions = read_blob_positions(calibration_path)
const calibration_times, = HDF5.h5open(calibration_path, "r") do file
    (read(file["time"]),)
end
const emergent_times, = HDF5.h5open(emergent_path, "r") do file
    (read(file["time"]),)
end
const tip = num_blobs

equivalence_figure = Figure(size = (1000, 450))
for (component_index, label) in ((1, L"x_{\mathrm{tip}}"), (3, L"z_{\mathrm{tip}}"))
    axis = Axis(
        equivalence_figure[1, component_index == 1 ? 1 : 2];
        xlabel = L"t", ylabel = label,
    )
    lines!(
        axis, calibration_times, calibration_positions[component_index, tip, :];
        label = "calibration",
    )
    lines!(
        axis, emergent_times, emergent_positions[component_index, tip, :];
        label = "emergent", linestyle = :dash,
    )
    axislegend(axis; position = :rb)
end
Label(
    equivalence_figure[0, 1:2],
    "calibration against emergent — cilium tip trajectory",
    fontsize = 18,
)
save(joinpath(figures_directory, "equivalence.png"), equivalence_figure)
