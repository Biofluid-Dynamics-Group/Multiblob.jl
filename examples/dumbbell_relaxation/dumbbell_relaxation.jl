# # Tutorial: Dumbbell relaxation
#
# Two bead-spring dumbbells — one stretched, one compressed — relax in the
# Stokes flow they generate. Nothing drives them: every degree of freedom
# carries the default zero-force prescription, and the motion comes entirely
# from each body's own elastic energy through the saddle-point solve. We
# validate the simulated spring lengths against the closed-form relaxation ODE
# of an *isolated* dumbbell, and read the residual deviation as the
# hydrodynamic interaction between the two bodies.
#
# The tutorial presupposes familiarity with the constrained-multiblob method.
# For the dumbbell's phase space, elastic force, and the relaxation ODE see
# [`theory/dynamical-bodies/bead_spring_dumbbell.md`](../../theory/dynamical-bodies/bead_spring_dumbbell.md).

using Multiblob
using StaticArrays
using HDF5
using CairoMakie

# All data in this tutorial is written to `data/examples/dumbbell_relaxation/`.

const repo_root = normpath(joinpath(@__DIR__, "..", ".."))
const output_directory = joinpath(
    repo_root, "data", "examples", "dumbbell_relaxation",
)

# ## 1. Physical setup
#
# We work in the nondimensional free-space units of the RPY mobility
# (`a = μ = 1` — [`theory/mobility/rpy.md`](../../theory/mobility/rpy.md) §2).
# A free dumbbell with spring constant $k$ and resting length $l_0$ relaxes
# along the scalar ODE (theory note §7)
#
# $$ \dot{l} = -2 k (l - l_0)\left(\mu_\text{self} - \mu_\parallel(l)\right), $$
#
# with a stationary midpoint and a constant direction. The mobility factors,
# written out from the published RPY tensor rather than taken from the
# production kernel, are

const T = Float64
const mu_self = 1 / (6 * T(π))
mu_parallel(r) = (1 - 2 / (3 * r^2)) / (4 * T(π) * r)

# The characteristic relaxation time is
# $\tau = 1/(2k(\mu_\text{self} - \mu_\parallel(l_0)))$.

relaxation_time(k, l0) = 1 / (2 * k * (mu_self - mu_parallel(l0)))

# ## 2. Constructing the dumbbells
#
# `BeadSpringDumbbell(spring_constant, resting_length, first_bead_position,
# direction)` builds a *passive* dumbbell: the default prescription tuple is
# all u-type zero, so the body is driven only by its own spring. The
# `direction` (any nonzero vector, normalised internally) points from bead 1
# to bead 2, and `initial_length` sets the initial stretch.
#
# Dumbbell A starts stretched by half its resting length, pointing along the
# body diagonal; dumbbell B starts compressed, along $\hat{x}$, with a stiffer
# spring. Their centres sit 12 length units apart — far enough that the
# isolated-dumbbell ODE is a good model, close enough that its imprint is
# measurable.

const spring_constant_a = T(5)
const resting_length_a = T(3)
const initial_length_a = T(4.5)
dumbbell_a = BeadSpringDumbbell(
    spring_constant_a, resting_length_a,
    SVector{3,T}(0, 0, 0), SVector{3,T}(1, 1, 1);
    initial_length = initial_length_a,
)

const spring_constant_b = T(8)
const resting_length_b = T(3)
const initial_length_b = T(2.2)
dumbbell_b = BeadSpringDumbbell(
    spring_constant_b, resting_length_b,
    SVector{3,T}(0, 12, 0), SVector{3,T}(1, 0, 0);
    initial_length = initial_length_b,
)

@info "relaxation times" tau_a = relaxation_time(spring_constant_a, resting_length_a) tau_b = relaxation_time(
    spring_constant_b, resting_length_b,
)

# ## 3. Building and running the simulation
#
# The grouped-builder API assembles the four configuration groups. The run file
# records every body's phase state, phase velocity and generalised force, and
# the blob fields ParaView draws; we keep every second step (`stride = 2`). The
# solver tolerance is deliberately tight so that, later, the deviation from the
# isolated-dumbbell ODE is set by physics rather than by solver error.

physics = PhysicsConfig(
    bodies = (dumbbell_a, dumbbell_b), domain = FreeSpace(),
)
solver = SolverConfig{T}(relative_tolerance = T(1e-10), max_iterations = 200)
const time_step = T(0.02)
time_config = TimeConfig(ExplicitEulerIntegrator(), time_step)
io_config = IOConfig(
    "relaxation"; output_directory = output_directory, stride = 2, existing = :replace,
)
simulation = Simulation(physics, solver, time_config, io_config)

# We run for roughly four relaxation times of the slower dumbbell. For
# ParaView, open `relaxation/simulation.vtkhdf` and set the representation to
# Point Gaussian (Gaussian Radius 1, Shader Preset Sphere) to see the beads at
# their true radius
# ([`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Viewing in
# ParaView).

const t_end = T(14)
run!(simulation, t_end; show_progress = true)

const run_file = joinpath(output_directory, "relaxation", "simulation.vtkhdf")

# ## 4. Reading the spring lengths
#
# Each dumbbell is its own group in the run file, `body_1` and `body_2`, and its
# `phase_state` has shape `(state rows, members, frames)`. The rows are named in
# the group's `phase_state_names`: a dumbbell's are its first bead's position,
# its orientation quaternion and its spring `length`
# ([`specs/bodies/bead_spring_dumbbell.md`](../../specs/bodies/bead_spring_dumbbell.md)
# §Phase State Packing). Asking for the row by name means nothing here has to
# know where a dumbbell keeps its length. (Makie also exports a function named
# `attributes`, hence `HDF5.attributes`.)

function spring_length(file, group_name)
    group = file["bodies/$(group_name)"]
    row = findfirst(==("length"), read(HDF5.attributes(group)["phase_state_names"]))
    return read(group["phase_state"])[row, 1, :]
end

recorded_times, lengths_a, lengths_b = h5open(run_file) do file
    (read(file["time"]), spring_length(file, "body_1"), spring_length(file, "body_2"))
end

# ## 5. The isolated-dumbbell reference
#
# We integrate the §7 scalar ODE with the *same* explicit Euler scheme and
# step as the simulation, then sample the fine trajectory at the recorded
# frame times.

function isolated_reference(times, k, l0, initial_length)
    n_steps = round(Int, last(times) / time_step)
    fine = Vector{T}(undef, n_steps + 1)
    fine[1] = initial_length
    for step in 1:n_steps
        l = fine[step]
        fine[step + 1] = l - time_step * 2 * k * (l - l0) * (mu_self - mu_parallel(l))
    end
    return [fine[round(Int, t / time_step) + 1] for t in times]
end

const reference_a = isolated_reference(
    recorded_times, spring_constant_a, resting_length_a, initial_length_a,
)
const reference_b = isolated_reference(
    recorded_times, spring_constant_b, resting_length_b, initial_length_b,
)

# ## 6. Relaxation against the closed form
#
# The left panel overlays the simulated $l(t)$ (solid) with the isolated-body
# ODE (dashed, same colour per dumbbell): both springs relax monotonically to
# their resting lengths, from opposite sides. The right panel shows
# $|l - l_\text{ODE}|$ on a log axis. It sits far above the $10^{-10}$ solver
# tolerance and far below the $|l - l_0|$ scale of the left panel: this
# residual is the *hydrodynamic interaction* — each dumbbell relaxes in the
# flow field of the other, which the isolated ODE ignores.

const floor_eps = T(1e-16)
deviation_a = max.(abs.(lengths_a .- reference_a), floor_eps)
deviation_b = max.(abs.(lengths_b .- reference_b), floor_eps)

relaxation_figure = Figure(size = (1100, 450))
length_axis = Axis(
    relaxation_figure[1, 1];
    xlabel = L"t", ylabel = L"l(t)",
)
lines!(
    length_axis, recorded_times, lengths_a;
    color = Cycled(1), label = "dumbbell A (simulated)",
)
lines!(
    length_axis, recorded_times, reference_a;
    color = Cycled(1), linestyle = :dash, label = "dumbbell A (isolated ODE)",
)
lines!(
    length_axis, recorded_times, lengths_b;
    color = Cycled(2), label = "dumbbell B (simulated)",
)
lines!(
    length_axis, recorded_times, reference_b;
    color = Cycled(2), linestyle = :dash, label = "dumbbell B (isolated ODE)",
)
axislegend(length_axis; position = :rb)

deviation_axis = Axis(
    relaxation_figure[1, 2];
    xlabel = L"t", ylabel = L"|l - l_\mathrm{ODE}|", yscale = log10,
)
lines!(
    deviation_axis, recorded_times[2:end], deviation_a[2:end];
    color = Cycled(1), label = "dumbbell A",
)
lines!(
    deviation_axis, recorded_times[2:end], deviation_b[2:end];
    color = Cycled(2), label = "dumbbell B",
)
axislegend(deviation_axis; position = :rb)
Label(
    relaxation_figure[0, 1:2],
    "spring-length relaxation against the isolated-dumbbell ODE",
    fontsize = 18,
)

const figures_directory = joinpath(output_directory, "figures")
mkpath(figures_directory)
save(joinpath(figures_directory, "relaxation.png"), relaxation_figure)

# ## 7. Elastic energy decay
#
# Each spring stores $U = \frac{1}{2} k (l - l_0)^2$, and the fluid can only
# dissipate it: $\mathrm{d}U/\mathrm{d}t = -\mathbf{\Lambda}^T \mathbf{M}
# \mathbf{\Lambda} \le 0$ since the mobility is positive definite. On a log
# axis the decay is close to a straight line of slope $-2/\tau$ (the energy is
# quadratic in the extension), with the stiffer dumbbell B relaxing faster.

elastic_energy(lengths, k, l0) = (k / 2) .* (lengths .- l0) .^ 2

energy_a = elastic_energy(lengths_a, spring_constant_a, resting_length_a)
energy_b = elastic_energy(lengths_b, spring_constant_b, resting_length_b)

energy_figure = Figure(size = (550, 450))
energy_axis = Axis(
    energy_figure[1, 1];
    xlabel = L"t", ylabel = L"U(t)", yscale = log10,
)
lines!(
    energy_axis, recorded_times, energy_a;
    color = Cycled(1), label = "dumbbell A",
)
lines!(
    energy_axis, recorded_times, energy_b;
    color = Cycled(2), label = "dumbbell B",
)
axislegend(energy_axis; position = :rt)
Label(
    energy_figure[0, 1], "elastic energy decay";
    fontsize = 18, tellwidth = false,
)

save(joinpath(figures_directory, "elastic_energy.png"), energy_figure)
