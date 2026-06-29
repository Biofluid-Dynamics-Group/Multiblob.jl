# # Tutorial: Tuning a model
#
# This is how to create generalised force functions that can be used to inform emergent
# simulations. A first simulation prescribes a chosen kinematic trajectory and records
# the generalised forces that would have driven it. A second simulation uses those recorded
# forces as its prescription and recovers the same trajectory. The recorded
# forces are the *tuned* internal forcing function for the body.
#
# The tutorial presupposes familiarity with the constrained-multiblob
# method. For background see
# [`theory/`](../../../theory/).

using Multiblob
using StaticArrays
using HDF5
using CairoMakie

# All data in this tutorial is written to
# `data/examples/tuning/`.

const repo_root = normpath(joinpath(@__DIR__, "..", ".."))
const output_directory = joinpath(repo_root, "data", "examples", "tuning")

# ## 1. Setting the reference kinematics
#
# We create a single body: a `RigidSphere` of `num_blobs = 12` blobs,
# with a radius chosen to give a reasonable blob spacing. We want to generate
# a simulation where we know how the body moves, say, a sinusoidal translation on the
# z-axis. This simulation will compute the generalised forces that would drive this motion.
# We aim to extract those forces and use them as prescribed data for an emergent simulation,
# thus reproducing an "internal driver" of the body that wants to move a certain way.
#
# First we choose our floating-point type, either in single or double precision,

const T = Float64

# after which we set the physical and discretisation parameters for our body.

const num_blobs = 12
const sphere_radius = T(0.6) * sqrt(T(num_blobs))

# The simulation requires that we set the phase velocity. We use an `AnalyticSource`, the
# interface required to set a closed-form function as our prescribed data.

const period = T(1)
const prescribed_z_velocity = AnalyticSource(
    (_, simulation_time) -> sin(T(2π) * simulation_time / period)
)

# The other DOFs are set to zero. For constant prescriptions, we use `ConstantSource`.

const zero_velocity = ConstantSource(zero(T))

# Prescriptions are fed to the simulation as a tuple for every DOF in the body, so we build
# it like this.

const tuning_velocities = (
    PrescribedPhaseVelocity(zero_velocity),          # x-linear velocity
    PrescribedPhaseVelocity(zero_velocity),          # y-linear velocity
    PrescribedPhaseVelocity(prescribed_z_velocity),  # z-linear velocity
    PrescribedPhaseVelocity(zero_velocity),          # x-angular velocity
    PrescribedPhaseVelocity(zero_velocity),          # y-angular velocity
    PrescribedPhaseVelocity(zero_velocity),          # z-angular velocity
)

# ## 2. Building the reference simulation
#
# We now build the four elements to a simulation: the physics
# (bodies in their initial conditions with their prescriptions and the mobility model),
# the linear solver for the saddle-point system, the time integrator and the data
# configuration.

reference_body = RigidSphere(
    num_blobs, sphere_radius,
    SVector{3,T}(0, 0, 0), Orientation{T}(),
    tuning_velocities,
)
reference_physics = PhysicsConfig(
    bodies = (reference_body,), mobility = RPYMobility{T}(),
)
solver = SolverConfig{T}(gmres_reltol = sqrt(eps(T)), gmres_maxiter = 200)
const time_step = T(1e-2)
time_config = TimeConfig(ExplicitEulerIntegrator(), time_step)
io_calibration = IOConfig(
    "reference";
    output_directory = output_directory, stride = 1,
    fields = (
        :blob_positions, :blob_velocities, :blob_forces,
        :generalised_forces,
    ),
    overwrite = true,
)
reference_simulation = Simulation(
    reference_physics, solver, time_config, io_calibration,
)

# ## 3. Running a simulation
#
# `run!` advances the simulation to `t_end` and follows the IO configuration in writing the
# data to disk. The run directory is `<output_directory>/reference/`;
# its `simulation.h5` carries the requested fields under named HDF5
# groups, alongside a `metadata.toml` summary and a `summary.toml` of run
# statistics. For ParaView, open `simulation.pvd` (a native VTK time series
# under `paraview/`); a `simulation.xmf` descriptor is also written, but
# ParaView 6.1.0's XDMF reader is unreliable, so prefer the `.pvd`. To see
# the blobs at their true radius, apply a Glyph (Sphere) filter.

const t_end = T(2 * period)
run!(reference_simulation, t_end; show_progress = true)
const reference_simulation_path = joinpath(
    output_directory, "reference", "simulation.h5",
)
# We can look at the datasets. This will print the variable "datasets", which contains the
# Sting names of the recorded data from the simulation.
HDF5.h5open(reference_simulation_path, "r") do file
    @info "recorded datasets" datasets = keys(file)
end

# ## 4. Extracting generalised forces
#
# Now we generate a force prescription object from the reference simulation. The
# `extract_prescriptions` function reads the recorded $\mathbf{Q}$ from
# `simulation.h5` and wraps each DOF as a
# `PrescribedGeneralisedForce(TabulatedSource(...))`. Before we used `AnalyticalSource` and
# `ConstantSource`. The final format `TabluatedSource` is the interface to generate
# functions from arrays: like a sampled signal. The output file
# carries an `original = "measured"` flag so downstream readers can
# distinguish a measured record from a hand-written prescription —
# see
# [`specs/data-handling/prescriptions.md`](../../../specs/data-handling/prescriptions.md)
# §Reaction-Force Recovery.
#
# The default output path is nested under `<simulation_h5_dir>/`; the
# tutorial passes `output_path` explicitly to place the file at the
# top of `data/examples/tuning/` as a sibling of `reference/` and
# (later) `emergent/`.

const body_parameters_dict = body_parameters(reference_body)
const forces_path = joinpath(
    output_directory, "generalised_forces", "sinusoid_sphere_forces.h5",
)
extract_prescriptions(
    reference_simulation_path, 1, body_parameters_dict;
    output_path = forces_path,
)

# ## 5. Plotting the recovered generalised force
#
# The tuned output is the per-DOF generalised force trajectory
# $Q_i(t)$.

const dof_labels = (L"Q_1", L"Q_2", L"Q_3", L"Q_4", L"Q_5", L"Q_6",)

recorded_times, recorded_forces = HDF5.h5open(
    reference_simulation_path, "r",
) do file
    (read(file["time"]), read(file["generalised_forces"]))
end

recovered_forces_figure = Figure(size = (1100, 600))
for dof_index in 1:6
    row = (dof_index - 1) ÷ 3 + 1
    col = (dof_index - 1) % 3 + 1
    axis = Axis(
        recovered_forces_figure[row, col];
        xlabel = L"t", ylabel = dof_labels[dof_index],
    )
    lines!(axis, recorded_times, recorded_forces[dof_index, :])
end
Label(
    recovered_forces_figure[0, 1:3],
    "reference generalised forces",
    fontsize = 18,
)

const figures_directory = joinpath(output_directory, "figures")
mkpath(figures_directory)
save(
    joinpath(figures_directory, "recovered_force.png"),
    recovered_forces_figure,
)

# ## 6. Building the emergent simulation
#
# `load_prescriptions` reads the file just written and returns an
# `NTuple{6, PrescribedGeneralisedForce}`. We now build a new `RigidSphere` with the same
# geometry but with the prescribed forces as its internal dynamics driver. The mobility,
# solver, and time integrator are unchanged.

const loaded_prescriptions = load_prescriptions(
    forces_path, body_parameters_dict,
)
@assert loaded_prescriptions isa NTuple{6, PrescribedGeneralisedForce}

emergent_body = RigidSphere(
    num_blobs, sphere_radius,
    SVector{3,T}(0, 0, 0), Orientation{T}(),
    loaded_prescriptions,
)
emergent_physics = PhysicsConfig(
    bodies = (emergent_body,), mobility = RPYMobility{T}(),
)
emergent_io = IOConfig(
    "emergent";
    output_directory = output_directory, stride = 1,
    fields = (
        :blob_positions, :blob_velocities, :blob_forces,
        :generalised_forces,
    ),
    overwrite = true,
)
emergent_simulation = Simulation(
    emergent_physics, solver, time_config, emergent_io,
)
run!(emergent_simulation, t_end; show_progress = true)
const emergent_simulation_path = joinpath(
    output_directory, "emergent", "simulation.h5",
)

# ## 7. Visualising equivalence
#
# If we plot the trajectories of both spheres, they should match. We will plot the
# position of the first blob in the body to see this.

# `blob_positions` is an HDF5 group with one `(3, n_blobs)` dataset per frame
# (named `frame_<i>`); we stack the frames into a `(3, n_blobs, n_frames)`
# array for plotting. See `specs/data-handling/io.md`.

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

reference_times, reference_forces = HDF5.h5open(
    reference_simulation_path, "r",
) do file
    (read(file["time"]), read(file["generalised_forces"]))
end
emergent_times, emergent_forces = HDF5.h5open(
    emergent_simulation_path, "r",
) do file
    (read(file["time"]), read(file["generalised_forces"]))
end

const reference_positions = read_blob_positions(reference_simulation_path)
const emergent_positions = read_blob_positions(emergent_simulation_path)

const blob_one_index = 1
const component_labels = (L"x", L"y", L"z")
const force_labels = (L"Q_1", L"Q_2", L"Q_3")

reference_initial_position = reference_positions[:, blob_one_index, 1]
emergent_initial_position = emergent_positions[:, blob_one_index, 1]

equivalence_figure = Figure(size = (1100, 700))
for component_index in 1:3
    axis = Axis(
        equivalence_figure[1, component_index];
        xlabel = L"t",
        ylabel = component_labels[component_index],
    )
    lines!(
        axis, reference_times,
        reference_positions[component_index, blob_one_index, :] .-
            reference_initial_position[component_index];
        label = "reference",
    )
    lines!(
        axis, emergent_times,
        emergent_positions[component_index, blob_one_index, :] .-
            emergent_initial_position[component_index];
        label = "emergent", linestyle = :dash,
    )
    axislegend(axis; position = :rb)
end
for component_index in 1:3
    axis = Axis(
        equivalence_figure[2, component_index];
        xlabel = L"t", ylabel = force_labels[component_index],
    )
    lines!(
        axis, reference_times,
        reference_forces[component_index, :];
        label = "reference",
    )
    lines!(
        axis, emergent_times,
        emergent_forces[component_index, :];
        label = "emergent", linestyle = :dash,
    )
    axislegend(axis; position = :rb)
end
Label(
    equivalence_figure[0, 1:3],
    "reference against emergent simulations",
    fontsize = 18,
)
save(
    joinpath(figures_directory, "equivalence.png"),
    equivalence_figure,
)
