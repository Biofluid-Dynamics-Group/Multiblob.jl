module Multiblob

using LinearAlgebra
using StaticArrays
using IterativeSolvers
using QuadGK
using HDF5
using ProgressMeter
using Dates
using TOML
using Interpolations

include("utils/orientation.jl")
include("utils/array_layout.jl")
include("bodies/body.jl")
include("bodies/phase_variables.jl")
include("prescriptions/prescription.jl")
# The reader is self-contained (HDF5 + TOML only) and is included before
# `prescriptions/io.jl`, which annotates against `SimulationRun`.
include("io/reader.jl")
include("prescriptions/io.jl")
include("bodies/rigid_body.jl")
include("bodies/rigid_sphere.jl")
include("bodies/bead_spring_dumbbell.jl")
include("bodies/fourier_type_beat.jl")
include("bodies/fourier_cilium.jl")
include("io/settings.jl")
include("mobility/abstract_mobility.jl")
include("mobility/domain.jl")
include("mobility/rpy_mobility.jl")
include("mobility/rpb_mobility.jl")
include("io/io_config.jl")
include("solver/system_workspace.jl")
include("io/simulation_writer.jl")
include("io/export_hdf5.jl")
include("solver/saddle_point_system.jl")
include("solver/step_logger.jl")
include("time/explicit_euler.jl")
include("time/adams_bashforth_2.jl")
include("interface/physics_config.jl")
include("interface/solver_config.jl")
include("interface/time_config.jl")
include("solver/simulation.jl")
include("io/metadata.jl")
include("solver/advance_timestep.jl")
include("solver/run.jl")

export Orientation,
    orientation_exp,
    orientation_dexp_inv,
    is_unit_quaternion,
    rotate,
    AbstractBody,
    RigidBody,
    RigidSphere,
    BeadSpringDumbbell,
    Cilium,
    FourierTypeBeat,
    fulford_blake_beat,
    beat_reference_position,
    beat_phase_gradient,
    beat_arclength_gradient,
    equal_arclength_nodes,
    beat_parameters,
    AbstractMobility,
    RPYMobility,
    RPBMobility,
    AbstractDomain,
    FreeSpace,
    HalfSpace,
    SystemWorkspace,
    SaddlePointSystem,
    IOConfig,
    SimulationWriter,
    SimulationRun,
    BodyRecord,
    body_records,
    read_time,
    read_blob_field,
    read_phase_state,
    read_phase_velocities,
    read_generalised_forces,
    export_hdf5,
    write_frame!,
    on_step!,
    StepRecord,
    StepLogger,
    RunSummary,
    summarise,
    Simulation,
    PhysicsConfig,
    SolverConfig,
    TimeConfig,
    run!,
    AbstractTimeIntegrator,
    ExplicitEulerIntegrator,
    AdamsBashforth2Integrator,
    restart_history!,
    blob_count,
    phase_dof_count,
    phase_state_count,
    PhaseVariable,
    phase_variables,
    phase_state_names,
    phase_dof_names,
    phase_state_periods,
    pack_phase_state!,
    unpack_phase_state!,
    write_blob_positions!,
    apply_kinematics!,
    apply_adjoint_kinematics!,
    add_elastic_generalised_force!,
    save_prescriptions,
    load_prescriptions,
    extract_prescriptions,
    AbstractPrescription,
    PrescribedPhaseVelocity,
    PrescribedGeneralisedForce,
    AbstractPrescriptionSource,
    ConstantSource,
    AnalyticSource,
    TabulatedSource,
    TimeAxis,
    PhaseStateAxis,
    evaluate,
    default_prescriptions,
    prescriptions,
    prescription_axis_state_vector,
    prescription_axis_bounds,
    body_parameters,
    update_state!,
    apply_mobility!,
    apply_saddle_point!,
    step!,
    advance_timestep!

# Extension interfaces that a script never calls are public but not exported, so
# their generic names stay out of the user's namespace: the spaces of phase
# variables (`Circle` is also exported by Makie, which the examples load next to
# Multiblob) — specs/bodies/phase_variables.md; the settings report
# `parameters` — specs/data-handling/io.md §Settings; and `restore_history!`,
# which only resume calls — specs/time/adams_bashforth_2.md §History at Resume.
public EuclideanSpace,
    Circle,
    RotationGroup,
    component_labels,
    dof_labels,
    component_periods,
    parameters,
    restore_history!
end
