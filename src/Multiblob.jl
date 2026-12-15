module Multiblob

using LinearAlgebra
using StaticArrays
using IterativeSolvers
using QuadGK
using HDF5
using ProgressMeter
using Dates
using TOML
using UUIDs
using Interpolations

include("utils/orientation.jl")
include("utils/array_layout.jl")
include("bodies/body.jl")
include("bodies/phase_variables.jl")
include("prescriptions/prescription.jl")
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
include("solver/saddle_point_system.jl")
include("solver/step_logger.jl")
include("time/explicit_euler.jl")
include("time/adams_bashforth_2.jl")
include("interface/physics_config.jl")
include("interface/solver_config.jl")
include("interface/time_config.jl")
# The writer records the configuration, so it follows the configuration types.
include("io/buffered_dataset.jl")
include("io/body_groups.jl")
include("io/vtkhdf.jl")
include("io/metadata.jl")
include("io/simulation_writer.jl")
include("io/run_file.jl")
include("solver/simulation.jl")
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
    on_step!,
    blob_series,
    load_frame!,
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
