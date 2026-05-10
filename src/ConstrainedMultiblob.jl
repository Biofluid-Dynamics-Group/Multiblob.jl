module ConstrainedMultiblob

using LinearAlgebra
using StaticArrays
using StructArrays
using IterativeSolvers

include("utils/orientation.jl")
include("utils/array_layout.jl")
include("bodies/body.jl")
include("bodies/rigid_body.jl")
include("bodies/rigid_sphere.jl")
include("mobility/abstract_mobility.jl")
include("mobility/rpy_mobility.jl")
include("solver/system_workspace.jl")
include("solver/saddle_point_system.jl")
include("time/explicit_euler.jl")
include("solver/simulation.jl")
include("solver/advance_timestep.jl")

export Orientation,
    orientation_exp,
    orientation_dexp_inv,
    is_unit_quaternion,
    rotate,
    AbstractBody,
    RigidBody,
    RigidSphere,
    AbstractMobility,
    RPYMobility,
    SystemWorkspace,
    SaddlePointSystem,
    Simulation,
    AbstractTimeIntegrator,
    ExplicitEulerIntegrator,
    blob_count,
    phase_dof_count,
    write_blob_positions!,
    apply_kinematics!,
    apply_adjoint_kinematics!,
    prescribed_phase_mask,
    prescribed_phase_vel_values,
    prescribed_generalised_forces,
    update_state!,
    apply_mobility!,
    apply_saddle_point!,
    step!,
    advance_timestep!
end
