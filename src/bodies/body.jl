"""
    AbstractBody

Abstract body interface for solver coupling and time integration.
"""
abstract type AbstractBody end

"""
    blob_count(body::AbstractBody) -> Int

Return number of blobs owned by `body`.
"""
function blob_count end

"""
    phase_dof_count(body::AbstractBody) -> Int

Return number of phase degrees of freedom owned by `body`.
"""
function phase_dof_count end

"""
    write_blob_positions!(
        positions::AbstractVector,
        body::AbstractBody,
        assigned_blob_range
    ) -> Nothing

Write spatial blob positions into `positions` over `assigned_blob_range`.
"""
function write_blob_positions! end

"""
    apply_kinematics!(
        blob_velocities::AbstractVector,
        body::AbstractBody,
        phase_velocity::AbstractVector,
        assigned_blob_range
    ) -> Nothing

Accumulate local kinematic action into `blob_velocities` over `assigned_blob_range`.

The accumulate (`+=`) semantics allow multi-body superposition: each body adds its
contribution to a shared output buffer without extra allocation — specs/bodies/body.md.
"""
function apply_kinematics! end

"""
    apply_adjoint_kinematics!(
        generalised_force::AbstractVector,
        body::AbstractBody,
        blob_forces::AbstractVector,
        assigned_blob_range,
        unknown_local_dofs::AbstractVector{Int}
    ) -> Nothing

Accumulate the local adjoint-kinematic action into `generalised_force` from `blob_forces`,
but only for the local-DOF indices listed in `unknown_local_dofs`.

The accumulate (`+=`) semantics allow multi-body superposition — specs/bodies/body.md
§Adjoint kinematics. The selective-DOF contract lets the solver skip any computation
that would be discarded for prescribed-velocity (k-type) DOFs in mixed-DOF problems;
implementations may return early if `unknown_local_dofs` is empty.
"""
function apply_adjoint_kinematics! end

"""
    prescribed_phase_mask(body::AbstractBody) -> AbstractVector{Bool}

Return mask for prescribed phase velocities.
"""
function prescribed_phase_mask end

"""
    prescribed_phase_vel_values(body::AbstractBody, t) -> AbstractVector

Return prescribed phase velocities at simulation time `t`.

The signature admits time- and body-state-dependent prescriptions: implementations may
read both `t` and any persistent body state (e.g. `body.center_position`,
`body.orientation`) when forming the returned values — specs/bodies/body.md
§Boundary-condition data.
"""
function prescribed_phase_vel_values end

"""
    prescribed_generalised_forces(body::AbstractBody, t) -> AbstractVector

Return prescribed generalised forces at simulation time `t` for unknown phase velocities.

The signature admits time- and body-state-dependent prescriptions, by the same rationale
as `prescribed_phase_vel_values` — specs/bodies/body.md §Boundary-condition data.
"""
function prescribed_generalised_forces end

"""
    update_state!(body::AbstractBody, phase_velocity::AbstractVector, dt::Real) -> Nothing

Update body state using local phase velocity and timestep `dt`.
"""
function update_state! end
