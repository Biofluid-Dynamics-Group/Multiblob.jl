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
        assigned_blob_range
    ) -> Nothing

Accumulate local adjoint-kinematic action into `generalised_force` from `blob_forces`.

The accumulate (`+=`) semantics allow multi-body superposition — specs/bodies/body.md.
"""
function apply_adjoint_kinematics! end

"""
    prescribed_phase_mask(body::AbstractBody) -> AbstractVector{Bool}

Return mask for prescribed phase velocities.
"""
function prescribed_phase_mask end

"""
    prescribed_phase_values(body::AbstractBody) -> AbstractVector

Return values for prescribed phase velocities.
"""
function prescribed_phase_values end

"""
    prescribed_generalised_forces(body::AbstractBody) -> AbstractVector

Return prescribed generalised forces for unknown phase velocities.
"""
function prescribed_generalised_forces end

"""
    update_state!(body::AbstractBody, phase_velocity::AbstractVector, dt::Real) -> Nothing

Update body state using local phase velocity and timestep `dt`.
"""
function update_state! end
