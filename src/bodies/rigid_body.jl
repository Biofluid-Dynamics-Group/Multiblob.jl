"""
    RigidBody{T<:AbstractFloat, PrescribedVelocityFn, PrescribedForcesFn} <: AbstractBody

Rigid body with fixed material geometry and a 6-dimensional phase space.

Fields:
- center_position: current centre-of-mass position in the spatial frame
- orientation: current orientation as a unit quaternion
- reference_blobs: material blob positions in the body frame (immutable after construction)
- prescribed_mask: SVector{6,Bool}; true at index i means DOF i has prescribed velocity
- prescribed_velocity_fn: callable (body, t) -> SVector{6,T} for prescribed phase velocities
- prescribed_forces_fn: callable (body, t) -> SVector{6,T} for prescribed generalised forces

Phase DOF order: (v₀ₓ, v₀ᵧ, v₀ᵤ, ωₓ, ωᵧ, ωᵤ) — specs/bodies/rigid_body.md §Phase Variables.
PrescribedVelocityFn and PrescribedForcesFn are type parameters for callable fields,
enabling constant (Base.Returns) or time/phase-dependent prescriptions without sacrificing
type stability — specs/bodies/rigid_body.md §Prescribed Data. Each callable receives
`(body, t)`, so it may close over no state, depend on `t`, depend on persistent body
state, or both.
"""
mutable struct RigidBody{
    T<:AbstractFloat, PrescribedVelocityFn, PrescribedForcesFn
} <: AbstractBody
    center_position::SVector{3,T}
    orientation::Orientation{T}
    reference_blobs::Vector{SVector{3,T}}
    prescribed_mask::SVector{6,Bool}
    prescribed_velocity_fn::PrescribedVelocityFn
    prescribed_forces_fn::PrescribedForcesFn
end

"""
    blob_count(body::RigidBody) -> Int

Return the number of blobs owned by `body`.
"""
blob_count(body::RigidBody) = length(body.reference_blobs)

"""
    phase_dof_count(::RigidBody) -> Int

Return 6: the rigid-body phase space dimension (3 translational + 3 rotational).
"""
phase_dof_count(::RigidBody) = 6

"""
    write_blob_positions!(positions, body::RigidBody, assigned_blob_range) -> Nothing

Write current spatial blob positions into the flat global array `positions`.

`positions` is a contiguous `AbstractVector{T}` of length 3N; global blob `b`
occupies flat indices 3b-2, 3b-1, 3b — specs/array-layout/array_layout.md.
"""
function write_blob_positions!(
    positions::AbstractVector,
    body::RigidBody,
    assigned_blob_range
)
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        spatial_position = body.center_position +
            rotate(body.orientation, body.reference_blobs[α])
        @views positions[blob_range(global_blob_index)] .= spatial_position
    end
    return nothing
end

"""
    apply_kinematics!(
        blob_velocities, body::RigidBody, phase_velocity, assigned_blob_range
    ) -> Nothing

Accumulate rigid-body kinematic action into the flat global array `blob_velocities`.

Kinematic map: v^α = v₀ + ω × (x^α - x₀) — specs/bodies/rigid_body.md §Kinematic Map.
`blob_velocities` and `phase_velocity` are flat `AbstractVector{T}` arrays.
"""
function apply_kinematics!(
    blob_velocities::AbstractVector,
    body::RigidBody{T},
    phase_velocity::AbstractVector,
    assigned_blob_range
) where {T <: AbstractFloat}
    translational_velocity = SVector{3,T}(
        phase_velocity[1], phase_velocity[2], phase_velocity[3]
    )
    angular_velocity = SVector{3,T}(
        phase_velocity[4], phase_velocity[5], phase_velocity[6]
    )
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        spatial_arm = rotate(body.orientation, body.reference_blobs[α])
        blob_velocity = translational_velocity + cross(angular_velocity, spatial_arm)
        @views blob_velocities[blob_range(global_blob_index)] .+= blob_velocity
    end
    return nothing
end

"""
    apply_adjoint_kinematics!(
        generalised_force, body::RigidBody, blob_forces,
        assigned_blob_range, unknown_local_dofs
    ) -> Nothing

Accumulate the adjoint-kinematic action into `generalised_force` from the flat array
`blob_forces`, restricted to the local-DOF indices listed in `unknown_local_dofs`.

Adjoint map: F = Σλ^α (DOFs 1:3), T = Σ(x^α-x₀)×λ^α (DOFs 4:6) —
specs/bodies/rigid_body.md §Adjoint Map. The two 3-vector blocks are computed
independently: the function skips the force sum when no unknown DOF lies in 1:3
and skips the torque sum when no unknown DOF lies in 4:6, so mixed-DOF problems
do not pay for entries the solver would discard.
"""
function apply_adjoint_kinematics!(
    generalised_force::AbstractVector,
    body::RigidBody{T},
    blob_forces::AbstractVector,
    assigned_blob_range,
    unknown_local_dofs::AbstractVector{Int}
) where {T <: AbstractFloat}
    compute_force  = any(d -> 1 <= d <= 3, unknown_local_dofs)
    compute_torque = any(d -> 4 <= d <= 6, unknown_local_dofs)
    (compute_force || compute_torque) || return nothing
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        blob_force = SVector{3,T}(@view(blob_forces[blob_range(global_blob_index)]))
        if compute_force
            @views generalised_force[1:3] .+= blob_force
        end
        if compute_torque
            spatial_arm = rotate(body.orientation, body.reference_blobs[α])
            torque = cross(spatial_arm, blob_force)
            @views generalised_force[4:6] .+= torque
        end
    end
    return nothing
end

"""
    prescribed_phase_mask(body::RigidBody) -> SVector{6,Bool}

Return the mask of prescribed phase velocities (true = prescribed).
"""
prescribed_phase_mask(body::RigidBody) = body.prescribed_mask

"""
    prescribed_phase_vel_values(body::RigidBody, t) -> SVector{6,T}

Return the prescribed phase-velocity values at simulation time `t` by invoking the
stored callable as `prescribed_velocity_fn(body, t)`.
"""
prescribed_phase_vel_values(body::RigidBody, t) = body.prescribed_velocity_fn(body, t)

"""
    prescribed_generalised_forces(body::RigidBody, t) -> SVector{6,T}

Return the prescribed generalised forces at simulation time `t` by invoking the
stored callable as `prescribed_forces_fn(body, t)`.
"""
prescribed_generalised_forces(body::RigidBody, t) = body.prescribed_forces_fn(body, t)

"""
    update_state!(body::RigidBody, phase_velocity, dt) -> Nothing

Update body position and orientation using `phase_velocity` and timestep `dt`.

Translational update: explicit Euler on center_position.
Rotational update: quaternion Lie-algebra exponential map — specs/time/explicit_euler.md.
"""
function update_state!(
    body::RigidBody{T}, phase_velocity::AbstractVector, dt::Real
) where {T <: AbstractFloat}
    translational_velocity = SVector{3,T}(
        phase_velocity[1], phase_velocity[2], phase_velocity[3]
    )
    angular_velocity = SVector{3,T}(
        phase_velocity[4], phase_velocity[5], phase_velocity[6]
    )
    body.center_position = body.center_position + T(dt) * translational_velocity
    rotation_increment = orientation_exp(T(dt) * angular_velocity)
    body.orientation = rotation_increment * body.orientation
    return nothing
end