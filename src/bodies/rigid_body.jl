"""
    RigidBody{T<:AbstractFloat, PrescribedVelocityFn, PrescribedForcesFn} <: AbstractBody

Rigid body with fixed material geometry and a 6-dimensional phase space.

Fields:
- center_position: current centre-of-mass position in the spatial frame
- orientation: current orientation as a unit quaternion
- reference_blobs: material blob positions in the body frame (immutable after construction)
- prescribed_mask: SVector{6,Bool}; true at index i means DOF i has prescribed velocity
- prescribed_velocity_fn: callable () -> SVector{6,T} for prescribed phase velocities
- prescribed_forces_fn: callable () -> SVector{6,T} for prescribed generalised forces

Phase DOF order: (v₀ₓ, v₀ᵧ, v₀ᵤ, ωₓ, ωᵧ, ωᵤ) — specs/bodies/rigid_body.md §Phase Variables.
PrescribedVelocityFn and PrescribedForcesFn are type parameters for callable fields,
enabling constant (Base.Returns) or time/phase-dependent prescriptions without sacrificing
type stability — specs/bodies/rigid_body.md §Prescribed Data.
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
    write_blob_positions!(positions, body::RigidBody, blob_range) -> Nothing

Write current spatial blob positions into the flat global array `positions`.

`positions` is a contiguous `AbstractVector{T}` of length 3N; global blob `b`
occupies flat indices 3b−2, 3b−1, 3b — specs/array-layout/array_layout.md.
"""
function write_blob_positions!(
    positions::AbstractVector,
    body::RigidBody,
    blob_range
)
    for (α, global_blob_index) in enumerate(blob_range)
        spatial_position = body.center_position +
            rotate(body.orientation, body.reference_blobs[α])
        flat_start = 3 * (global_blob_index - 1) + 1
        positions[flat_start]     = spatial_position[1]
        positions[flat_start + 1] = spatial_position[2]
        positions[flat_start + 2] = spatial_position[3]
    end
    return nothing
end

"""
    apply_kinematics!(
        blob_velocities, body::RigidBody, phase_velocity, blob_range
    ) -> Nothing

Accumulate rigid-body kinematic action into the flat global array `blob_velocities`.

Kinematic map: v^α = v₀ + ω × (x^α − x₀) — specs/bodies/rigid_body.md §Kinematic Map.
`blob_velocities` and `phase_velocity` are flat `AbstractVector{T}` arrays.
"""
function apply_kinematics!(
    blob_velocities::AbstractVector,
    body::RigidBody{T},
    phase_velocity::AbstractVector,
    blob_range
) where {T <: AbstractFloat}
    translational_velocity = SVector{3,T}(
        phase_velocity[1], phase_velocity[2], phase_velocity[3]
    )
    angular_velocity = SVector{3,T}(
        phase_velocity[4], phase_velocity[5], phase_velocity[6]
    )
    for (α, global_blob_index) in enumerate(blob_range)
        spatial_arm = rotate(body.orientation, body.reference_blobs[α])
        blob_velocity = translational_velocity + cross(angular_velocity, spatial_arm)
        flat_range = 3 * (global_blob_index - 1) + 1 : 3 * global_blob_index
        @views blob_velocities[flat_range] .+= blob_velocity
    end
    return nothing
end

"""
    apply_adjoint_kinematics!(
        generalised_force, body::RigidBody, blob_forces, blob_range
    ) -> Nothing

Accumulate adjoint-kinematic action into `generalised_force` from the flat array
`blob_forces`.

Adjoint map: F = Σλ^α, T = Σ(x^α−x₀)×λ^α — specs/bodies/rigid_body.md §Adjoint Map.
`generalised_force` is a mutable 6-element `AbstractVector{T}`; `blob_forces` is flat.
"""
function apply_adjoint_kinematics!(
    generalised_force::AbstractVector,
    body::RigidBody{T},
    blob_forces::AbstractVector,
    blob_range
) where {T <: AbstractFloat}
    for (α, global_blob_index) in enumerate(blob_range)
        flat_range = 3 * (global_blob_index - 1) + 1 : 3 * global_blob_index
        blob_force = SVector{3,T}(
            blob_forces[flat_range[1]],
            blob_forces[flat_range[2]],
            blob_forces[flat_range[3]]
        )
        spatial_arm = rotate(body.orientation, body.reference_blobs[α])
        torque = cross(spatial_arm, blob_force)
        @views generalised_force[1:3] .+= blob_force
        @views generalised_force[4:6] .+= torque
    end
    return nothing
end

"""
    prescribed_phase_mask(body::RigidBody) -> SVector{6,Bool}

Return the mask of prescribed phase velocities (true = prescribed).
"""
prescribed_phase_mask(body::RigidBody) = body.prescribed_mask

"""
    prescribed_phase_values(body::RigidBody) -> SVector{6,T}

Return the current prescribed phase-velocity values by invoking the stored callable.
"""
prescribed_phase_values(body::RigidBody) = body.prescribed_velocity_fn()

"""
    prescribed_generalised_forces(body::RigidBody) -> SVector{6,T}

Return the current prescribed generalised forces by invoking the stored callable.
"""
prescribed_generalised_forces(body::RigidBody) = body.prescribed_forces_fn()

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