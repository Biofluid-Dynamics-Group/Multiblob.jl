"""
    RigidBody{
        T<:AbstractFloat, Prescriptions<:NTuple{6,AbstractPrescription}
    } <: AbstractBody

Rigid body with fixed material geometry and a 6-dimensional phase space.

Fields:
- centre_position: current position of the reference point x₀ (the body-frame origin)
  in the spatial frame
- orientation: current orientation as a unit quaternion
- reference_blobs: material blob positions in the body frame (immutable after construction)
- prescriptions: per-DOF prescription tuple (length 6) —
specs/data-handling/prescriptions.md
- parameters: physical, constructive inputs (Dict, TOML-compatible) used at run-start
  to gate prescription reuse and to feed `metadata.toml` — empty for direct `RigidBody`
  construction (no portable reuse), populated by the constructor

Phase DOF order: (v₀ₓ, v₀ᵧ, v₀ᵤ, ωₓ, ωᵧ, ωᵤ) — specs/bodies/rigid_body.md §Phase Variables.
The `Prescriptions` type parameter carries the concrete `NTuple` element types so that
tuple iteration inside the solver's hot path is fully specialised and allocation-free
— specs/bodies/rigid_body.md §Type Stability. Direct `RigidBody` construction with an
arbitrary reference-blob array has no portable parameter representation; reuse across
runs must go through subtype-aware constructor.
"""
mutable struct RigidBody{
    T<:AbstractFloat, Prescriptions<:NTuple{6,AbstractPrescription}
} <: AbstractBody
    centre_position::SVector{3,T}
    orientation::Orientation{T}
    reference_blobs::Vector{SVector{3,T}}
    prescriptions::Prescriptions
    parameters::Dict{String,Any}
end

"""
    RigidBody(
        centre_position, orientation, reference_blobs, prescriptions
    ) -> RigidBody

Convenience constructor that initialises `parameters` to an empty dictionary —
direct `RigidBody` construction is not reusable across runs.
"""
function RigidBody(
    centre_position::SVector{3,T},
    orientation::Orientation{T},
    reference_blobs::Vector{SVector{3,T}},
    prescriptions::NTuple{6,AbstractPrescription}
) where {T<:AbstractFloat}
    return RigidBody(
        centre_position, orientation, reference_blobs, prescriptions, Dict{String,Any}()
    )
end

"""
    blob_count(body::RigidBody) -> Int

Return the number of blobs owned by `body`.
"""
blob_count(body::RigidBody) = length(body.reference_blobs)

"""
    phase_variables(::RigidBody) -> Tuple

The reference point's `position` in ℝ³ and the `orientation` in the rotation
group: 7 stored numbers, 6 DOFs (v₀, ω) — specs/bodies/rigid_body.md §Phase
State Packing, specs/bodies/phase_variables.md.
"""
phase_variables(::RigidBody) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
)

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
        spatial_position = body.centre_position +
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
        assigned_blob_range, selected_local_dofs
    ) -> Nothing

Accumulate the adjoint-kinematic action into `generalised_force` from the flat array
`blob_forces`, restricted to the local-DOF indices listed in `selected_local_dofs`.

Adjoint map: F = Σλ^α (DOFs 1:3), T = Σ(x^α-x₀)×λ^α (DOFs 4:6) —
specs/bodies/rigid_body.md §Adjoint Map. The two 3-vector blocks are computed
independently: the function skips the force sum when no selected DOF lies in 1:3
and skips the torque sum when no selected DOF lies in 4:6, so mixed-DOF problems
do not pay for entries the caller would discard.
"""
function apply_adjoint_kinematics!(
    generalised_force::AbstractVector,
    body::RigidBody{T},
    blob_forces::AbstractVector,
    assigned_blob_range,
    selected_local_dofs::AbstractVector{Int}
) where {T <: AbstractFloat}
    compute_force = any(d -> 1 <= d <= 3, selected_local_dofs)
    compute_torque = any(d -> 4 <= d <= 6, selected_local_dofs)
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
    prescriptions(body::RigidBody) -> NTuple{6, AbstractPrescription}

Return the body's per-DOF prescription tuple — specs/data-handling/prescriptions.md
§Core Idea.
"""
prescriptions(body::RigidBody) = body.prescriptions

"""
    prescription_axis_state_vector(::RigidBody{T}) -> SVector{0, T}

Rigid bodies expose no phase-state axes for prescription evaluation —
specs/bodies/rigid_body.md §Prescription Axes.
"""
prescription_axis_state_vector(::RigidBody{T}) where {T} = SVector{0,T}()

"""
    prescription_axis_bounds(::RigidBody) -> Tuple{}

Empty axis-bounds tuple matching the zero-axis declaration.
"""
prescription_axis_bounds(::RigidBody) = ()

"""
    body_parameters(body::RigidBody) -> Dict{String, Any}

Return the body's stored physical-parameter dictionary —
specs/data-handling/prescriptions.md §Body Parameters and Validation.
"""
body_parameters(body::RigidBody) = body.parameters

"""
    pack_phase_state!(buffer, body::RigidBody, offset) -> Int

Pack the rigid body's phase state into a flat buffer starting at `offset + 1`:
indices 1:3 receive `centre_position`, index 4 receives `orientation.q0`,
indices 5:7 receive `orientation.qv`. Returns `offset + 7` —
specs/bodies/rigid_body.md §Phase State Packing.
"""
function pack_phase_state!(
    buffer::AbstractVector, body::RigidBody, offset::Int
)
    buffer[offset + 1] = body.centre_position[1]
    buffer[offset + 2] = body.centre_position[2]
    buffer[offset + 3] = body.centre_position[3]
    buffer[offset + 4] = body.orientation.q0
    buffer[offset + 5] = body.orientation.qv[1]
    buffer[offset + 6] = body.orientation.qv[2]
    buffer[offset + 7] = body.orientation.qv[3]
    return offset + 7
end

"""
    unpack_phase_state!(body::RigidBody, values, offset) -> Int

Set `centre_position` from `values[offset + 1 : offset + 3]` and `orientation`
from the quaternion in `values[offset + 4 : offset + 7]`, the reverse of
`pack_phase_state!`; returns `offset + 7` — specs/bodies/rigid_body.md §Phase
State Packing. The orientation is rebuilt with `orientation_from_unit_quaternion`,
which keeps the four stored numbers as they are; `Orientation(q0, qv)` would
renormalise them and change the last digits of a restored state.
"""
function unpack_phase_state!(
    body::RigidBody{T}, values::AbstractVector, offset::Int,
) where {T<:AbstractFloat}
    body.centre_position = SVector{3,T}(
        values[offset + 1], values[offset + 2], values[offset + 3],
    )
    body.orientation = orientation_from_unit_quaternion(
        T(values[offset + 4]),
        SVector{3,T}(values[offset + 5], values[offset + 6], values[offset + 7]),
    )
    return offset + 7
end

"""
    update_state!(body::RigidBody, phase_velocity, dt) -> Nothing

Update body position and orientation using `phase_velocity` and timestep `dt`.

Translational update: explicit Euler on centre_position.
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
    body.centre_position = body.centre_position + T(dt) * translational_velocity
    rotation_increment = orientation_exp(T(dt) * angular_velocity)
    body.orientation = rotation_increment * body.orientation
    return nothing
end
