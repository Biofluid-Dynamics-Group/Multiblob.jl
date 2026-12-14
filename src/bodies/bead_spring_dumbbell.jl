"""
    BeadSpringDumbbell{
        T<:AbstractFloat, Prescriptions<:NTuple{7,AbstractPrescription}
    } <: AbstractBody

Bead-spring dumbbell: two single-blob beads joined by a massless linear
spring — the first dynamical body (its elastic energy generates part of its
own generalised force) — specs/bodies/bead_spring_dumbbell.md,
theory/dynamical-bodies/bead_spring_dumbbell.md.

Fields:
- first_bead_position: current position of bead 1 in the spatial frame
- orientation: unit quaternion; the spring direction is e(q) = R(q) x̂
- spring_length: current spring length l (bead 2 sits at x₁ + l·e, derived,
  never stored)
- spring_constant, resting_length: construction-time physical parameters,
  never mutated (fields for hot-path access)
- prescriptions: per-DOF prescription tuple (length 7) —
  specs/data-handling/prescriptions.md
- parameters: physical, constructive inputs (Dict, TOML-compatible)

Phase DOF order: (v₁ₓ, v₁ᵧ, v₁ᵤ, ωₓ, ωᵧ, ωᵤ, l̇) — spec §Topology. The
`Prescriptions` type parameter carries the concrete `NTuple` element types for
hot-path specialisation, as for `RigidBody` — specs/bodies/rigid_body.md
§Type stability of the prescription tuple.
"""
mutable struct BeadSpringDumbbell{
    T<:AbstractFloat, Prescriptions<:NTuple{7,AbstractPrescription}
} <: AbstractBody
    first_bead_position::SVector{3,T}
    orientation::Orientation{T}
    spring_length::T
    spring_constant::T
    resting_length::T
    prescriptions::Prescriptions
    parameters::Dict{String,Any}
end

# Spring direction e(q) = R(q) x̂ from the stored orientation —
# specs/bodies/bead_spring_dumbbell.md §Core Idea.
function _spring_direction(body::BeadSpringDumbbell{T}) where {T<:AbstractFloat}
    return rotate(body.orientation, SVector{3,T}(one(T), zero(T), zero(T)))
end

# Minimal rotation taking the reference direction x̂ to `unit_direction`:
# the shortest-arc quaternion (1 + x̂·d, x̂×d), normalised by the `Orientation`
# constructor. The antiparallel case picks a fixed 180° rotation about ẑ —
# specs/bodies/bead_spring_dumbbell.md §Constructor.
function _orientation_from_x_axis(unit_direction::SVector{3,T}) where {T<:AbstractFloat}
    reference = SVector{3,T}(one(T), zero(T), zero(T))
    axis = cross(reference, unit_direction)
    cosine = unit_direction[1]
    if norm(axis) == zero(T)
        cosine > zero(T) && return Orientation{T}()
        return orientation_from_unit_quaternion(
            zero(T), SVector{3,T}(zero(T), zero(T), one(T)),
        )
    end
    return Orientation(one(T) + cosine, axis)
end

"""
    BeadSpringDumbbell(
        spring_constant, resting_length, first_bead_position, direction;
        initial_length = resting_length,
        prescriptions = <all-u-type zero>,
    ) -> BeadSpringDumbbell

Construct a bead-spring dumbbell — specs/bodies/bead_spring_dumbbell.md
§Constructor.

`direction` is any nonzero vector pointing from bead 1 to bead 2; the initial
orientation is the minimal rotation taking x̂ to `normalize(direction)` (the
antiparallel case picks a fixed 180° rotation about ẑ). The default
prescription tuple is all u-type zero: a free dumbbell whose motion is driven
entirely by its own elasticity. Bead overlap is *not* rejected here (backlog
A6.8); the construction-time half-space guard applies to the blobs unchanged.
"""
function BeadSpringDumbbell(
    spring_constant::T,
    resting_length::T,
    first_bead_position::SVector{3,T},
    direction::SVector{3,T};
    initial_length::T = resting_length,
    prescriptions::NTuple{7,AbstractPrescription} = ntuple(
        _ -> PrescribedGeneralisedForce(ConstantSource(zero(T))), Val(7),
    ),
) where {T<:AbstractFloat}
    spring_constant > zero(T) || throw(
        ArgumentError("spring_constant must be positive; got $spring_constant"),
    )
    resting_length > zero(T) || throw(
        ArgumentError("resting_length must be positive; got $resting_length"),
    )
    initial_length > zero(T) || throw(
        ArgumentError("initial_length must be positive; got $initial_length"),
    )
    direction_norm = norm(direction)
    direction_norm > zero(T) || throw(
        ArgumentError("direction must be a nonzero vector; got $direction"),
    )
    unit_direction = direction / direction_norm
    parameters = Dict{String,Any}(
        "kind" => "BeadSpringDumbbell",
        "spring_constant" => spring_constant,
        "resting_length" => resting_length,
        "initial_length" => initial_length,
        "direction" => [unit_direction[1], unit_direction[2], unit_direction[3]],
    )
    return BeadSpringDumbbell(
        first_bead_position,
        _orientation_from_x_axis(unit_direction),
        initial_length,
        spring_constant,
        resting_length,
        prescriptions,
        parameters,
    )
end

"""
    blob_count(::BeadSpringDumbbell) -> Int

Return 2: one blob per bead; local blob order is (bead 1, bead 2) —
specs/bodies/bead_spring_dumbbell.md §Topology.
"""
blob_count(::BeadSpringDumbbell) = 2

"""
    phase_variables(::BeadSpringDumbbell) -> Tuple

The first bead's `position` in ℝ³, the `orientation` in the rotation group and
the spring `length` in ℝ: 8 stored numbers, 7 DOFs (v₁, ω, l̇) —
specs/bodies/bead_spring_dumbbell.md §Phase State Packing,
specs/bodies/phase_variables.md.
"""
phase_variables(::BeadSpringDumbbell) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
    PhaseVariable("length", EuclideanSpace()),
)

"""
    write_blob_positions!(
        positions, body::BeadSpringDumbbell, assigned_blob_range
    ) -> Nothing

Write the two bead positions into the flat global array `positions`:
bead 1 at x₁, bead 2 at x₁ + l·e — specs/bodies/bead_spring_dumbbell.md
§Core Idea.
"""
function write_blob_positions!(
    positions::AbstractVector,
    body::BeadSpringDumbbell,
    assigned_blob_range
)
    first_blob = first(assigned_blob_range)
    second_position = body.first_bead_position +
        body.spring_length * _spring_direction(body)
    @views positions[blob_range(first_blob)] .= body.first_bead_position
    @views positions[blob_range(first_blob + 1)] .= second_position
    return nothing
end

"""
    apply_kinematics!(
        blob_velocities, body::BeadSpringDumbbell, phase_velocity,
        assigned_blob_range
    ) -> Nothing

Accumulate the dumbbell kinematic action into the flat global array
`blob_velocities`: v¹ = v₁, v² = v₁ + l (ω × e) + l̇ e —
theory/dynamical-bodies/bead_spring_dumbbell.md §3.
"""
function apply_kinematics!(
    blob_velocities::AbstractVector,
    body::BeadSpringDumbbell{T},
    phase_velocity::AbstractVector,
    assigned_blob_range
) where {T<:AbstractFloat}
    translational_velocity = SVector{3,T}(
        phase_velocity[1], phase_velocity[2], phase_velocity[3]
    )
    angular_velocity = SVector{3,T}(
        phase_velocity[4], phase_velocity[5], phase_velocity[6]
    )
    length_rate = T(phase_velocity[7])
    direction = _spring_direction(body)
    second_velocity = translational_velocity +
        body.spring_length * cross(angular_velocity, direction) +
        length_rate * direction
    first_blob = first(assigned_blob_range)
    @views blob_velocities[blob_range(first_blob)] .+= translational_velocity
    @views blob_velocities[blob_range(first_blob + 1)] .+= second_velocity
    return nothing
end

"""
    apply_adjoint_kinematics!(
        generalised_force, body::BeadSpringDumbbell, blob_forces,
        assigned_blob_range, selected_local_dofs
    ) -> Nothing

Accumulate the adjoint-kinematic action into `generalised_force`, restricted
to `selected_local_dofs`: Q₁:₃ = λ¹ + λ², Q₄:₆ = l e × λ², Q₇ = e · λ² —
theory/dynamical-bodies/bead_spring_dumbbell.md §4. Blob 1 contributes only
to the force block, so the torque/axial-only case reads blob 2's force alone
— specs/bodies/bead_spring_dumbbell.md §Adjoint Map.
"""
function apply_adjoint_kinematics!(
    generalised_force::AbstractVector,
    body::BeadSpringDumbbell{T},
    blob_forces::AbstractVector,
    assigned_blob_range,
    selected_local_dofs::AbstractVector{Int}
) where {T<:AbstractFloat}
    compute_force = any(d -> 1 <= d <= 3, selected_local_dofs)
    compute_torque = any(d -> 4 <= d <= 6, selected_local_dofs)
    compute_axial = any(d -> d == 7, selected_local_dofs)
    (compute_force || compute_torque || compute_axial) || return nothing
    first_blob = first(assigned_blob_range)
    second_force = SVector{3,T}(@view(blob_forces[blob_range(first_blob + 1)]))
    if compute_force
        first_force = SVector{3,T}(@view(blob_forces[blob_range(first_blob)]))
        @views generalised_force[1:3] .+= first_force .+ second_force
    end
    if compute_torque || compute_axial
        direction = _spring_direction(body)
        if compute_torque
            torque = body.spring_length * cross(direction, second_force)
            @views generalised_force[4:6] .+= torque
        end
        if compute_axial
            generalised_force[7] += dot(direction, second_force)
        end
    end
    return nothing
end

"""
    add_elastic_generalised_force!(
        generalised_force, body::BeadSpringDumbbell
    ) -> Nothing

Accumulate the spring's elastic generalised force: the energy
U = ½ k (l - l₀)² yields Q_elastic = (0, 0, -k (l - l₀)) on the axial DOF
alone — theory/dynamical-bodies/bead_spring_dumbbell.md §5. Entries 1:6 are
untouched (their elastic contribution is identically zero) —
specs/bodies/bead_spring_dumbbell.md §Elastic Generalised Force.
"""
function add_elastic_generalised_force!(
    generalised_force::AbstractVector, body::BeadSpringDumbbell
)
    generalised_force[7] -=
        body.spring_constant * (body.spring_length - body.resting_length)
    return nothing
end

"""
    prescriptions(body::BeadSpringDumbbell) -> NTuple{7, AbstractPrescription}

Return the body's per-DOF prescription tuple —
specs/bodies/bead_spring_dumbbell.md §Prescribed Data.
"""
prescriptions(body::BeadSpringDumbbell) = body.prescriptions

"""
    prescription_axis_state_vector(::BeadSpringDumbbell{T}) -> SVector{0, T}

The dumbbell exposes no prescription axes in this pass; its prescriptions are
functions of time alone. Exposing the spring length l as a phase-state axis
is the designated landing site for the deferred `PhaseStateAxis{j}()` support
— specs/bodies/bead_spring_dumbbell.md §Prescribed Data.
"""
prescription_axis_state_vector(::BeadSpringDumbbell{T}) where {T} = SVector{0,T}()

"""
    prescription_axis_bounds(::BeadSpringDumbbell) -> Tuple{}

Empty axis-bounds tuple matching the zero-axis declaration.
"""
prescription_axis_bounds(::BeadSpringDumbbell) = ()

"""
    body_parameters(body::BeadSpringDumbbell) -> Dict{String, Any}

Return the body's stored physical-parameter dictionary —
specs/data-handling/prescriptions.md §Body Parameters and Validation.
"""
body_parameters(body::BeadSpringDumbbell) = body.parameters

"""
    pack_phase_state!(buffer, body::BeadSpringDumbbell, offset) -> Int

Pack the dumbbell's phase state into a flat buffer starting at `offset + 1`:
indices 1:3 receive `first_bead_position`, index 4 `orientation.q0`, indices
5:7 `orientation.qv`, index 8 `spring_length`. Returns `offset + 8` —
specs/bodies/bead_spring_dumbbell.md §Phase State Packing.
"""
function pack_phase_state!(
    buffer::AbstractVector, body::BeadSpringDumbbell, offset::Int
)
    buffer[offset + 1] = body.first_bead_position[1]
    buffer[offset + 2] = body.first_bead_position[2]
    buffer[offset + 3] = body.first_bead_position[3]
    buffer[offset + 4] = body.orientation.q0
    buffer[offset + 5] = body.orientation.qv[1]
    buffer[offset + 6] = body.orientation.qv[2]
    buffer[offset + 7] = body.orientation.qv[3]
    buffer[offset + 8] = body.spring_length
    return offset + 8
end

"""
    unpack_phase_state!(body::BeadSpringDumbbell, values, offset) -> Int

Set `first_bead_position`, `orientation` and `spring_length` from the 8 scalars
`pack_phase_state!` writes, starting at `values[offset + 1]`; returns
`offset + 8` — specs/bodies/bead_spring_dumbbell.md §Phase State Packing. The
orientation keeps its four stored numbers exactly
(`orientation_from_unit_quaternion`), as for the rigid body.
"""
function unpack_phase_state!(
    body::BeadSpringDumbbell{T}, values::AbstractVector, offset::Int,
) where {T<:AbstractFloat}
    body.first_bead_position = SVector{3,T}(
        values[offset + 1], values[offset + 2], values[offset + 3],
    )
    body.orientation = orientation_from_unit_quaternion(
        T(values[offset + 4]),
        SVector{3,T}(values[offset + 5], values[offset + 6], values[offset + 7]),
    )
    body.spring_length = T(values[offset + 8])
    return offset + 8
end

"""
    update_state!(body::BeadSpringDumbbell, phase_velocity, dt) -> Nothing

Advance the dumbbell state by `dt`: explicit Euler on `first_bead_position`
(DOFs 1:3) and `spring_length` (DOF 7); quaternion Lie-algebra exponential-map
update on `orientation` (DOFs 4:6), identical to the rigid body —
theory/quaternions/quaternion_time_integration.md §4.2. No spin-gauge
projection is applied to ω: the spin component is unobservable and stays at
round-off plus an O(Δt²)-per-step geometric residue —
theory/dynamical-bodies/bead_spring_dumbbell.md §6.
"""
function update_state!(
    body::BeadSpringDumbbell{T}, phase_velocity::AbstractVector, dt::Real
) where {T<:AbstractFloat}
    translational_velocity = SVector{3,T}(
        phase_velocity[1], phase_velocity[2], phase_velocity[3]
    )
    angular_velocity = SVector{3,T}(
        phase_velocity[4], phase_velocity[5], phase_velocity[6]
    )
    body.first_bead_position =
        body.first_bead_position + T(dt) * translational_velocity
    rotation_increment = orientation_exp(T(dt) * angular_velocity)
    body.orientation = rotation_increment * body.orientation
    body.spring_length = body.spring_length + T(dt) * T(phase_velocity[7])
    return nothing
end
