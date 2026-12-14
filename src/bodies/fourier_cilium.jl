"""
    Cilium{T<:AbstractFloat, Beat, Prescriptions<:NTuple{1,AbstractPrescription}}
        <: AbstractBody

Prescribed-shape cilium: a filament attached to a surface whose body-frame shape
is supplied by a `Beat` as a function of a single scalar phase `ψ` — the body
used for the Fulford & Blake beat — specs/bodies/fourier_cilium.md §Cilium,
theory/cilia/fourier_beat_cilium.md.

Fields:
- base_position: spatial attachment point x₀ (fixed)
- orientation: fixed attachment rotation R = R(q₀) (fixed)
- filament_length: L (fixed)
- phase: ψ, the evolving state, stored unwrapped
- beat: the shape provider (a `FourierTypeBeat`); knows nothing of attachment
- node_coordinates: fixed material coordinates s̃ₙ, base skipped (fixed)
- prescriptions: per-DOF prescription tuple (length 1)
- parameters: physical, constructive inputs (Dict, TOML-compatible)

Only `phase` mutates. `Cilium` is parametrised on the concrete `Beat` type so the
beat field carries no abstraction cost; the body owns attachment, discretisation,
prescription/axis machinery, and state update, while the beat owns only shape —
specs/bodies/fourier_cilium.md §Module Split. The `Prescriptions` type parameter
carries the concrete single-element `NTuple` type for hot-path specialisation.
"""
mutable struct Cilium{
    T<:AbstractFloat, Beat, Prescriptions<:NTuple{1,AbstractPrescription}
} <: AbstractBody
    base_position::SVector{3,T}
    orientation::Orientation{T}
    filament_length::T
    phase::T
    beat::Beat
    node_coordinates::Vector{T}
    prescriptions::Prescriptions
    parameters::Dict{String,Any}
end

"""
    Cilium(
        beat, filament_length, base_position, surface_normal, stroke_direction,
        num_blobs;
        reference_phase = 0, initial_phase = 0,
        prescriptions = (PrescribedGeneralisedForce(ConstantSource(zero(T))),),
    ) -> Cilium

Construct a cilium — specs/bodies/fourier_cilium.md §Constructor. `T` is the
beat's element type; `filament_length`, `base_position`, `surface_normal`, and
`stroke_direction` must share it.

`num_blobs` is the number of blobs placed *on the filament* (the base node
`s̃ = 0` is skipped). Nodes are the fixed material coordinates solving the
equal-arclength condition at `reference_phase` (theory note §4), obtained from
the beat — the body stays beat-agnostic. `surface_normal` and `stroke_direction`
build the fixed attachment rotation: the beat's normal axis X₂ maps to the
normalised `surface_normal` n̂, its stroke axis X₁ maps to the component of
`stroke_direction` orthogonal to n̂ (normalised) t̂, and the third axis is
t̂ × n̂. The default prescription is a single u-type zero (a passive, undriven
cilium).

Validation (`ArgumentError`): `filament_length > 0`, `num_blobs ≥ 1`,
`norm(surface_normal) > 0`, and `stroke_direction` not parallel to
`surface_normal`. Wall clearance is left to the mobility's construction-time
guard.
"""
function Cilium(
    beat::FourierTypeBeat{M0,N1,T},
    filament_length::T,
    base_position::SVector{3,T},
    surface_normal::SVector{3,T},
    stroke_direction::SVector{3,T},
    num_blobs::Integer;
    reference_phase::Real = zero(T),
    initial_phase::Real = zero(T),
    prescriptions::NTuple{1,AbstractPrescription} = (
        PrescribedGeneralisedForce(ConstantSource(zero(T))),
    ),
) where {M0,N1,T<:AbstractFloat}
    filament_length > zero(T) ||
        throw(ArgumentError("filament_length must be positive; got $filament_length"))
    num_blobs >= 1 ||
        throw(ArgumentError("num_blobs must be ≥ 1; got $num_blobs"))
    normal_norm = norm(surface_normal)
    normal_norm > zero(T) ||
        throw(ArgumentError("surface_normal must be a nonzero vector; got $surface_normal"))
    normal_axis = surface_normal / normal_norm
    stroke_in_plane = stroke_direction - dot(stroke_direction, normal_axis) * normal_axis
    stroke_norm = norm(stroke_in_plane)
    stroke_norm > zero(T) || throw(ArgumentError(
        "stroke_direction must not be parallel to surface_normal; got " *
        "stroke_direction = $stroke_direction, surface_normal = $surface_normal",
    ))
    stroke_axis = stroke_in_plane / stroke_norm
    orientation = orientation_from_frame(
        hcat(stroke_axis, normal_axis, cross(stroke_axis, normal_axis)),
    )
    node_coordinates = equal_arclength_nodes(beat, reference_phase, num_blobs)

    parameters = Dict{String,Any}(
        "kind" => "Cilium",
        "filament_length" => filament_length,
        "num_blobs" => Int(num_blobs),
        "reference_phase" => T(reference_phase),
        "base_position" => collect(base_position),
        "surface_normal" => collect(normal_axis),
        "stroke_direction" => collect(stroke_axis),
    )
    merge!(parameters, beat_parameters(beat))

    return Cilium(
        base_position,
        orientation,
        filament_length,
        T(initial_phase),
        beat,
        node_coordinates,
        prescriptions,
        parameters,
    )
end

"""
    blob_count(body::Cilium) -> Int

Return the number of retained filament blobs — the base node is skipped
(specs/bodies/fourier_cilium.md §Topology).
"""
blob_count(body::Cilium) = length(body.node_coordinates)

"""
    phase_variables(::Cilium{T}) -> Tuple

The beat `phase`, an angle of period 2π stored unwrapped: one stored number, one
DOF (ψ̇) — specs/bodies/fourier_cilium.md §Phase State Packing,
specs/bodies/phase_variables.md.
"""
phase_variables(::Cilium{T}) where {T} = (PhaseVariable("phase", Circle(T(2π))),)

"""
    write_blob_positions!(positions, body::Cilium, assigned_blob_range) -> Nothing

Write each node's spatial position xⁿ = x₀ + L R ξ̂(s̃ₙ, ψ) into the flat global
array `positions`, overwriting the body's range — specs/bodies/fourier_cilium.md
§Geometry, theory/cilia/fourier_beat_cilium.md §2.
"""
function write_blob_positions!(
    positions::AbstractVector,
    body::Cilium{T},
    assigned_blob_range,
) where {T<:AbstractFloat}
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        reference = beat_reference_position(body.beat, body.node_coordinates[α], body.phase)
        spatial_position = body.base_position +
            body.filament_length * rotate(body.orientation, reference)
        @views positions[blob_range(global_blob_index)] .= spatial_position
    end
    return nothing
end

"""
    apply_kinematics!(
        blob_velocities, body::Cilium, phase_velocity, assigned_blob_range
    ) -> Nothing

Accumulate the cilium kinematic action vⁿ = L R (∂ξ̂/∂ψ)(s̃ₙ, ψ) ψ̇ into the flat
global array `blob_velocities` — specs/bodies/fourier_cilium.md §Kinematic Map,
theory/cilia/fourier_beat_cilium.md §3.
"""
function apply_kinematics!(
    blob_velocities::AbstractVector,
    body::Cilium{T},
    phase_velocity::AbstractVector,
    assigned_blob_range,
) where {T<:AbstractFloat}
    phase_rate = T(phase_velocity[1])
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        gradient = beat_phase_gradient(body.beat, body.node_coordinates[α], body.phase)
        blob_velocity = body.filament_length *
            rotate(body.orientation, gradient) * phase_rate
        @views blob_velocities[blob_range(global_blob_index)] .+= blob_velocity
    end
    return nothing
end

"""
    apply_adjoint_kinematics!(
        generalised_force, body::Cilium, blob_forces, assigned_blob_range,
        selected_local_dofs
    ) -> Nothing

Accumulate the scalar generalised force Q = Σₙ K(s̃ₙ, ψ) · λⁿ, with
K = L R ∂ξ̂/∂ψ, into `generalised_force[1]` — specs/bodies/fourier_cilium.md
§Adjoint Map. The body has a single local DOF, so the action returns early when
`selected_local_dofs` is empty and otherwise computes the one scalar.
"""
function apply_adjoint_kinematics!(
    generalised_force::AbstractVector,
    body::Cilium{T},
    blob_forces::AbstractVector,
    assigned_blob_range,
    selected_local_dofs::AbstractVector{Int},
) where {T<:AbstractFloat}
    isempty(selected_local_dofs) && return nothing
    generalised_force_scalar = zero(T)
    for (α, global_blob_index) in enumerate(assigned_blob_range)
        gradient = beat_phase_gradient(body.beat, body.node_coordinates[α], body.phase)
        kinematic = body.filament_length * rotate(body.orientation, gradient)
        blob_force = SVector{3,T}(@view(blob_forces[blob_range(global_blob_index)]))
        generalised_force_scalar += dot(kinematic, blob_force)
    end
    generalised_force[1] += generalised_force_scalar
    return nothing
end

"""
    prescriptions(body::Cilium) -> NTuple{1, AbstractPrescription}

Return the body's per-DOF prescription tuple —
specs/bodies/fourier_cilium.md §Prescribed Data.
"""
prescriptions(body::Cilium) = body.prescriptions

"""
    prescription_axis_state_vector(body::Cilium{T}) -> SVector{1, T}

Return the phase wrapped into [0, 2π) — the hot-path query fed to `evaluate` so a
phase-axis source stays in-grid even though the stored phase grows unbounded —
specs/bodies/fourier_cilium.md §Prescribed Data.
"""
prescription_axis_state_vector(body::Cilium{T}) where {T} =
    SVector{1,T}(mod2pi(body.phase))

"""
    prescription_axis_bounds(::Cilium{T}) -> Tuple{Tuple{T, T}}

Return the phase axis physical range [0, 2π) —
specs/bodies/fourier_cilium.md §Prescribed Data.
"""
prescription_axis_bounds(::Cilium{T}) where {T} = ((zero(T), T(2π)),)

"""
    body_parameters(body::Cilium) -> Dict{String, Any}

Return the body's stored physical-parameter dictionary —
specs/bodies/fourier_cilium.md §Body Parameters.
"""
body_parameters(body::Cilium) = body.parameters

"""
    pack_phase_state!(buffer, body::Cilium, offset) -> Int

Pack the unwrapped phase ψ into `buffer[offset + 1]` and return `offset + 1` —
specs/bodies/fourier_cilium.md §Phase State Packing. The running phase (not the
wrapped value) is the informative quantity for downstream analysis.
"""
function pack_phase_state!(buffer::AbstractVector, body::Cilium, offset::Int)
    buffer[offset + 1] = body.phase
    return offset + 1
end

"""
    unpack_phase_state!(body::Cilium, values, offset) -> Int

Set the unwrapped phase ψ from `values[offset + 1]` and return `offset + 1`, the
reverse of `pack_phase_state!` — specs/bodies/fourier_cilium.md §Phase State
Packing.
"""
function unpack_phase_state!(
    body::Cilium{T}, values::AbstractVector, offset::Int,
) where {T<:AbstractFloat}
    body.phase = T(values[offset + 1])
    return offset + 1
end

"""
    update_state!(body::Cilium, phase_velocity, dt) -> Nothing

Advance the scalar phase on its flat manifold: ψ ← ψ + Δt ψ̇ —
specs/bodies/fourier_cilium.md §State Update. The phase is left unwrapped;
wrapping to [0, 2π) is applied only by `prescription_axis_state_vector`.
"""
function update_state!(
    body::Cilium{T}, phase_velocity::AbstractVector, dt::Real,
) where {T<:AbstractFloat}
    body.phase = body.phase + T(dt) * T(phase_velocity[1])
    return nothing
end
