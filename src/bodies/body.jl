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
    prescriptions(body::AbstractBody) -> Tuple{Vararg{AbstractPrescription}}

Return the per-DOF prescription tuple — specs/data-handling/prescriptions.md
§Core Idea. Tuple length equals `phase_dof_count(body)`; position is the
local DOF index; element type is the k/u tag plus its concrete
`AbstractPrescriptionSource`.
"""
function prescriptions end

"""
    prescription_axis_state_vector(body::AbstractBody) -> SVector{T}

Return the body's current phase-state values on the axes it exposes for
prescription evaluation — specs/data-handling/prescriptions.md §Body-Side Axis
Declarations. The `SVector`'s length is body-defined: zero for rigid bodies
(no body-state axis exposed; rigid-body prescriptions are functions of time
alone), positive for bodies with intrinsic phase coordinates (e.g. an
oscillator's phase angle). Hot-path query feeding
`evaluate(source, axis_state, simulation_time)`.
"""
function prescription_axis_state_vector end

"""
    prescription_axis_bounds(body::AbstractBody) -> Tuple{Vararg{Tuple{T, T}}}

Return the physical bounds `(lower, upper)` for each exposed prescription axis.
Tuple length matches `length(prescription_axis_state_vector(body))` — empty for
rigid bodies. Used only at run-start when sampling an analytic source onto a
default grid (Pass 2 territory; unused on the hot path).
"""
function prescription_axis_bounds end

"""
    body_parameters(body::AbstractBody) -> Dict{String, Any}

Return the body's physical, constructive inputs as a TOML-compatible dictionary
— specs/data-handling/prescriptions.md §Body Parameters and Validation.
Used at run-start to gate prescription reuse and to feed `metadata.toml`.
"""
function body_parameters end

"""
    update_state!(body::AbstractBody, phase_velocity::AbstractVector, dt::Real) -> Nothing

Update body state using local phase velocity and timestep `dt`.
"""
function update_state! end
