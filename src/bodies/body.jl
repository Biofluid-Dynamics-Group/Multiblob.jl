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
    phase_variables(body::AbstractBody) -> Tuple{Vararg{PhaseVariable}}

Return the body's phase variables — each named part of its phase state with the
space it lives in — in packing order: specs/bodies/phase_variables.md
§Declaration. The state and DOF counts, the row names and the row periods derive
from this declaration (`phase_state_count`, `phase_dof_count`,
`phase_state_names`, `phase_dof_names`, `phase_state_periods`).
"""
function phase_variables end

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
        selected_local_dofs::AbstractVector{Int}
    ) -> Nothing

Accumulate the local adjoint-kinematic action into `generalised_force` from `blob_forces`,
but only for the local-DOF indices listed in `selected_local_dofs`.

The accumulate (`+=`) semantics allow multi-body superposition — specs/bodies/body.md
§Adjoint kinematics. The body interface is partition-agnostic: the caller decides
which DOF subset to compute. The saddle-point operator passes u-type indices to
build the saddle-point lower block; the post-solve generalised-force recovery
passes k-type indices to build Q_k = K_k^T Λ — theory/saddle-point/
resistance_mobility.md §3 eq. (Q_k). Implementations may return early if
`selected_local_dofs` is empty.
"""
function apply_adjoint_kinematics! end

"""
    add_elastic_generalised_force!(
        generalised_force::AbstractVector,
        body::AbstractBody
    ) -> Nothing

Accumulate (`+=`) the body's elastic generalised force
Q_elastic = -∂U/∂ψ into `generalised_force`, over **all** local DOFs —
specs/bodies/body.md §Elastic generalised force,
theory/constrained_multiblob_method.md §1.3.

Unlike `apply_adjoint_kinematics!` the action is not selective: elastic
evaluation is a closed-form function of the body's phase state and
construction parameters (never of simulation time, prescriptions, or
cross-body state), so there is no per-blob work to skip; the caller
discards entries it does not need. Called once per body per timestep
during RHS assembly and once during post-solve generalised-force
recovery (specs/solver/simulation_loop.md §3, §6) — never inside the
iterative-solve operator. Implementations must be allocation-free.

The default is a no-op: bodies without elastic energy implement nothing
and pay nothing.
"""
add_elastic_generalised_force!(::AbstractVector, ::AbstractBody) = nothing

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
    eltype(body::AbstractBody) -> Type{<:AbstractFloat}

Return the body's floating-point element type — specs/bodies/body.md
§Element type. Derived view with a default for every body: the element type
of `prescription_axis_state_vector(body)`, whose `SVector{P,T}` carries `T`
even in the zero-axis case. Conforming bodies implement nothing; consumers
(e.g. `PhysicsConfig`) need no per-body-type registration.
"""
Base.eltype(body::AbstractBody) = eltype(prescription_axis_state_vector(body))

"""
    body_parameters(body::AbstractBody) -> Dict{String, Any}

Return the body's physical, constructive inputs as a TOML-compatible dictionary
— specs/data-handling/prescriptions.md §Body Parameters and Validation.
Used at run-start to gate prescription reuse and to feed `metadata.toml`.
"""
function body_parameters end

"""
    pack_phase_state!(buffer::AbstractVector, body::AbstractBody, offset::Int) -> Int

Write `phase_state_count(body)` scalars representing the body's current phase
state into `buffer[offset + 1 : offset + phase_state_count(body)]`, in the
order of `phase_variables(body)`, returning the new offset
`offset + phase_state_count(body)`. The caller chains the returned value into
the next body's pack call — specs/bodies/body.md §Phase State Packing.
"""
function pack_phase_state! end

"""
    unpack_phase_state!(body::AbstractBody, values::AbstractVector, offset::Int) -> Int

Set the body's phase state from the `phase_state_count(body)` scalars starting
at `values[offset + 1]`, as `pack_phase_state!` writes them, and return the new
offset `offset + phase_state_count(body)` — its exact reverse: unpacking what
was packed restores the state bit for bit, so a resumed run continues from the
saved state itself — specs/bodies/body.md §Phase State Packing.
"""
function unpack_phase_state! end

"""
    update_state!(body::AbstractBody, phase_velocity::AbstractVector, dt::Real) -> Nothing

Update body state using local phase velocity and timestep `dt`.
"""
function update_state! end

"""
    body_groups(bodies::Tuple) -> Vector{Pair{String, Vector{Int}}}

A group table for which bodies share body-series arrays in the run file, as
`group name => member bodies` entries in which every body appears exactly once
— specs/data-handling/io.md §Bodies and groups. Without composite bodies every
body is its own group, named `body_<i>` after its position in `bodies`. The
composite model will supply its own table, with names such as
`ciliate_1/cilia`, and the run file's layout will not change.
"""
body_groups(bodies::Tuple) = ["body_$(index)" => [index] for index in eachindex(bodies)]
