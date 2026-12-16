"""
    _check_group_table(groups, bodies) -> (group_of_body, member_of_body)

Check that every body is in exactly one group and that the members of a group
have the same body type and phase variables, which their shared arrays need.
Return each body's group (an index into `groups`) and its member index there.
"""
function _check_group_table(groups::Vector{Pair{String,Vector{Int}}}, bodies::Tuple)
    n_bodies = length(bodies)
    group_of_body = zeros(Int, n_bodies)
    member_of_body = zeros(Int, n_bodies)
    for (group_index, (name, members)) in enumerate(groups)
        isempty(members) && throw(ArgumentError("Group $(repr(name)) has no members."))
        for (member, body) in enumerate(members)
            1 <= body <= n_bodies || throw(ArgumentError(
                "Group $(repr(name)) lists body $body; there are $n_bodies bodies.",
            ))
            group_of_body[body] == 0 || throw(ArgumentError(
                "Body $body is in more than one group.",
            ))
            group_of_body[body] = group_index
            member_of_body[body] = member
            reference = bodies[first(members)]
            nameof(typeof(bodies[body])) == nameof(typeof(reference)) &&
                phase_variables(bodies[body]) == phase_variables(reference) ||
                throw(ArgumentError(
                    "The members of group $(repr(name)) must have the same body type " *
                    "and phase variables; body $body differs from body $(first(members)).",
                ))
        end
    end
    unassigned = findfirst(iszero, group_of_body)
    unassigned === nothing ||
        throw(ArgumentError("Body $unassigned is in no group of the group table."))
    return group_of_body, member_of_body
end

"Each body's rows in the packed phase state of all bodies."
function _phase_state_ranges(bodies::Tuple)
    ranges = UnitRange{Int}[]
    offset = 0
    for body in bodies
        count = phase_state_count(body)
        push!(ranges, (offset + 1):(offset + count))
        offset += count
    end
    return ranges
end

"""
    _bodies_part!(layout, file, workspace, groups, ...) -> Vector{GatheredSeries}

The body-to-group table, and per group its description, what of each member
does not change in time, and the body series, whose frames are gathered from
the packed phase state and the workspace's phase-velocity and generalised-force
arrays; created for a new run, opened to resume one (`layout`). The gathers are
what make the file independent of how the solver stores its bodies.
"""
function _bodies_part!(
    layout, file::HDF5.File, workspace::SystemWorkspace{T}, groups, group_of_body,
    member_of_body, exclude::Tuple, phase_state::Vector{T},
    state_ranges::Vector{UnitRange{Int}}, capacity::Int,
) where {T<:AbstractFloat}
    bodies = workspace.bodies
    bodies_group = _group(layout, file, "bodies")
    _once(layout) do
        HDF5.attributes(bodies_group)["n_bodies"] = length(bodies)
        HDF5.attributes(bodies_group)["n_blobs"] = workspace.n_blobs
        bodies_group["body_group"] = [first(groups[index]) for index in group_of_body]
        bodies_group["body_member"] = member_of_body
    end

    series = GatheredSeries{T,2}[]
    for (name, members) in groups
        group = _group(layout, bodies_group, name)
        reference = bodies[first(members)]
        _once(layout) do
            _write_group_description!(group, reference)
            _write_member_data!(group, name, bodies, members, workspace)
        end
        n_members = length(members)
        push!(series, GatheredSeries(
            BufferedDataset(
                layout, group, "phase_state", T,
                (phase_state_count(reference), n_members), 1, capacity,
            ),
            phase_state, state_ranges[members],
        ))
        for (part, source) in (
            (:phase_velocities, workspace.assembled_phase_velocities),
            (:generalised_forces, workspace.assembled_generalised_forces),
        )
            part in exclude && continue
            push!(series, GatheredSeries(
                BufferedDataset(
                    layout, group, String(part), T,
                    (phase_dof_count(reference), n_members), 1, capacity,
                ),
                source, workspace.body_phase_ranges[members],
            ))
        end
    end
    return series
end

"The group's body type, row names and phase variables, from one member."
function _write_group_description!(group::HDF5.Group, body)
    attributes = HDF5.attributes(group)
    attributes["body_type"] = string(nameof(typeof(body)))
    attributes["phase_state_names"] = phase_state_names(body)
    attributes["phase_dof_names"] = phase_dof_names(body)
    variables = HDF5.create_group(group, "variables")
    state_row = 0
    dof_row = 0
    for variable in phase_variables(body)
        name, space = variable.name, variable.space
        state_names = [_row_name(name, label) for label in component_labels(space)]
        dof_names = [_row_name(name, label) for label in dof_labels(space)]
        description = HDF5.attributes(HDF5.create_group(variables, name))
        description["space"] = string(nameof(typeof(space)))
        description["periods"] = collect(Float64, component_periods(space))
        description["state_rows"] = [state_row + 1, state_row + length(state_names)]
        description["dof_rows"] = [dof_row + 1, dof_row + length(dof_names)]
        description["state_names"] = state_names
        description["dof_names"] = dof_names
        state_row += length(state_names)
        dof_row += length(dof_names)
    end
    return nothing
end

_prescription_role(::PrescribedPhaseVelocity) = "phase_velocity"
_prescription_role(::PrescribedGeneralisedForce) = "generalised_force"

"What does not change in time, one column per member: roles, blob ranges, parameters."
function _write_member_data!(
    group::HDF5.Group, group_name::AbstractString, bodies::Tuple, members::Vector{Int},
    workspace,
)
    roles = [
        _prescription_role(prescription)
        for body in members for prescription in prescriptions(bodies[body])
    ]
    group["dof_prescription"] = reshape(roles, :, length(members))
    group["body_index"] = members
    group["blob_first"] = [first(workspace.body_blob_ranges[body]) for body in members]
    group["blob_count"] = [length(workspace.body_blob_ranges[body]) for body in members]

    parameters_group = HDF5.create_group(group, "parameters")
    member_parameters = [body_parameters(bodies[body]) for body in members]
    for key in keys(first(member_parameters))
        values = [parameters[key] for parameters in member_parameters]
        parameters_group[key] = _member_columns(group_name, key, values)
    end
    return nothing
end

"""
    _member_columns(group_name, key, values) -> Array

One column per member: a scalar parameter gives an `(M,)` array, a vector of
length `L` an `(L, M)` array. Datasets rather than attributes, because in the
oldest HDF5 format one attribute holds at most 64 KB.
"""
function _member_columns(group_name::AbstractString, key::AbstractString, values::Vector)
    if all(value -> value isa AbstractVector, values)
        allequal(length.(values)) && return stack(values)
    elseif !any(value -> value isa AbstractVector, values)
        columns = identity.(values)
        isconcretetype(eltype(columns)) && return columns
    end
    throw(ArgumentError(
        "The members of group $(repr(group_name)) report parameter $(repr(key)) in " *
        "different shapes or types, so it cannot be one dataset.",
    ))
end

"""
    _member_parameters(parameters::HDF5.Group, member) -> Dict{String, Any}

One member's `body_parameters` as recorded: the reverse of `_member_columns`.
"""
function _member_parameters(parameters::HDF5.Group, member::Int)
    recorded = Dict{String,Any}()
    for key in keys(parameters)
        columns = read(parameters[key])
        recorded[key] = ndims(columns) == 1 ? columns[member] : columns[:, member]
    end
    return recorded
end
