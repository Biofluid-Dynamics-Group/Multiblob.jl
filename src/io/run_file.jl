const _BLOB_FIELDS = (:positions, :velocities, :forces)

"""
    blob_series(run_file, field) -> Array{T,3}

A blob field of a run file as a `(3, n_blobs, n_blob_frames)` array; `field` is
`:positions`, `:velocities` or `:forces`. On disk each blob frame's blobs follow
the previous frame's, the layout ParaView reads; this is the one reshape that
gives the natural array — specs/data-handling/io.md §Blob fields. `run_file` is
a path or an open `HDF5.File`.
"""
blob_series(run_file::AbstractString, field::Symbol) =
    HDF5.h5open(file -> blob_series(file, field), run_file)

function blob_series(file::HDF5.File, field::Symbol)
    field in _BLOB_FIELDS || throw(ArgumentError(
        "blob_series: $(repr(field)) is not a blob field; it is one of $(_BLOB_FIELDS).",
    ))
    path = "blobs/$(field)"
    haskey(file, path) ||
        throw(ArgumentError("blob_series: the run left out its blob $(field)."))
    n_blobs = read(HDF5.attributes(file["bodies"])["n_blobs"])
    # After a kill the data can hold a batch more than the blob time says.
    n_frames = length(file["blobs/time"])
    return reshape(file[path][:, 1:(n_blobs * n_frames)], 3, n_blobs, n_frames)
end

"""
    load_frame!(bodies, run_file, frame) -> time

Set the state of `bodies` to frame `frame` of a run file and return the frame's
time — specs/data-handling/io.md §Julia layer. Each state is restored bit for
bit through `unpack_phase_state!`, so whatever a body computes from its state
can be evaluated at every frame without having been stored. The bodies must be
the run's: as many, in the same order, each with the recorded type, float type,
phase variables and parameters. `run_file` is a path or an open `HDF5.File`;
keep the file open to replay many frames.
"""
load_frame!(bodies::Tuple, run_file::AbstractString, frame::Integer) =
    HDF5.h5open(file -> load_frame!(bodies, file, frame), run_file)

function load_frame!(bodies::Tuple, file::HDF5.File, frame::Integer)
    n_frames = length(file["time"])
    1 <= frame <= n_frames || throw(ArgumentError(
        "load_frame!: the run has $n_frames frames; asked for frame $frame.",
    ))
    _check_bodies(file, bodies, "load_frame!")
    return _load_state!(bodies, file, frame)
end

"Put frame `frame`'s state into `bodies`, known to be the run's; return its time."
function _load_state!(bodies::Tuple, file::HDF5.File, frame::Integer)
    recorded = file["bodies"]
    group_names = read(recorded["body_group"])
    members = read(recorded["body_member"])
    for (index, body) in enumerate(bodies)
        group = recorded[group_names[index]]
        unpack_phase_state!(body, group["phase_state"][:, members[index], frame], 0)
    end
    return file["time"][frame]
end

"""
    _check_bodies(file, bodies, caller) -> Nothing

Throw `ArgumentError` unless `bodies` are those the run file records: as many,
and each with the recorded body type, float type, phase variables and
parameters.
"""
function _check_bodies(file::HDF5.File, bodies::Tuple, caller::AbstractString)
    recorded = file["bodies"]
    n_bodies = read(HDF5.attributes(recorded)["n_bodies"])
    length(bodies) == n_bodies || throw(ArgumentError(
        "$caller: the run has $n_bodies bodies; got $(length(bodies)).",
    ))
    float_type = read(HDF5.attributes(file["numerics"])["float_type"])
    group_names = read(recorded["body_group"])
    members = read(recorded["body_member"])
    for (index, body) in enumerate(bodies)
        group = recorded[group_names[index]]
        body_type = string(nameof(typeof(body)))
        recorded_type = read(HDF5.attributes(group)["body_type"])
        body_type == recorded_type || throw(ArgumentError(
            "$caller: body $index is a $body_type; the run's is a $recorded_type.",
        ))
        string(eltype(body)) == float_type || throw(ArgumentError(
            "$caller: body $index computes in $(eltype(body)); the run used $float_type.",
        ))
        _same_phase_variables(group, body) || throw(ArgumentError(
            "$caller: body $index declares other phase variables than the run's.",
        ))
        _verify_body_parameters(
            _member_parameters(group["parameters"], members[index]), body_parameters(body),
            "$caller: body $index",
        )
    end
    return nothing
end

"Whether `body` declares the phase variables its group in the run file records."
function _same_phase_variables(group::HDF5.Group, body)
    description = HDF5.attributes(group)
    read(description["phase_state_names"]) == phase_state_names(body) || return false
    read(description["phase_dof_names"]) == phase_dof_names(body) || return false
    variables = group["variables"]
    for variable in phase_variables(body)
        haskey(variables, variable.name) || return false
        recorded = HDF5.attributes(variables[variable.name])
        space = variable.space
        read(recorded["space"]) == string(nameof(typeof(space))) || return false
        isequal(read(recorded["periods"]), collect(Float64, component_periods(space))) ||
            return false
    end
    return true
end
