_record_run!(
    ::_Open, file::HDF5.File, run_directory::AbstractString, settings, bodies::Tuple,
    _groups, _group_of_body, _member_of_body,
) = _check_resumable(file, run_directory, settings, bodies)

"""
    _check_resumable(file, run_directory, settings, bodies) -> Nothing

Throw `ArgumentError`, naming the difference, unless the job describes the run in
`file`: the same settings, those of `run` aside, and the same bodies, each with
the recorded type, float type, phase variables, parameters and prescriptions.
Only `t_end` may change.
"""
function _check_resumable(
    file::HDF5.File, run_directory::AbstractString, settings, bodies::Tuple,
)
    for (key, value) in settings
        key == "run" || _check_settings(file[key], value, key)
    end
    _check_bodies(file, bodies, "resume")
    for (index, body) in enumerate(bodies)
        _check_prescriptions(
            joinpath(run_directory, "prescriptions", "body_$(index).h5"), body,
            "resume: body $index",
        )
    end
    return nothing
end

"Throw `ArgumentError` unless `group` records exactly the settings tree `settings`."
function _check_settings(group, settings::AbstractDict, path::AbstractString)
    recorded = HDF5.attributes(group)
    given(key) = haskey(settings, key) && !(settings[key] isa AbstractDict)
    for key in keys(recorded)
        given(key) || throw(ArgumentError(
            "resume: the run file records $path/$key = $(repr(read(recorded[key]))); " *
            "the job gives no such setting.",
        ))
    end
    for (key, value) in settings
        name = "$path/$key"
        if value isa AbstractDict
            haskey(group, key) || throw(ArgumentError(
                "resume: the job gives settings $name, which the run file does not record.",
            ))
            _check_settings(group[key], value, name)
        else
            haskey(recorded, key) || throw(ArgumentError(
                "resume: the job gives $name = $(repr(value)), which the run file does " *
                "not record.",
            ))
            stored = read(recorded[key])
            isequal(stored, value) || throw(ArgumentError(
                "resume: $name is $(repr(stored)) in the run file; the job gives " *
                "$(repr(value)). Only t_end may change.",
            ))
        end
    end
    return nothing
end

"""
    _cut_back!(::_Open, writer) -> Nothing

Cut every dataset back to the complete frames, dropping what a kill during a
batch write left beyond them, and take up the counts where the run file leaves
them. A frame is complete once `time` and `step` hold it; a blob frame once the
ParaView index counts it.
"""
function _cut_back!(::_Open, writer::SimulationWriter)
    n_frames = min(length(writer.time.dataset), length(writer.step.dataset))
    n_blob_frames = _complete_blob_frames(writer.paraview_index, writer.blob_time)
    for buffered in (writer.time, writer.step)
        _cut!(buffered, n_frames)
    end
    for series in writer.body_series
        _cut!(series.buffered, n_frames)
    end
    diagnostics = writer.diagnostics
    for name in fieldnames(DiagnosticSeries)
        _cut!(getfield(diagnostics, name), n_frames)
    end
    _cut!(writer.blob_time, n_blob_frames)
    for series in writer.blob_series
        _cut!(series.buffered, n_blob_frames)
    end
    for colouring in writer.colouring
        _cut!(colouring.buffered, n_blob_frames)
    end
    _cut!(writer.paraview_index, n_blob_frames)

    writer.frames_written = n_frames
    writer.blob_frames_written = n_blob_frames
    writer.last_frame_step = writer.step.dataset[n_frames]
    # Whether the last frame has its blob frame too.
    last_is_blob_frame = n_blob_frames > 0 &&
        writer.blob_time.dataset[n_blob_frames] == writer.time.dataset[n_frames]
    writer.last_blob_frame_step = last_is_blob_frame ? writer.last_frame_step : -1
    return nothing
end

_complete_blob_frames(::Nothing, blob_time::BufferedDataset) = length(blob_time.dataset)
_complete_blob_frames(index::ParaViewIndex, blob_time::BufferedDataset) =
    min(length(blob_time.dataset), Int(read(index.n_steps)))

"Cut a dataset back to `frames` frames."
function _cut!(buffered::BufferedDataset, frames::Int)
    HDF5.set_extent_dims(buffered.dataset, (buffered.leading..., frames * buffered.width))
    return nothing
end

_cut!(::Nothing, ::Int) = nothing

function _cut!(index::ParaViewIndex, frames::Int)
    for table in index.tables
        _cut!(table.buffered, frames)
    end
    for zero_rows in index.topology_offsets
        _cut!(zero_rows, frames)
    end
    _set_n_steps!(index, frames)
    return nothing
end

"""
    _resume!(sim) -> Nothing

Continue the run whose run file `sim.io` reopened: the bodies take the last
frame's state, bit for bit, the clock its time and step, and the integrator its
history when the frame before is one full step earlier — one step on, and `dt`
later. A new run file holds no frame, and nothing changes.
"""
function _resume!(sim::Simulation{T}) where {T<:AbstractFloat}
    writer = sim.io
    n_frames = writer.frames_written
    n_frames == 0 && return nothing
    file = writer.file
    sim.time[] = T(_load_state!(sim.workspace.bodies, file, n_frames))
    sim.step_counter[] = writer.last_frame_step
    n_frames > 1 || return nothing
    times = writer.time.dataset[(n_frames - 1):n_frames]
    steps = writer.step.dataset[(n_frames - 1):n_frames]
    one_full_step = steps[2] - steps[1] == 1 &&
        _count_steps(T(times[1]), T(times[2]), sim.dt) == (1, false)
    one_full_step && _restore_history!(sim.integrator, file, n_frames - 1)
    return nothing
end

"Give the integrator each body's phase velocity at frame `frame`, if the run kept them."
function _restore_history!(integrator, file::HDF5.File, frame::Int)
    recorded = file["bodies"]
    group_names = read(recorded["body_group"])
    members = read(recorded["body_member"])
    for (index, name) in enumerate(group_names)
        group = recorded[name]
        haskey(group, "phase_velocities") || return nothing
        restore_history!(
            integrator, index, group["phase_velocities"][:, members[index], frame],
        )
    end
    return nothing
end
