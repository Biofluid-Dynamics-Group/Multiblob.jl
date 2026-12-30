const _RUN_FILE_NAME = "simulation.vtkhdf"

# A batch is written when its buffers are full, which they are at about this many
# bytes of frames (at least one frame), or when its oldest frame is this old —
# specs/data-handling/io.md §Batches.
const _BATCH_BYTES = 1024 * 1024
const _BATCH_AGE_NS = 1_000_000_000

"""
    DiagnosticSeries

The datasets of `/diagnostics`: per frame, over the steps since the previous
frame — specs/data-handling/io.md §Diagnostics.
"""
struct DiagnosticSeries
    steps::BufferedDataset{Int64,0}
    solver_iterations::BufferedDataset{Int64,0}
    solver_residual_max::BufferedDataset{Float64,0}
    unconverged_steps::BufferedDataset{Int64,0}
    mobility_seconds::BufferedDataset{Float64,0}
    step_seconds::BufferedDataset{Float64,0}
    write_seconds::BufferedDataset{Float64,0}
end

function DiagnosticSeries(layout, parent, capacity::Int)
    series(name, E) = BufferedDataset(layout, parent, name, E, (), 1, capacity)
    return DiagnosticSeries(
        series("steps", Int64), series("solver_iterations", Int64),
        series("solver_residual_max", Float64), series("unconverged_steps", Int64),
        series("mobility_seconds", Float64), series("step_seconds", Float64),
        series("write_seconds", Float64),
    )
end

"The steps since the last frame, summed (the residual: its maximum)."
mutable struct StepWindow
    steps::Int
    solver_iterations::Int
    solver_residual_max::Float64
    unconverged_steps::Int
    mobility_seconds::Float64
    step_seconds::Float64
    write_seconds::Float64
end

StepWindow() = StepWindow(0, 0, 0.0, 0, 0.0, 0.0, 0.0)

function _record_step!(window::StepWindow, metrics)
    window.steps += 1
    window.solver_iterations += metrics.solver_iterations
    # A comparison with NaN is false, so a residual that is not a number leaves the
    # maximum alone; its step counts as unconverged.
    residual = Float64(metrics.solver_residual)
    residual > window.solver_residual_max && (window.solver_residual_max = residual)
    window.unconverged_steps += !metrics.solver_converged
    window.mobility_seconds += metrics.mobility_wall_clock_seconds
    window.step_seconds += metrics.total_wall_clock_seconds
    return nothing
end

function _capture!(diagnostics::DiagnosticSeries, window::StepWindow, slot::Int)
    diagnostics.steps.buffer[slot] = window.steps
    diagnostics.solver_iterations.buffer[slot] = window.solver_iterations
    diagnostics.solver_residual_max.buffer[slot] = window.solver_residual_max
    diagnostics.unconverged_steps.buffer[slot] = window.unconverged_steps
    diagnostics.mobility_seconds.buffer[slot] = window.mobility_seconds
    diagnostics.step_seconds.buffer[slot] = window.step_seconds
    diagnostics.write_seconds.buffer[slot] = window.write_seconds
    window.steps = 0
    window.solver_iterations = 0
    window.solver_residual_max = 0.0
    window.unconverged_steps = 0
    window.mobility_seconds = 0.0
    window.step_seconds = 0.0
    window.write_seconds = 0.0
    return nothing
end

function _write_frames!(diagnostics::DiagnosticSeries, frames_before::Int, n::Int)
    _write_frames!(diagnostics.steps, frames_before, n)
    _write_frames!(diagnostics.solver_iterations, frames_before, n)
    _write_frames!(diagnostics.solver_residual_max, frames_before, n)
    _write_frames!(diagnostics.unconverged_steps, frames_before, n)
    _write_frames!(diagnostics.mobility_seconds, frames_before, n)
    _write_frames!(diagnostics.step_seconds, frames_before, n)
    _write_frames!(diagnostics.write_seconds, frames_before, n)
    return nothing
end

"""
    SimulationWriter{T,WS,Index}

The open run file of a simulation and everything that writes to it —
specs/data-handling/io.md. Built once, from the configuration the run file
records and the workspace whose arrays are the source of every frame; every
group and dataset is created then, and writing only extends and assigns.

Two series of snapshots are kept. A *frame* — time, step, every group's body
series and the diagnostics — is taken every `stride` steps; a *blob frame* — the
blob fields and colouring arrays — every `blob_stride` steps. Both are copied
into buffers and reach the file in batches: when a buffer is full, when the
oldest buffered frame is a second old (checked every step), and on `flush` and
`close`. `Index` is `ParaViewIndex`, or `Nothing` when blob positions are left
out.
"""
mutable struct SimulationWriter{T<:AbstractFloat,WS<:SystemWorkspace{T},Index}
    run_directory::String
    file::HDF5.File
    workspace::WS
    stride::Int
    blob_stride::Int

    # Frames.
    time::BufferedDataset{Float64,0}
    step::BufferedDataset{Int64,0}
    body_series::Vector{GatheredSeries{T,2}}
    diagnostics::DiagnosticSeries
    window::StepWindow
    # Every body's packed phase state, refreshed before each capture.
    phase_state::Vector{T}

    # Blob frames.
    blob_time::BufferedDataset{Float64,0}
    blob_series::Vector{GatheredSeries{T,1}}
    colouring::Vector{ColouringSeries}
    paraview_index::Index

    # Batches.
    frame_capacity::Int
    blob_frame_capacity::Int
    frames_buffered::Int
    frames_written::Int
    blob_frames_buffered::Int
    blob_frames_written::Int
    batch_started_ns::UInt64
    last_frame_step::Int
    last_blob_frame_step::Int

    # The run's history: `run/@status`, `run/@finished` and `run/launches`.
    run_group::HDF5.Group
    launches::HDF5.Group

    # Time spent in the writer. It lives here, on the component being measured,
    # not on the solver workspace.
    write_wall_clock_ns::UInt64
end

"""
    SimulationWriter(
        io_config, physics, solver, time_config, workspace;
        groups = body_groups(workspace.bodies),
    ) -> SimulationWriter

Create the run directory and the run file, record the settings (and copy them
into `metadata.toml`), and create every group and dataset the run will write.
`groups` is the group table (`body_groups`); the writer checks that it fits the
bodies, and that the phase-variable names can name HDF5 groups, before anything
touches disk. The file stays open until `close(writer)`.

With `existing = :resume` and a run file holding a frame, the writer instead
checks the job against the run file, opens what the run appends to and cuts
back what a kill left beyond the last complete frame; `_resume!` then continues
the simulation from that frame — specs/data-handling/io.md §Resume.
"""
function SimulationWriter(
    io_config::IOConfig, physics::PhysicsConfig, solver::SolverConfig,
    time_config::TimeConfig, workspace::SystemWorkspace{T};
    groups::Vector{Pair{String,Vector{Int}}} = body_groups(workspace.bodies),
) where {T<:AbstractFloat}
    bodies = workspace.bodies
    group_of_body, member_of_body = _check_group_table(groups, bodies)
    for (_, members) in groups
        body = bodies[first(members)]
        _check_phase_variable_names(string(nameof(typeof(body))), phase_variables(body))
    end

    run_directory, layout = _run_directory(io_config)
    file = HDF5.h5open(
        joinpath(run_directory, _RUN_FILE_NAME), _file_mode(layout);
        # The oldest format every reader can read (superblock version 0).
        # `HDF5_jll` follows recent libhdf5, whose default format the older HDF5
        # bundled with ParaView cannot read — specs/data-handling/io.md §HDF5 format.
        libver_bounds = (:earliest, v"1.10"),
    )
    try
        settings = _run_settings(io_config, physics, solver, time_config, T)
        _record_run!(
            layout, file, run_directory, settings, bodies, groups, group_of_body,
            member_of_body,
        )
        run_group = file["run"]
        launches = _launches(layout, run_group)

        exclude = io_config.exclude
        state_ranges = _phase_state_ranges(bodies)
        colouring_rows = :blob_positions in exclude || :colouring in exclude ?
            ColouringRows[] : _colouring_rows(bodies, state_ranges)
        frame_capacity, blob_frame_capacity =
            _batch_capacities(workspace, exclude, length(colouring_rows))

        phase_state = Vector{T}(undef, last(last(state_ranges)))
        time = BufferedDataset(layout, file, "time", Float64, (), 1, frame_capacity)
        step = BufferedDataset(layout, file, "step", Int64, (), 1, frame_capacity)
        body_series = _bodies_part!(
            layout, file, workspace, groups, group_of_body, member_of_body, exclude,
            phase_state, state_ranges, frame_capacity,
        )
        diagnostics = DiagnosticSeries(
            layout, _group(layout, file, "diagnostics"), frame_capacity,
        )
        blob_time, blob_series, colouring, paraview_index = _blob_part!(
            layout, file, workspace, exclude, colouring_rows, blob_frame_capacity,
        )

        writer = SimulationWriter{T,typeof(workspace),typeof(paraview_index)}(
            run_directory, file, workspace, io_config.stride, io_config.blob_stride,
            time, step, body_series, diagnostics, StepWindow(), phase_state,
            blob_time, blob_series, colouring, paraview_index,
            frame_capacity, blob_frame_capacity, 0, 0, 0, 0, zero(UInt64), -1, -1,
            run_group, launches, zero(UInt64),
        )
        _cut_back!(layout, writer)
        flush(file)
        return writer
    catch
        close(file)
        rethrow()
    end
end

"""
    _run_directory(io_config) -> (run_directory, layout)

Make the run directory ready and say how to meet its run file: `_Open` to resume,
when `existing = :resume` finds a run file holding a frame, and `_Create`
otherwise. A run directory that exists is an error with `existing = :error`, is
deleted with `:replace`, and is kept with `:resume`, whose run file, if it holds
no frame, is started again.
"""
function _run_directory(io_config::IOConfig)
    run_directory = joinpath(io_config.output_directory, io_config.simulation_name)
    run_file = joinpath(run_directory, _RUN_FILE_NAME)
    if io_config.existing === :resume
        if isfile(run_file)
            _complete_frames(run_file) > 0 && return run_directory, _Open()
            rm(run_file)
        end
    elseif ispath(run_directory)
        io_config.existing === :replace || throw(ArgumentError(
            "Run directory $(run_directory) already exists. Pass " *
            "`existing = :replace` to IOConfig to delete it and start again, or " *
            "`existing = :resume` to continue its run.",
        ))
        rm(run_directory; recursive = true)
    end
    mkpath(run_directory)
    return run_directory, _Create()
end

"The frames a run file holds in full: those both `time` and `step` hold."
_complete_frames(run_file::AbstractString) =
    HDF5.h5open(file -> min(length(file["time"]), length(file["step"])), run_file)

_file_mode(::_Create) = "w"
_file_mode(::_Open) = "r+"

"""
    _record_run!(layout, file, run_directory, settings, bodies, groups, ...) -> Nothing

For a new run, write the settings into the run file and, with each body's group,
type and parameters, into `metadata.toml`. To resume, check the job against what
the run file records instead (resume.jl).
"""
function _record_run!(
    ::_Create, file::HDF5.File, run_directory::AbstractString, settings, bodies::Tuple,
    groups, group_of_body, member_of_body,
)
    _write_settings!(file, settings)
    _write_metadata_toml(run_directory, settings, [
        Dict{String,Any}(
            "group" => first(groups[group_of_body[index]]),
            "member" => member_of_body[index],
            "body_type" => string(nameof(typeof(body))),
            "parameters" => body_parameters(body),
        )
        for (index, body) in enumerate(bodies)
    ])
    HDF5.attributes(file["run"])["status"] = "running"
    HDF5.attributes(file["run"])["finished"] = ""
    return nothing
end

_cut_back!(::_Create, ::SimulationWriter) = nothing

"""
    _batch_capacities(workspace, exclude, n_colouring) -> (frames, blob_frames)

How many frames and blob frames the buffers hold: as many as fit in
`_BATCH_BYTES` each, and at least one.
"""
function _batch_capacities(
    workspace::SystemWorkspace{T}, exclude::Tuple, n_colouring::Int,
) where {T<:AbstractFloat}
    dof_series = count(part -> !(part in exclude), (:phase_velocities, :generalised_forces))
    body_values = sum(
        phase_state_count(body) + dof_series * phase_dof_count(body)
        for body in workspace.bodies
    )
    # time, step and seven diagnostics, eight bytes each.
    frame_bytes = 9 * 8 + body_values * sizeof(T)
    blob_fields = count(
        part -> !(part in exclude), (:blob_positions, :blob_velocities, :blob_forces),
    )
    # Blob time, then per blob the fields and Float32 colouring arrays.
    blob_frame_bytes =
        8 + workspace.n_blobs * (3 * blob_fields * sizeof(T) + 4 * n_colouring)
    return max(1, _BATCH_BYTES ÷ frame_bytes), max(1, _BATCH_BYTES ÷ blob_frame_bytes)
end

# ------------------------------------------------------------------ launches --

const _LAUNCH_FIELDS = (
    "started_at" => String, "first_frame" => Int64, "t_end" => Float64,
    "status" => String, "julia_version" => String, "multiblob_version" => String,
)

function _launches(layout, run_group::HDF5.Group)
    launches = _group(layout, run_group, "launches")
    _once(layout) do
        for (name, E) in _LAUNCH_FIELDS
            HDF5.create_dataset(
                launches, name, HDF5.datatype(E), HDF5.dataspace((0,); max_dims = (-1,));
                chunk = (8,),
            )
        end
    end
    return launches
end

function _append_launch!(launches::HDF5.Group, entry::NamedTuple)
    for (name, value) in pairs(entry)
        dataset = launches[String(name)]
        index = length(dataset) + 1
        HDF5.set_extent_dims(dataset, (index,))
        dataset[index] = value
    end
    return nothing
end

"""
    _start_launch!(writer, t_end) -> Nothing

Record a launch of `run!` towards `t_end`. `run!` does so before anything that
can fail, so that a launch failing before its first step is recorded too —
specs/interface/simulation_builder.md §run! Driver.
"""
function _start_launch!(writer::SimulationWriter, t_end::Real)
    started_ns = time_ns()
    _append_launch!(writer.launches, (
        started_at = _utc_now(),
        first_frame = writer.frames_written + writer.frames_buffered + 1,
        t_end = Float64(t_end),
        status = "running",
        julia_version = string(VERSION),
        multiblob_version = string(pkgversion(@__MODULE__)),
    ))
    _set_attribute!(writer.run_group, "status", "running")
    writer.write_wall_clock_ns += time_ns() - started_ns
    return nothing
end

"Whether the run file holds the frame of `step`: for a resumed run, its last one."
_holds_step(writer::SimulationWriter, step::Integer) = writer.last_frame_step == step

"""
    _write_first_frame!(writer, sim) -> Nothing

Write the frame of the state the launch starts from, at once, so it is on disk
before the first step. Like the launch record, its time counts towards the
writer's total but no frame's window — specs/data-handling/io.md §Diagnostics.
"""
function _write_first_frame!(writer::SimulationWriter, sim)
    started_ns = time_ns()
    _capture_frame!(writer, sim.time[], sim.step_counter[])
    _capture_blob_frame!(writer, sim.time[], sim.step_counter[])
    _write_batch!(writer)
    # In no frame's window, as the priming solve is in no step's time: in a fresh
    # session this is also where the writer compiles.
    writer.write_wall_clock_ns += time_ns() - started_ns
    return nothing
end

"""
    _finish_launch!(writer, sim, failure) -> Nothing

End the launch and close the run file, which is closed even when ending the
launch fails. A completed launch (`failure === nothing`) gains a final frame and
blob frame at the end time when its last step was not on the strides; a failed
one keeps the frames it has, since its state may be half-way through a step. The
status — `"completed"` or `"failed: <error>"` — goes to the launch and the run,
and the run summary to `summary.toml`.
"""
function _finish_launch!(writer::SimulationWriter, sim, failure)
    try
        started_ns = time_ns()
        status = if failure === nothing
            time, step = sim.time[], sim.step_counter[]
            writer.last_frame_step == step || _capture_frame!(writer, time, step)
            writer.last_blob_frame_step == step || _capture_blob_frame!(writer, time, step)
            "completed"
        else
            "failed: " * first(eachsplit(sprint(showerror, failure), '\n'))
        end
        _write_batch!(writer)
        launch_status = writer.launches["status"]
        launch_status[length(launch_status)] = status
        _set_attribute!(writer.run_group, "status", status)
        _set_attribute!(writer.run_group, "finished", _utc_now())
        flush(writer.file)
        _add_write_time!(writer, started_ns)
        _write_summary_toml(writer.run_directory, writer.file)
    finally
        close(writer)
    end
    return nothing
end

# ------------------------------------------------------------------- frames --

function _pack_phase_state!(writer::SimulationWriter)
    offset = 0
    for body in writer.workspace.bodies
        offset = pack_phase_state!(writer.phase_state, body, offset)
    end
    return nothing
end

function _start_batch_clock!(writer::SimulationWriter)
    if writer.frames_buffered == 0 && writer.blob_frames_buffered == 0
        writer.batch_started_ns = time_ns()
    end
    return nothing
end

"Copy a frame — time, step, body series, diagnostics — into the buffers."
function _capture_frame!(writer::SimulationWriter, time::Real, step::Int)
    _start_batch_clock!(writer)
    slot = writer.frames_buffered + 1
    writer.time.buffer[slot] = time
    writer.step.buffer[slot] = step
    _pack_phase_state!(writer)
    for series in writer.body_series
        _capture!(series, slot)
    end
    _capture!(writer.diagnostics, writer.window, slot)
    writer.frames_buffered = slot
    writer.last_frame_step = step
    return nothing
end

"Copy a blob frame — blob fields and colouring arrays — into the buffers."
function _capture_blob_frame!(writer::SimulationWriter, time::Real, step::Int)
    isempty(writer.blob_series) && return nothing
    _start_batch_clock!(writer)
    slot = writer.blob_frames_buffered + 1
    writer.blob_time.buffer[slot] = time
    for series in writer.blob_series
        _capture!(series, slot)
    end
    if !isempty(writer.colouring)
        _pack_phase_state!(writer)
        blob_ranges = writer.workspace.body_blob_ranges
        for colouring in writer.colouring
            _capture!(colouring, writer.phase_state, blob_ranges, slot)
        end
    end
    writer.blob_frames_buffered = slot
    writer.last_blob_frame_step = step
    return nothing
end

function _batch_due(writer::SimulationWriter)
    writer.frames_buffered + writer.blob_frames_buffered == 0 && return false
    return writer.frames_buffered == writer.frame_capacity ||
        writer.blob_frames_buffered == writer.blob_frame_capacity ||
        time_ns() - writer.batch_started_ns >= _BATCH_AGE_NS
end

"""
    _write_batch!(writer) -> Nothing

Write the buffered frames: the data first, then `time` and `step`, which say how
many frames there are, then the ParaView index, then flush the file. A kill
during the write can leave some datasets one batch longer than `time`, which
readers ignore — specs/data-handling/io.md §Crash safety.
"""
function _write_batch!(writer::SimulationWriter)
    frames, blob_frames = writer.frames_buffered, writer.blob_frames_buffered
    frames + blob_frames == 0 && return nothing
    frames_before, blob_frames_before = writer.frames_written, writer.blob_frames_written
    for series in writer.body_series
        _write_frames!(series.buffered, frames_before, frames)
    end
    _write_frames!(writer.diagnostics, frames_before, frames)
    for series in writer.blob_series
        _write_frames!(series.buffered, blob_frames_before, blob_frames)
    end
    for colouring in writer.colouring
        _write_frames!(colouring.buffered, blob_frames_before, blob_frames)
    end
    _write_frames!(writer.time, frames_before, frames)
    _write_frames!(writer.step, frames_before, frames)
    _write_frames!(writer.blob_time, blob_frames_before, blob_frames)
    _write_index!(writer.paraview_index, blob_frames_before, blob_frames)
    flush(writer.file)
    writer.frames_written += frames
    writer.blob_frames_written += blob_frames
    writer.frames_buffered = 0
    writer.blob_frames_buffered = 0
    return nothing
end

function _add_write_time!(writer::SimulationWriter, started_ns::UInt64)
    elapsed_ns = time_ns() - started_ns
    writer.write_wall_clock_ns += elapsed_ns
    writer.window.write_seconds += elapsed_ns * 1e-9
    return nothing
end

"""
    flush(writer::SimulationWriter) -> Nothing

Write the buffered frames to the run file now, and flush it.
"""
function Base.flush(writer::SimulationWriter)
    HDF5.isopen(writer.file) || return nothing
    started_ns = time_ns()
    _write_batch!(writer)
    _add_write_time!(writer, started_ns)
    return nothing
end

"""
    close(writer::SimulationWriter) -> Nothing

Write the buffered frames and close the run file, which is closed even when the
write fails. Idempotent.
"""
function Base.close(writer::SimulationWriter)
    HDF5.isopen(writer.file) || return nothing
    try
        _write_batch!(writer)
    finally
        HDF5.close(writer.file)
    end
    return nothing
end

"""
    on_step!(writer::SimulationWriter, sim, metrics) -> Nothing
    on_step!(::Nothing, sim, metrics) -> Nothing

Per-step hook, called by `advance_timestep!` after the solve: add the step to the
diagnostics, take a frame when `metrics.step` is on the stride (and a blob frame
when it is on the blob stride), and write the batch when it is due. Taking a
frame allocates nothing. The method on `Nothing` is the no-op for a simulation
without output.
"""
on_step!(::Nothing, _sim, _metrics) = nothing

function on_step!(writer::SimulationWriter, _sim, metrics)
    started_ns = time_ns()
    _record_step!(writer.window, metrics)
    step = metrics.step
    if step % writer.stride == 0
        _capture_frame!(writer, metrics.time, step)
        step % writer.blob_stride == 0 && _capture_blob_frame!(writer, metrics.time, step)
    end
    _batch_due(writer) && _write_batch!(writer)
    _add_write_time!(writer, started_ns)
    return nothing
end
