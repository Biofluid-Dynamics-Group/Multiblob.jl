"""
    HDFXDMFWriter{T,N,WS}

Runtime resource for writing simulation data to HDF5 + XDMF —
specs/data-handling/io.md.

Holds the open `HDF5.File`, the dataset handles for each selected field, the
run-directory path, frame and step counters, and a back-reference to the
workspace whose flat global arrays are the source of every spatial dataset.
Constructed by passing an `IOConfig` and a `SystemWorkspace`. The file is
opened during construction and must be closed explicitly via `close(writer)`
(`run!` wraps that in a `try/finally`).

`T` matches the workspace element type; `N` is the number of selected fields
(from `IOConfig{N}`); `WS` is the concrete workspace type for type-stable
back-reference.
"""
mutable struct HDFXDMFWriter{
    T<:AbstractFloat, N, WS
}
    config::IOConfig{N}
    run_directory::String
    h5_file::HDF5.File
    workspace::WS

    time_dataset::HDF5.Dataset
    blob_positions_dataset::Union{Nothing, HDF5.Dataset}
    blob_velocities_dataset::Union{Nothing, HDF5.Dataset}
    blob_forces_dataset::Union{Nothing, HDF5.Dataset}
    phase_state_dataset::Union{Nothing, HDF5.Dataset}
    generalised_forces_dataset::Union{Nothing, HDF5.Dataset}

    # Per-frame simulation times, appended in `write_frame!`. Used by
    # `write_xdmf!` to emit numeric `<Time Value="…" />` entries that
    # ParaView interprets as the temporal coordinate.
    frame_times::Vector{T}

    # Preallocated pack buffer reused by `_append_phase_state!`; `nothing`
    # when `:phase_state` is not in `config.fields`.
    phase_state_buffer::Union{Nothing, Vector{T}}

    frame_counter::Int
    step_counter::Int
end

function _create_extendable_dataset(
    file::HDF5.File, name::AbstractString, ::Type{T}, frame_size::Int,
    chunk_frames::Int = 64
) where {T<:AbstractFloat}
    return HDF5.create_dataset(
        file, name, HDF5.datatype(T),
        HDF5.dataspace((frame_size, 0), max_dims=(frame_size, -1));
        chunk=(frame_size, chunk_frames)
    )
end

"""
    HDFXDMFWriter(config::IOConfig, workspace::SystemWorkspace{T}) -> HDFXDMFWriter

Construct a writer rooted at `config.output_directory/config.simulation_name`.

Creates the run directory (errors if it already exists unless
`config.overwrite == true`), opens `simulation.h5`, and creates an
extendable, chunked dataset for each selected field plus an extendable
`time` dataset. The file remains open until `close(writer)` is called.
"""
function HDFXDMFWriter(
    config::IOConfig{N}, workspace::SystemWorkspace{T}
) where {T<:AbstractFloat, N}
    run_directory = joinpath(config.output_directory, config.simulation_name)
    if isdir(run_directory) && !config.overwrite
        error(
            "Run directory $(run_directory) already exists. " *
            "Pass overwrite=true on IOConfig to reuse it."
        )
    end
    mkpath(run_directory)
    h5_file = HDF5.h5open(joinpath(run_directory, "simulation.h5"), "w")

    n_blobs = workspace.n_blobs
    blob_field_size = 3 * n_blobs

    time_dataset = HDF5.create_dataset(
        h5_file, "time", HDF5.datatype(T),
        HDF5.dataspace((0,), max_dims=(-1,));
        chunk=(64,)
    )

    blob_positions_dataset = :blob_positions in config.fields ?
        _create_extendable_dataset(h5_file, "blob_positions", T, blob_field_size) :
        nothing
    blob_velocities_dataset = :blob_velocities in config.fields ?
        _create_extendable_dataset(h5_file, "blob_velocities", T, blob_field_size) :
        nothing
    blob_forces_dataset = :blob_forces in config.fields ?
        _create_extendable_dataset(h5_file, "blob_forces", T, blob_field_size) :
        nothing
    phase_state_selected = :phase_state in config.fields
    # Phase state per body: each body declares its packed-state size via
    # `phase_state_count`. The writer sums them to size the per-frame buffer;
    # `_append_phase_state!` dispatches into each body's `pack_phase_state!`.
    phase_state_size = sum(phase_state_count(body) for body in workspace.bodies)
    phase_state_dataset = phase_state_selected ?
        _create_extendable_dataset(h5_file, "phase_state", T, phase_state_size) :
        nothing
    phase_state_buffer = phase_state_selected ?
        Vector{T}(undef, phase_state_size) :
        nothing

    generalised_forces_dataset = :generalised_forces in config.fields ?
        _create_extendable_dataset(
            h5_file, "generalised_forces", T, workspace.total_phase_dof_count
        ) :
        nothing

    return HDFXDMFWriter{T,N,typeof(workspace)}(
        config, run_directory, h5_file, workspace,
        time_dataset,
        blob_positions_dataset,
        blob_velocities_dataset,
        blob_forces_dataset,
        phase_state_dataset,
        generalised_forces_dataset,
        T[],
        phase_state_buffer,
        0, 0
    )
end

function _append_blob_field!(dataset::HDF5.Dataset, source::AbstractVector, frame::Int)
    HDF5.set_extent_dims(dataset, (length(source), frame))
    dataset[:, frame] = source
    return nothing
end

function _append_phase_state!(
    dataset::HDF5.Dataset, buffer::Vector, workspace, frame::Int
)
    offset = 0
    for body in workspace.bodies
        offset = pack_phase_state!(buffer, body, offset)
    end
    HDF5.set_extent_dims(dataset, (length(buffer), frame))
    dataset[:, frame] = buffer
    return nothing
end

"""
    write_frame!(writer::HDFXDMFWriter, simulation_time) -> Nothing

Append one frame at the given simulation time. Each selected dataset grows
by one column; the source data is read directly from the workspace's flat
global arrays. Increments `writer.frame_counter`.
"""
function write_frame!(
    writer::HDFXDMFWriter{T}, simulation_time::Real
) where {T<:AbstractFloat}
    workspace = writer.workspace
    writer.frame_counter += 1
    frame = writer.frame_counter

    simulation_time_typed = T(simulation_time)
    push!(writer.frame_times, simulation_time_typed)
    HDF5.set_extent_dims(writer.time_dataset, (frame,))
    writer.time_dataset[frame] = simulation_time_typed

    if writer.blob_positions_dataset !== nothing
        _append_blob_field!(writer.blob_positions_dataset, workspace.blob_positions, frame)
    end
    if writer.blob_velocities_dataset !== nothing
        _append_blob_field!(writer.blob_velocities_dataset, workspace.blob_velocities, frame)
    end
    if writer.blob_forces_dataset !== nothing
        _append_blob_field!(writer.blob_forces_dataset, workspace.blob_forces, frame)
    end
    if writer.phase_state_dataset !== nothing
        _append_phase_state!(
            writer.phase_state_dataset, writer.phase_state_buffer, workspace, frame
        )
    end
    if writer.generalised_forces_dataset !== nothing
        _append_blob_field!(
            writer.generalised_forces_dataset,
            workspace.assembled_generalised_forces,
            frame
        )
    end
    return nothing
end

"""
    close(writer::HDFXDMFWriter) -> Nothing

Close the underlying HDF5 file and emit the XDMF descriptor referencing the
written frames. Idempotent.
"""
function Base.close(writer::HDFXDMFWriter)
    if HDF5.isopen(writer.h5_file)
        write_xdmf!(writer)
        HDF5.close(writer.h5_file)
    end
    return nothing
end

"""
    write_xdmf!(writer::HDFXDMFWriter) -> Nothing

Emit `simulation.xmf` alongside `simulation.h5`. Each saved frame appears as
a `<Grid>` with a `Polyvertex` topology pointing at the corresponding HDF5
slab of `blob_positions`, with selected fields attached as `Attribute`s.
"""
function write_xdmf!(writer::HDFXDMFWriter{T}) where {T<:AbstractFloat}
    n_frames = writer.frame_counter
    n_blobs = writer.workspace.n_blobs
    n_frames == 0 && return nothing
    writer.blob_positions_dataset === nothing && return nothing

    h5_basename = "simulation.h5"
    xmf_path = joinpath(writer.run_directory, "simulation.xmf")
    precision = sizeof(T)

    open(xmf_path, "w") do io
        println(io, "<?xml version=\"1.0\" ?>")
        println(io, "<Xdmf Version=\"3.0\">")
        println(io, "  <Domain>")
        println(io,
            "    <Grid Name=\"simulation\" GridType=\"Collection\" CollectionType=\"Temporal\">"
        )
        for frame in 1:n_frames
            println(io, "      <Grid Name=\"frame_$(frame - 1)\" GridType=\"Uniform\">")
            println(io, "        <Time Value=\"$(writer.frame_times[frame])\" />")
            println(io,
                "        <Topology TopologyType=\"Polyvertex\" NumberOfElements=\"$n_blobs\" />"
            )
            println(io, "        <Geometry GeometryType=\"XYZ\">")
            println(io,
                "          <DataItem Dimensions=\"$n_blobs 3\" NumberType=\"Float\" " *
                "Precision=\"$precision\" Format=\"HDF\">"
            )
            println(io,
                "            $h5_basename:/blob_positions[:, $frame]"
            )
            println(io, "          </DataItem>")
            println(io, "        </Geometry>")
            if writer.blob_velocities_dataset !== nothing
                println(io,
                    "        <Attribute Name=\"blob_velocities\" AttributeType=\"Vector\" centre=\"Node\">"
                )
                println(io,
                    "          <DataItem Dimensions=\"$n_blobs 3\" NumberType=\"Float\" " *
                    "Precision=\"$precision\" Format=\"HDF\">"
                )
                println(io,
                    "            $h5_basename:/blob_velocities[:, $frame]"
                )
                println(io, "          </DataItem>")
                println(io, "        </Attribute>")
            end
            if writer.blob_forces_dataset !== nothing
                println(io,
                    "        <Attribute Name=\"blob_forces\" AttributeType=\"Vector\" centre=\"Node\">"
                )
                println(io,
                    "          <DataItem Dimensions=\"$n_blobs 3\" NumberType=\"Float\" " *
                    "Precision=\"$precision\" Format=\"HDF\">"
                )
                println(io,
                    "            $h5_basename:/blob_forces[:, $frame]"
                )
                println(io, "          </DataItem>")
                println(io, "        </Attribute>")
            end
            println(io, "      </Grid>")
        end
        println(io, "    </Grid>")
        println(io, "  </Domain>")
        println(io, "</Xdmf>")
    end
    return nothing
end

"""
    on_step!(writer::HDFXDMFWriter, sim, metrics) -> Nothing
    on_step!(::Nothing, sim, metrics) -> Nothing

Per-step callback dispatched from `advance_timestep!`. The writer's own
`step_counter` decides when to emit a frame: a frame is written every
`writer.config.stride` calls. The no-op overload on `Nothing` provides the
type-stable default when no I/O is attached.
"""
on_step!(::Nothing, _sim, _metrics) = nothing

function on_step!(writer::HDFXDMFWriter, sim, metrics)
    writer.step_counter += 1
    if writer.step_counter % writer.config.stride == 0
        write_frame!(writer, sim.time[])
    end
    return nothing
end
