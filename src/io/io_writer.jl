"""
    HDFXDMFWriter{T,N,WS}

Runtime resource for writing simulation data to HDF5 + XDMF —
specs/data-handling/io.md.

Holds the open `HDF5.File`, the dataset/group handles for each selected
field, the run-directory path, frame and step counters, and a back-reference
to the workspace whose flat global arrays are the source of every dataset.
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
    # Blob fields are HDF5 *groups*: one fixed-size `(3, n_blobs)` dataset
    # per frame, created in `write_frame!`. A plain `Uniform` XDMF DataItem
    # references each per-frame dataset directly — no HyperSlab, which fails
    # across ParaView 6.1.0 readers — specs/data-handling/io.md.
    blob_positions_group::Union{Nothing, HDF5.Group}
    blob_velocities_group::Union{Nothing, HDF5.Group}
    blob_forces_group::Union{Nothing, HDF5.Group}
    phase_state_dataset::Union{Nothing, HDF5.Dataset}
    generalised_forces_dataset::Union{Nothing, HDF5.Dataset}

    # ParaView-native VTK time series (`simulation.pvd` + per-frame `.vtp`),
    # written alongside HDF5+XDMF because ParaView 6.1.0's XDMF reader is
    # unreliable. `nothing` when `:blob_positions` is not selected (no point
    # cloud to render) — specs/data-handling/io.md.
    vtk_export::Union{Nothing, ParaViewVTKExport}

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

# Per-chunk byte budget for extendable datasets. Chunks larger than this
# slow ParaView's per-frame reads and inflate HDF5 chunk cache pressure;
# smaller chunks under-amortise append cost. 64 MB hits both well across
# n_blobs from 10^3 to 10^6 — specs/data-handling/io.md.
const _CHUNK_BYTES_TARGET = 64 * 1024 * 1024

function _adaptive_chunk_frames(
    frame_size::Int, ::Type{T},
) where {T<:AbstractFloat}
    frame_bytes = frame_size * sizeof(T)
    return clamp(_CHUNK_BYTES_TARGET ÷ max(frame_bytes, 1), 1, 64)
end

function _create_extendable_dataset(
    file::HDF5.File, name::AbstractString, ::Type{T}, frame_shape::Tuple,
) where {T<:AbstractFloat}
    chunk_frames = _adaptive_chunk_frames(prod(frame_shape), T)
    dims_init = (frame_shape..., 0)
    dims_max = (frame_shape..., -1)
    chunk_dims = (frame_shape..., chunk_frames)
    return HDF5.create_dataset(
        file, name, HDF5.datatype(T),
        HDF5.dataspace(dims_init, max_dims=dims_max);
        chunk=chunk_dims,
    )
end

# Per-frame dataset name inside a blob-field group. `frame` is the 1-based
# frame counter; the dataset is named with the 0-based, zero-padded index
# (`frame_00000`, `frame_00001`, …) so HDF5-browser listings sort naturally.
_frame_dataset_name(frame::Int) = "frame_" * lpad(frame - 1, 5, '0')

"""
    HDFXDMFWriter(config::IOConfig, workspace::SystemWorkspace{T}) -> HDFXDMFWriter

Construct a writer rooted at `config.output_directory/config.simulation_name`.

Creates the run directory (errors if it already exists unless
`config.overwrite == true`), opens `simulation.h5`, creates an extendable
`time` dataset, an extendable chunked dataset for each selected flat field
(`phase_state`, `generalised_forces`), and an HDF5 group for each selected
blob field (the per-frame datasets are created later in `write_frame!`).
The file remains open until `close(writer)` is called.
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
    # Cap the HDF5 format to the earliest, universally-readable version.
    # `HDF5_jll` tracks bleeding-edge libhdf5 (2.x), whose default on-disk
    # format is newer than the HDF5 bundled in ParaView 6.1.0 — an older
    # library cannot read a newer file, so every XDMF reader crashes.
    # `libver_bounds = (:earliest, v"1.10")` floors the file to superblock
    # v0 while still covering chunked/extendable datasets —
    # specs/data-handling/io.md.
    h5_file = HDF5.h5open(
        joinpath(run_directory, "simulation.h5"), "w";
        libver_bounds = (:earliest, v"1.10"),
    )

    n_blobs = workspace.n_blobs

    time_dataset = HDF5.create_dataset(
        h5_file, "time", HDF5.datatype(T),
        HDF5.dataspace((0,), max_dims=(-1,));
        chunk=(64,)
    )

    # Each blob field is a group holding one `(3, n_blobs)` dataset per
    # frame; the datasets are created on demand by `write_frame!`.
    blob_positions_group = :blob_positions in config.fields ?
        HDF5.create_group(h5_file, "blob_positions") :
        nothing
    blob_velocities_group = :blob_velocities in config.fields ?
        HDF5.create_group(h5_file, "blob_velocities") :
        nothing
    blob_forces_group = :blob_forces in config.fields ?
        HDF5.create_group(h5_file, "blob_forces") :
        nothing
    phase_state_selected = :phase_state in config.fields
    # Phase state per body: each body declares its packed-state size via
    # `phase_state_count`. The writer sums them to size the per-frame buffer;
    # `_append_phase_state!` dispatches into each body's `pack_phase_state!`.
    # Not visualised in XDMF; stays on the flat `(d, n_frames)` layout.
    phase_state_size = sum(phase_state_count(body) for body in workspace.bodies)
    phase_state_dataset = phase_state_selected ?
        _create_extendable_dataset(h5_file, "phase_state", T, (phase_state_size,)) :
        nothing
    phase_state_buffer = phase_state_selected ?
        Vector{T}(undef, phase_state_size) :
        nothing

    generalised_forces_dataset = :generalised_forces in config.fields ?
        _create_extendable_dataset(
            h5_file, "generalised_forces", T, (workspace.total_phase_dof_count,)
        ) :
        nothing

    # ParaView-native VTK output requires a point cloud, so it is created
    # only when blob positions are saved and `config.paraview_vtk` is on.
    vtk_export = config.paraview_vtk && :blob_positions in config.fields ?
        ParaViewVTKExport(run_directory, config.fields, n_blobs) :
        nothing

    return HDFXDMFWriter{T,N,typeof(workspace)}(
        config, run_directory, h5_file, workspace,
        time_dataset,
        blob_positions_group,
        blob_velocities_group,
        blob_forces_group,
        phase_state_dataset,
        generalised_forces_dataset,
        vtk_export,
        T[],
        phase_state_buffer,
        0, 0
    )
end

function _write_blob_frame!(
    group::HDF5.Group, source::AbstractVector, n_blobs::Int, frame::Int,
)
    # One fixed-size `(3, n_blobs)` dataset per frame. The `reshape` returns
    # a zero-allocation `ReshapedArray` sharing memory with the flat
    # workspace vector; on disk it presents as `(n_blobs, 3)` — the
    # list-of-3D-points shape a plain `Uniform` XDMF DataItem reads.
    group[_frame_dataset_name(frame)] = reshape(source, 3, n_blobs)
    return nothing
end

function _append_packed_field!(
    dataset::HDF5.Dataset, source::AbstractVector, frame::Int,
)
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
    _append_packed_field!(dataset, buffer, frame)
    return nothing
end

"""
    write_frame!(writer::HDFXDMFWriter, simulation_time) -> Nothing

Append one frame at the given simulation time. Each selected blob field
gains a new per-frame `(3, n_blobs)` dataset and each flat field grows by
one column; the source data is read directly from the workspace's flat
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

    n_blobs = workspace.n_blobs
    if writer.blob_positions_group !== nothing
        _write_blob_frame!(
            writer.blob_positions_group, workspace.blob_positions, n_blobs, frame,
        )
    end
    if writer.blob_velocities_group !== nothing
        _write_blob_frame!(
            writer.blob_velocities_group, workspace.blob_velocities, n_blobs, frame,
        )
    end
    if writer.blob_forces_group !== nothing
        _write_blob_frame!(
            writer.blob_forces_group, workspace.blob_forces, n_blobs, frame,
        )
    end
    if writer.phase_state_dataset !== nothing
        _append_phase_state!(
            writer.phase_state_dataset, writer.phase_state_buffer, workspace, frame,
        )
    end
    if writer.generalised_forces_dataset !== nothing
        _append_packed_field!(
            writer.generalised_forces_dataset,
            workspace.assembled_generalised_forces,
            frame,
        )
    end
    write_vtk_frame!(writer.vtk_export, workspace, frame, simulation_time_typed)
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
        close_vtk!(writer.vtk_export)
        HDF5.close(writer.h5_file)
    end
    return nothing
end

"""
    write_xdmf!(writer::HDFXDMFWriter) -> Nothing

Emit `simulation.xmf` alongside `simulation.h5`. Each saved frame appears as
a `<Grid>` with a `Polyvertex` topology pointing at that frame's own
`blob_positions/frame_<i>` dataset, with selected fields attached as
`Attribute`s referencing their per-frame datasets.
"""
function _emit_uniform_dataitem(
    io::IO, indent::AbstractString, h5_basename::AbstractString,
    field::AbstractString, frame::Int, n_blobs::Int, precision::Int,
)
    # A plain `Uniform` XDMF DataItem naming this frame's own `(n_blobs, 3)`
    # dataset — the meshio / FEniCS time-series pattern that every ParaView
    # reader reads. HyperSlab is deliberately avoided: it fails across
    # ParaView 6.1.0 readers — specs/data-handling/io.md.
    println(io,
        "$(indent)<DataItem Dimensions=\"$n_blobs 3\" " *
        "NumberType=\"Float\" Precision=\"$precision\" Format=\"HDF\">",
    )
    println(io, "$(indent)  $h5_basename:/$field/$(_frame_dataset_name(frame))")
    println(io, "$(indent)</DataItem>")
    return nothing
end

function _emit_blob_attribute(
    io::IO, name::AbstractString, h5_basename::AbstractString,
    frame::Int, n_blobs::Int, precision::Int,
)
    println(io,
        "        <Attribute Name=\"$name\" AttributeType=\"Vector\" Center=\"Node\">",
    )
    _emit_uniform_dataitem(io, "          ", h5_basename, name, frame, n_blobs, precision)
    println(io, "        </Attribute>")
    return nothing
end

function write_xdmf!(writer::HDFXDMFWriter{T}) where {T<:AbstractFloat}
    n_frames = writer.frame_counter
    n_blobs = writer.workspace.n_blobs
    n_frames == 0 && return nothing
    writer.blob_positions_group === nothing && return nothing

    h5_basename = "simulation.h5"
    xmf_path = joinpath(writer.run_directory, "simulation.xmf")
    precision = sizeof(T)

    open(xmf_path, "w") do io
        println(io, "<?xml version=\"1.0\" ?>")
        println(io, "<Xdmf Version=\"3.0\">")
        println(io, "  <Domain>")
        println(io,
            "    <Grid Name=\"simulation\" GridType=\"Collection\" " *
            "CollectionType=\"Temporal\">",
        )
        for frame in 1:n_frames
            println(io, "      <Grid Name=\"frame_$(frame - 1)\" GridType=\"Uniform\">")
            println(io, "        <Time Value=\"$(writer.frame_times[frame])\" />")
            println(io,
                "        <Topology TopologyType=\"Polyvertex\" " *
                "NumberOfElements=\"$n_blobs\" />",
            )
            println(io, "        <Geometry GeometryType=\"XYZ\">")
            _emit_uniform_dataitem(
                io, "          ", h5_basename, "blob_positions", frame, n_blobs,
                precision,
            )
            println(io, "        </Geometry>")
            if writer.blob_velocities_group !== nothing
                _emit_blob_attribute(
                    io, "blob_velocities", h5_basename, frame, n_blobs, precision,
                )
            end
            if writer.blob_forces_group !== nothing
                _emit_blob_attribute(
                    io, "blob_forces", h5_basename, frame, n_blobs, precision,
                )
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
