"""
    SimulationWriter{T,N,WS,BK,PF,FF}

Runtime resource writing a simulation to a VTKHDF store —
specs/data-handling/io.md.

Holds the open `HDF5.File`, one handle per dataset it appends to, the
run-directory path, frame and step counters, and a back-reference to the
workspace whose flat global arrays are the source of every field. Constructed
from an `IOConfig` and a `SystemWorkspace`; the file is opened during
construction and must be closed explicitly via `close(writer)` (`run!` wraps
that in a `try/finally`).

Every dataset is created once, at construction. `write_frame!` only extends and
assigns — there is no per-frame file, group, or dataset creation.

Type parameters: `T` is the workspace element type; `N` the number of selected
fields (from `IOConfig{N}`); `WS` the concrete workspace type; `BK` the VTKHDF
bookkeeping bundle (`Nothing` when no point cloud is stored); `PF` and `FF` the
concretely-typed tuples of per-frame field writers, so the per-frame walk is
statically dispatched rather than a chain of runtime `!== nothing` branches.
"""

# The four PolyData cell categories, in the order VTKHDF fixes them. All four
# groups are mandatory even when empty, and `NTopologies = 4` sizes the
# `CellOffsets` / `ConnectivityIdOffsets` tables —
# specs/data-handling/io.md §Schema.
const _VTKHDF_TOPOLOGIES = ("Vertices", "Lines", "Polygons", "Strips")

# Per-chunk byte target for appended datasets. Two constraints, both measured
# by benchmark/io_write.jl:
#
#   * it must stay within libhdf5's raw-data chunk cache (1 MB by default),
#     since a single frame is a *partial* write of a multi-frame chunk and is
#     serviced through the cache until the chunk fills; and
#   * HDF5 allocates whole chunks, so an over-deep chunk wastes file space on
#     any run shorter than one chunk. At 512 KB a short small-body run paid
#     2.46× its payload in file size; at 64 KB that falls to 1.33×, and to
#     1.01× at multi-cilium scale, with no measurable time cost either way.
#
# specs/data-handling/io.md §Chunking.
const _CHUNK_BYTES_TARGET = 64 * 1024

# Chunk depth for the two 1-D datasets appended one scalar per frame.
const _SCALAR_CHUNK_FRAMES = 256

function _chunk_frames(frame_size::Int, ::Type{E}) where {E}
    frame_bytes = frame_size * sizeof(E)
    return clamp(_CHUNK_BYTES_TARGET ÷ max(frame_bytes, 1), 1, 1024)
end

"""
    _create_appendable(parent, name, E, frame_shape, chunk_frames) -> HDF5.Dataset

Create a chunked dataset holding zero frames, extendable along its last
dimension. `frame_shape` is the shape of one frame's block; `()` gives a 1-D
dataset of one scalar per frame.
"""
function _create_appendable(
    parent, name::AbstractString, ::Type{E}, frame_shape::Tuple, chunk_frames::Int,
) where {E}
    return HDF5.create_dataset(
        parent, name, HDF5.datatype(E),
        HDF5.dataspace((frame_shape..., 0), max_dims = (frame_shape..., -1));
        chunk = (frame_shape..., chunk_frames),
    )
end

"""
    _write_ascii_attribute!(parent, name, value) -> Nothing

Write a fixed-length ASCII string attribute.

VTKHDF's `Type` attribute is an ASCII string, and the reference writer emits it
as a fixed-length ASCII dtype rather than an HDF5 variable-length string.
`HDF5.jl`'s default `String` attribute is variable-length, so build the type
explicitly.
"""
function _write_ascii_attribute!(parent, name::AbstractString, value::AbstractString)
    dtype = HDF5.Datatype(HDF5.API.h5t_copy(HDF5.API.H5T_C_S1))
    HDF5.API.h5t_set_size(dtype, length(value))
    HDF5.API.h5t_set_cset(dtype, HDF5.API.H5T_CSET_ASCII)
    dataspace = HDF5.Dataspace(HDF5.API.h5s_create(HDF5.API.H5S_SCALAR))
    attribute = HDF5.create_attribute(parent, name, dtype, dataspace)
    HDF5.API.h5a_write(attribute, dtype, Vector{UInt8}(value))
    close(attribute)
    return nothing
end

"""
    StepCount

One per-frame `Int64` table of the VTKHDF index: a `Steps` offset table or a
`NumberOf*` count. Every such entry is affine in the frame number —
`PartOffsets` is `frame - 1`, `PointOffsets` is `(frame - 1) * n_blobs`, the cell
counts are constant because the topology is static — so a table is its dataset
plus `constant + slope * (frame - 1)`.
"""
struct StepCount
    values::HDF5.Dataset
    constant::Int64
    slope::Int64
end

"""
    VTKHDFBookkeeping

The VTKHDF machinery that is not itself simulation data: the point coordinates,
the per-frame time values, and the index that tells a reader where each frame
lives.

The index — `NSteps`, every `Steps` offset table, every `NumberOf*` count — is
appended **every frame**, after the frame's data, and the file is then flushed.
A run killed between frames therefore leaves a store that opens and reads up
to its last complete frame; it never depends on `close` running —
specs/data-handling/io.md §Crash safety.
"""
struct VTKHDFBookkeeping
    points::HDF5.Dataset
    step_values::HDF5.Dataset
    # Every one-entry-per-frame Int64 table of the index.
    step_counts::Vector{StepCount}
    # `CellOffsets` and `ConnectivityIdOffsets`: one zero column per frame
    # (`(NSteps, NTopologies)` on disk), since the topology never changes.
    topology_offsets::NTuple{2,HDF5.Dataset}
    zero_column::Vector{Int64}
    # The `Steps/@NSteps` attribute, rewritten every frame from `n_steps_value`.
    n_steps::HDF5.Attribute
    n_steps_value::Base.RefValue{Int64}
    n_blobs::Int
end

"""
    PointFieldWriter{Field}

One per-frame VTKHDF `PointData` array. `Field` is the `IOConfig` field symbol,
carried in the type so the source array is resolved by dispatch rather than by
a runtime branch.
"""
struct PointFieldWriter{Field}
    values::HDF5.Dataset
end

"""
    FlatFieldWriter{Field}

One per-frame `(d, n_frames)` dataset under `/multiblob`. These are not point
arrays — they have one row per phase DOF or state scalar, not one per blob.
"""
struct FlatFieldWriter{Field}
    values::HDF5.Dataset
end

"""
    ScalarPointFieldWriter{Field, T}

One per-frame VTKHDF `PointData` array holding a single scalar per blob, as
opposed to `PointFieldWriter`'s 3-vector per blob. The source is not a flat
global array the workspace already maintains, so the writer owns the scratch
buffer it scatters into — one allocation at construction, none per frame.
"""
struct ScalarPointFieldWriter{Field, T}
    values::HDF5.Dataset
    buffer::Vector{T}
end

@inline _point_source(workspace, ::PointFieldWriter{:blob_velocities}) =
    workspace.blob_velocities
@inline _point_source(workspace, ::PointFieldWriter{:blob_forces}) =
    workspace.blob_forces

"""
    _fill_blob_phase!(buffer, workspace) -> buffer

Broadcast each body's phase across the blobs it owns.

The value is the body's prescription-axis state — for a `Cilium`, `mod2pi(ψ)`
(src/bodies/fourier_cilium.jl). Bodies that declare no prescription axis
(`RigidBody`, `BeadSpringDumbbell`) have no cyclic phase to colour by and get
`NaN`, which ParaView renders in its NaN colour rather than as a spurious zero.

Reusing `prescription_axis_state_vector` rather than adding a body method
keeps the render-side array off the `AbstractBody` interface: the declaration
that a body has a wrapped, bounded phase axis already exists for the
prescription machinery — specs/data-handling/io.md §Colouring.
"""
function _fill_blob_phase!(buffer::Vector{T}, workspace) where {T<:AbstractFloat}
    for (index, body) in enumerate(workspace.bodies)
        axis_state = prescription_axis_state_vector(body)
        value = isempty(axis_state) ? T(NaN) : T(axis_state[1])
        @views buffer[workspace.body_blob_ranges[index]] .= value
    end
    return buffer
end

mutable struct SimulationWriter{
    T<:AbstractFloat, N, WS, BK, PF<:Tuple, FF<:Tuple,
}
    config::IOConfig{N}
    run_directory::String
    store::HDF5.File
    workspace::WS

    bookkeeping::BK
    point_fields::PF
    flat_fields::FF

    # `/multiblob/time`. Mirrors `Steps/Values` so each half of the file is
    # self-contained; a run without a point cloud still records its times.
    time_dataset::HDF5.Dataset

    # Preallocated pack buffer for `:phase_state`; empty when not selected.
    phase_state_buffer::Vector{T}

    frame_counter::Int
    step_counter::Int

    # Accumulated wall clock spent writing, in nanoseconds. Instrumentation
    # lives on the component being instrumented, not on `SystemWorkspace` —
    # specs/data-handling/io.md §Performance.
    write_wall_clock_ns::UInt64
end

"""
    SimulationWriter(config::IOConfig, workspace::SystemWorkspace{T}) -> SimulationWriter

Construct a writer rooted at `config.output_directory/config.simulation_name`.

Creates the run directory (an error if it already exists unless
`config.overwrite`), opens `simulation.vtkhdf`, and builds every dataset the run
will append to, plus the static arrays (`body_id`, cell connectivity) and the
per-body index map. The file stays open until `close(writer)`.

The `/VTKHDF` group is created only when `:blob_positions` is selected: without
blob positions there is no point cloud to render, and VTKHDF requires one.
`/multiblob` is always created.
"""
function SimulationWriter(
    config::IOConfig{N}, workspace::SystemWorkspace{T},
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
    # format is newer than the HDF5 ParaView bundles; HDF5's compatibility
    # guarantee is one-directional, so an older library cannot read it —
    # specs/data-handling/io.md §HDF5 format version.
    store = HDF5.h5open(
        joinpath(run_directory, "simulation.vtkhdf"), "w";
        libver_bounds = (:earliest, v"1.10"),
    )

    bookkeeping, point_fields = :blob_positions in config.fields ?
        _build_vtkhdf!(store, workspace, config, T) :
        (nothing, ())

    multiblob = HDF5.create_group(store, "multiblob")
    HDF5.attributes(multiblob)["n_bodies"] = length(workspace.bodies)
    HDF5.attributes(multiblob)["n_blobs"] = workspace.n_blobs
    HDF5.attributes(multiblob)["schema_version"] = 1
    time_dataset = _create_appendable(multiblob, "time", T, (), _SCALAR_CHUNK_FRAMES)
    _write_body_index_map!(multiblob, workspace)

    phase_state_size = sum(phase_state_count(body) for body in workspace.bodies)
    flat_fields = _build_flat_fields!(
        multiblob, config, T, phase_state_size, workspace.total_phase_dof_count,
    )
    phase_state_buffer = :phase_state in config.fields ?
        Vector{T}(undef, phase_state_size) :
        Vector{T}(undef, 0)

    return SimulationWriter{
        T, N, typeof(workspace), typeof(bookkeeping),
        typeof(point_fields), typeof(flat_fields),
    }(
        config, run_directory, store, workspace,
        bookkeeping, point_fields, flat_fields,
        time_dataset, phase_state_buffer,
        0, 0, zero(UInt64),
    )
end

function _build_vtkhdf!(
    store::HDF5.File, workspace, config::IOConfig, ::Type{T},
) where {T<:AbstractFloat}
    n_blobs = workspace.n_blobs
    root = HDF5.create_group(store, "VTKHDF")
    HDF5.attributes(root)["Version"] = Int64[2, 0]
    _write_ascii_attribute!(root, "Type", "PolyData")

    block_chunk = _chunk_frames(3 * n_blobs, T) * n_blobs
    points = _create_appendable(root, "Points", T, (3,), block_chunk)

    # The index tables start empty and gain one entry per frame.
    step_counts = StepCount[]
    count_table(group, name, constant, slope) = push!(step_counts, StepCount(
        _create_appendable(group, name, Int64, (), _SCALAR_CHUNK_FRAMES),
        constant, slope,
    ))
    count_table(root, "NumberOfPoints", n_blobs, 0)

    for name in _VTKHDF_TOPOLOGIES
        group = HDF5.create_group(root, name)
        populated = name == "Vertices"
        # Static connectivity: one `Verts` cell per blob, written once and
        # re-read at offset 0 every step. An empty cell category still carries
        # a one-element offsets array.
        group["Offsets"] = populated ? collect(Int64, 0:n_blobs) : Int64[0]
        group["Connectivity"] = populated ? collect(Int64, 0:(n_blobs - 1)) : Int64[]
        cell_count = populated ? n_blobs : 0
        count_table(group, "NumberOfCells", cell_count, 0)
        count_table(group, "NumberOfConnectivityIds", cell_count, 0)
    end

    point_data = HDF5.create_group(root, "PointData")
    # Static point array assigning each blob its owning body's index — the
    # mechanism for masking by body in ParaView (Threshold on `body_id`).
    point_data["body_id"] = _body_id_array(workspace)

    steps = HDF5.create_group(root, "Steps")
    HDF5.attributes(steps)["NSteps"] = Int64(0)
    n_steps = HDF5.open_attribute(steps, "NSteps")
    step_values = _create_appendable(steps, "Values", T, (), _SCALAR_CHUNK_FRAMES)
    count_table(steps, "PartOffsets", 0, 1)
    count_table(steps, "NumberOfParts", 1, 0)
    count_table(steps, "PointOffsets", 0, n_blobs)
    topology_offsets = ntuple(2) do index
        name = ("CellOffsets", "ConnectivityIdOffsets")[index]
        _create_appendable(
            steps, name, Int64, (length(_VTKHDF_TOPOLOGIES),), _SCALAR_CHUNK_FRAMES,
        )
    end

    # A streamed point array's frames stride by n_blobs; `body_id`, written
    # once, is re-read at offset 0 every step.
    point_data_offsets = HDF5.create_group(steps, "PointDataOffsets")
    count_table(point_data_offsets, "body_id", 0, 0)

    point_fields = ()
    for field in (:blob_velocities, :blob_forces)
        field in config.fields || continue
        name = String(field)
        values = _create_appendable(point_data, name, T, (3,), block_chunk)
        count_table(point_data_offsets, name, 0, n_blobs)
        point_fields = (point_fields..., PointFieldWriter{field}(values))
    end

    # One scalar per point, so the frame shape is `()` and the chunk counts
    # elements rather than 3-vectors.
    if :blob_phase in config.fields
        values = _create_appendable(
            point_data, "blob_phase", T, (), _chunk_frames(n_blobs, T) * n_blobs,
        )
        count_table(point_data_offsets, "blob_phase", 0, n_blobs)
        point_fields = (
            point_fields...,
            ScalarPointFieldWriter{:blob_phase,T}(values, Vector{T}(undef, n_blobs)),
        )
    end

    bookkeeping = VTKHDFBookkeeping(
        points, step_values, step_counts, topology_offsets,
        zeros(Int64, length(_VTKHDF_TOPOLOGIES)), n_steps, Ref(zero(Int64)), n_blobs,
    )
    return (bookkeeping, point_fields)
end

function _build_flat_fields!(
    multiblob::HDF5.Group, config::IOConfig, ::Type{T},
    phase_state_size::Int, total_phase_dof_count::Int,
) where {T<:AbstractFloat}
    writers = ()
    if :phase_state in config.fields
        dataset = _create_appendable(
            multiblob, "phase_state", T, (phase_state_size,),
            _chunk_frames(phase_state_size, T),
        )
        writers = (writers..., FlatFieldWriter{:phase_state}(dataset))
    end
    # Phase velocities and generalised forces share the per-DOF rows.
    for field in (:phase_velocities, :generalised_forces)
        field in config.fields || continue
        dataset = _create_appendable(
            multiblob, String(field), T, (total_phase_dof_count,),
            _chunk_frames(total_phase_dof_count, T),
        )
        writers = (writers..., FlatFieldWriter{field}(dataset))
    end
    return writers
end

"Per-blob owning-body index, in the global blob ordering."
function _body_id_array(workspace)
    body_id = Vector{Int32}(undef, workspace.n_blobs)
    for (index, range) in enumerate(workspace.body_blob_ranges)
        body_id[range] .= Int32(index)
    end
    return body_id
end

"""
    _write_body_index_map!(multiblob, workspace) -> Nothing

Record each body's identity and its row blocks in the flat datasets, so
consumers read row ranges from the file instead of re-deriving them by summing
counts across bodies — specs/data-handling/io.md §Per-body index map.
"""
function _write_body_index_map!(multiblob::HDF5.Group, workspace)
    bodies_group = HDF5.create_group(multiblob, "bodies")
    phase_state_first = 1
    generalised_force_first = 1
    for (index, body) in enumerate(workspace.bodies)
        group = HDF5.create_group(bodies_group, "body_$(index)")
        attributes = HDF5.attributes(group)
        attributes["kind"] = string(nameof(typeof(body)))
        attributes["parameters"] = _toml_encode(body_parameters(body))
        attributes["blob_first"] = first(workspace.body_blob_ranges[index])
        attributes["blob_last"] = last(workspace.body_blob_ranges[index])
        attributes["phase_state_first"] = phase_state_first
        attributes["phase_state_count"] = phase_state_count(body)
        attributes["generalised_force_first"] = generalised_force_first
        attributes["phase_dof_count"] = phase_dof_count(body)
        phase_state_first += phase_state_count(body)
        generalised_force_first += phase_dof_count(body)
    end
    return nothing
end

# ---------------------------------------------------------------- appending --

@inline function _append_scalar!(dataset::HDF5.Dataset, frame::Int, value)
    HDF5.set_extent_dims(dataset, (frame,))
    dataset[frame] = value
    return nothing
end

@inline function _append_column!(
    dataset::HDF5.Dataset, source::AbstractVector, frame::Int,
)
    HDF5.set_extent_dims(dataset, (length(source), frame))
    dataset[:, frame] = source
    return nothing
end

@inline function _append_point_block!(
    dataset::HDF5.Dataset, source::AbstractVector, n_blobs::Int, frame::Int,
)
    # `reshape` returns a zero-allocation `ReshapedArray` sharing memory with
    # the workspace's flat global array. On disk the block presents as
    # `(n_blobs, 3)` — the canonical list-of-3D-points layout.
    HDF5.set_extent_dims(dataset, (3, frame * n_blobs))
    dataset[:, ((frame - 1) * n_blobs + 1):(frame * n_blobs)] =
        reshape(source, 3, n_blobs)
    return nothing
end

# Scalar-per-point sibling of `_append_point_block!`: one flat run of `n_blobs`
# values per frame, so the dataset is 1-D and needs no reshape.
@inline function _append_point_scalars!(
    dataset::HDF5.Dataset, source::AbstractVector, n_blobs::Int, frame::Int,
)
    HDF5.set_extent_dims(dataset, (frame * n_blobs,))
    dataset[((frame - 1) * n_blobs + 1):(frame * n_blobs)] = source
    return nothing
end

# Val-recursive walks over the field tuples: each recursive call specialises on
# a concrete index, so every field access is statically dispatched even though
# the tuples are heterogeneous.
@inline _write_point_fields!(::Tuple, _ws, ::Int, ::Int, ::Val{0}) = nothing
@inline function _write_point_fields!(
    fields::Tuple, workspace, n_blobs::Int, frame::Int, ::Val{I},
) where {I}
    _write_point_field!(fields[I], workspace, n_blobs, frame)
    return _write_point_fields!(fields, workspace, n_blobs, frame, Val(I - 1))
end

# One method per point-array kind, mirroring `_write_flat_field!`: the writer's
# type says both where the values come from and how a frame is shaped.
@inline function _write_point_field!(
    field::PointFieldWriter, workspace, n_blobs::Int, frame::Int,
)
    _append_point_block!(
        field.values, _point_source(workspace, field), n_blobs, frame,
    )
    return nothing
end

@inline function _write_point_field!(
    field::ScalarPointFieldWriter{:blob_phase}, workspace, n_blobs::Int, frame::Int,
)
    _fill_blob_phase!(field.buffer, workspace)
    _append_point_scalars!(field.values, field.buffer, n_blobs, frame)
    return nothing
end

@inline _write_flat_fields!(::Tuple, _ws, ::Vector, ::Int, ::Val{0}) = nothing
@inline function _write_flat_fields!(
    fields::Tuple, workspace, buffer::Vector, frame::Int, ::Val{I},
) where {I}
    _write_flat_field!(fields[I], workspace, buffer, frame)
    return _write_flat_fields!(fields, workspace, buffer, frame, Val(I - 1))
end

@inline function _write_flat_field!(
    field::FlatFieldWriter{:generalised_forces}, workspace, _buffer, frame::Int,
)
    _append_column!(field.values, workspace.assembled_generalised_forces, frame)
    return nothing
end

@inline function _write_flat_field!(
    field::FlatFieldWriter{:phase_velocities}, workspace, _buffer, frame::Int,
)
    _append_column!(field.values, workspace.assembled_phase_velocities, frame)
    return nothing
end

@inline function _write_flat_field!(
    field::FlatFieldWriter{:phase_state}, workspace, buffer::Vector, frame::Int,
)
    offset = 0
    for body in workspace.bodies
        offset = pack_phase_state!(buffer, body, offset)
    end
    _append_column!(field.values, buffer, frame)
    return nothing
end

_write_vtkhdf_frame!(::Nothing, _workspace, ::Int, _time) = nothing
function _write_vtkhdf_frame!(
    bookkeeping::VTKHDFBookkeeping, workspace, frame::Int, simulation_time,
)
    _append_scalar!(bookkeeping.step_values, frame, simulation_time)
    _append_point_block!(
        bookkeeping.points, workspace.blob_positions, bookkeeping.n_blobs, frame,
    )
    return nothing
end

# The index entries for one frame. Called after the frame's data is written, so
# the index never points at data that is not yet in the file.
_append_vtkhdf_index!(::Nothing, ::Int) = nothing
function _append_vtkhdf_index!(bookkeeping::VTKHDFBookkeeping, frame::Int)
    for count in bookkeeping.step_counts
        _append_scalar!(count.values, frame, count.constant + count.slope * (frame - 1))
    end
    for offsets in bookkeeping.topology_offsets
        _append_column!(offsets, bookkeeping.zero_column, frame)
    end
    bookkeeping.n_steps_value[] = frame
    HDF5.API.h5a_write(
        bookkeeping.n_steps, HDF5.hdf5_type_id(Int64), bookkeeping.n_steps_value,
    )
    return nothing
end

"""
    write_frame!(writer::SimulationWriter, simulation_time) -> Nothing

Append one frame at the given simulation time. Every selected field gains one
frame's worth of data, appended to a dataset that already exists; the source
data is read directly from the workspace's flat global arrays. The VTKHDF
index then gains the frame's entries and the file is flushed, so the store on
disk is complete and readable after every frame — specs/data-handling/io.md
§Crash safety. Increments `writer.frame_counter` and accumulates the write wall
clock.
"""
function write_frame!(
    writer::SimulationWriter{T}, simulation_time::Real,
) where {T<:AbstractFloat}
    start_ns = time_ns()
    workspace = writer.workspace
    writer.frame_counter += 1
    frame = writer.frame_counter
    simulation_time_typed = T(simulation_time)

    _append_scalar!(writer.time_dataset, frame, simulation_time_typed)
    _write_vtkhdf_frame!(
        writer.bookkeeping, workspace, frame, simulation_time_typed,
    )
    _write_point_fields!(
        writer.point_fields, workspace, workspace.n_blobs, frame,
        Val(length(writer.point_fields)),
    )
    _write_flat_fields!(
        writer.flat_fields, workspace, writer.phase_state_buffer, frame,
        Val(length(writer.flat_fields)),
    )
    _append_vtkhdf_index!(writer.bookkeeping, frame)
    flush(writer.store)

    writer.write_wall_clock_ns += time_ns() - start_ns
    return nothing
end

"""
    close(writer::SimulationWriter) -> Nothing

Close the underlying HDF5 file. The index is already complete — every frame
appends its own entries — so closing finalises nothing. Idempotent.
"""
function Base.close(writer::SimulationWriter)
    HDF5.isopen(writer.store) && HDF5.close(writer.store)
    return nothing
end

"""
    on_step!(writer::SimulationWriter, sim, metrics) -> Nothing
    on_step!(::Nothing, sim, metrics) -> Nothing

Per-step callback dispatched from `advance_timestep!`. The writer's own
`step_counter` decides when to emit a frame: a frame is written every
`writer.config.stride` calls. The no-op overload on `Nothing` provides the
type-stable default when no I/O is attached.
"""
on_step!(::Nothing, _sim, _metrics) = nothing

function on_step!(writer::SimulationWriter, sim, metrics)
    writer.step_counter += 1
    if writer.step_counter % writer.config.stride == 0
        write_frame!(writer, sim.time[])
    end
    return nothing
end
