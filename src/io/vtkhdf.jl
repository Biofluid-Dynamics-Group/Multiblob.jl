const _VTKHDF_TOPOLOGIES = ("Vertices", "Lines", "Polygons", "Strips")

"""
    IndexTable

One `Int64` table of the VTKHDF index, an entry per blob frame. Every entry is
affine in the blob-frame number — `PointOffsets` is `(k - 1) N`, the cell counts
are constant because the topology never changes — so a batch's entries are
computed when it is written, not buffered frame by frame.
"""
struct IndexTable
    buffered::BufferedDataset{Int64,0}
    constant::Int64
    slope::Int64
end

"""
    ParaViewIndex

What tells VTK where each blob frame lives: the `Int64` tables, the all-zero
`CellOffsets` and `ConnectivityIdOffsets` (one row of four per blob frame) and
`Steps/@NSteps`. A batch writes it after the data it indexes, so the index never
points at data that is not in the file — specs/data-handling/io.md §Crash safety.
"""
struct ParaViewIndex
    tables::Vector{IndexTable}
    topology_offsets::NTuple{2,BufferedDataset{Int64,1}}
    n_steps::HDF5.Attribute
    n_steps_value::Base.RefValue{Int64}
end

"""
    ColouringSeries

One colouring array: for every blob, its body's value of one periodic state row,
wrapped to `[0, period)`, as `Float32`; `NaN` for bodies without that row —
specs/data-handling/io.md §Colouring. `state_rows[b]` is the row's position in
the packed phase state of all bodies (0 if body `b` has no such row) and
`periods[b]` its period.
"""
struct ColouringSeries
    buffered::BufferedDataset{Float32,0}
    state_rows::Vector{Int}
    periods::Vector{Float64}
end

function _capture!(
    colouring::ColouringSeries, phase_state::Vector, blob_ranges::Vector{UnitRange{Int}},
    slot::Int,
)
    buffer = colouring.buffered.buffer
    offset = (slot - 1) * colouring.buffered.frame_length
    for (body, blobs) in enumerate(blob_ranges)
        row = colouring.state_rows[body]
        value = row == 0 ? NaN32 : Float32(mod(phase_state[row], colouring.periods[body]))
        for blob in blobs
            buffer[offset + blob] = value
        end
    end
    return nothing
end

const ColouringRows = Pair{String,Tuple{Vector{Int},Vector{Float64}}}

"""
    _colouring_rows(bodies, state_ranges) -> Vector{ColouringRows}

One entry per name of a state row with a finite period, in the order the bodies
first declare them: for each body, the row's position in the packed phase state
(0 if the body has no such row) and its period. The periods come from the spaces
the bodies declare; nothing here knows what a circle is.
"""
function _colouring_rows(bodies::Tuple, state_ranges::Vector{UnitRange{Int}})
    rows = ColouringRows[]
    n_bodies = length(bodies)
    for (body_index, body) in enumerate(bodies)
        names = phase_state_names(body)
        for (row, period) in enumerate(phase_state_periods(body))
            isfinite(period) || continue
            entry = findfirst(pair -> first(pair) == names[row], rows)
            if entry === nothing
                push!(rows, names[row] => (zeros(Int, n_bodies), fill(NaN, n_bodies)))
                entry = length(rows)
            end
            positions, periods = last(rows[entry])
            positions[body_index] = state_ranges[body_index][row]
            periods[body_index] = period
        end
    end
    return rows
end

"Per-blob index of the owning body, in the global blob order."
function _body_index_array(workspace)
    body_index = Vector{Int32}(undef, workspace.n_blobs)
    for (index, range) in enumerate(workspace.body_blob_ranges)
        body_index[range] .= Int32(index)
    end
    return body_index
end

"""
    _write_ascii_attribute!(parent, name, value) -> Nothing

Write a fixed-length ASCII string attribute. VTKHDF's `Type` attribute is one,
as the reference writer emits it; `HDF5.jl` writes a `String` as a
variable-length string, so the type is built explicitly.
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

"A second name `name` for the object at `target`, both paths from the file root."
_hard_link!(file::HDF5.File, target::AbstractString, name::AbstractString) =
    HDF5.API.h5l_create_hard(
        file, target, file, name, HDF5.API.H5P_DEFAULT, HDF5.API.H5P_DEFAULT,
    )

"""
    _blob_part!(layout, file, workspace, exclude, colouring_rows, capacity)
        -> (blob_time, blob_series, colouring, index)

Every dataset of the blob fields, with buffers for `capacity` blob frames;
created for a new run, opened to resume one (`layout`). With blob positions,
they live in the ParaView part and `/blobs` gives them second names; without,
there are no points to draw, so the remaining fields are ordinary datasets under
`/blobs` and there is neither an index nor colouring.
"""
function _blob_part!(
    layout, file::HDF5.File, workspace::SystemWorkspace{T}, exclude::Tuple,
    colouring_rows, capacity::Int,
) where {T<:AbstractFloat}
    n = workspace.n_blobs
    fields = [
        (name, source) for (part, name, source) in (
            (:blob_velocities, "velocities", workspace.blob_velocities),
            (:blob_forces, "forces", workspace.blob_forces),
        ) if !(part in exclude)
    ]
    blob_field(parent, name, source) = GatheredSeries(
        BufferedDataset(layout, parent, name, T, (3,), n, capacity), source, [1:(3n)],
    )

    if :blob_positions in exclude
        blobs = _group(layout, file, "blobs")
        _once(() -> blobs["body_index"] = _body_index_array(workspace), layout)
        blob_time = BufferedDataset(layout, blobs, "time", Float64, (), 1, capacity)
        series = GatheredSeries{T,1}[
            blob_field(blobs, name, source) for (name, source) in fields
        ]
        return blob_time, series, ColouringSeries[], nothing
    end

    root = _group(layout, file, "VTKHDF")
    _once(layout) do
        HDF5.attributes(root)["Version"] = Int64[2, 0]
        _write_ascii_attribute!(root, "Type", "PolyData")
    end
    tables = IndexTable[]
    function table!(parent, name, constant, slope)
        buffered = BufferedDataset(layout, parent, name, Int64, (), 1, capacity)
        push!(tables, IndexTable(buffered, constant, slope))
    end

    series = [blob_field(root, "Points", workspace.blob_positions)]
    table!(root, "NumberOfPoints", n, 0)
    for name in _VTKHDF_TOPOLOGIES
        group = _group(layout, root, name)
        populated = name == "Vertices"
        # One vertex cell per blob, written once and re-read at offset 0 every
        # step. An empty cell category still carries a one-element offsets array.
        _once(layout) do
            group["Offsets"] = populated ? collect(Int64, 0:n) : Int64[0]
            group["Connectivity"] = populated ? collect(Int64, 0:(n - 1)) : Int64[]
        end
        cells = populated ? n : 0
        table!(group, "NumberOfCells", cells, 0)
        table!(group, "NumberOfConnectivityIds", cells, 0)
    end

    steps = _group(layout, root, "Steps")
    _once(() -> HDF5.attributes(steps)["NSteps"] = Int64(0), layout)
    blob_time = BufferedDataset(layout, steps, "Values", Float64, (), 1, capacity)
    table!(steps, "PartOffsets", 0, 1)
    table!(steps, "NumberOfParts", 1, 0)
    table!(steps, "PointOffsets", 0, n)
    n_topologies = length(_VTKHDF_TOPOLOGIES)
    topology_offsets = map(("CellOffsets", "ConnectivityIdOffsets")) do name
        zero_rows = BufferedDataset(
            layout, steps, name, Int64, (n_topologies,), 1, capacity,
        )
        fill!(zero_rows.buffer, 0)
        zero_rows
    end

    point_data = _group(layout, root, "PointData")
    offsets = _group(layout, steps, "PointDataOffsets")
    # Static: written once, so every step re-reads it at offset 0.
    _once(() -> point_data["body_index"] = _body_index_array(workspace), layout)
    table!(offsets, "body_index", 0, 0)
    for (name, source) in fields
        push!(series, blob_field(point_data, name, source))
        table!(offsets, name, 0, n)
    end

    colouring = ColouringSeries[]
    if !(:colouring in exclude)
        for (name, (state_rows, periods)) in colouring_rows
            buffered = BufferedDataset(layout, point_data, name, Float32, (), n, capacity)
            _once(layout) do
                HDF5.attributes(buffered.dataset)["colouring_array"] =
                    "for colouring only: each blob holds its body's $(name), wrapped " *
                    "to [0, period); NaN for bodies without it. Unwrapped values are " *
                    "in /bodies/<group>/phase_state."
            end
            push!(colouring, ColouringSeries(buffered, state_rows, periods))
            table!(offsets, name, 0, n)
        end
    end

    _once(layout) do
        HDF5.create_group(file, "blobs")
        _hard_link!(file, "VTKHDF/Points", "blobs/positions")
        for (name, _) in fields
            _hard_link!(file, "VTKHDF/PointData/" * name, "blobs/" * name)
        end
        _hard_link!(file, "VTKHDF/PointData/body_index", "blobs/body_index")
        _hard_link!(file, "VTKHDF/Steps/Values", "blobs/time")
    end

    index = ParaViewIndex(
        tables, topology_offsets, HDF5.open_attribute(steps, "NSteps"), Ref(zero(Int64)),
    )
    return blob_time, series, colouring, index
end

"Set `Steps/@NSteps`, the number of blob frames VTK reads."
function _set_n_steps!(index::ParaViewIndex, n_steps::Int)
    index.n_steps_value[] = n_steps
    HDF5.API.h5a_write(index.n_steps, HDF5.hdf5_type_id(Int64), index.n_steps_value)
    return nothing
end

_write_index!(::Nothing, ::Int, ::Int) = nothing

function _write_index!(index::ParaViewIndex, blob_frames_before::Int, n::Int)
    n == 0 && return nothing
    for table in index.tables
        for k in 1:n
            blob_frame = blob_frames_before + k
            table.buffered.buffer[k] = table.constant + table.slope * (blob_frame - 1)
        end
        _write_frames!(table.buffered, blob_frames_before, n)
    end
    for zero_rows in index.topology_offsets
        _write_frames!(zero_rows, blob_frames_before, n)
    end
    _set_n_steps!(index, blob_frames_before + n)
    return nothing
end
