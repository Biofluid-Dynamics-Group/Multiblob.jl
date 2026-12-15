const _CHUNK_BYTES_TARGET = 64 * 1024  # must be within chunk caches

_chunk_frames(frame_bytes::Int) = clamp(_CHUNK_BYTES_TARGET ÷ max(frame_bytes, 1), 1, 1024)

"""
    BufferedDataset{E,D}

An appendable dataset and the buffer its next frames wait in. The dataset has
the `D` dimensions `leading`, then a last dimension that grows: each frame adds
`width` entries to it, 1 for most series and the number of blobs for the
ParaView arrays, which put each frame's blobs after the previous frame's. Frame
`k` of a batch occupies `buffer[(k - 1) * frame_length .+ (1:frame_length)]`.
"""
struct BufferedDataset{E,D}
    dataset::HDF5.Dataset
    buffer::Vector{E}
    leading::NTuple{D,Int}
    width::Int
    frame_length::Int
end

"""
    BufferedDataset(parent, name, E, leading, width, capacity) -> BufferedDataset

Create the dataset, holding no frames, chunked in whole frames, with a buffer for
`capacity` frames.
"""
function BufferedDataset(
    parent, name::AbstractString, ::Type{E}, leading::NTuple{D,Int}, width::Int,
    capacity::Int,
) where {E,D}
    frame_length = prod(leading; init = 1) * width
    chunk_entries = _chunk_frames(frame_length * sizeof(E)) * width
    dataset = HDF5.create_dataset(
        parent, name, HDF5.datatype(E),
        HDF5.dataspace((leading..., 0); max_dims = (leading..., -1));
        chunk = (leading..., chunk_entries),
    )
    buffer = Vector{E}(undef, capacity * frame_length)
    return BufferedDataset{E,D}(dataset, buffer, leading, width, frame_length)
end

"""
    _write_frames!(buffered::BufferedDataset, frames_before, n) -> Nothing

Append the first `n` buffered frames to the dataset, which holds `frames_before`
frames. The write reads the buffer in place, so it copies nothing and allocates
only the dataspace handles.
"""
function _write_frames!(
    buffered::BufferedDataset{E}, frames_before::Int, n::Int,
) where {E}
    n == 0 && return nothing
    leading = buffered.leading
    first_entry = frames_before * buffered.width
    entries = n * buffered.width
    HDF5.set_extent_dims(buffered.dataset, (leading..., first_entry + entries))
    file_space = HDF5.dataspace(buffered.dataset)
    memory_space = HDF5.dataspace((leading..., entries))
    memory_type = HDF5.datatype(E)
    new_entries = (first_entry + 1):(first_entry + entries)
    try
        HDF5.select_hyperslab!(file_space, (map(d -> 1:d, leading)..., new_entries))
        HDF5.API.h5d_write(
            buffered.dataset, memory_type, memory_space, file_space,
            buffered.dataset.xfer, buffered.buffer,
        )
    finally
        close(memory_type)
        close(memory_space)
        close(file_space)
    end
    return nothing
end

"""
    GatheredSeries{T,D}

A series whose frames are copied from one of the solver's flat arrays: a frame
is `source[range]` for each range in `ranges`, one after another. The gather is
how a group's members, wherever the solver keeps them, become one column each.
"""
struct GatheredSeries{T,D}
    buffered::BufferedDataset{T,D}
    source::Vector{T}
    ranges::Vector{UnitRange{Int}}
end

function _capture!(series::GatheredSeries, slot::Int)
    buffer = series.buffered.buffer
    destination = (slot - 1) * series.buffered.frame_length
    for range in series.ranges
        copyto!(buffer, destination + 1, series.source, first(range), length(range))
        destination += length(range)
    end
    return nothing
end
