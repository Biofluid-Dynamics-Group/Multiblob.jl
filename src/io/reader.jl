"""
    BodyRecord

One body's identity and its row blocks in a run's flat datasets, as recorded in
the store's per-body index map — specs/data-handling/io.md §Per-body index map.

`blob_range` indexes the global blob ordering; `phase_state_rows` and
`generalised_force_rows` index the rows of `phase_state` and
`generalised_forces` respectively. The two row ranges differ in length whenever
a body packs more state scalars than it has velocity DOFs — a rigid body has 6
DOFs but 7 state scalars, because orientation is a unit quaternion.
"""
struct BodyRecord
    kind::String
    parameters::Dict{String,Any}
    blob_range::UnitRange{Int}
    phase_state_rows::UnitRange{Int}
    generalised_force_rows::UnitRange{Int}
end

"""
    SimulationRun

Read handle for a completed run directory.

This is the only supported way to read a run. It hides the store's internal
division between the `/VTKHDF` groups ParaView reads and the `/multiblob`
groups it ignores, the concatenated-frame layout of the point arrays, and every
per-body offset. Consumers ask for a field and get an array in the shape they
expect.

Construct with a run directory, and close it when done — or use the do-block
form, which closes on the way out:

```julia
SimulationRun(run_directory) do run
    positions = read_blob_field(run, :positions; body = 2)
end
```
"""
struct SimulationRun
    run_directory::String
    store::HDF5.File
    n_blobs::Int
    n_frames::Int
    records::Vector{BodyRecord}
end

const _STORE_FILENAME = "simulation.vtkhdf"

# Maps the reader's field selector onto its dataset path. `:positions` lives in
# the VTKHDF geometry rather than in `PointData`, because the point coordinates
# *are* the geometry — the one place the two halves of the file are not
# symmetric.
const _BLOB_FIELD_PATHS = Dict(
    :positions  => "VTKHDF/Points",
    :velocities => "VTKHDF/PointData/blob_velocities",
    :forces     => "VTKHDF/PointData/blob_forces",
)

"""
    SimulationRun(run_directory) -> SimulationRun
    SimulationRun(f::Function, run_directory)

Open the store in `run_directory` for reading.
"""
function SimulationRun(run_directory::AbstractString)
    store_path = joinpath(run_directory, _STORE_FILENAME)
    isfile(store_path) || throw(ArgumentError(
        "No $(_STORE_FILENAME) in $(run_directory).",
    ))
    store = HDF5.h5open(store_path, "r")
    multiblob = store["multiblob"]
    n_blobs = read(HDF5.attributes(multiblob)["n_blobs"])
    n_bodies = read(HDF5.attributes(multiblob)["n_bodies"])
    n_frames = length(multiblob["time"])
    records = [_read_body_record(multiblob["bodies"]["body_$(i)"]) for i in 1:n_bodies]
    return SimulationRun(String(run_directory), store, n_blobs, n_frames, records)
end

function SimulationRun(f::Function, run_directory::AbstractString)
    run = SimulationRun(run_directory)
    try
        return f(run)
    finally
        close(run)
    end
end

function _read_body_record(group::HDF5.Group)
    attributes = HDF5.attributes(group)
    blob_first = read(attributes["blob_first"])
    phase_state_first = read(attributes["phase_state_first"])
    generalised_force_first = read(attributes["generalised_force_first"])
    return BodyRecord(
        read(attributes["kind"]),
        TOML.parse(read(attributes["parameters"])),
        blob_first:read(attributes["blob_last"]),
        phase_state_first:(phase_state_first + read(attributes["phase_state_count"]) - 1),
        generalised_force_first:(
            generalised_force_first + read(attributes["phase_dof_count"]) - 1
        ),
    )
end

Base.close(run::SimulationRun) = (HDF5.isopen(run.store) && HDF5.close(run.store); nothing)

function Base.show(io::IO, run::SimulationRun)
    print(
        io, "SimulationRun(\"", run.run_directory, "\", ",
        length(run.records), " bodies, ", run.n_blobs, " blobs, ",
        run.n_frames, " frames)",
    )
end

"""
    body_records(run::SimulationRun) -> Vector{BodyRecord}

Every body's identity and row blocks, in the order the simulation held them.
"""
body_records(run::SimulationRun) = run.records

"""
    read_time(run::SimulationRun) -> Vector

Simulation time at each saved frame.
"""
read_time(run::SimulationRun) = read(run.store["multiblob"]["time"])

function _require(run::SimulationRun, path::AbstractString, what::AbstractString)
    haskey(run.store, path) || throw(ArgumentError(
        "Run $(run.run_directory) has no $(what); add it to IOConfig.fields " *
        "and re-run.",
    ))
    return run.store[path]
end

function _checked_record(run::SimulationRun, body::Int)
    checkbounds(Bool, run.records, body) || throw(ArgumentError(
        "Run $(run.run_directory) has $(length(run.records)) bodies; " *
        "asked for body $(body).",
    ))
    return run.records[body]
end

"""
    read_blob_field(run, which; body = nothing) -> Array{T,3}

Read a per-blob vector field as `(3, n_blobs, n_frames)`, or, when `body` is
given, just that body's blobs as `(3, blob_count, n_frames)`.

`which` is `:positions`, `:velocities`, or `:forces`.

On disk these are stored as one long `(3, n_blobs * n_frames)` run of frames —
the layout VTKHDF reads — so the whole-run form is a reshape rather than a copy
of a copy. The per-body form reads only that body's columns from each frame,
so slicing one cilium out of an array does not pull the whole array into
memory.
"""
function read_blob_field(
    run::SimulationRun, which::Symbol; body::Union{Nothing,Int} = nothing,
)
    haskey(_BLOB_FIELD_PATHS, which) || throw(ArgumentError(
        "read_blob_field: unknown field :$(which); expected one of " *
        "$(sort(collect(keys(_BLOB_FIELD_PATHS)))).",
    ))
    dataset = _require(run, _BLOB_FIELD_PATHS[which], "blob $(which)")
    n_blobs, n_frames = run.n_blobs, run.n_frames

    if body === nothing
        return reshape(read(dataset), 3, n_blobs, n_frames)
    end

    range = _checked_record(run, body).blob_range
    output = Array{eltype(dataset),3}(undef, 3, length(range), n_frames)
    for frame in 1:n_frames
        first_column = (frame - 1) * n_blobs + first(range)
        output[:, :, frame] = dataset[:, first_column:(first_column + length(range) - 1)]
    end
    return output
end

function _read_flat(
    run::SimulationRun, name::AbstractString, what::AbstractString,
    rows_of::Function, body::Union{Nothing,Int},
)
    dataset = _require(run, "multiblob/" * name, what)
    body === nothing && return read(dataset)
    rows = rows_of(_checked_record(run, body))
    return dataset[rows, :]
end

"""
    read_phase_state(run; body = nothing) -> Matrix

Read packed phase state as `(n_state_scalars, n_frames)`, or, when `body` is
given, that body's rows alone — the generic "read ψ(t) for one body" accessor.

The meaning of a body's rows is the body's own packing convention; see its
specification under `specs/bodies/`.
"""
read_phase_state(run::SimulationRun; body::Union{Nothing,Int} = nothing) =
    _read_flat(run, "phase_state", "phase state", r -> r.phase_state_rows, body)

"""
    read_generalised_forces(run; body = nothing) -> Matrix

Read the generalised-force vector as `(n_phase_dofs, n_frames)`, or, when `body`
is given, that body's rows alone.

u-type rows carry the prescribed force; k-type rows carry the recovered
reaction generalised force — specs/data-handling/io.md §Generalised forces.
"""
read_generalised_forces(run::SimulationRun; body::Union{Nothing,Int} = nothing) =
    _read_flat(
        run, "generalised_forces", "generalised forces",
        r -> r.generalised_force_rows, body,
    )

"""
    read_phase_velocities(run; body = nothing) -> Matrix

Read the phase velocity ψ̇ as `(n_phase_dofs, n_frames)`, or, when `body` is
given, that body's rows alone. The rows are those of the generalised forces:
k-type rows carry the prescribed velocity, u-type rows the solved one.
"""
read_phase_velocities(run::SimulationRun; body::Union{Nothing,Int} = nothing) =
    _read_flat(
        run, "phase_velocities", "phase velocities",
        r -> r.generalised_force_rows, body,
    )
