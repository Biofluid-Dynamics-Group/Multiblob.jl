"""
    IOConfig{N}

What a run writes and where — specs/data-handling/io.md §Output Configuration.

Fields:
- `simulation_name`: the run directory's name; the run lands in
  `output_directory/simulation_name/`.
- `output_directory`: where run directories are made.
- `stride`: steps between frames.
- `blob_stride`: steps between blob frames, a multiple of `stride`.
- `exclude`: optional parts left out, any of `IO_EXCLUDABLE`.
- `existing`: what to do when the run directory exists — `:error`;
  `:replace`, which deletes it and starts again; or `:resume`, which continues
  the run in it (specs/data-handling/io.md §Resume).

Plain data: the open run file lives on `SimulationWriter`.
"""
struct IOConfig{N}
    simulation_name::String
    output_directory::String
    stride::Int
    blob_stride::Int
    exclude::NTuple{N,Symbol}
    existing::Symbol
end

# The phase state, `time` and `step` are not here: replay and resume need them.
const IO_EXCLUDABLE = (
    :phase_velocities, :generalised_forces, :blob_positions, :blob_velocities,
    :blob_forces, :colouring,
)

const _IO_EXISTING = (:error, :replace, :resume)

"""
    IOConfig(
        simulation_name;
        output_directory = "./data", stride = 1, blob_stride = stride,
        exclude = (), existing = :error,
    ) -> IOConfig

Throws `ArgumentError` for a stride below 1, a blob stride that is not a
positive multiple of the stride, an unknown name in `exclude` or an unknown
`existing`, and for a `simulation_name` that is empty, contains a path
separator, or is `.` or `..`: `existing = :replace` deletes the run directory,
so the name must stay one directory inside `output_directory`.
"""
function IOConfig(
    simulation_name::AbstractString;
    output_directory::AbstractString = "./data",
    stride::Integer = 1,
    blob_stride::Integer = stride,
    exclude::Tuple{Vararg{Symbol}} = (),
    existing::Symbol = :error,
)
    stride >= 1 || throw(ArgumentError("IOConfig: stride must be at least 1; got $stride."))
    blob_stride >= 1 && blob_stride % stride == 0 || throw(ArgumentError(
        "IOConfig: blob_stride must be a positive multiple of stride = $stride; " *
        "got $blob_stride.",
    ))
    for part in exclude
        part in IO_EXCLUDABLE || throw(ArgumentError(
            "IOConfig: cannot exclude :$part; the parts that can be left out are " *
            "$(IO_EXCLUDABLE).",
        ))
    end
    existing in _IO_EXISTING || throw(ArgumentError(
        "IOConfig: existing must be one of $(_IO_EXISTING); got :$existing.",
    ))
    if isempty(simulation_name) || simulation_name in (".", "..") ||
            occursin('/', simulation_name) || occursin('\\', simulation_name)
        throw(ArgumentError(
            "IOConfig: the simulation name must name one directory; got " *
            "$(repr(simulation_name)).",
        ))
    end
    return IOConfig{length(exclude)}(
        String(simulation_name), String(output_directory), Int(stride),
        Int(blob_stride), exclude, existing,
    )
end
