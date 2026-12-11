"""
    IOConfig{N}

Declarative output policy for a simulation run — specs/data-handling/io.md.

Fields:
- simulation_name: subdirectory name under `output_directory`; the run lands
  in `output_directory/simulation_name/`.
- output_directory: base directory for runs (default `"./data"`).
- stride: write a frame every `stride` completed timesteps.
- fields: tuple of `Symbol`s naming which datasets to write. Must be a subset
  of `(:phase_state, :phase_velocities, :blob_positions, :blob_velocities,
  :blob_forces, :blob_phase, :generalised_forces)`.
- overwrite: if `false` (default), constructing a writer over an existing run
  directory is an error; if `true`, the directory is reused.

Selecting `:blob_positions` is what gives the run a point cloud, and hence a
`/VTKHDF` group that ParaView can open. Without it the store holds only the
`/multiblob` analysis groups.

The struct is plain data — no file handles, no allocations. The runtime
resource (the open store and its dataset handles) lives on `SimulationWriter`.
"""
struct IOConfig{N}
    simulation_name::String
    output_directory::String
    stride::Int
    fields::NTuple{N,Symbol}
    overwrite::Bool
end

const ALLOWED_IO_FIELDS = (
    :phase_state, :phase_velocities, :blob_positions, :blob_velocities,
    :blob_forces, :blob_phase, :generalised_forces,
)

"""
    IOConfig(simulation_name; stride, fields, output_directory="./data",
             overwrite=false) -> IOConfig

Keyword constructor with validation. Throws `ArgumentError` for unknown field
names or non-positive stride.
"""
function IOConfig(
    simulation_name::AbstractString;
    stride::Integer,
    fields::Tuple{Vararg{Symbol}},
    output_directory::AbstractString = "./data",
    overwrite::Bool = false,
)
    stride > 0 || throw(ArgumentError("IOConfig stride must be positive, got $stride."))
    for field in fields
        field in ALLOWED_IO_FIELDS || throw(ArgumentError(
            "IOConfig field :$field is not one of $(ALLOWED_IO_FIELDS)."
        ))
    end
    return IOConfig{length(fields)}(
        String(simulation_name),
        String(output_directory),
        Int(stride),
        fields,
        overwrite,
    )
end
