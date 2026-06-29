"""
    IOConfig{N}

Declarative output policy for a simulation run — specs/data-handling/io.md.

Fields:
- simulation_name: subdirectory name under `output_directory`; the run lands
  in `output_directory/simulation_name/`.
- output_directory: base directory for runs (default `"./data"`).
- stride: write a frame every `stride` completed timesteps.
- fields: tuple of `Symbol`s naming which datasets to write. Must be a subset
  of `(:phase_state, :blob_positions, :blob_velocities, :blob_forces,
  :generalised_forces)`.
- overwrite: if `false` (default), constructing a writer over an existing run
  directory is an error; if `true`, the directory is reused.
- paraview_vtk: if `true` (default) and `:blob_positions` is selected, also
  emit a ParaView-native VTK time series (`simulation.pvd` + per-frame
  `paraview/frame_<i>.vtp`) alongside the HDF5+XDMF store. This is the
  reliably-renderable output (ParaView's XDMF reader is unreliable). Set
  `false` to skip the per-frame `.vtp` writes — a meaningful cost on long /
  large-`n_blobs` runs, and the lever the allocation-budget test exercises.

The struct is plain data — no file handles, no allocations. The runtime
resource (open HDF5 file, dataset handles, XDMF buffer, VTK collection)
lives on `HDFXDMFWriter`.
"""
struct IOConfig{N}
    simulation_name::String
    output_directory::String
    stride::Int
    fields::NTuple{N,Symbol}
    overwrite::Bool
    paraview_vtk::Bool
end

const ALLOWED_IO_FIELDS = (
    :phase_state, :blob_positions, :blob_velocities, :blob_forces,
    :generalised_forces
)

"""
    IOConfig(simulation_name; stride, fields, output_directory="./data",
             overwrite=false, paraview_vtk=true) -> IOConfig

Keyword constructor with validation. Throws `ArgumentError` for unknown field
names or non-positive stride.
"""
function IOConfig(
    simulation_name::AbstractString;
    stride::Integer,
    fields::Tuple{Vararg{Symbol}},
    output_directory::AbstractString = "./data",
    overwrite::Bool = false,
    paraview_vtk::Bool = true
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
        paraview_vtk
    )
end
