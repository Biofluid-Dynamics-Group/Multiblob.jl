"""
    export_hdf5(run_directory; output_path = nothing) -> String

Write a run's data as plain, conventionally-shaped HDF5 arrays and return the
path written — specs/data-handling/io.md §Plain-array export.

This is a **post-processing** step. It is never called from the simulation
loop, and it reads nothing the canonical store does not already hold; its whole
purpose is to hand a run to tools that expect one contiguous array per field:

```text
/time                (n_frames,)
/blob_positions      (3, n_blobs, n_frames)
/blob_velocities     (3, n_blobs, n_frames)
/blob_forces         (3, n_blobs, n_frames)
/phase_state         (n_state_scalars, n_frames)
/phase_velocities    (n_phase_dofs, n_frames)
/generalised_forces  (n_phase_dofs, n_frames)
/bodies/body_<i>     the run's per-body index map, carried across
```

Fields the run did not record are omitted rather than written empty. The
per-body index map travels with the export so a downstream reader can still
find one body's rows without knowing the body ordering.

Julia's `(3, n_blobs, n_frames)` presents to Python as `(n_frames, n_blobs, 3)`
and to MATLAB's `h5read` as `(3, n_blobs, n_frames)`; in every case it is one
call and no reshape, which the canonical store's frame-concatenated `Points`
dataset cannot offer.
"""
function export_hdf5(
    run_directory::AbstractString; output_path::Union{Nothing,AbstractString} = nothing,
)
    destination = output_path === nothing ?
        joinpath(run_directory, "simulation.h5") :
        String(output_path)
    mkpath(dirname(destination))

    SimulationRun(run_directory) do run
        # Cap the format for the same reason the canonical store does: consumers
        # bundle their own libhdf5, often an old one, and HDF5's compatibility
        # guarantee runs one way only.
        HDF5.h5open(destination, "w"; libver_bounds = (:earliest, v"1.10")) do file
            file["time"] = read_time(run)

            for (field, name) in (
                (:positions, "blob_positions"),
                (:velocities, "blob_velocities"),
                (:forces, "blob_forces"),
            )
                haskey(run.store, _BLOB_FIELD_PATHS[field]) || continue
                file[name] = read_blob_field(run, field)
            end

            haskey(run.store, "multiblob/phase_state") &&
                (file["phase_state"] = read_phase_state(run))
            haskey(run.store, "multiblob/phase_velocities") &&
                (file["phase_velocities"] = read_phase_velocities(run))
            haskey(run.store, "multiblob/generalised_forces") &&
                (file["generalised_forces"] = read_generalised_forces(run))

            _export_body_index_map!(file, run)
        end
    end
    return destination
end

function _export_body_index_map!(file::HDF5.File, run::SimulationRun)
    bodies_group = HDF5.create_group(file, "bodies")
    for (index, record) in enumerate(body_records(run))
        group = HDF5.create_group(bodies_group, "body_$(index)")
        attributes = HDF5.attributes(group)
        attributes["kind"] = record.kind
        attributes["parameters"] = _toml_encode(record.parameters)
        attributes["blob_first"] = first(record.blob_range)
        attributes["blob_last"] = last(record.blob_range)
        attributes["phase_state_first"] = first(record.phase_state_rows)
        attributes["phase_state_count"] = length(record.phase_state_rows)
        attributes["generalised_force_first"] = first(record.generalised_force_rows)
        attributes["phase_dof_count"] = length(record.generalised_force_rows)
    end
    return nothing
end
