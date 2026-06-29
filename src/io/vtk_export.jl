"""
    ParaViewVTKExport

ParaView-native VTK time-series output, written alongside the HDF5+XDMF
store — specs/data-handling/io.md.

ParaView 6.1.0's XDMF reader is unreliable (it crashes on HDF5+XDMF input
that is demonstrably valid — the HDF5 reads correctly under libhdf5 1.14,
the XDMF is the canonical `Polyvertex` pattern). This exporter sidesteps
the XDMF reader entirely by emitting a `simulation.pvd` collection that
references one `paraview/frame_<i>.vtp` `PolyData` file per saved frame,
read by ParaView's native, reliable PVD/VTP reader.

The blob point cloud is written with one `Verts` cell per blob so the
points render directly. Selected blob fields (`blob_velocities`,
`blob_forces`) ride along as `PointData` vectors. The `Verts` cells depend
only on `n_blobs`, so they are built once at construction and reused.

This duplicates the blob data already in `simulation.h5`; the storage /
performance trade is flagged for the by-body visualisation design pass
(see PLAN.md).
"""
mutable struct ParaViewVTKExport
    collection::WriteVTK.CollectionFile
    vtk_directory::String
    cells::Vector{WriteVTK.MeshCell{WriteVTK.PolyData.Verts, Tuple{Int}}}
    n_blobs::Int
    write_velocities::Bool
    write_forces::Bool
end

"""
    ParaViewVTKExport(run_directory, fields, n_blobs) -> ParaViewVTKExport

Open a `simulation.pvd` collection at `run_directory` and a `paraview/`
subdirectory for the per-frame `.vtp` files. `fields` is the `IOConfig`
field tuple — `blob_velocities` / `blob_forces` are attached as point data
when selected.
"""
function ParaViewVTKExport(
    run_directory::AbstractString, fields, n_blobs::Int,
)
    vtk_directory = joinpath(run_directory, "paraview")
    mkpath(vtk_directory)
    collection = WriteVTK.paraview_collection(joinpath(run_directory, "simulation"))
    cells = [WriteVTK.MeshCell(WriteVTK.PolyData.Verts(), (i,)) for i in 1:n_blobs]
    return ParaViewVTKExport(
        collection, vtk_directory, cells, n_blobs,
        :blob_velocities in fields, :blob_forces in fields,
    )
end

"""
    write_vtk_frame!(export, workspace, frame, simulation_time) -> Nothing
    write_vtk_frame!(::Nothing, args...) -> Nothing

Write one `.vtp` `PolyData` frame from the workspace's flat blob arrays and
add it to the `.pvd` collection at `simulation_time`. The `reshape`s are
zero-allocation `ReshapedArray`s sharing memory with the workspace.
"""
write_vtk_frame!(::Nothing, _workspace, _frame, _time) = nothing

function write_vtk_frame!(
    vtk_export::ParaViewVTKExport, workspace, frame::Int, simulation_time::Real,
)
    n_blobs = vtk_export.n_blobs
    frame_path = joinpath(vtk_export.vtk_directory, _frame_dataset_name(frame))
    vtp = WriteVTK.vtk_grid(
        frame_path, reshape(workspace.blob_positions, 3, n_blobs), vtk_export.cells,
    )
    if vtk_export.write_velocities
        vtp["blob_velocities"] = reshape(workspace.blob_velocities, 3, n_blobs)
    end
    if vtk_export.write_forces
        vtp["blob_forces"] = reshape(workspace.blob_forces, 3, n_blobs)
    end
    # Assigning into the collection both writes the `.vtp` and records it in
    # the `.pvd` at this timestep.
    vtk_export.collection[simulation_time] = vtp
    return nothing
end

"""
    close_vtk!(export) -> Nothing
    close_vtk!(::Nothing) -> Nothing

Finalise and write `simulation.pvd`. Idempotent enough for the writer's
`close`, which is itself guarded by `HDF5.isopen`.
"""
close_vtk!(::Nothing) = nothing
close_vtk!(vtk_export::ParaViewVTKExport) = (WriteVTK.vtk_save(vtk_export.collection); nothing)
