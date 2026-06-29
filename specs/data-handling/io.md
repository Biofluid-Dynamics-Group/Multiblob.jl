# Data I/O

This specification defines the output format and output policy for simulation data.

## Purpose

The I/O layer records simulation state for analysis, debugging, and visualization without changing the internal architecture of the solver. The chosen output format is:

- HDF5 for numerical data storage,
- XDMF metadata for visualization in ParaView.

## Core Idea

The computational core uses global contiguous arrays and body-owned persistent state. The I/O layer exports selected parts of that state into a stable external file format. The output format should reflect the simulation state clearly, but it should not force the internal solver implementation to mirror the file layout exactly.

## File Formats

### HDF5

HDF5 is used as the main binary storage format.

It is chosen because it supports:

- structured datasets,
- extension along a time dimension,
- efficient binary storage,
- compatibility with large numerical arrays.

### XDMF

XDMF metadata is written alongside the HDF5 data so that ParaView can read the blob geometry and associated fields directly. Blob data are represented as a `Polyvertex` topology.

## Output Configuration

Output is controlled by a configuration object specifying:

- output filename,
- save stride,
- which optional fields to write.

At minimum, the design should allow selective saving of:

- phase state,
- blob positions,
- blob velocities,
- blob forces,
- generalised forces.

This keeps output policy flexible without complicating the simulation core.

## Exported Data

The output layer may export datasets such as:

- simulation time,
- phase data,
- blob positions,
- blob velocities,
- blob forces,
- generalised forces (one row per local DOF; one column per output frame),
- body IDs,
- component IDs.

The exact internal path names may be chosen by implementation, but the exported structure should remain stable once adopted.

### Generalised forces

The `:generalised_forces` field exports the full generalised-force vector $\mathbf{Q}$ at every output frame, with shape $(d, n_{\text{frames}})$ where $d$ is the total number of local phase DOFs across all bodies (matching the global ordering in [indexing_and_state.md](../array-layout/indexing_and_state.md)). The u-type rows reproduce the prescribed force values supplied by the user; the k-type rows deliver the reaction generalised forces $\mathbf{Q}_k = -\mathbf{K}_k^\top \mathbf{\Lambda}$ derived from the solve. This is the workflow primitive that lets a calibration run hand off forces to an emergent run — see [prescriptions.md](prescriptions.md) §Reaction-Force Recovery.

## Prescription Files

Every run also writes per-body prescription files at startup:

```
{output_directory}/{simulation_name}/prescriptions/body_<i>.h5
```

One file per body, capturing the full per-DOF prescription tuple (sources, axes, kinds, body parameters). The file is written before the first timestep regardless of source kind, so the run's I/O surface is uniform: any simulation produces a portable, self-describing prescription record. Layout, loading rules, and the run-start sampling defaults for analytic sources are specified in [prescriptions.md](prescriptions.md).

## Relation to Internal Arrays

The internal solver uses contiguous global arrays for spatial blob data. This is compatible with efficient export, especially for blob positions, velocities, and forces.

Where possible, output should write directly from existing global arrays or their cheap reshaped views rather than constructing unnecessary copies. This is especially relevant for large datasets written every few timesteps.

## Time-Series Layout

The output format should support appending frames over time. For HDF5, this means datasets should be created in a way that allows extension along the saved-frame dimension. Chunked datasets are appropriate for this and are part of the intended design.

### Blob-field datasets: per-frame layout

The three blob-field datasets `blob_positions`, `blob_velocities`, and `blob_forces` are visualised in ParaView through the XDMF descriptor and must be laid out so that ParaView reads them directly.

Each blob field is an HDF5 **group** holding one fixed-size dataset per saved frame:

```
/blob_positions/frame_00000     Julia (3, n_blobs)  → on disk (n_blobs, 3)
/blob_positions/frame_00001
/blob_velocities/frame_00000
/blob_forces/frame_00000
```

Per-frame datasets are named `frame_<i>` with `i` the 0-based, zero-padded frame index so HDF5-browser listings sort naturally.

Julia is column-major and libhdf5 stores rows-fast on disk; `HDF5.jl` does not transpose. A per-frame Julia array of declared shape $(3, n_{\text{blobs}})$ presents to a C/Python/VTK reader as $(n_{\text{blobs}}, 3)$ — the canonical XDMF "list of 3D points" layout, with each blob's xyz triple contiguous on disk. Each frame's geometry is then a plain `Uniform` `DataItem` (below), the universally-read pattern.

Datasets that are *not* visualised in XDMF — `phase_state` and `generalised_forces` — stay on the flat, extendable $(d, n_{\text{frames}})$ layout. They are consumed only by Julia-side readers (notably the prescription save/load layer) where the column-major convention is natural.

> **Why per-frame `Uniform` datasets, not a single `HyperSlab`-sliced dataset.** Earlier writer iterations packed all frames into one extendable dataset and selected each frame with an XDMF `HyperSlab` `DataItem`: first a 3D layout $(3, n_{\text{blobs}}, n_{\text{frames}})$, then a 2D layout $(3, n_{\text{blobs}} \cdot n_{\text{frames}})$. Both failed to render in ParaView 6.1.0 across *all* readers — the legacy `XDMF Reader` produced garbage magnitudes (0 → $10^{60}$), `Xdmf3 Reader S` crashed on open, and `Xdmf3 Reader T` resolved zero points. The HDF5 bytes were correct in every case; the `HyperSlab` `DataItem` is the unreliable element (cf. ParaView issue #17525). The per-frame `Uniform` pattern — one dataset per frame, referenced directly — is what `meshio` / FEniCS `XDMFFile` emit and what every ParaView reader reads. It also removes the HyperSlab machinery entirely.

### Chunking budget (flat fields only)

Per-frame blob datasets are written once at fixed size $(3, n_{\text{blobs}})$ and need no chunking. The adaptive chunk budget applies only to the extendable flat fields `phase_state` and `generalised_forces`, with chunk shape $(d, k)$ where $k$ is `chunk_frames`. The writer picks $k$ to target a fixed bytes-per-chunk budget (currently 64 MB):

$$
  k = \mathrm{clamp}\!\left(\left\lfloor \frac{64\,\mathrm{MB}}{\text{frame bytes}} \right\rfloor, 1, 64\right)
$$

The 64-frame ceiling avoids over-large chunks at small $d$; the per-frame floor of one preserves append correctness even if a single frame exceeds the budget. libhdf5 caps individual chunks at 4 GB; the budget keeps every realistic scale well under that.

### XDMF per-frame `Uniform` DataItem

Each per-frame `<Geometry>` and `<Attribute>` references that frame's own dataset with a plain `Uniform` `DataItem`:

```xml
<DataItem Dimensions="$n_blobs 3" NumberType="Float" Precision="$precision" Format="HDF">
  $h5_basename:/blob_positions/frame_00000
</DataItem>
```

`Dimensions="$n_blobs 3"` matches the dataset's on-disk shape exactly; there is no HyperSlab, no inner selection matrix, no singleton to drop. The `Center` attribute on `<Attribute>` is spelt with the US `e`; the British `Centre` and `centre` spellings are rejected.

> **Blob radius in ParaView.** Blobs render as points. To see them at the true blob radius $a$, apply a ParaView **Glyph** filter (Sphere source, radius $a$) to the loaded points. Emitting radius as a dataset and per-body glyph conventions are deferred to the by-body visualisation design pass.

### ParaView-native VTK output (`.pvd` + `.vtp`)

ParaView 6.1.0's XDMF reader is unreliable: it crashes (Xdmf3 Reader) or
errors `Failed to read data` (legacy XDMF Reader) even on the canonical
minimal `Polyvertex` point cloud. This is a reader regression, **not** an
output defect — the HDF5 reads correctly under libhdf5 1.14 (the version
ParaView bundles), and the XDMF is the standard pattern. To give a reliably
renderable artefact, the writer additionally emits a **ParaView-native VTK
time series**, read by ParaView's native (robust) PVD/VTP reader rather than
the XDMF reader:

```
{run}/simulation.pvd                 collection: one <DataSet> per frame, with timestep
{run}/paraview/frame_00000.vtp       PolyData point cloud (one Verts cell per blob)
{run}/paraview/frame_00001.vtp
```

Built on `WriteVTK.jl`. Each `.vtp` carries the blob positions as points and
the selected `blob_velocities` / `blob_forces` as `PointData` vectors. The
user opens `simulation.pvd`. This is emitted when `:blob_positions` is
selected and `IOConfig.paraview_vtk` (default `true`) is set.

> **Design debt (flagged for the by-body visualisation design pass).** The
> `.vtp` files duplicate the blob data already in `simulation.h5`, and each
> frame writes a whole compressed file (not the lean, near-zero-alloc HDF5
> append path — the allocation-budget test therefore measures the HDF5 path
> with `paraview_vtk = false`). The storage/performance balance of keeping
> both an HDF5 store and a VTK render copy — versus a single format, or a
> separate on-demand export step — is an open question for that pass.

### HDF5 format version (ParaView compatibility)

The writer opens `simulation.h5` with `libver_bounds = (:earliest, v"1.10")`, capping the on-disk format to the earliest universally-readable version (superblock v0, object-header v1). This is **not** optional polish: `HDF5_jll` tracks bleeding-edge libhdf5 (currently 2.x), and HDF5's compatibility guarantee is one-directional — a newer library reads older files, but an older library *cannot* read a newer file. ParaView 6.1.0 bundles an older HDF5; left uncapped, libhdf5 2.x writes a format that ParaView's HDF5 layer cannot read, and every XDMF reader (legacy and Xdmf3) crashes. The `v"1.10"` cap still covers every feature used here (contiguous per-frame datasets; chunked, extendable `time` / `phase_state` / `generalised_forces`). The test in `test/test_io.jl` asserts superblock version 0 so a future `HDF5_jll` bump cannot silently reintroduce an unreadable format.

## Performance Notes

I/O is not part of the matrix-free hot path, but it should still avoid unnecessary large temporary allocations.

In particular:

- output buffers should be reused where practical,
- large global arrays should be written directly when possible,
- the file layout should support efficient incremental writes over long simulations.

The choice of HDF5 plus XDMF is retained as the project standard.

### Per-frame allocation budget

A single `write_frame!` call allocates only the HDF5 handles libhdf5/HDF5.jl create internally to define each per-frame dataset (dataspace + dataset per blob field) and the flat-field selections — no Julia-side temporaries for the data path. The pack buffer for `phase_state` is preallocated once at writer construction and reused, and blob-field writes use `reshape(flat_vector, 3, n_blobs)` which is a zero-allocation `ReshapedArray` sharing memory with the workspace's flat global arrays.

The test suite pins the per-frame budget at 8 KB with a worked baseline of ≈3.2 KB observed on the per-frame-dataset layout with four fields enabled. The test in `test/test_io.jl` flips RED on a 10× regression so any future layout change that quietly multiplies the dataset/dataspace overhead is caught immediately.

## References

- `array_layout.md`
- `simulation_loop.md`
- [`prescriptions.md`](prescriptions.md)