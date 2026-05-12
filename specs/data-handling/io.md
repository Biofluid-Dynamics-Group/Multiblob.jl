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

## Performance Notes

I/O is not part of the matrix-free hot path, but it should still avoid unnecessary large temporary allocations.

In particular:

- output buffers should be reused where practical,
- large global arrays should be written directly when possible,
- the file layout should support efficient incremental writes over long simulations.

The choice of HDF5 plus XDMF is retained as the project standard.

## References

- `array_layout.md`
- `simulation_loop.md`
- [`prescriptions.md`](prescriptions.md)