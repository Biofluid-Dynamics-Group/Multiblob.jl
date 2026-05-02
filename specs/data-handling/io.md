# Data I/O Specification

This document specifies the Data Input/Output layout and performance strategy for `ConstrainedMultiBlob.jl`.

## 1. Format and Framework
- **Backend Storage**: HDF5 (`HDF5.jl`) for high-performance, binary, chunked data storage.
- **Visualisation Metadata**: XDMF format (XML) referencing the HDF5 file. This enables native reading and animation in ParaView.
- **Topology**: Blobs are represented as a `Polyvertex` grid in XDMF.

## 2. Configuration
Data saving is configured via a struct to allow skipping timesteps and selectively saving optional quantities.

```julia
"""
    OutputConfig

Configuration for simulation data saving.
Phase `ψ` is always saved. Other arrays are optional.
"""
@kwdef struct OutputConfig
    filename::String
    save_stride::Int = 100
    save_positions::Bool = true
    save_velocities::Bool = false
    save_forces::Bool = false
end
```

## 3. HDF5 File Layout
To ensure zero-copy writes from the flat SoA structures (as defined in `array_layout.md`), we use chunked HDF5 datasets extending along the time dimension `T`.

Array shapes:
- `N` is the total number of blobs.
- `B` is the total number of bodies.
- `d` is the total phase dimension.
- `T` is the number of saved frames (growing dimension).

### Datasets
- `/metadata/body_id` (Type: `Int32`, Shape: `N`): ID of the body each blob belongs to.
- `/metadata/component_id` (Type: `Int32`, Shape: `N`): ID of the component each blob belongs to.
- `/metadata/body_names` (Type: `String`, Shape: `B`): Names assigned to bodies based on their concrete type (e.g., `RigidSphere0`, `RigidSphere1`).
- `/time` (Type: `Float64`, Shape: `T`): Simulation time at each saved frame.
- `/state/phase` (Type: `Float64`, Shape: `d x T`): System phase variables $\mathbf{\psi}$.
- `/geometry/positions` (Type: `Float64`, Shape: `3 x N x T`): Optional. Blob positions $\mathbf{X}$.
- `/state/velocities` (Type: `Float64`, Shape: `3 x N x T`): Optional. Blob velocities $\mathbf{v}$.
- `/state/forces` (Type: `Float64`, Shape: `3 x N x T`): Optional. Blob generalized forces $\mathbf{\Lambda}$.

## 4. XDMF Generation for ParaView
An accompanying `.xdmf` file is generated or updated during the simulation. 
- **Time Animation**: Uses a `Grid` with `GridType="Collection"` and `CollectionType="Temporal"`.
- **Masking/Filtering**: `body_id` and `component_id` are exported as Node `Attribute`s (Type: `Scalar`). In ParaView, the "Threshold" filter can isolate specific bodies or components based on these IDs.
- **Coloring**: `phase` (mapped to blobs or treated globally), `velocities` (Type: `Vector`), and `forces` (Type: `Vector`) are exported as Node `Attribute`s.

## Performance
- **Chunking**: HDF5 datasets must be created with chunking enabled (e.g., chunk size of `(3, N, 1)`) to allow infinite dataset extension via `HDF5.set_extent_dims` without reallocation.
- **Zero Allocation**: Since `X_flat`, `v_flat`, and `Λ_flat` are contiguous `Vector{T}` of size `3N` (from `array_layout.md`), they map directly to a `3 x N` matrix slice in HDF5. We write directly from the flat underlying arrays using `HDF5.jl` views (`dset[:, :, frame_idx] = reshape(X_flat, 3, N)`), avoiding intermediate allocations.

## References

### Specifications

### Theory
