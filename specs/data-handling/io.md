# Data I/O

This specification defines the output format and output policy for simulation data.

## Purpose

The I/O layer records simulation state for analysis, debugging, and visualisation without changing the internal architecture of the solver. It has three obligations, in priority order:

1. **It must not become the bottleneck.** Simulations scale out to many bodies and long runs, and the mobility operator is expected to move to a GPU backend. Writing must stay a bounded fraction of step cost, allocation-free on the data path, and free of per-frame file or dataset creation.
2. **The data must be manipulable.** A run must be easy to analyse afterwards from Julia, Python, or MATLAB, without the reader needing to know the solver's internal index arithmetic.
3. **It must render in ParaView.** Every blob visible as a sphere or marker, colourable by its own velocity or force, and maskable by the body it belongs to.

A single format satisfies all three: **VTKHDF**.

## File format: VTKHDF

VTKHDF is an HDF5 layout that ParaView reads natively. It is a documented arrangement of plain HDF5 groups and datasets, so it is written with `HDF5.jl` alone — no VTK dependency, and no XML.

This resolves what used to be a genuine conflict. Earlier revisions of this specification carried three parallel outputs: HDF5 for storage, XDMF to describe it to ParaView, and a `WriteVTK` `.pvd`/`.vtp` series because ParaView 6.1.0's XDMF reader is unreliable. The `.vtp` series wrote one whole XML file per frame from inside the simulation loop. All three are retired; see [Retired formats](#retired-formats).

### One file, all timesteps

Classical VTK XML practice is one file per timestep plus a `.pvd` collection. VTKHDF's transient support (VTK 9.3 / ParaView 5.12) instead flattens every timestep into single growing datasets and records read offsets in a `Steps` group. ParaView's `VTKHDFReader` also supports a file-series mode — *"if more than one file is specified, the reader will switch to file series mode and provide one file per time step"* — which this project deliberately declines.

Single-file transient is the whole point: the runtime writer performs a **plain append into pre-existing datasets**, with no file creation, no dataset creation, and no XML serialisation per frame.

### Canonical, not exported

The VTKHDF file is the *canonical* store, not a rendering copy. Its `Points` dataset doubles as the analysis array (see [On-disk orientation](#on-disk-orientation)), so ParaView support costs no duplicated bytes and no post-processing step. Data that has no place in a point cloud — phase state, generalised forces, per-body metadata — lives in a sibling root group that the reader ignores.

## Run directory layout

```text
{output_directory}/{simulation_name}/
├── simulation.vtkhdf          canonical store (this document)
├── metadata.toml              run/physics/time/io/solver record, written at run start
├── summary.toml               totals and averages, written at run end
├── log.csv                    optional per-step CSV (StepLogger.log_csv_path)
└── prescriptions/
    └── body_<i>.h5            one per body, written before the first timestep
```

`export_hdf5` optionally adds `simulation.h5` — see [Plain-array export](#plain-array-export).

## Output configuration

Output is controlled by `IOConfig`, which is plain data: no file handles, no allocations. The runtime resource — the open file and its dataset handles — lives on the writer.

`IOConfig` specifies the run name and output directory, the save stride, whether an existing run directory may be reused, and which optional fields to write. The selectable fields are:

```julia
const ALLOWED_IO_FIELDS = (
    :phase_state, :phase_velocities, :blob_positions, :blob_velocities,
    :blob_forces, :blob_phase, :generalised_forces,
)
```

A frame is written every `stride` completed timesteps, plus one frame at run start before the first step.

The two velocity fields are the solution's motion, not solver internals. `:phase_velocities` is the phase velocity $\dot{\boldsymbol{\psi}}$: prescribed on k-type rows, solved on u-type rows. `:blob_velocities` is the physical velocity of every blob, $\mathbf{U} = \mathbf{K}\dot{\boldsymbol{\psi}}$, which equals $\mathbf{M}\mathbf{\Lambda}$ to the solver tolerance ([simulation_loop.md](../solver/simulation_loop.md) §7).

## Canonical store: `simulation.vtkhdf`

### On-disk orientation

Julia is column-major; libhdf5 stores rows-fast and `HDF5.jl` does not transpose. **Every multidimensional shape in this specification is stated in Julia dims, and presents to VTK, Python, and MATLAB reversed.**

| Julia dims | on disk / what VTK sees |
|---|---|
| $(3, N \cdot T)$ | $(N \cdot T, 3)$ — the canonical list-of-3D-points layout |
| $(4, T)$ | $(T, 4)$ — `(NSteps, NTopologies)` |

This reversal is the most error-prone part of the writer and is asserted directly in the test suite by reading shapes back, not inferred.

Because the blob count $N$ is constant in time, the concatenated `Points` dataset *is* the analysis array under a reshape:

```julia
reshape(points, 3, N, T)                     # Julia:  (3, N, T)
```
```python
f['VTKHDF/Points'][:].reshape(T, N, 3)       # Python: (T, N, 3)
```

### Schema

With $N$ = `n_blobs` and $T$ = number of saved frames:

```text
/VTKHDF                      @Version = Int64[2,0]
                             @Type    = "PolyData"  (fixed-length ASCII)
  NumberOfPoints             (T,)      Int64   N, appended per frame
  Points                     (3, N*T)  T       appended per frame
  Vertices/                                    one Verts cell per blob
    NumberOfCells            (T,)      Int64   N, appended per frame
    NumberOfConnectivityIds  (T,)      Int64   N, appended per frame
    Offsets                  (N+1,)    Int64   0:N       written once
    Connectivity             (N,)      Int64   0:N-1     written once
  Lines/ Polygons/ Strips/                     mandatory, empty
    NumberOfCells            (T,)      Int64   zeros
    NumberOfConnectivityIds  (T,)      Int64   zeros
    Offsets                  (1,)      Int64   [0]       written once
    Connectivity             (0,)      Int64             written once
  PointData/
    blob_velocities          (3, N*T)  T       per frame, if selected
    blob_forces              (3, N*T)  T       per frame, if selected
    blob_phase               (N*T,)    T       per frame, if selected
    body_id                  (N,)      Int32   STATIC, written once
  Steps/                     @NSteps = T
    Values                   (T,)      T       simulation times
    PartOffsets              (T,)      Int64   0, 1, 2, …
    NumberOfParts            (T,)      Int64   ones
    PointOffsets             (T,)      Int64   (step-1)*N
    CellOffsets              (4, T)    Int64   zeros
    ConnectivityIdOffsets    (4, T)    Int64   zeros
    PointDataOffsets/
      blob_velocities        (T,)      Int64   (step-1)*N
      blob_forces            (T,)      Int64   (step-1)*N
      blob_phase             (T,)      Int64   (step-1)*N
      body_id                (T,)      Int64   zeros

/multiblob                   @n_bodies @n_blobs @schema_version
  time                       (T,)      T
  phase_state                (Σ nᵢ, T) T       if :phase_state selected
  phase_velocities           (Σ dᵢ, T) T       if :phase_velocities selected
  generalised_forces         (Σ dᵢ, T) T       if :generalised_forces selected
  bodies/
    body_<i>                 @kind @parameters @blob_first @blob_last
                             @phase_state_first @phase_state_count
                             @generalised_force_first @phase_dof_count
```

**All four topology groups are mandatory** for `PolyData` even when empty; the reader errors on a missing group. Only `Vertices` is populated, giving one `Verts` cell per blob — a point cloud.

### Static-array reuse

VTKHDF addresses arrays through the offsets in `Steps`, so an array written **once** and referenced with offset `0` at every step is valid and is re-read for each timestep. Connectivity and `body_id` exploit this: they are written at construction and never touched again.

This is what keeps the per-frame cost proportional to the data that actually changes. It is verified in the test suite by reading `body_id` back at several timesteps and asserting it is unchanged and correct.

### Crash safety

A run killed by the scheduler, the OOM killer or a power cut never reaches `close`, so nothing the reader needs may be deferred to it. Every index entry the schema marks "appended per frame" (`@NSteps`, every `Steps` offset table, every `NumberOf*` count) is appended in `write_frame!` **after** that frame's data, and the file is then flushed. The store on disk is therefore complete after every frame. A run killed between frames leaves a file that ParaView, `h5py` and the reader open as-is, holding every complete frame. `close` only closes the file.

Three details make this hold:

- **The index follows the data.** The index never points at data that is not yet in the file.
- **No open-for-write flag.** Superblock v0 ([HDF5 format version](#hdf5-format-version)) has none, so a file left by a killed writer needs no `h5clear` before it opens.
- **What the guarantee does not cover.** HDF5 keeps no journal, so a kill *during* the roughly 1 ms frame write can still leave that frame, or the file's metadata, inconsistent.

The test suite copies a store between frames, which captures exactly what a kill leaves on disk, and reads the full index from the copy. Without the per-frame flush such a copy does not open at all ("bad object header version").

### `body_id` and masking by body

`body_id` is a static `Int32` point array assigning each blob the 1-based index of its owning body, built from `SystemWorkspace.body_blob_ranges`. It is the mechanism for **masking by body** in ParaView: a `Threshold` filter on `body_id` isolates any single body — one cilium out of an array, or the cilia off a sphere.

It also fills the "body IDs" role this specification has always listed under exported data.

### Sibling analysis group

`/multiblob` is a sibling of `/VTKHDF` at the file root. The VTKHDF reader opens `/VTKHDF` and ignores everything else, so the analysis data rides in the same file at no cost to rendering. This is verified in the test suite by reading a file carrying `/multiblob` through VTK and asserting the point cloud is unaffected.

### Per-body index map

`phase_state`, `phase_velocities` and `generalised_forces` remain **flat** $(d, T)$ datasets: one contiguous append per frame regardless of body count, so an array of $M$ cilia does not become $M$ small writes per frame.

What changes is that the per-body row blocks are now **recorded** rather than re-derived. Each `/multiblob/bodies/body_<i>` group carries its body's `kind` (the Julia type name), `parameters` (the TOML-encoded `body_parameters` dictionary), its blob range, and its first row and row count in *both* row layouts: the state rows of `phase_state`, and the per-DOF rows that `phase_velocities` and `generalised_forces` share.

Two counts are needed because they differ per body type and neither derives from the other:

| body | `blob_count` | `phase_dof_count` | `phase_state_count` |
|---|---|---|---|
| `RigidBody` / `RigidSphere` | $N_b$ | 6 | 7 (quaternion) |
| `BeadSpringDumbbell` | 2 | 7 | 8 |
| `Cilium` | $N_b$ | 1 | 1 |

This is the substrate that replaces hand-computed row blocks. Consumers must not reconstruct offsets by summing counts across bodies, and must not read them from the `prescriptions/body_<i>.h5` sidecars — the run's own file is now self-describing.

### Generalised forces

The `:generalised_forces` field exports the active generalised-force vector $\boldsymbol{Q}_{\text{active}}$, on every row, at every output frame, with shape $(d, T)$ where $d$ is the total number of local phase DOFs across all bodies, in the global ordering of [indexing_and_state.md](../array-layout/indexing_and_state.md). The u-type rows reproduce the prescribed active forces supplied by the user; the k-type rows deliver the recovered $\boldsymbol{Q}_{\text{active},k} = \mathbf{K}_k^\top \mathbf{\Lambda} - \boldsymbol{Q}_{\text{elastic},k}$ that sustained the prescribed motion. The elastic part is never stored: a body recomputes it from its state, so the total $\boldsymbol{Q}$ differs from the export only for bodies with an elastic energy. This is the workflow primitive that lets a calibration run hand off forces to an emergent run — see [prescriptions.md](prescriptions.md) §Reaction-Force Recovery.

## Prescription files

Every run also writes per-body prescription files at startup:

```text
{output_directory}/{simulation_name}/prescriptions/body_<i>.h5
```

One file per body, capturing the full per-DOF prescription tuple (sources, axes, kinds, body parameters). The file is written before the first timestep regardless of source kind, so the run's I/O surface is uniform: any simulation produces a portable, self-describing prescription record. Layout, loading rules, and the run-start sampling defaults for analytic sources are specified in [prescriptions.md](prescriptions.md).

These files remain the *prescription* record. They are no longer a source of index-map information for reading `simulation.vtkhdf`.

## Reader API

The layout above is an implementation detail of the I/O module. Consumers use the reader, which hides the `/VTKHDF` versus `/multiblob` split, the concatenated-frame layout, and every offset:

```julia
SimulationRun(run_directory)                      # also Base.close and a do-block form
read_time(run)                                    # (T,)
read_blob_field(run, :positions; body = nothing)  # (3, N, T) or (3, nᵢ, T)
                                                  # also :velocities, :forces
read_phase_state(run; body = nothing)             # (Σnᵢ, T) or (nᵢ, T)
read_phase_velocities(run; body = nothing)        # (Σdᵢ, T) or (dᵢ, T)
read_generalised_forces(run; body = nothing)      # (Σdᵢ, T) or (dᵢ, T)
body_records(run)                                 # kind, parameters, ranges per body
```

`read_phase_state(run; body = i)` is the generic *"read $\boldsymbol{\psi}(t)$ for body $i$"* accessor. No consumer inside or outside the package should open `simulation.vtkhdf` with raw `HDF5.jl` calls.

## Plain-array export

`export_hdf5(run_directory)` is a **post-processing** step, never called from the simulation loop. It reads the canonical store through the reader and writes `simulation.h5` with contiguous, conventionally-shaped arrays for tools that expect them:

```text
/time                (T,)
/blob_positions      (3, N, T)
/blob_velocities     (3, N, T)
/blob_forces         (3, N, T)
/phase_state         (Σ nᵢ, T)
/phase_velocities    (Σ dᵢ, T)
/generalised_forces  (Σ dᵢ, T)
/bodies/body_<i>     same index-map attributes as /multiblob/bodies/body_<i>
```

This is the artefact for someone who wants `h5read(file, "/blob_positions")` to hand them a three-index array with no reshape and no knowledge of VTKHDF. No XDMF descriptor is emitted.

## HDF5 format version

The writer opens the file with `libver_bounds = (:earliest, v"1.10")`, capping the on-disk format to the earliest universally-readable version (superblock v0, object-header v1).

This is not optional polish. `HDF5_jll` tracks bleeding-edge libhdf5 (currently 2.x), and HDF5's compatibility guarantee is one-directional: a newer library reads older files, but an older library *cannot* read a newer file. ParaView bundles an older HDF5; left uncapped, libhdf5 2.x writes a format ParaView's HDF5 layer cannot read. The `v"1.10"` cap still covers every feature used here (chunked, extendable datasets). The test suite asserts superblock version 0 so a future `HDF5_jll` bump cannot silently reintroduce an unreadable format.

## Chunking

Every appended dataset is chunked along the frame dimension, in whole frames:

$$
  k = \mathrm{clamp}\!\left(\left\lfloor \frac{B}{\text{frame bytes}} \right\rfloor, 1, 1024\right)
$$

where $B$ is the per-chunk byte target. Two constraints bound it, and they pull the same way:

- **$B$ must stay within libhdf5's raw-data chunk cache**, which defaults to 1 MB. A single frame is a *partial* write of a $k$-frame chunk, so it is serviced through the cache, where it stays until the chunk fills (the per-frame flush of [Crash safety](#crash-safety) also writes the partial chunk to disk); a chunk larger than the cache cannot be held there and degrades into a read-modify-write per frame. A previous revision of this specification set $B$ to 64 MB — 64× the cache, exactly this failure mode.
- **HDF5 allocates whole chunks**, so an over-deep chunk wastes file space on any run shorter than one chunk. This dominates at small blob counts, where a frame is small and $k$ is correspondingly large.

`benchmark/io_write.jl` measures both. File size as a multiple of payload:

| configuration | $B$ = 512 KB | 128 KB | **64 KB** | 32 KB |
|---|---|---|---|---|
| 2 bodies × 12 blobs, 400 frames | 2.46× | 1.44× | **1.33×** | 1.32× |
| 4 bodies × 50 blobs, 400 frames | 1.15× | 1.05× | **1.05×** | 1.03× |
| 16 bodies × 50 blobs, 400 frames | 1.03× | 1.02× | **1.01×** | 1.01× |

Per-frame write cost was 108–170 µs across every combination — inside run-to-run noise, so the choice is decided by space alone. $B$ = **64 KB**: comfortably inside the cache, and within 1% of the best observed overhead at every scale. At large blob counts a single frame exceeds $B$, giving $k = 1$ and full-chunk writes, which is the efficient case anyway.

## Performance

I/O is not part of the matrix-free hot path, but on scale-out runs it is the difference between a simulation that finishes and one that does not.

### Invariants

- **No per-frame dataset or file creation.** Every dataset is created once at writer construction; `write_frame!` only extends and assigns.
- **No Julia-side temporaries on the data path.** Blob fields are written through `reshape(flat_vector, 3, n_blobs)`, a zero-allocation `ReshapedArray` sharing memory with the workspace's global arrays. The `phase_state` pack buffer is allocated once at construction and reused.
- **Static-shape field table.** The set of written fields is fixed by `IOConfig.fields` at construction and held as a concretely-typed tuple, so the per-frame walk is statically dispatched rather than a chain of runtime `!== nothing` branches.

### Budgets

Two regression tests defend the invariants:

- **Per-frame allocation budget.** `write_frame!` allocates only the handles libhdf5 and `HDF5.jl` create internally for dataspace selection, about 670 B per append. The test configuration makes 7 data and 19 index appends per frame (median 17.4 KB). The test pins a ceiling and flips RED on an order-of-magnitude regression.
- **I/O time fraction.** On a representative multi-body configuration, write wall-clock must remain a small fraction of step wall-clock. This is the direct expression of obligation 1. Write timing is accumulated **on the writer**, not on `SystemWorkspace`: instrumentation belongs to the component being instrumented, and solver state is not an I/O scratchpad.

### Measured cost

With the per-frame index and flush, `benchmark/io_write.jl` measures 0.9–1.5 ms per frame from 2 × 12 to 64 × 50 blobs. Splitting `write_frame!` puts about 0.3 ms in the data appends, 0.44 ms in the 19 index appends and 0.15 ms in the flush. Writing takes 0.15% and 0.03% of a full run at 4 × 50 and 16 × 50 blobs. For runs whose steps take well under a millisecond, such as a few small cilia, writing every step costs about as much as the step itself; a `stride` above one makes it negligible again.

### GPU backend seam

When the mobility moves to a GPU backend, the workspace's blob arrays become device arrays and cannot be handed to libhdf5 directly. The single place this is resolved is the field-write step of `write_frame!`, where a device-to-host `copyto!` into a persistent pinned staging buffer precedes the dataset assignment. Every other part of the writer is already backend-agnostic: it consumes `AbstractVector` and never indexes elementwise.

No staging code exists yet, deliberately — there is no device array type to write it against. This section records where it goes so the answer is not re-derived.

## Viewing in ParaView

### Opening

Open `simulation.vtkhdf`. The extension is registered, so the **VTKHDF Reader** is selected automatically; if an "Open Data With…" dialog appears, choose the VTKHDF entry from the **Files of type** dropdown, which forces that reader.

> **Environment constraint.** ParaView on Windows fails to open an HDF5-backed file stored on a WSL path. The failure surfaces as three identical `vtkExecutive.cxx:730 … vtkFileSeriesReader returned failure for request: REQUEST_DATA_OBJECT` blocks with no more specific message, which looks exactly like a malformed file and is not. The same bytes read correctly under VTK in WSL and render correctly once copied to the Windows filesystem. This is HDF5 file locking over the network path, not an output defect. **Copy the run directory to a native Windows location before opening it.**

### Masking by body

Apply a **Threshold** filter on `body_id`, setting lower and upper limits to the body's index. Bodies are numbered in the order they appear in `PhysicsConfig.bodies`, and the mapping is recorded in `/multiblob/bodies/body_<i>`.

### Rendering blobs at their true radius

Blobs render as points by default. To see them at the blob hydrodynamic radius, apply a **Glyph** filter with **Glyph Type = Sphere**.

Two ParaView defaults work against a correct size and must both be overridden:

- `vtkSphereSource` constructs a sphere of radius **0.5**, so the glyph's **Radius** must be set explicitly.
- **Scale Factor** applies a constant scaling *"independent of the Scale Array and Vector Scale Mode properties"*, and ParaView auto-picks it from the dataset bounds, so it must be set explicitly to **1**.

Lengths are nondimensionalised by the blob radius $a$ ([nondimensionalisation.md](../foundations/nondimensionalisation.md)), so $a = 1$ and the settings are:

| property | value |
|---|---|
| Glyph Type | Sphere |
| Radius | 1 |
| Scale Array | No scale array |
| Scale Factor | 1 |

Four non-default settings is why tutorials ship a `.pvsm` state file rather than prose. To confirm the scaling independently, two blobs placed exactly $2a$ apart must render as spheres that touch without overlapping.

No radius array is emitted: with $a$ constant it would be a constant array, and it would not remove either manual step above. A `blob_radius` point array is the extension point should per-blob radii ever be introduced.

### Colouring

`blob_velocities` and `blob_forces` are point vector arrays and colour directly, by magnitude or by component.

`blob_phase` is the scalar point array for colouring by a body's phase. Each blob carries the phase of the body that owns it, so a population of phase-bearing bodies reads as a field: bodies at the same phase share a colour, and coordination is the moment the colours stop differing. It is opt-in through `IOConfig.fields`, and unlike `body_id` it is streamed — one value per blob per frame.

The value is the body's **prescription-axis state**, `prescription_axis_state_vector(body)[1]`, which for a `Cilium` is $\mathrm{mod}(\psi, 2\pi)$. Two consequences follow, and both are deliberate:

- It is the *wrapped* phase, on $[0, 2\pi)$, because a colourmap wants a bounded domain. The unwrapped state scalar the integrator advances stays in `/multiblob/phase_state`, which is what analysis reads.
- Bodies declaring no prescription axis — `RigidBody`, `BeadSpringDumbbell`, whose `prescription_axis_state_vector` is `SVector{0,T}()` — get `NaN`. They have state, but no cyclic phase to colour by, and ParaView renders NaN in its own NaN colour rather than as a spurious zero at one end of the map.

Reusing `prescription_axis_state_vector` is what keeps this array off the `AbstractBody` interface: the declaration that a body owns a wrapped, bounded phase axis already exists for the prescription machinery ([prescriptions.md](prescriptions.md) §Body-Side Axis Declarations), so no body gains a method for a rendering concern.

Colour it with a **cyclic** colourmap and rescale the range to $[0, 2\pi]$ — a sequential map puts a false discontinuity at the wrap, where the physics is continuous.

`blob_phase` is write-only: there is no reader accessor and `export_hdf5` skips it, because per-body $\psi(t)$ for analysis already comes from `read_phase_state`. `body_id` is the existing precedent for a render-side-only array.

## Retired formats

Three outputs were removed when VTKHDF was adopted. They are recorded here so the decisions are not revisited from scratch:

- **XDMF (`simulation.xmf`).** ParaView 6.1.0's XDMF reader fails on the canonical minimal `Polyvertex` point cloud — a reader regression, not an output defect. Successive layouts (3D `HyperSlab`, 2D `HyperSlab`, per-frame `Uniform` datasets) were tried and none rendered reliably. VTKHDF makes the descriptor unnecessary.
- **`WriteVTK` `.pvd` + per-frame `.vtp`.** Added as a reliably-renderable fallback while XDMF was broken. It duplicated the blob data, wrote a whole XML file per frame from inside the simulation loop, and produced thousands of files per run. VTKHDF renders natively from the canonical store, so the fallback and the `WriteVTK` dependency are both gone.
- **Per-frame blob-field groups (`/blob_positions/frame_00000`).** A layout forced by XDMF's `HyperSlab` failures. It created one dataset per field per frame, which is per-frame metadata cost and awkward to load anywhere. Superseded by the single appended `Points` dataset.

## References

- [`array_layout.md`](../array-layout/array_layout.md)
- [`indexing_and_state.md`](../array-layout/indexing_and_state.md)
- [`simulation_loop.md`](../solver/simulation_loop.md)
- [`prescriptions.md`](prescriptions.md)
- [VTKHDF format specification](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/vtkhdf_specifications.html)
- [Writing time-dependent data in VTKHDF files](https://www.kitware.com/how-to-write-time-dependent-data-in-vtkhdf-files/)
- [ParaView User's Guide — Loading Data](https://docs.paraview.org/en/latest/UsersGuide/dataIngestion.html), [Filtering Data](https://docs.paraview.org/en/latest/UsersGuide/filteringData.html)
