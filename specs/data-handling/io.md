# Simulation Data: the Run File

This specification defines what a simulation writes, where it writes it, and how
the result is read.

## Purpose

A simulation is a dynamical system, so its data are functions of time: each
body's phase state, phase velocity and generalised force, and each blob's
position, velocity and force. The output has four obligations:

1. **It must not slow the simulation down.** Writing stays a small fraction of
   a step, and the time spent writing is recorded.
2. **Any language reads it.** Julia, Python (`h5py`) and MATLAB read one body's
   $\psi(t)$ in a few lines. Names, spaces and parameters are stored in the file
   as plain values: no string parsing, no Julia required.
3. **ParaView opens it directly.** Every blob can be drawn, coloured by its
   velocity, its force or its body's phase, and selected by body.
4. **It records what was simulated.** Physical and numerical settings, every
   body's parameters and prescriptions, the package version and the run's
   history are in the run directory, and a run killed by a time limit can be
   resumed.

## Definitions

- **Step**: one time step of the integrator, of size `dt`.
- **Frame**: one saved snapshot at one simulation time.
- **Stride**: the number of steps between frames (stride 4 saves every 4th step).
- **Blob stride**: the number of steps between frames that also save the blob
  fields. It is a multiple of the stride, so every blob frame is also a frame.
- **Body series**: the per-body time series: phase state $\boldsymbol{\psi}$,
  phase velocity $\dot{\boldsymbol{\psi}}$, active generalised force
  $\boldsymbol{Q}$.
- **Blob fields**: per-blob position, velocity and force.
- **Phase variable**: one named part of a body's phase state together with the
  space it lives in ([phase_variables.md](../bodies/phase_variables.md)), e.g. a
  cilium's `phase` (a circle of period $2\pi$), a rigid body's `position` (a
  Euclidean space) and `orientation` (the rotation group).
- **Unwrapped angle**: an angle stored as a real number that keeps counting past
  its period, so differences and rates stay smooth. Its point on the circle is
  the value modulo the period.
- **Group, member**: a set of bodies whose body series share one array; each body
  in it is a member.
- **Run file**: `simulation.vtkhdf`, the one HDF5 file a run writes.
- **ParaView part**: the `/VTKHDF` group of the run file, in the layout ParaView
  reads.
- **Colouring array**: a value derived only for colouring in ParaView. It is
  labelled as such and never read back as data.
- **Attribute, dataset**: an HDF5 attribute is a small named value attached to a
  group or dataset; a dataset is an array that can be read in part.
- **Hard link**: a second name for the same HDF5 dataset. Nothing is copied.
- **Batch**: frames held in memory and written to the file together.
- **Launch**: one start of the program on a run — the first start, then each
  resume after a kill.

## Run Directory

```text
{output_directory}/{simulation_name}/
├── simulation.vtkhdf   the run file (this document)
├── metadata.toml       copy of the run file's settings, for reading by eye
├── summary.toml        copy of the run summary, for reading by eye
└── prescriptions/
    └── body_<i>.h5     what drove body i (prescriptions.md), one file per body
```

`metadata.toml` and `summary.toml` are written from the same values as the run
file and are never read back. `summary.toml` is written when a launch ends, read
back from the run file: the run's `status`, the number of `launches` and
`frames`, and, once there is a frame, the last frame's `step` and `time` (as
`steps` and `final_time`) and the diagnostics over all frames (§Diagnostics):
the sums of `solver_iterations`, `unconverged_steps`, `mobility_seconds`,
`step_seconds` and `write_seconds`, and the largest `solver_residual_max`. What was run — the
methods and their settings — is in `metadata.toml`. The prescription files
stay one per body until
composite bodies make bodies numerous; they then move into the run file
([prescriptions.md](prescriptions.md) §Run-Start Record).

## Output Configuration

`IOConfig` is plain data — no file handles. The open file lives on the writer.

```julia
IOConfig(
    simulation_name;
    output_directory = "./data",
    stride = 1,
    blob_stride = stride,
    exclude = (),
    existing = :error,
)
```

- `stride` — steps between frames.
- `blob_stride` — steps between blob frames; a positive multiple of `stride`.
- `exclude` — optional parts to leave out, any of `:phase_velocities`,
  `:generalised_forces`, `:blob_positions`, `:blob_velocities`, `:blob_forces`,
  `:colouring`. The phase state, `time` and `step` are always written: replay
  and resume need them.
- `existing` — what to do when the run directory exists: `:error`; `:replace`,
  which deletes the directory and starts again; or `:resume`, which continues
  the run in it (§Resume).

The constructor throws `ArgumentError` for a stride below 1, a blob stride that
is not a multiple of the stride, an unknown name in `exclude`, an unknown
`existing`, and a `simulation_name` that is empty, contains a path separator, or
is `.` or `..` — the last because `:replace` deletes the run directory.

## The Run File

### Array order

Julia stores arrays column-major; HDF5 stores them row-major, and `HDF5.jl` does
not transpose. Every shape in this document is Julia's. Python sees it reversed;
MATLAB sees it as Julia does. `phase_state` of shape $(n, M, T)$ reads in `h5py`
as $(T, M, n)$.

### Layout

```text
/
  time    (T,)  Float64      time of each frame
  step    (T,)  Int64        step number of each frame
  run/          @name @run_id @status @created @finished @script
    launches/   started_at, first_frame, t_end, status,
                julia_version, multiblob_version          one entry per launch
  physics/      @viscosity @units
    domain/     what the domain reports (§Settings)
  numerics/     @float_type
    mobility/             what the mobility reports
    saddle_point_solver/  what the solver configuration reports
    time_integrator/      what the integrator reports, plus @dt @initial_time
  output/       @stride @blob_stride @excluded
  bodies/       @n_bodies @n_blobs
    body_group  (n_bodies,)  String   group of each body, PhysicsConfig order
    body_member (n_bodies,)  Int64    its member index inside that group
    <group>/    @body_type @phase_state_names @phase_dof_names
      variables/<name>/              one per phase variable
      phase_state                    (n_state, M, T)
      phase_velocities               (n_dof, M, T)     excludable
      generalised_forces             (n_dof, M, T)     excludable
      dof_prescription               (n_dof, M)  String
      body_index, blob_first, blob_count   (M,)  Int64
      parameters/<key>               (…, M)
  diagnostics/  steps, solver_iterations, solver_residual_max,
                unconverged_steps, mobility_seconds, step_seconds,
                write_seconds                                        (T,)
  blobs/        hard links into /VTKHDF: time, positions, velocities,
                forces, body_index
/VTKHDF         the ParaView part, one entry per blob frame (§ParaView Part)
```

### Frames and time

A frame is written at the start of a run (step 0), every `stride` steps, and at
the end of `run!` when the last step was not on the stride. A run that fails
keeps the frames it has and gains no final frame, since its state may be part
way through a step. `time` and `step` hold one entry per frame, and the number
of frames is `length(time)`. After a kill, other datasets can hold one batch
more than `time` (§Crash Safety); readers use `length(time)`.

### Bodies and groups

Body $b$ (in the order of `PhysicsConfig.bodies`) is member `body_member[b]` of
the group named `body_group[b]`. A group's body series are arrays with one
column per member, so its members must have the same body type and the same
phase variables; the writer checks this when it is built.

The writer does not decide the groups. It takes a **group table** from the body
model, `body_groups(bodies) -> Vector{Pair{String, Vector{Int}}}` — a list of
`group name => member bodies` entries in which every body appears exactly once.
The writer checks the table, and that the phase-variable names can name HDF5
groups ([phase_variables.md](../bodies/phase_variables.md) §Declaration), before
anything touches disk.

- **Today**, without composite bodies, every body is its own group, named
  `body_1`, `body_2`, … in PhysicsConfig order.
- **Composite bodies** (roadmap) will supply nested names. A composite's parent
  and children have different phase variables, so each kind of part is its own
  group, side by side under the composite's name:

  ```text
  bodies/ciliate_1/cell     1 member:    position, orientation
  bodies/ciliate_1/cilia    300 members: phase
  bodies/ciliate_2/cell     1 member:    position, orientation
  bodies/ciliate_2/cilia    300 members: phase
  ```

  The file layout does not change; only the table does.

The writer copies each group's values every frame, so the file does not depend
on how the solver stores its bodies.

Per group:

- `@body_type` — the Julia type name of the members.
- `variables/<name>/` — one subgroup per phase variable, in the body's order:
  `@space` (`"EuclideanSpace"`, `"Circle"` or `"RotationGroup"`), `@periods`
  (the period of each stored number, `NaN` where none), `@state_rows` and
  `@dof_rows` (first and last row, 1-based), `@state_names` and `@dof_names`.
- `@phase_state_names`, `@phase_dof_names` — the name of every state row and
  every DOF row, derived from the phase variables
  ([phase_variables.md](../bodies/phase_variables.md)). A reader wraps exactly
  the rows whose period is finite.
- `phase_state` — $\boldsymbol{\psi}$ as the body packs it
  ([body.md](../bodies/body.md) §Phase State Packing). Angles are unwrapped.
- `phase_velocities` — $\dot{\boldsymbol{\psi}}$ of the solution at the frame's
  time: the prescribed value on DOFs whose velocity is prescribed, the solved
  value elsewhere.
- `generalised_forces` — the active $\boldsymbol{Q}$: the prescribed value on
  DOFs whose force is prescribed, the recovered value elsewhere. The elastic part
  is never stored ([prescriptions.md](prescriptions.md) §Reaction-Force
  Recovery).
- `dof_prescription` — `"phase_velocity"` or `"generalised_force"`: which of
  the two was prescribed on that DOF.
- `body_index`, `blob_first`, `blob_count` — each member's body index and its
  blob range in the blob fields.
- `parameters/<key>` — every key of `body_parameters(body)`, one column per
  member: a scalar parameter is $(M,)$, a vector of length $L$ is $(L, M)$,
  strings are string arrays. Datasets rather than attributes, because the run
  file uses the oldest HDF5 format (§HDF5 Format), where one attribute holds at
  most 64 KB, and 300 cilia × 48 beat coefficients exceed that.

**Fields over the members.** A group's member axis is a sampled coordinate, and
its parameters give the coordinate's values. For a row of cilia in one group,
`phase_state[1, :, :]` is every cilium's phase over time and
`parameters/base_position[2, :]` is where each cilium stands along the row:
plotting one against the other gives the kymograph. Until composite bodies
exist, each cilium is its own group and the kymograph first joins their arrays.

### Blob fields

Blob positions, velocities and forces are written once, inside `/VTKHDF`,
because ParaView reads them only there and only in its layout: each blob frame's
$N$ blobs follow the previous frame's, giving shape $(3, N \cdot T_b)$.

The `/blobs` group gives the same datasets plain names through hard links:

| name | same dataset as |
|---|---|
| `/blobs/positions` | `/VTKHDF/Points` |
| `/blobs/velocities` | `/VTKHDF/PointData/velocities` |
| `/blobs/forces` | `/VTKHDF/PointData/forces` |
| `/blobs/body_index` | `/VTKHDF/PointData/body_index` |
| `/blobs/time` | `/VTKHDF/Steps/Values` |

Nothing is copied: `h5py` reports each pair as the same object, and VTK's HDF
reader returns identical points and arrays at every step of a file carrying
these links (VTK 9.7.2, 2026-12-13).

Because $N$ is constant in time, one reshape gives the natural array:

```julia
reshape(read(file["blobs/positions"]), 3, n_blobs, :)        # (3, N, T_b)
```
```python
f["blobs/positions"][:].reshape(-1, n_blobs, 3)              # (T_b, N, 3)
```
```matlab
reshape(h5read(file, '/blobs/positions'), 3, n_blobs, [])    % (3, N, T_b)
```

with `n_blobs` the attribute of `/bodies`. The velocities are the physical blob
velocities $\mathbf{U} = \mathbf{K}\dot{\boldsymbol{\psi}}$, equal to
$\mathbf{M}\mathbf{\Lambda}$ to the solver tolerance
([simulation_loop.md](../solver/simulation_loop.md) §7); the forces are
$\mathbf{\Lambda}$.

A blob frame is written at the start of a run, every `blob_stride` steps, and
at the end of `run!`. Leaving out `:blob_positions` removes the ParaView part,
since there are no points to draw, and with it the colouring arrays; any
remaining blob fields are then ordinary datasets under `/blobs`, with the same
names and shapes. With no blob field at all, there are no blob frames and
`/blobs/time` stays empty.

### Settings: run, physics, numerics, output

- `run/` — `@name`; `@run_id`, a random UUID identifying the run;
  `@status` (`"running"`, then `"completed"` or `"failed: <error>"`, the first
  line of the error's message — a killed run stays `"running"`); `@created` and
  `@finished` (UTC, ISO 8601; `@finished` is empty until a launch ends);
  `@script`, the file name of the Julia script, without its directory.
- `run/launches/` — one entry per launch, in datasets of equal length:
  `started_at`, `first_frame`, `t_end`, `status`, `julia_version`,
  `multiblob_version`.
- `physics/` — `@viscosity` (1) and `@units`, the nondimensional units of
  [nondimensionalisation.md](../foundations/nondimensionalisation.md); and
  `domain/`.
- `numerics/` — `@float_type`; `mobility/`, `saddle_point_solver/` and
  `time_integrator/` (the latter also `@dt` and `@initial_time`).
- `output/` — `@stride`, `@blob_stride`, `@excluded`.

The domain, the mobility, the saddle-point solver configuration and the time
integrator each report their own settings through one function,
`parameters(component) -> Dict{String, Any}`, the way bodies report
`body_parameters`. A domain is physics, not a method: it reports its `"name"`
and where its walls are. The other components report their `"method"` and every
setting that changes the result, e.g. `"preconditioner"` and the tolerances for
a solver. Values are strings, numbers or vectors of numbers, which every reader
parses natively. The writer stores what they report as attributes, so a
user-supplied domain, mobility, solver or preconditioner is recorded without
changing the writer. A component that does not implement the function is
recorded by its type name, as its `"name"` or `"method"`. Each component's spec
lists what it reports. When the deprecated `mobility` keyword of
`PhysicsConfig` chose the mobility, there is no domain, and `physics/domain/`
records `@name = "unspecified"`.

The settings are written when the writer is built, and copied into
`metadata.toml` from the same values, with each body's group, type and
parameters added for reading by eye.

### Diagnostics

`diagnostics/` holds, per frame, values over the steps since the previous frame:
`steps`, `solver_iterations` (sum), `solver_residual_max`, `unconverged_steps`
(the steps whose solve missed its tolerance,
[saddle_point_solver.md](../solver/saddle_point_solver.md) §Failure),
`mobility_seconds`, `step_seconds` and `write_seconds` (sums). At the
first frame the window is empty and every value is zero. A NaN residual leaves
the maximum unchanged; its step counts as unconverged. `write_seconds` is the time spent in
the writer, so the cost of output is measured in every run; time spent writing
a frame counts towards the next one. The start of a launch — its first frame
and, in a fresh Julia session, the writer's compilation — is in no window, as
the priming solve is in no step's time.

### Data stays independent of code

The run file describes itself: names, spaces, roles, parameters and settings
are in it, so any reader — bundled with Multiblob, or written ad hoc from this
document or from the file itself — needs nothing else. No layout version number
or source commit is stamped into the file; the package version in
`run/launches` is the only reference to code.

### HDF5 format

The run file is written with `libver_bounds = (:earliest, v"1.10")`, the
oldest universally readable on-disk format (superblock version 0). `HDF5_jll`
follows recent libhdf5 (2.x today), and HDF5's compatibility runs one way only:
a newer library reads older files, but the older HDF5 bundled with ParaView
cannot read a newer format. Every feature used here (chunked, extendable
datasets; hard links) exists in that format. The test suite asserts
superblock version 0.

## The ParaView Part

`/VTKHDF` is a VTKHDF `PolyData` point cloud ([VTKHDF format
specification](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/vtkhdf_specifications.html)),
one VTK time step per blob frame, with $N$ blobs:

```text
/VTKHDF                  @Version = Int64[2,0]   @Type = "PolyData" (fixed-length ASCII)
  NumberOfPoints         (T_b,)     N per blob frame
  Points                 (3, N·T_b) blob positions
  Vertices/              one vertex cell per blob
    NumberOfCells, NumberOfConnectivityIds   (T_b,)
    Offsets (N+1,) = 0:N, Connectivity (N,) = 0:N-1       written once
  Lines/ Polygons/ Strips/                   mandatory, empty
  PointData/
    velocities           (3, N·T_b)            excludable
    forces               (3, N·T_b)            excludable
    body_index           (N,)  Int32           written once
    <periodic row name>  (N·T_b,) Float32      colouring arrays (§Colouring)
  Steps/                 @NSteps = T_b
    Values               (T_b,)  blob-frame times
    PartOffsets, NumberOfParts, PointOffsets             (T_b,)
    CellOffsets, ConnectivityIdOffsets                   (4, T_b)
    PointDataOffsets/<array>                             (T_b,)
```

- **All four topology groups are mandatory**, even when empty; the reader fails
  on a missing one. Only `Vertices` is populated.
- **Static arrays are written once.** VTKHDF finds each step's data through the
  `Steps` offsets, so an array written once and given offset 0 at every step is
  re-read for each step. Connectivity and `body_index` use this, so a frame
  costs only the data that changes.
- **Everything outside `/VTKHDF` is ignored by the reader**, so the analysis
  groups and the `/blobs` links cost ParaView nothing (checked with VTK 9.7.2).
- **Every index entry is affine in the blob-frame number** — `PointOffsets` is
  $(k-1)N$, the cell counts are constant — so the writer computes a batch's
  index entries rather than storing them.

### Colouring

For every state row with a period — a row of a circle variable, such as a
cilium's `phase` — the ParaView part carries a colouring array named after the
row: each blob holds its body's value of that row, wrapped to
$[0, \text{period})$, as `Float32`; blobs of bodies without that row hold `NaN`,
which ParaView draws in its NaN colour rather than at one end of the colour map.
The array has the attribute `colouring_array` saying what it is, and nothing
reads it back: the unwrapped values are in `phase_state`.

No method exists for oscillators: the periods come from the spaces the bodies
declare. A body with no circle variable adds no colouring array, and a body
with two adds two. The choice of which to colour by is made in ParaView's
"Color by" list. `exclude = (:colouring,)` leaves them all out.

## Writing

### Batches

After each step, `on_step!(writer, sim, metrics)` adds the step to the
diagnostics and, on the stride, copies a frame (and on the blob stride a blob
frame) into buffers prepared when the writer is built: no memory is allocated
per frame, and this copy is where a future GPU run moves data to the CPU. A
batch is written to the file

- when its buffers are full (the frame buffers and the blob-frame buffers each
  hold up to 1 MiB, at least one frame),
- when its oldest frame is at least 1 s old, checked after every step, or
- on `flush(writer)` and `close(writer)`.

`run!` also writes the batch at once when a launch starts, so the launch and its
first frame are on disk before the first step.

Writing a batch appends the data first, then `time`, `step`, the ParaView index
and `NSteps`, and then flushes the file.

Measured with `benchmark/io_write.jl`'s rigid-sphere configurations, every part
written at every step, on the development machine: the writer's mean time per
frame, its share of the batch writes included (2026-12-15), against the writer
it replaced, which appended and flushed every frame alone (2026-12-13; repeated
runs differ by up to about 50% at the largest size):

| configuration (bodies × blobs) | frame size | per frame, written alone | per frame, batched |
|---|---|---|---|
| 2 × 12 | 2.1 KB | 0.70 ms | 0.004 ms |
| 4 × 50 | 15 KB | 0.86 ms | 0.08 ms |
| 16 × 50 | 60 KB | 0.85 ms | 0.37 ms |
| 64 × 50 | 240 KB | 1.0–1.3 ms | 3.8 ms |

Small frames gain up to two orders of magnitude, because the cost of a frame
written alone is the number of HDF5 calls, not its bytes. Many bodies cost a
batch more calls: until composite bodies exist every body is its own group, so
each body adds an append per body series to every batch, while large blob
frames fill their buffers after a few frames (4 at 64 × 50). That makes the
largest configuration dearer per frame than before; a step of that size still
takes seconds, so the share of a run spent writing stays small (0.04% for a run
of 16 × 50). `blob_stride` reduces the bytes, and composite bodies will gather
many bodies into few groups.

### Crash safety

A run killed by a scheduler, the OOM killer or a power cut never reaches
`close`. Because each batch is written in full, index last, and then flushed:

- every frame older than about one second is on disk, and the run file opens in
  ParaView, `h5py` and Julia as it is;
- a kill during a batch write (about 1 ms per second of running) can leave some
  datasets one batch longer than `time`, which readers ignore by using
  `length(time)`; HDF5 keeps no journal, so a kill inside a write can, rarely,
  also damage the file's metadata;
- the oldest file format has no open-for-writing flag, so a file left by a
  killed writer needs no `h5clear` before it opens.

### Chunking

Every appended dataset is chunked along the frame dimension in whole frames,
$k = \mathrm{clamp}(\lfloor B / \text{frame bytes} \rfloor, 1, 1024)$ with
$B$ = 64 KB: inside libhdf5's 1 MB chunk cache, and small enough that a short
run does not waste space on a half-empty chunk (HDF5 allocates whole chunks).
At this value the run files of `benchmark/io_write.jl` are 1.1 to 1.8 times
their data, the excess at small sizes being the file's fixed structure and
partly filled chunks (2026-12-15); at 512 KB a small run's file was 2.46 times
its data.

### Invariants

- No dataset or group is created after the writer is built; writing only
  extends and assigns.
- Taking a frame allocates nothing; a batch write allocates only the handles
  `HDF5.jl` creates for each append (about 700 bytes each).
- The set of written datasets is fixed when the writer is built, so the frame
  copy dispatches statically.
- Timing lives on the writer, not on the solver workspace.

## Reading

The run file is read directly; no Multiblob code is needed. One body's phase
over time:

```python
import h5py
with h5py.File("simulation.vtkhdf", "r") as f:
    t = f["time"][:]
    psi = f["bodies/body_1/phase_state"][:, 0, 0]      # (T,)
    print(f["bodies/body_1"].attrs["phase_state_names"])
```
```matlab
t   = h5read(file, '/time');
psi = squeeze(h5read(file, '/bodies/body_1/phase_state'));   % (T,)
```
```julia
using HDF5
t, ψ = h5open("simulation.vtkhdf") do f
    read(f["time"]), read(f["bodies/body_1/phase_state"])[1, 1, :]
end
```

`h5py` returns string datasets as bytes; `.asstr()[...]` gives `str`. It
returns a single string attribute (such as `run/@status`) as bytes too, and
`.decode()` gives `str`.

### Julia layer

Multiblob adds only what needs its own types:

- `blob_series(run_file, field) -> Array{T,3}` — a blob field reshaped to
  $(3, N, T_b)$; `field` is `:positions`, `:velocities` or `:forces`. $T_b$ is
  the length of `/blobs/time`, so a batch cut short by a kill is ignored.
- `load_frame!(bodies, run_file, frame) -> time` — sets the state of body
  objects to a saved frame (through `unpack_phase_state!`,
  [body.md](../bodies/body.md)), bit for bit, and returns its time. The bodies
  must be the run's — as many, in the same order, each with the recorded body
  type, float type, phase variables and parameters — checked against the file;
  a difference is an `ArgumentError` naming the body. This is replay: any
  quantity a body can compute from its state — tip positions, curvature,
  energy — can be evaluated at every frame without having been stored, blob
  positions included at frames without blob fields.

Both take a path or an open `HDF5.File`; keep the file open to replay many
frames.

## Resume

With `existing = :resume`, the same job script starts a new run when the run
directory has no run file, or one without a frame (a run that failed before
its first frame is started again, as with `:replace`), and continues the run
otherwise:

1. **Check.** The settings — physics, numerics, output — must equal those the
   run file records, and so must the bodies: as many, in the same order, each
   with the recorded body type, float type, phase variables and parameters, and
   with the prescriptions its prescription file records — per DOF the same kind
   and source: the same constant, the same table, or, for an analytic source,
   the same values at the recorded times. Only `t_end` may change; the `run`
   settings, such as the script's name, are not compared. A difference is an
   `ArgumentError` naming it, raised before the run file is changed.
2. **Trim.** A frame is complete once `time` and `step` both hold it, and a blob
   frame once the ParaView index counts it (`/blobs/time` holds it, without a
   ParaView part). Datasets holding more — a batch cut short by a kill — are cut
   back to the complete frames.
3. **Load the last frame.** Its state goes into the bodies
   (`unpack_phase_state!`), and the simulation takes its time and step.
4. **Restore the integrator's history** where the file holds it. Adams–Bashforth
   2 needs the phase velocity of the step before. When the frame before the last
   is exactly one full step earlier — one step on, and `dt` later — its
   `phase_velocities` is that velocity — recorded and applied velocities come
   from the same helper ([simulation_loop.md](../solver/simulation_loop.md) §7)
   — and is handed to the integrator. Otherwise (a stride above 1, a last step
   shortened to land on `t_end`, or phase velocities left out), the integrator
   restarts with one Euler step, as `run!` does after a shortened step. That one
   step's error is of order $\Delta t^2$, the order of the method's global
   error, so the accuracy of the run is unchanged.
5. **Continue.** A new launch is recorded, `run!` performs its priming solve at
   the loaded state without writing a frame (the last frame already holds it),
   and frames are appended. The prescription files are not written again: they
   record what drove the run from its start.

The continuation agrees with an uninterrupted run to the solver tolerance when
the history was restored, and to the integrator's accuracy otherwise.

## Viewing in ParaView

### Opening

Open `simulation.vtkhdf`; ParaView selects its VTKHDF reader from the extension.

> **Environment constraint.** ParaView on Windows cannot open an HDF5 file on a
> WSL path. It fails with three identical `vtkExecutive.cxx:730 …
> REQUEST_DATA_OBJECT` blocks and no other message, which looks like a
> malformed file and is not: the same bytes open under VTK in WSL and in ParaView
> once copied. Copy the run directory to a Windows disk first.

### Selecting one body

Apply a **Threshold** filter on `body_index`, with lower and upper limits both
set to the body's index (its position in `PhysicsConfig.bodies`).

### Colouring by phase

Colour by the variable's colouring array (`phase` for cilia) with a **cyclic**
colour map over $[0, 2\pi]$: a sequential map would show a false jump at the
wrap, where the physics is continuous.

### Blobs at their true radius

Blobs are points. To draw them as spheres of the blob radius ($a = 1$ in the
nondimensional units), set the representation to **Point Gaussian** with
Gaussian Radius = 1 and Shader Preset = Sphere. No filter is needed, and it
stays fast for many blobs. Checked 2026-12-13 on an E1 screenshot: matching the
blob spacing of a cilium against the run gives a drawn radius of 1.02 $a$,
within the measurement's few percent.

A **Glyph** filter does the same with solid geometry (for export, or a filter
that needs surfaces): Glyph Type = Sphere, Radius = 1, Scale Array = No scale
array, Scale Factor = 1. All four are non-default: ParaView's sphere source has
radius 0.5, and its Scale Factor is picked from the data bounds unless set.

Either way, two blobs $2a$ apart must render as touching spheres.

## Design Rationale

The layout was chosen against the obligations above (design pass of
2026-12-11 to 2026-12-13):

| | today's file + names | **one run file, two parts** | all in VTKHDF field data + macro | one VTK block per body or kind | record + generated ParaView file |
|---|---|---|---|---|---|
| reading from any language | TOML text, index tables | natural shapes, plain values | concatenated, offsets | blocks, offsets | cleanest |
| colouring by phase | one step | one step | needs a macro | one step | after a Julia step |
| nothing stored twice | yes | yes (hard links) | yes | yes | no: positions twice |
| dense arrays for groups | no | yes | reshape | per block | yes |
| write cost | ~1 ms per frame | batched | plus field offsets | ~15 index tables per block | lowest |
| ParaView opens the run | yes | yes | yes | yes | no |
| unknowns | none | low | medium | high | low |

- **One VTK block per body** fails on cost before support: each block carries
  its own `Steps` index of about 15 tables, so 300 cilia make about 4,500 index
  appends per frame, and a kymograph has to stack blocks.
- **A plain record with a generated ParaView file** writes fastest, but needs a
  Julia step before every viewing and stores positions twice.
- **HDF5** is the only format that Julia, Python, MATLAB and ParaView all read
  natively. Zarr, ADIOS2, Parquet and JLD2 each lose one of those readers.
- **From H5MD** (an HDF5 layout standard for particle simulations) the layout
  borrows a time axis shared through hard links, a free-form parameters group,
  and creator metadata. Full compliance is not sought.
- **A per-body list of angle periods** was rejected: a special-purpose question
  every body would have to answer, with the knowledge of wrapping split between
  bodies and writer. The spaces of the declared phase variables own it instead.
- **Typed phase values** — state fields whose types integrators dispatch on to
  choose their update — are deferred. The run file needs only what the declared
  spaces say (row names, periods); the values stay in each body's fields.
- **Storing the integrator's history at every frame** would make a resume with
  a stride above 1 bit-identical, at the cost of an extra dataset and an
  integrator interface; one Euler step at the resume point keeps the accuracy
  and needs neither.
- **Grouping by kind** was rejected: it merges the cilia of two organisms, and
  then needs a per-member label saying which organism — the composite model's
  declaration again. A manual naming API was rejected for the same reason: the
  composite model owns the names.
- **A background writer thread** would hide writing behind computation but adds
  thread synchronisation and error propagation; batching makes it unnecessary
  for now.
- **Pre-sized datasets** would avoid extending datasets but leave unwritten
  frames in the file and rely on unverified VTK behaviour.
- **Virtual datasets** could present blob fields as $(3, N, T)$ without a
  reshape; deferred, as their behaviour in the readers of interest is
  unverified.

## Retired

Recorded so the decisions are not revisited from scratch:

- **The flat `/multiblob` group (layout of 2026-08).** Per-body rows found
  through an index map, parameters as TOML text, `SimulationRun`, `BodyRecord`,
  the `read_*` functions, and `export_hdf5`, which copied everything into a
  second file to give other languages natural shapes. Replaced by the groups,
  plain values and hard links above.
- **`:blob_phase`.** A colouring array built from the prescription axis. Replaced
  by colouring arrays derived from the periods of declared phase variables.
- **Per-frame flush.** Every frame appended and flushed alone (about 1 ms per
  frame whatever its size). Replaced by batches.
- **XDMF, `WriteVTK` `.pvd`/`.vtp`, per-frame groups.** ParaView 6.1.0's XDMF
  reader fails on a minimal point cloud; the `.vtp` series wrote one XML file
  per frame; per-frame groups created one dataset per field per frame. VTKHDF
  replaced all three.

## References

- [array_layout.md](../array-layout/array_layout.md),
  [indexing_and_state.md](../array-layout/indexing_and_state.md)
- [simulation_loop.md](../solver/simulation_loop.md)
- [prescriptions.md](prescriptions.md)
- [phase_variables.md](../bodies/phase_variables.md), [body.md](../bodies/body.md)
- [VTKHDF format specification](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/vtkhdf_specifications.html)
- [H5MD format specification](https://h5md.nongnu.org/h5md.html)
- [ParaView User's Guide — Loading Data](https://docs.paraview.org/en/latest/UsersGuide/dataIngestion.html),
  [Filtering Data](https://docs.paraview.org/en/latest/UsersGuide/filteringData.html)
