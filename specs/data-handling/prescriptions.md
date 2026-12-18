# Prescriptions

This specification defines the Prescription system: how prescribed phase
velocities and prescribed generalised forces are represented per
degree-of-freedom, evaluated during the timestep, persisted across runs,
and validated on reload.

## Purpose

Every phase DOF of every body is partitioned at construction time into
one of two roles:

- **k-type** — phase velocity prescribed, generalised force solved,
- **u-type** — generalised force prescribed, phase velocity solved.

This partition is the entry point of the mixed saddle-point problem
([theory/saddle-point/resistance_mobility.md](../../theory/saddle-point/resistance_mobility.md)
§3): for each DOF the simulation needs a numerical value at the current
simulation time, drawn either from $\dot{\boldsymbol{\psi}}_k$ or from
$\mathbf{Q}_u$.

The Prescription system is the abstraction that owns those values. It
captures three concerns under one interface:

- a per-DOF declaration of which role the DOF plays,
- a value source that delivers a number at run time,
- a persistent, code-independent record of that source so a calibration
  run can hand off reference forces to an emergent run.

## Naming Discipline

Throughout this spec and the code that follows, "phase" and "phase
velocity" are never used interchangeably:

- "phase state" or "phase coordinate" or $\boldsymbol{\psi}$ — the state.
- "phase velocity" or $\dot{\boldsymbol{\psi}}$ — its time derivative; what
  may be prescribed on k-type DOFs.
- "generalised force" or $\mathbf{Q}$ — what may be prescribed on
  u-type DOFs.

Any identifier referring to phase velocities must say so explicitly.
Bare "phase" always means state.

## Core Idea

A body owns a tuple of per-DOF prescriptions:

```
prescriptions(body) -> NTuple{d, AbstractPrescription}
```

where $d$ is the body's phase-DOF count. Each tuple element is either:

- `PrescribedPhaseVelocity(source)` — k-type DOF; the source supplies
  $\dot{\psi}_i$,
- `PrescribedGeneralisedForce(source)` — u-type DOF; the source supplies
  $Q_i$.

The tuple position is the local DOF index. The tag type is the
partition. The u/k mask used by global indexing
([indexing_and_state.md](../array-layout/indexing_and_state.md)) is a
derived view computed from the tuple types at zero runtime cost.

A value source implements one method:

```
evaluate(source, phase_state_axis_values, t) -> Real
```

where `phase_state_axis_values` is an `SVector{P, T}` of body-exposed
phase-state scalars (§Body-Side Axis Declarations). Three concrete source
implementations cover the design space:

- `ConstantSource` — constant everywhere on the body's phase-state $\times$
  time domain,
- `AnalyticSource` — wraps a user callable,
- `TabulatedSource` — wraps a cubic-spline interpolator over a recorded
  sample grid.

The body sees one interface; the I/O layer sees one storage layout; the
solver sees the same hot-path call regardless of which source the user
selected.

## Argument Model

Prescription values are conceptually functions of the body's *full*
phase-state vector and time. In storage, only a subset of axes is *live*
(actually varying); on the rest, the value is assumed constant. The
argument model spans:

- a scalar value — constant on the whole phase-state $\times$ time
  domain,
- a 1D table in $t$ — varies in time only,
- a 1D table in a phase-state coordinate $\psi_j$ — varies in one phase
  coordinate only,
- a 2D table in $(\psi_j, t)$ — varies in that pair,
- in principle, higher-rank tables on any subset of the body's axes.

Cross-body coupling (a DOF on body $A$ depending on the state of body $B$)
is out of scope. The body is the unit of the phase-state vector.

## Per-DOF Model

The body holds prescriptions as an `NTuple` because:

- the body's DOF count $d$ is known at the type level; a tuple is a
  compile-time-typed container,
- each tuple slot carries its own concrete source type; the body's full
  type therefore encodes every source variant, and dispatch through
  the tuple is fully specialised,
- per-DOF uniqueness is structural (one slot, one prescription) — no
  separate validation step is needed.

The body constructor takes the tuple as a positional argument and
verifies its length equals $d$, throwing `ArgumentError` on mismatch.

The derived view `prescribed_phase_velocity_mask(body) -> SVector{d,
Bool}` is computed from the tuple's tag types. Implementations may emit
the mask once at construction time or recompute it on demand; either is
allocation-free because it is a compile-time fold over the tuple.

## Value Sources

The abstract supertype is `AbstractPrescriptionSource`. Three concrete
leaves:

### `ConstantSource{T}`

Wraps a scalar. `evaluate(source, _, _) = source.value`. The dedicated
type is preferred over `AnalyticSource(Returns(v))` for three reasons:

- the on-disk representation is a single HDF5 attribute, not a degenerate
  1-point sample grid,
- the default tuple produced by `default_prescriptions` is full of
  `ConstantSource(0.0)` entries; a dedicated type makes that common case
  cheapest in code and in storage,
- readers of user code see `ConstantSource(0.0)` and know immediately
  that the value never varies; the intent does not have to be inferred
  from a callable's body.

### `AnalyticSource{F, LiveAxes}`

Wraps a callable

$$
    f \colon (\text{phase-state axis values}, t) \to \mathbb{R}.
$$

The callable's concrete type `F` is a type parameter so every dispatch
site through the source is statically resolved — matching the existing
pattern for prescribed-callable storage in
[rigid_body.jl:14-19](../../src/bodies/rigid_body.jl).

`LiveAxes` is a compile-time `Tuple` of axis-tag singletons declaring
which axes the callable actually inspects. The default
`(TimeAxis(),)` covers the dominant case (time-only prescriptions). Other
choices: `(PhaseStateAxis{j}(),)` for a 1D dependence on the $j$-th
exposed phase-state coordinate, or `(PhaseStateAxis{j}(), TimeAxis())`
for the 2D case. The declaration matters only at run-start
serialisation: it tells the writer which axes to sample on when
materialising the analytic source to disk (§Storage Format).

`AnalyticSource` is the only source that cannot be reconstructed from
disk — see §Storage Format.

### `TabulatedSource{N, LiveAxes, Itp}`

Wraps an $N$-dimensional cubic-spline interpolator from
[`Interpolations.jl`](https://juliamath.github.io/Interpolations.jl/),
built as `interpolate(values, BSpline(Cubic(Line(OnGrid()))))`. `Itp` is
the interpolator's concrete type; queries are allocation-free.

Behaviour outside the recorded sample bounds is `extrapolate(itp,
Throw())` — queries past the grid raise an error. This is the correct
default for a force database tied to a physical regime: silent
extrapolation would invent values the database has no evidence for.

`LiveAxes` is the same compile-time tuple of axis-tag singletons as for
`AnalyticSource`. The evaluator projects `(phase_state_axis_values, t)`
onto the live axes, in the declared order, and forwards to the
interpolator. Non-live axes are silently ignored — the value is assumed
constant in them. Both the tuple and the singletons are
compile-time-known; the projection unrolls.

A `TabulatedSource` also keeps what it was built from and where that came
from, none of which the hot path touches:

- `grid` and `values` — the samples the spline was built on, so writing the
  source stores them unchanged rather than re-evaluating the spline at its
  knots (which drifts by about one unit in the last place per save);
- `origin` — `"user_tabulated"` (the default), `"analytic"` (an analytic
  source sampled at run start) or `"measured"` (recovered from a run by
  `extract_prescriptions`);
- `description` — free text saying where the table came from; for a measured
  table, the source run and the body, DOF and axis it was read from.

Constructors take `origin` and `description` as keywords.

### Uniform Hot-Path Interface

All three sources implement

```
evaluate(source, phase_state_axis_values::SVector{P, T}, t::T) -> T
```

The call is allocation-free, type-stable, and inlines fully through the
prescription tag and source type parameters.

## Body-Side Axis Declarations

A body declares which phase-state scalars are exposable as prescription
axes:

```
prescription_axis_state_vector(body) -> SVector{P, T}
prescription_axis_bounds(body)       -> NTuple{P, NTuple{2, T}}
```

The first returns the body's *current* phase-state values for those
axes; it is the hot-path query that feeds `evaluate`. The second returns
physical bounds; it is used only at run-start when sampling an analytic
source onto a default grid.

The size $P$ is a compile-time parameter so the live-axis dispatch and
the interpolator coordinate projection are statically resolved.

For a rigid body, both methods return their zero-axis defaults
(`SVector{0, T}()` and `()`): rigid-body prescriptions in current usage
are functions of time alone, and quaternion components or spatial
coordinates are not natural prescription axes. A future body with
intrinsic phase coordinates (e.g. an oscillator) returns its
nontrivial axes.

## Hot-Path Contract

The right-hand-side assembly
([simulation_loop.md](../solver/simulation_loop.md))
walks the prescription tuple once per body per timestep:

- for `PrescribedPhaseVelocity(source)`, the value
  `evaluate(source, prescription_axis_state_vector(body),
  simulation_time)` is written into the body's local phase-velocity
  buffer at the corresponding DOF index, and the local kinematic action
  accumulates `K_k * ψ̇_k` into the RHS upper block,
- for `PrescribedGeneralisedForce(source)`, the value is written, with a
  negative sign, into the RHS lower block at the body's packed u-type
  offset.

The tuple walk uses `ntuple(Val(d))` so the loop unrolls for small $d$
(rigid body: $d = 6$). Tag dispatch (k vs u) is a compile-time
`isa` check inside the unrolled body, eliminated by the compiler.

For composite bodies with very large $d$, the unroll is not appropriate;
that case must fall back to a runtime loop. Today's atomic bodies stay
small.

The evaluator must be allocation-free under
[BenchmarkTools.@btime](https://juliaci.github.io/BenchmarkTools.jl/)
measurement across all three source kinds.

## Storage Format

Each body's prescriptions are persisted as a single HDF5 file. Layout:

```
prescriptions.h5
  /body                                       (attrs)
    type                    = "<body type name>"
    phase_dof_count         = d
    phase_state_count       = length of the body's phase state
    prescription_axis_count = P
    /parameters/<key>       = one dataset per body_parameters key
  /dof_<i>                                    (i = 1..d, one group per DOF)
    attrs:
      kind        = "phase_velocity" | "generalised_force"
      source_type = "constant" | "analytic_sampled" | "tabulated"
      (for constant:)
      value = <scalar>
      (for tabulated / analytic_sampled:)
      origin      = "user_tabulated" | "analytic" | "measured"
      description = free text, possibly empty
      live_axes   = string array, e.g. ["time"] or ["phase"]
    /axes/<j>  = 1D dataset, the sample grid for live axis j
    /values    = N-D dataset, shape = (length(axes_1), ..., length(axes_N))
```

Parameters are stored as plain values (numbers, strings, vectors), not as
encoded text, so any language reads them, and `load_prescriptions` compares
them with the supplied dictionary key by key.

Loading rules:

- a recorded `ConstantSource` returns to memory as a `ConstantSource`,
- a recorded `TabulatedSource` (whether originally measured, user-supplied,
  or sampled from an analytic source) returns as a `TabulatedSource` with its
  recorded `origin` and `description` and exactly the recorded samples,
- an `AnalyticSource` cannot be reconstructed from disk; the callable
  body lives in code, not in data. Analytic sources are always
  materialised to disk by sampling, then read back as
  `TabulatedSource` with `origin = "analytic"`.

Because the origin travels with the source, writing a loaded source again — as
every run does at start — keeps it: a measured law reused by a later run is
recorded as measured, with its description, and its values are written
unchanged.

The portability promise: anything written can be read back as a pure-data
source whose evaluation matches the original up to cubic-spline
approximation error on the live axes (and exactly on the non-live axes,
which are constant by construction).

## Body Parameters and Validation

Every body type exposes:

```
body_parameters(body) -> Dict{String, Any}
```

The dictionary lists the **physical, constructive** inputs to the body —
the quantities the user supplied when constructing it. For a rigid
sphere:

```
Dict(
    "kind"      => "RigidSphere",
    "num_blobs" => N,
    "radius"    => R,
    "seeding"   => "fibonacci",
)
```

Floating-point geometry hashes are explicitly excluded. The parameters
are the physical inputs, not the realisation; two spheres built from
the same `(N, R, seeding)` tuple are geometrically equivalent, and a
hash of the resulting blob positions would add fragility without
adding information.

`RigidBody` constructed directly with an arbitrary
reference-blob array has no portable parameter representation. Reuse
across runs in that mode is not supported by this spec; reuse must go
through a body subtype that knows its construction rule.

`load_prescriptions(path, body_parameters_dict)` reads
`/body[parameters]`, compares to the supplied dictionary, and throws
`ArgumentError` on mismatch with a key-level diff message. This is the
sole gatekeeper between a recorded force database and a new run that
might or might not be geometrically applicable.

`body_parameters` is also stored in the run file, one column per group
member ([io.md](io.md) §Bodies and groups).

## User-Facing Construction Surface

The user builds the prescription tuple before constructing the body.
Idiomatic forms:

```julia
prescriptions = (
    PrescribedPhaseVelocity(ConstantSource(2π)),         # DOF 1, k-type
    PrescribedGeneralisedForce(ConstantSource(0.0)),     # DOF 2, u-type
    PrescribedGeneralisedForce(AnalyticSource((axes, t) -> sin(t))),
    PrescribedPhaseVelocity(ConstantSource(0.0)),
    PrescribedGeneralisedForce(ConstantSource(0.0)),
    PrescribedGeneralisedForce(ConstantSource(0.0)),
)
body = RigidSphere(num_blobs, radius, x0, q0, prescriptions)
```

Three convenience helpers cover the common cases without imposing
configuration:

- `default_prescriptions(body; phase_velocity = scalar_or_svector)` —
  every DOF becomes
  `PrescribedPhaseVelocity(ConstantSource(value_i))`. This is the
  calibration-run default: prescribe velocities, measure forces.
- `default_prescriptions(body; generalised_force = scalar_or_svector)` —
  every DOF becomes
  `PrescribedGeneralisedForce(ConstantSource(value_i))`. The
  no-argument call produces the force-free passive body.
- `load_prescriptions(path, body_parameters_dict) -> NTuple{d,
  AbstractPrescription}` — reads `prescriptions.h5`, validates body
  parameters against the dictionary, returns the full reconstructed
  tuple. Each DOF returns with its recorded `kind` and a source of the
  appropriate concrete type.

The user composes them as needed — for example, loading the calibrated
tuple and then overriding one DOF before construction via `Base.setindex`
on the returned tuple.

`body_parameters_dict` is a plain `Dict`. There is no
`BodyPrototype` wrapper type: a wrapper that forwards one dictionary to
one consumer would be a shallow module. Callers either pass the
dictionary literally, or pass `body_parameters(existing_body)`.

## Run-Start Record

The driver `run!` writes one `prescriptions.h5` per body before the
first timestep of a new run, regardless of source kinds. A resumed run keeps
them, and resume checks the job's prescriptions against them ([io.md](io.md)
§Resume). Once composite bodies make bodies
numerous, this record moves into the run file, each distinct prescription
stored once ([io.md](io.md) §Run Directory); until then it is one file per
body. The file lives at

```
{output_directory}/{simulation_name}/prescriptions/body_<i>.h5
```

alongside `simulation.vtkhdf`. The serialisation verb is

```
save_prescriptions(path::AbstractString, body, time_axis::AbstractRange) -> Nothing
```

The caller (typically `run!`) builds `time_axis` from its own scheduler state;
the body owns its phase-axis bounds. Per-source strategy:

- `ConstantSource` writes its scalar attribute. No grid.
- `TabulatedSource` writes its kept samples, `origin` and `description`
  unchanged.
- `AnalyticSource` is sampled on a default grid and written as a
  tabulated record with `origin = "analytic"`. Default grid:
  - time axis (when `TimeAxis() ∈ LiveAxes`): the `time_axis` argument
    passed to `save_prescriptions`. `run!` builds this from the steps it
    counts before the first one: the times its full steps end on,
    `range(sim.time[]; step = dt, length = n_full + 1)`
    ([simulation_builder.md](../interface/simulation_builder.md) §run! Driver).
  - phase-state axis $j$ (when `PhaseStateAxis{j}() ∈ LiveAxes`): 256
    samples on `prescription_axis_bounds(body)[j]`.

No `PrescriptionSamplingConfig` struct exists. Users who disagree with
the default grid sample the source themselves, build a `TabulatedSource`,
and the framework copies it through. This pushes the choice down to the
user without adding a configuration knob.

## Reaction-Force Recovery

The I/O field `:generalised_forces` emits the active generalised-force
vector on *every* row at every output frame, including the rows that
correspond to k-type DOFs — i.e. the recovered active generalised forces
$\mathbf{Q}_{\text{active},k} = \mathbf{K}_k^\top \mathbf{\Lambda} -
\mathbf{Q}_{\text{elastic},k}$ that drove the prescribed kinematics. This is the workflow primitive: a calibration
run prescribes the velocities and records what generalised forces the
solve produced; a downstream emergent run loads those forces and runs
the same body force-free in the prescribed directions.

The recovery is on-the-fly: per timestep, after the GMRES solve, the
framework calls `apply_adjoint_kinematics!` with the body's *k-type*
local DOF index set — the complement of the u-type subset already used
by the saddle-point operator
([saddle_point_system.jl:90-105](../../src/solver/saddle_point_system.jl)).
This yields $\mathbf{K}_k^\top \mathbf{\Lambda}$ on the k-type rows and
nothing else; subtracting the elastic part gives the stored
$\mathbf{Q}_{\text{active},k} = \mathbf{K}_k^\top \mathbf{\Lambda} -
\mathbf{Q}_{\text{elastic},k}$. The u-type rows are *not* recomputed
via the adjoint: the saddle-point lower block enforces $-\mathbf{K}_u^\top
\mathbf{\Lambda} = -\mathbf{Q}_u$ at convergence, so the values are
already known from the prescription evaluated at RHS-assembly time.

Storage: the workspace carries an `assembled_generalised_forces` buffer of
length $\sum_i d_i$. Each step, the buffer is zeroed at RHS-assembly time;
`_write_prescribed_generalised_forces!` writes u-type values into their slots
during the same tuple walk that writes `-Q_u` into the saddle-point RHS;
post-solve, `apply_adjoint_kinematics!` on each body's k-type subset
accumulates $K_k^\top \Lambda$ into a per-body scratch buffer; the elastic part
is subtracted and the result scattered into the assembled buffer's k-type slots. The per-body
offset into the assembled buffer is `first(body_phase_ranges[i]) - 1`. The
run file stores it per group as `generalised_forces`, of shape
$(d, M, n_{\text{frames}})$ ([io.md](io.md) §Bodies and groups).

The post-run helper

```julia
extract_prescriptions(
    run_directory::AbstractString,
    body_index::Int,
    body_parameters_dict::AbstractDict;
    axes = (TimeAxis(),),
    output_path::Union{Nothing, AbstractString} = nothing,
    n_samples::Union{Nothing, Int} = nothing,
) -> String
```

reads body `body_index`'s recorded $\mathbf{Q}$ from the run file — the body's
group and member come from `/bodies/body_group` and `/bodies/body_member` — and
writes a fresh prescriptions HDF5 file consumable by `load_prescriptions`,
returning its path. Each output DOF is encoded as
`PrescribedGeneralisedForce(TabulatedSource(...))` with `origin = "measured"`
and a `description` naming the source run (its name, `run_id` and start time),
the body, the DOF and the axis — the helper does not partition rows by
k-type vs u-type. The recorded vector contains both: k-type rows are the
on-the-fly recovered active generalised forces
$\mathbf{Q}_{\text{active},k} = \mathbf{K}_k^\top \mathbf{\Lambda} -
\mathbf{Q}_{\text{elastic},k}$ (theory/saddle-point/resistance_mobility.md
§3), u-type rows are the originally-prescribed values
cached during RHS assembly. The choice of which extracted DOFs to
actually prescribe in a downstream simulation lives at use-site, in the
construction of the next body's prescription tuple.

`body_parameters_dict` is validated against the recorded body's
parameters via the same key-level diff used by `load_prescriptions`
(symmetric gating; the user is the source of truth on body identity).

Only frames on the stride — `step` a multiple of the run's stride — are used,
so the final frame `run!` writes at `t_end` off the stride never distorts the
uniform sample grid ([io.md](io.md) §Frames and time).

`output_path` defaults to
`joinpath(run_directory, "prescriptions_measured", "body_<body_index>.h5")`,
inside the run directory. The parent directory is created if
absent. An explicit `output_path` overrides the default.

`n_samples` controls the output time grid: when `nothing`, the helper
emits one sample per recorded frame (no resampling — the output spline
is built directly on the recorded grid). When an explicit `Int` is
supplied, the recorded data is fit with a cubic spline on its native
grid and evaluated at `n_samples` uniformly-spaced points spanning the
recorded window, producing a coarser tabulated record. `n_samples`
greater than the recorded frame count is rejected with `ArgumentError`:
upsampling would fabricate values between recorded knots that the
simulation never produced.

`axes` accepts `(TimeAxis(),)` (the default, recovering $Q(t)$) and
`(PhaseStateAxis{1}(),)` (recovering a periodic $Q(\psi)$). The phase-axis
form reads the body's recorded phase state for its phase sweep and its
generalised forces for the Q rows, then builds a periodic
`TabulatedSource` over one period so the emergent run reads $Q$ at each
cilium's own phase. It requires the calibration to sweep exactly one period
with monotonically increasing phase; `n_samples` resampling is not offered on
the phase axis. Any other axis set throws `ArgumentError`. Checking the
one-period sweep against the period of the circle variable being extracted over
is not done yet; it belongs with deriving prescription axes from declared phase
variables ([phase_variables.md](../bodies/phase_variables.md) §Not Yet
Specified).

The output is uniformly force-typed: every DOF is written as
`PrescribedGeneralisedForce(TabulatedSource(...))` regardless of whether
the calibration run prescribed it as k-type or u-type. k-type rows
carry the recovered $\mathbf{Q}_k = \mathbf{K}_k^\top
\boldsymbol{\Lambda}$; u-type rows carry the original prescription
values cached during RHS assembly. The helper deliberately does not
preserve the partition — the partition is a property of the *use*, not
of the *force database*. The same measured file therefore feeds an
all-emergent run (the loaded tuple consumed as-is), a fully-prescribed
replay (every entry replaced with `PrescribedPhaseVelocity` driving the
original kinematics), or any partial-emergent composition in between:

```julia
loaded = load_prescriptions(measured_path, params)
mixed = (
    PrescribedPhaseVelocity(ConstantSource(zero(T))),
    loaded[2], loaded[3], loaded[4], loaded[5], loaded[6],
)
```

The caller assembles a fresh prescription tuple by indexing into
`loaded` and substituting `PrescribedPhaseVelocity` entries where
external control is wanted. This composition is the canonical mechanism
for partial-emergent calibration → emergent workflows; the end-to-end
all-emergent variant is exercised by
`test/test_calibration_emergent_loop.jl`.

## Out of Scope

- Time-derivative prescriptions or analytic-source derivatives for
  implicit integrators. No current integrator needs them.
- Cross-body coupling of prescriptions. The body is the unit of the
  phase-state vector.
- Fourier or spectral source kinds. They fit cleanly under
  `AbstractPrescriptionSource` if needed later, but the immediate
  workflow is covered by the three sources above.
- On-the-fly grid resampling. Cubic-spline grids are built once at load
  time.
- Efficient runtime loop for large $d$ expected in composite bodies: take advantage of fast Julia looping for this.
- Non-uniform sample grids on `TabulatedSource`. Save and load both assume a
  uniform-stride sample grid: the on-disk representation is a collected
  `AbstractRange`, and `load_prescriptions` reconstructs the axis as
  `range(first, last; length)`. A stored axis with non-uniform spacing
  would silently lose stride information on reload. Support for irregular
  grids would require an `Interpolations.Gridded` variant and is deferred
  until a body whose phase-state grid is naturally non-uniform appears.

## References

- [theory/saddle-point/resistance_mobility.md](../../theory/saddle-point/resistance_mobility.md) §3
- [specs/array-layout/indexing_and_state.md](../array-layout/indexing_and_state.md)
- [specs/bodies/body.md](../bodies/body.md)
- [specs/solver/simulation_loop.md](../solver/simulation_loop.md)
- [specs/data-handling/io.md](io.md)
- [specs/interface/simulation_builder.md](../interface/simulation_builder.md)
