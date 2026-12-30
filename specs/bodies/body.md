# Abstract Body Interface

This specification defines what it means to be a body in the constrained multiblob system. A body provides the local physical structure needed by the global solver, while retaining ownership of its own material state.

## Purpose

Bodies are the bridge between physical modeling and global linear algebra.

A body knows:
- what its own state means (its motion function),
- how its blobs are positioned in the material configuration,
- how its phase velocities induce blob velocities (kinematic tensor),
- how blob forces induce generalised forces (adjoint kinematic tensor),
- how its elastic energy, if it has one, generates a generalised force
  (theory/constrained_multiblob_method.md §1.3),
- which DOFs carry a prescribed phase velocity and which carry a prescribed generalised force, together with the value sources for each
  ([prescriptions.md](../data-handling/prescriptions.md)).

The solver does not need to know the internal details of a body. It only needs the body to provide the required local actions.

## Naming Discipline

"Phase" and "phase velocity" are never used interchangeably:

- "phase state" or "phase coordinate" or $\boldsymbol{\psi}$ — the state.
- "phase velocity" or $\dot{\boldsymbol{\psi}}$ — its time derivative.
- "generalised force" or $\mathbf{Q}$ — its conjugate.

Any identifier referring to phase velocities must say so explicitly. Bare "phase" always means state.

## Core Idea

A body owns physical meaning and persistent state, but it does not own the large runtime arrays used by the global solve. Instead, each body acts on assigned ranges inside global arrays owned by the simulation/workspace. This keeps body implementations readable and keeps the solver efficient.

## Atomic and Composite Bodies

A body may be atomic or composite.

### Atomic body
An atomic body directly defines:
- a local set of blobs,
- a local phase space,
- a local kinematic map,
- a local adjoint map.

### Composite body
A composite body groups simpler units into a larger object.

Composite bodies preserve modeling structure, but the solver indexing rules remain those of the global flattened ordering described in `indexing_and_state.md`.

## Required Responsibilities

Every concrete body type must provide enough information to support the following operations.

### Topology
The body must define:
- how many blobs it contributes,
- its phase variables, from which its phase DOFs and their order follow,
- a deterministic local ordering for both.

### Phase variables
The body must declare its phase state as named variables, each living in a
known space — a Euclidean space, a circle with a period, or the rotation group:

```julia
phase_variables(body) -> Tuple{Vararg{PhaseVariable}}
```

The declaration fixes the packing order of the state and the order of the DOFs.
The space, not the body, answers the geometric questions — how many numbers it
stores, how many DOFs it has, which stored numbers wrap and with what period —
so the state and DOF counts, the row names and the row periods all derive from
the declaration ([phase_variables.md](phase_variables.md)).

### Geometry
The body must be able to write its current blob positions into a specified range of the global position array.

### Kinematics
The body must be able to apply its local kinematic map:

$$
\mathbf{v}_{\text{local}} = \mathbf{K}_{\text{local}} \dot{\mathbf{\psi}}_{\text{local}}.
$$

This action **accumulates** (`+=`) blob velocities into the body’s assigned range of the global
blob-velocity array. It does not overwrite. This semantics allows the solver to loop over all
bodies and accumulate their contributions into a single shared output buffer without intermediate
allocation; the buffer is zeroed once by the caller before the loop.

Once per solve the solver also reads the columns of $\mathbf{K}_{\text{local}}$ through this action,
with one phase velocity set to one and the others to zero, and stores them
([saddle_point_operator.md](../solver/saddle_point_operator.md) §Grand Kinematic Matrix). The output
array then holds the body's own blobs only and the assigned range starts at 1. The action must
therefore be linear in the phase velocity and depend on nothing but the body's present state.

### Adjoint kinematics
The body must be able to apply the local adjoint map:

$$
\mathbf{Q}_{\text{local}} = \mathbf{K}_{\text{local}}^T \mathbf{\Lambda}_{\text{local}}.
$$

This action **accumulates** (`+=`) into the local generalised-force buffer, for the same reason
as the kinematic map: the caller zeroes the buffer once before calling `apply_adjoint_kinematics!`
and accumulates across however many components the body has.

This action produces generalised forces associated with the body’s local phase DOFs.

The action is **selective**: callers pass the index set of local DOFs they want
computed (`selected_local_dofs`) alongside the buffer, and the body must compute
only those entries. After each solve, the reaction-recovery step passes the k-type
indices to build $\mathbf{K}_k^T \mathbf{\Lambda}$, from which
$\mathbf{Q}_{\text{active},k} = \mathbf{K}_k^T \mathbf{\Lambda} - \mathbf{Q}_{\text{elastic},k}$
is recovered. The u-type rows are already known, and computing them would be
wasted work. The selective contract lets the
body skip blob-level computations whose results target only the discarded rows.
The solve itself does not use this action: it multiplies by the transpose of the
stored columns.
An empty selected set is permitted: the body must return without modifying the
output buffer.

### Elastic generalised force
A body whose configuration stores an elastic energy $W(\boldsymbol{\psi})$ must expose
the corresponding generalised force:

```julia
add_elastic_generalised_force!(generalised_force, body) -> Nothing
```

This action **accumulates** (`+=`) the elastic generalised force

$$
\mathbf{Q}_{\text{elastic}} = -\frac{\partial W}{\partial \boldsymbol{\psi}}
$$

into the caller's local generalised-force buffer, over **all** local DOFs — the
generalised force balance is $\mathbf{K}^T \mathbf{\Lambda} = \mathbf{Q} =
\mathbf{Q}_{\text{active}} + \mathbf{Q}_{\text{elastic}}$
(theory/constrained_multiblob_method.md §1.3). Contract:

- **The default is a no-op.** A fallback method on `AbstractBody` does nothing, so
  bodies without elastic energy implement nothing and pay nothing.
- **Not selective.** Unlike the adjoint map, the action computes every local DOF: the
  selective contract exists to skip per-blob loops, and elastic evaluation involves no
  blob loop — it is a closed-form function of the body's phase state. The caller
  discards entries it does not need.
- **A function of body state and body parameters only** — never of simulation time,
  prescriptions, or cross-body state. Active (time- or phase-tabulated) forcing goes
  through the prescription system; the elastic term is intrinsic to the body.
- **Hot-path cost.** The solver calls this once per body per timestep during RHS
  assembly and once during post-solve generalised-force recovery
  ([simulation_loop.md](../solver/simulation_loop.md) §3, §6) — never inside the
  iterative-solve operator. The implementation must be allocation-free.

The parameters that shape the elastic law (e.g. a spring constant and resting length)
are body construction inputs and appear in `body_parameters`.

### Prescriptions
The body must expose a per-DOF tuple of prescriptions:

```
prescriptions(body) -> NTuple{d, AbstractPrescription}
```

Each tuple element is either `PrescribedPhaseVelocity(source)` (k-type: phase velocity prescribed, generalised force solved) or `PrescribedGeneralisedForce(source)` (u-type: generalised force prescribed, phase velocity solved). The tuple position is the local DOF index; the tag type carries the partition. The derived view `prescribed_phase_velocity_mask(body) -> SVector{d, Bool}` is computed from the tag types — nothing is stored twice.

The body also exposes which phase-state scalars are exposable as prescription axes:

```
prescription_axis_state_vector(body) -> SVector{P, T}     # hot path
prescription_axis_bounds(body)       -> NTuple{P, NTuple{2, T}}  # setup
```

The first returns the body's *current* phase-state values for those axes. The second returns physical bounds, used at run start when sampling analytic sources onto a default grid. For a body whose prescriptions are time-only or constant, both default to the zero-axis case (`SVector{0, T}()` and `()`).

The simulation evaluates each prescription's value once per timestep, at $t = \mathtt{sim.time[]}$ (start-of-step value, explicit-Euler convention — `simulation_loop.md`). Implementations of value sources may depend on simulation time, on the body's exposed phase-state axis values, or on both — but not on cross-body state. The full prescription contract is defined in [prescriptions.md](../data-handling/prescriptions.md).

### Element type
Every body has a floating-point element type, exposed as a **derived view**:

```julia
eltype(body) -> Type{<:AbstractFloat}
```

A default on the abstract type returns
`eltype(prescription_axis_state_vector(body))` — the axis state vector is an
`SVector{P, T}` and carries `T` even in the zero-axis case — so a conforming
body implements nothing and no consumer keeps a per-body-type registry. This
is deliberate information hiding: the convention that a body's scalar type is
its first struct type parameter stays private to each body definition, and
adding a body type cannot require edits outside `src/bodies/`. Consumers
(e.g. the `PhysicsConfig` builder, which needs `T` to instantiate a mobility)
call `eltype` on a body value.

### Body parameters
Every body type exposes its **physical, constructive** inputs:

```
body_parameters(body) -> Dict{String, Any}
```

The dictionary lists the parameters the user supplied at construction (e.g. for `RigidSphere`: `kind`, `num_blobs`, `radius`, `seeding`). It is the load-time gatekeeper between a recorded prescription database and a new run that might or might not be geometrically applicable, and it is stored in the run file, one column per group member ([io.md](../data-handling/io.md) §Bodies and groups). Values are numbers, strings, or vectors of them, so every language reads them without parsing. Floating-point geometry hashes are excluded: parameters are physical inputs, not their realisation.

### Phase State Packing
The body must support writing its current phase state into a flat buffer, and
setting its state from one — for the run file's `phase_state`
([io.md](../data-handling/io.md)), replay and resume:

```julia
pack_phase_state!(buffer::AbstractVector, body, offset::Int) -> Int
unpack_phase_state!(body, values::AbstractVector, offset::Int) -> Int
```

`pack_phase_state!` writes the body's `phase_state_count(body)` scalars starting
at `buffer[offset + 1]`, in the order of `phase_variables(body)`, and returns
`offset + phase_state_count(body)`, which the caller threads through the next
body's call. `unpack_phase_state!` is its exact reverse: it reads the same
scalars from `values[offset + 1]` onward, sets the body's state to them, and
returns the same new offset. Unpacking what was packed restores the state bit
for bit; in particular an orientation is rebuilt from its four stored numbers
without renormalising them, so a resumed run continues from exactly the saved
state.

`phase_state_count` differs from `phase_dof_count` whenever a variable stores
more numbers than it has DOFs: an orientation (the rotation group) stores a unit
quaternion of 4 numbers for 3 rotational DOFs, so a rigid body has 7 state
scalars against 6 DOFs. Both counts derive from `phase_variables(body)`; a body
does not implement them.

### Time stepping support
The body must support updating its persistent state from local phase-velocity information during time integration.

## Ownership Model

### Body-owned data
Examples include:
- position,
- orientation,
- internal shape variables,
- reference geometry,
- local prescribed data.

### Not body-owned
Bodies should not own separate mutable copies of:
- current global blob positions,
- current global blob forces,
- packed global solve vectors.

Those belong to the simulation/workspace.

## Performance Notes

Body-local operations used inside the matrix-free solve must be allocation-free.

In CPU implementations, atomic bodies typically have small compile-time-known local dimensions. Future implementations should take advantage of this where appropriate for local masks, local vectors, and local algebra.

At the same time, this specification does not require one exact concrete representation, only that the resulting implementation be clear, deterministic, and efficient.

## References

- `indexing_and_state.md`
- `array_layout.md`
- [`phase_variables.md`](phase_variables.md)
- `rigid_body.md`
- `simulation_loop.md`
- [`prescriptions.md`](../data-handling/prescriptions.md)
- [`io.md`](../data-handling/io.md)