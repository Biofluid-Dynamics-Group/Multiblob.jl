# Simulation Loop and System Orchestration

This specification defines the top-level timestep flow of the constrained multiblob simulation.

## Purpose

The simulation loop connects:

- body-owned material state,
- simulation-owned spatial arrays,
- the matrix-free saddle-point solve,
- time integration.

It is responsible for advancing the system consistently from one timestep to the next.

## Core Idea

At each timestep, the simulation:

1. constructs the current spatial configuration from the body-owned material state,
2. assembles the right-hand side from prescribed data,
3. solves for blob forces and unknown phase velocities,
4. reconstructs the local phase-velocity information needed by the bodies,
5. updates the body-owned persistent state.

This is the main material-to-spatial-to-material cycle of the code.

## Setup Versus Timestep Work

The simulation distinguishes between work done once and work done every timestep.

### Setup
At initialization, the simulation determines:

- the body hierarchy,
- global indexing metadata,
- global array sizes,
- reusable solver buffers,
- the matrix-free saddle-point operator,
- the simulation-time clock.

These items are bundled into a `Simulation` value that owns the workspace, the
mobility operator, the saddle-point operator, the time integrator, and the current
simulation time. The bundle is constructed once; its contents are reused unless
topology changes.

### Type stability of the bundle

The `Simulation` value is parameterised on the concrete types of its workspace
(`WS`), mobility (`Mob`), saddle-point operator (`Saddle`), and integrator
(`Integ`). The workspace itself is parameterised on the concrete `Bodies` tuple
type. Carrying the concrete types as type parameters — rather than as abstract
field annotations like `::AbstractMobility` or `::Vector{AbstractBody}` — keeps
every per-step dispatch site (mobility action, body kinematic action, integrator
step) statically resolved and free of dynamic dispatch.

### Per timestep
At each timestep, the simulation:

- advances each body's persistent state by `dt` using the phase velocity computed by the previous solve (in the workspace's `phase_velocity_u` buffer, merged with the prescribed k-type velocities at the pre-advance simulation time),
- advances the simulation-time clock by `dt`,
- updates current spatial blob positions to reflect the post-advance state,
- evaluates prescribed data at the new `sim.time[]`,
- assembles the packed right-hand side,
- solves the matrix-free saddle-point system (operator is reused, not rebuilt),
- recovers the full generalised-force vector $\mathbf{Q}$ (u-type rows cached during RHS assembly, k-type rows recovered via the adjoint).

After this sequence the workspace holds a consistent snapshot — body state, blob positions, and $\mathbf{Q}$ — at the new `sim.time[]`. The I/O writer, if attached, then writes one frame at that time. This ordering makes every recorded frame a single-time snapshot.

### Initial Frame

Before the first timestep `run!` performs a **priming solve** at the initial `sim.time[]`: build spatial configuration, assemble RHS, solve, recover $\mathbf{Q}$. This serves two purposes:

- it fills `phase_velocity_u` and `assembled_generalised_forces` with values at the initial time, so the first timestep's state advance consumes a valid phase velocity rather than the workspace's zero-initialised buffers,
- it makes the initial recorded frame (at $t = 0$) a consistent snapshot at the initial time, matching the per-step frames written thereafter.

The priming solve runs whether or not I/O is attached — the state advance in the first `advance_timestep!` requires it.

## Timestep Flow

### 1. Advance body-owned state

Each body updates its own persistent state using the merged local phase velocity (prescribed k-type entries evaluated at the pre-advance `simulation_time`; solved u-type entries copied from the workspace's `phase_velocity_u`, populated by the previous solve). The chosen time integrator is invoked with `dt`; for multistep integrators the integrator's own history mechanism is unchanged. The simulation-time clock then ticks by `dt`.

### 2. Build the current spatial configuration

Using the post-advance body-owned material state, each body writes its blob positions into its assigned range of the global spatial array.

### 3. Assemble the right-hand side

The right-hand side has the block form

$$
\mathbf{b}
=
\begin{pmatrix}
\mathbf{K}_k \dot{\mathbf{\psi}}_k \\
-\mathbf{Q}_u
\end{pmatrix}.
$$

Assembly walks each body's prescription tuple ([prescriptions.md](../data-handling/prescriptions.md)) once and dispatches on the per-DOF tag:

- A `PrescribedPhaseVelocity(source)` evaluates `evaluate(source, prescription_axis_state_vector(body), simulation_time)` and writes the result into the body's local phase-velocity buffer at the corresponding DOF index. The body's local kinematic action then accumulates $\mathbf{K}_k \dot{\boldsymbol{\psi}}_k$ into the RHS upper block.
- A `PrescribedGeneralisedForce(source)` evaluates the same way and writes the negated result into the RHS lower block at the body's packed u-type offset.

Tuple traversal is intended to unroll for small DOF counts (atomic bodies); k-vs-u tag dispatch is a compile-time `isa` check inside the unrolled body and produces no runtime branch on the source kind.

### 4. Solve the matrix-free constrained system

The simulation applies an iterative solver to the saddle-point operator to obtain:

- the global blob force vector,
- the packed unknown phase velocity vector.

The solve acts only on contiguous global arrays.

### 5. Extract solved quantities

The blob force vector $\mathbf{\Lambda}$ is copied into `ws.blob_forces`. The unknown phase velocities $\dot{\boldsymbol{\psi}}_u$ are copied into `ws.phase_velocity_u`, where they remain for the *next* timestep's state advance to consume.

### 6. Recover unknown generalised forces

After the solve, the simulation recovers the full generalised-force vector $\mathbf{Q}$ on each body. The k-type rows are the unknown generalised forces $\mathbf{Q}_k = \mathbf{K}_k^\top \mathbf{\Lambda}$ — the forces required to sustain the prescribed kinematics, per [theory/saddle-point/resistance_mobility.md](../../theory/saddle-point/resistance_mobility.md) §3 eq. (Q_k) — and are computed by calling the local adjoint map on the **k-type subset** of the body's local DOFs (the complement of the u-type subset already consumed by the saddle-point operator). The u-type rows of $\mathbf{Q}$ are *not* recomputed: the saddle-point lower block enforces $-\mathbf{K}_u^\top \mathbf{\Lambda} = -\mathbf{Q}_u$ at convergence, so they equal the prescribed force values evaluated at RHS-assembly time.

Storage: a workspace-resident `assembled_generalised_forces` buffer of length $\sum_i d_i$ accumulates the full vector across bodies. The buffer is zeroed at RHS-assembly time; the u-type values are written into the buffer in the same tuple walk that writes `-Q_u` into the saddle-point RHS; the k-type rows are written post-solve by calling `apply_adjoint_kinematics!` with `selected_local_dofs = body_known_local_dof_indices[i]` and copying the accumulated $\mathbf{K}_k^\top \mathbf{\Lambda}$ into the buffer's k-type slots. The per-body offset is `first(body_phase_ranges[i]) - 1`. Stored Q is uniformly the applied generalised force across both k-type and u-type slots — calibration → emergent round-trip is exercised by `test/test_calibration_emergent_loop.jl`.

These generalised forces are the workflow primitive of the prescription system: a calibration run prescribes velocities and records the generalised forces the solve produced; a downstream emergent run loads those forces and runs the same body force-free in the prescribed directions ([prescriptions.md](../data-handling/prescriptions.md) §Reaction-Force Recovery).

The recovered vector is exported to HDF5 when the I/O config requests `:generalised_forces` ([io.md](../data-handling/io.md)). The post-run helper `extract_prescriptions` converts the recorded trajectory into a `prescriptions.h5` file consumable by a later run.

### Frame Invariant

Every recorded frame at recorded time `t` reflects the simulation at `t`: body state (and therefore `blob_positions`, `phase_state`), the assembled generalised-force vector $\mathbf{Q}$, and any other exported field are all evaluated at the same `simulation_time` = `t`. This invariant is the load-bearing semantic of the calibration → emergent workflow: a `TabulatedSource` rebuilt from the recorded `(time, generalised_forces)` series, when consumed by an emergent run, returns the correct $\mathbf{Q}$ value at every `simulation_time` the emergent integrator queries.

## Data and Ownership

### Body-owned
- material configuration,
- persistent phase/state,
- prescribed data.

### Simulation-owned
- global spatial arrays,
- packed solver vectors,
- RHS buffers,
- structural indexing metadata,
- solver workspace.

This separation is part of the architecture and should remain visible in future implementations.

## Performance Notes

The simulation loop should allocate its large work buffers during setup and reuse them across timesteps.

Per-timestep work should consist primarily of:
- overwriting global arrays,
- applying body-local actions,
- calling the matrix-free solver.

Hot paths inside operator application and mobility action must remain allocation-free.

## References

- `indexing_and_state.md`
- `array_layout.md`
- `body.md`
- `abstract_mobility.md`
- `saddle_point_operator.md`
- [`prescriptions.md`](../data-handling/prescriptions.md)