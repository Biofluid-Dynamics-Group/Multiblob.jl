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

- evaluates prescribed data at the current simulation time `t = sim.time[]`,
- updates current spatial blob positions,
- assembles the packed right-hand side,
- solves the matrix-free saddle-point system (operator is reused, not rebuilt),
- recovers full local phase velocities and advances body state,
- advances the simulation-time clock by `dt`.

## Timestep Flow

### 1. Build the current spatial configuration

Using the current body-owned material state, each body writes its blob positions into its assigned range of the global spatial array.

### 2. Assemble the right-hand side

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

### 3. Solve the matrix-free constrained system

The simulation applies an iterative solver to the saddle-point operator to obtain:

- the global blob force vector,
- the packed unknown phase velocity vector.

The solve acts only on contiguous global arrays.

### 4. Recover complete local phase velocities

For each body, the solved unknown phase velocities are combined with prescribed known phase velocities to recover the local phase-velocity data required for time integration.

### 5. Recover reaction generalised forces

After the solve, the simulation recovers the full generalised-force vector $\mathbf{Q}$ on each body. The k-type rows are the reaction generalised forces $\mathbf{Q}_k = -\mathbf{K}_k^\top \mathbf{\Lambda}$ — the forces that drove the prescribed kinematics — and are computed by calling the local adjoint map on the **k-type subset** of the body's local DOFs (the complement of the u-type subset already consumed by the saddle-point operator). The u-type rows of $\mathbf{Q}$ are *not* recomputed: the saddle-point lower block enforces $-\mathbf{K}_u^\top \mathbf{\Lambda} = -\mathbf{Q}_u$ at convergence, so they equal the prescribed force values evaluated at RHS-assembly time.

Storage: a workspace-resident `assembled_generalised_forces` buffer of length $\sum_i d_i$ accumulates the full vector across bodies. The buffer is zeroed at RHS-assembly time; the u-type values are written into the buffer in the same tuple walk that writes `-Q_u` into the saddle-point RHS; the k-type rows are written post-solve by calling `apply_adjoint_kinematics!` with `selected_local_dofs = body_known_local_dof_indices[i]` and negating the accumulated values into the buffer's k-type slots. The per-body offset is `first(body_phase_ranges[i]) - 1`.

These reaction forces are the workflow primitive of the prescription system: a calibration run prescribes velocities and records the generalised forces the solve produced; a downstream emergent run loads those forces and runs the same body force-free in the prescribed directions ([prescriptions.md](../data-handling/prescriptions.md) §Reaction-Force Recovery).

The recovered vector is exported to HDF5 when the I/O config requests `:generalised_forces` ([io.md](../data-handling/io.md)). The post-run helper `extract_prescriptions` converts the recorded trajectory into a `prescriptions.h5` file consumable by a later run.

### 6. Advance body-owned state

Each body updates its own persistent state using the recovered local phase-velocity information and the chosen time integrator.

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