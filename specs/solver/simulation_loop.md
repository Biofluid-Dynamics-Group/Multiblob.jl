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
- the saddle-point operator,
- the simulation-time clock.

These items are bundled into a `Simulation` value that owns the workspace, the
mobility operator, the saddle-point operator, the time integrator, and the current
simulation time. The bundle is constructed once; its contents are reused unless
topology changes.

### Type stability of the bundle

The `Simulation` value is parameterised on the concrete types of its workspace
(`WS`), mobility (`Mob`), saddle-point operator (`System`), and integrator
(`Integ`). The workspace itself is parameterised on the concrete `Bodies` tuple
type. Carrying the concrete types as type parameters — rather than as abstract
field annotations like `::AbstractMobility` or `::Vector{AbstractBody}` — keeps
every per-step dispatch site (mobility action, body kinematic action, integrator
step) statically resolved and free of dynamic dispatch.

### Per timestep
At each timestep, the simulation:

- advances each body's persistent state by `dt` using the phase velocity computed by the previous solve (in the workspace's `phase_velocity_u` buffer, merged with the prescribed k-type velocities at the pre-advance simulation time),
- moves the simulation-time clock to the end of the step (§1),
- updates the blob positions and the grand kinematic matrix to reflect the post-advance state,
- evaluates prescribed data at the new `sim.time[]`,
- assembles the packed right-hand side,
- solves the matrix-free saddle-point system (operator is reused, not rebuilt),
- recovers the active generalised-force vector $\mathbf{Q}_{\text{active}}$ on every row (u-type rows cached during RHS assembly, k-type rows recovered via the adjoint),
- records the phase velocity $\dot{\boldsymbol{\psi}}$ and the blob velocities $\mathbf{K}\dot{\boldsymbol{\psi}}$.

After this sequence the workspace holds a consistent snapshot — body state, blob positions, $\mathbf{Q}$, $\dot{\boldsymbol{\psi}}$ and the blob velocities — at the new `sim.time[]`. The I/O writer, if attached, then records one frame at that time (copied into its batch, written to the file later — [io.md](../data-handling/io.md) §Batches). This ordering makes every recorded frame a single-time snapshot.

### Initial Frame

Before the first timestep `run!` performs a **priming solve** at the initial `sim.time[]`: build spatial configuration, assemble RHS, solve, recover $\mathbf{Q}$. This serves two purposes:

- it fills `phase_velocity_u`, `assembled_generalised_forces`, `assembled_phase_velocities` and `blob_velocities` with values at the initial time, so the first timestep's state advance consumes a valid phase velocity rather than the workspace's zero-initialised buffers,
- it makes the initial recorded frame (at $t = 0$) a consistent snapshot at the initial time, matching the per-step frames written thereafter.

The priming solve runs whether or not I/O is attached — the state advance in the first `advance_timestep!` requires it.

### Resumed Start

A run resumed from its run file ([io.md](../data-handling/io.md) §Resume) starts
from the last saved frame instead of the bodies' initial state: the bodies take
that frame's state (restored with `unpack_phase_state!`), and the clock its time
and step. The priming solve then runs as above, at that state; no frame is
written at the start, because the last frame already holds it. The integrator's
history is restored from the frame before when that frame is exactly one step
earlier; otherwise the first resumed step bootstraps with Euler.

## Timestep Flow

### 1. Advance body-owned state

Each body updates its own persistent state using the merged local phase velocity (prescribed k-type entries evaluated at the pre-advance `simulation_time`; solved u-type entries copied from the workspace's `phase_velocity_u`, populated by the previous solve). The chosen time integrator is invoked with `dt`; for multistep integrators the integrator's own history mechanism is unchanged. The simulation-time clock then moves to the end of the step. Called directly, `advance_timestep!` adds `dt` to it; `run!` sets it to the time computed from its step count, $t_0 + k\,\Delta t$, so round-off does not accumulate over a run and the last step ends exactly on `t_end` ([simulation_builder.md](../interface/simulation_builder.md) §run! Driver).

### 2. Build the current spatial configuration

Using the post-advance body-owned material state, `update_configuration!(workspace)` has each body write its blob positions into its assigned range of the global spatial array, and then fills the columns $\mathbf{K}_u$ of the grand kinematic matrix ([saddle_point_operator.md](saddle_point_operator.md) §Grand Kinematic Matrix). Both stay fixed until the next step.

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

On the lower block, $\mathbf{Q}_u$ is the total generalised force on the u-type rows: the *active* (prescribed) part plus the *elastic* part generated by the body itself,

$$
\mathbf{Q}_u = \mathbf{Q}_{\text{active},u} + \mathbf{Q}_{\text{elastic},u},
\qquad
\mathbf{Q}_{\text{elastic}} = -\frac{\partial W}{\partial \boldsymbol{\psi}}
$$

(theory/constrained_multiblob_method.md §1.3). Assembly walks each body's prescription tuple ([prescriptions.md](../data-handling/prescriptions.md)) once and dispatches on the per-DOF tag:

- A `PrescribedPhaseVelocity(source)` evaluates `evaluate(source, prescription_axis_state_vector(body), simulation_time)` and writes the result into the body's local phase-velocity buffer at the corresponding DOF index. The body's local kinematic action then accumulates $\mathbf{K}_k \dot{\boldsymbol{\psi}}_k$ into the RHS upper block.
- A `PrescribedGeneralisedForce(source)` evaluates the same way and writes the negated result into the RHS lower block at the body's packed u-type offset.

After the prescription walk, the body's elastic contribution is added: `add_elastic_generalised_force!` ([body.md](../bodies/body.md) §Elastic generalised force) accumulates $\mathbf{Q}_{\text{elastic}}$ into a preallocated local scratch buffer (`local_elastic_generalised_force`, sized to the maximum per-body DOF count), and each u-type entry is subtracted from the RHS lower block at the same precomputed absolute index used by the prescription walk (the per-body rhs-index table; k-type slots carry a 0 sentinel and are skipped). Bodies without elastic energy hit the no-op default and contribute nothing.

Tuple traversal is intended to unroll for small DOF counts (atomic bodies); k-vs-u tag dispatch is a compile-time `isa` check inside the unrolled body and produces no runtime branch on the source kind. The elastic evaluation runs once per body per timestep — it is not part of the iterative-solve operator.

### 4. Solve the matrix-free constrained system

The simulation applies an iterative solver to the saddle-point operator to obtain:

- the global blob force vector,
- the packed unknown phase velocity vector.

The solve acts only on contiguous global arrays. Its settings are those of the simulation's `SolverConfig` and nothing else, and a solve that misses its tolerance warns and lets the run continue ([saddle_point_solver.md](saddle_point_solver.md)).

### 5. Extract solved quantities

The blob force vector $\mathbf{\Lambda}$ is copied into `ws.blob_forces`. The unknown phase velocities $\dot{\boldsymbol{\psi}}_u$ are copied into `ws.phase_velocity_u`, where they remain for the *next* timestep's state advance to consume.

### 6. Recover unknown generalised forces

After the solve, the simulation recovers the **active** generalised-force vector on each body. On k-type rows the total conjugate force required to sustain the prescribed kinematics is $\mathbf{Q}_k = \mathbf{K}_k^T \mathbf{\Lambda}$, per [theory/saddle-point/resistance_mobility.md](../../theory/saddle-point/resistance_mobility.md) §3 eq. (Q_k); the recovered *active* part subtracts the body's own elastic contribution:

$$
\mathbf{Q}_{\text{active},k} = \mathbf{K}_k^T \mathbf{\Lambda} - \mathbf{Q}_{\text{elastic},k}.
$$

The adjoint term is computed by calling the local adjoint map on the **k-type subset** of the body's local DOFs; the elastic term re-evaluates `add_elastic_generalised_force!` at the same (unchanged within the step) body state. The u-type rows are *not* recomputed: the saddle-point lower block enforces $-\mathbf{K}_u^T \mathbf{\Lambda} = -\mathbf{Q}_u$ at convergence, so their active part equals the prescribed force values evaluated at RHS-assembly time.

Storage: a workspace-resident `assembled_generalised_forces` buffer of length $\sum_i d_i$ accumulates the full vector across bodies. The buffer is zeroed at RHS-assembly time; the u-type values are written into the buffer in the same tuple walk that writes `-Q_u` into the saddle-point RHS; the k-type rows are written post-solve as $\mathbf{K}_k^T \mathbf{\Lambda} - \mathbf{Q}_{\text{elastic},k}$ using `apply_adjoint_kinematics!` with `selected_local_dofs = body_known_local_dof_indices[i]`. The per-body offset is `first(body_phase_ranges[i]) - 1`.

**Stored Q is uniformly the *active* applied generalised force** across both k-type and u-type slots — it excludes body-internal elastic contributions. This is what closes the calibration → emergent loop for elastic bodies: a calibration run that prescribes a phase velocity records the active force needed on top of the body's own elasticity; the downstream emergent run prescribes that recorded force and the body re-adds its elastic term itself, so nothing is double-counted. For bodies without elastic energy the two conventions coincide, and the round-trip is exercised by `test/test_calibration_emergent_loop.jl`.

These generalised forces are the workflow primitive of the prescription system: a calibration run prescribes velocities and records the generalised forces the solve produced; a downstream emergent run loads those forces and runs the same body force-free in the prescribed directions ([prescriptions.md](../data-handling/prescriptions.md) §Reaction-Force Recovery).

The recovered vector is exported to HDF5 when the I/O config requests `:generalised_forces` ([io.md](../data-handling/io.md)). The post-run helper `extract_prescriptions` converts the recorded trajectory into a `prescriptions.h5` file consumable by a later run.

### 7. Record phase and blob velocities

The solve's phase velocity is assembled into a workspace-resident `assembled_phase_velocities` buffer of length $\sum_i d_i$, in the same rows as `assembled_generalised_forces`: prescribed values on k-type rows (evaluated at the solve's `simulation_time`), solved $\dot{\boldsymbol{\psi}}_u$ on u-type rows. The blob velocities are then written into `blob_velocities` as

$$
\mathbf{U} = \mathbf{K}\dot{\boldsymbol{\psi}},
$$

the physical velocity of every blob, by the bodies' own `apply_kinematics!`. At convergence $\mathbf{U} = \mathbf{M}\mathbf{\Lambda}$ to the solver tolerance. $\mathbf{K}\dot{\boldsymbol{\psi}}$ is used because it holds exactly for any tolerance, matches the motion the integrator applies, and costs one kinematic pass rather than a mobility product. The saddle-point operator keeps no velocity buffer of its own: it writes $\mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u\dot{\boldsymbol{\psi}}_u$ straight into its output, so no workspace array holds the image of a Krylov vector.

A body's merged $\dot{\boldsymbol{\psi}}$ is assembled by one helper, `_write_phase_velocity!`, shared with the state advance of step 1, so the recorded velocities and the applied motion cannot disagree.

### Frame Invariant

Every recorded frame at recorded time `t` reflects the simulation at `t`: body state (and therefore `blob_positions`, `phase_state`), the assembled active generalised-force vector $\mathbf{Q}_{\text{active}}$, and any other exported field are all evaluated at the same `simulation_time` = `t`. This invariant is the load-bearing semantic of the calibration → emergent workflow: a `TabulatedSource` rebuilt from the recorded `(time, generalised_forces)` series, when consumed by an emergent run, returns the correct $\mathbf{Q}$ value at every `simulation_time` the emergent integrator queries.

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