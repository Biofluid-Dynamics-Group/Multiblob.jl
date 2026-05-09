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

Its assembly is driven by body-local prescribed data together with the global indexing metadata.

### 3. Solve the matrix-free constrained system

The simulation applies an iterative solver to the saddle-point operator to obtain:

- the global blob force vector,
- the packed unknown phase velocity vector.

The solve acts only on contiguous global arrays.

### 4. Recover complete local phase velocities

For each body, the solved unknown phase velocities are combined with prescribed known phase velocities to recover the local phase-velocity data required for time integration.

### 5. Recover reaction generalised forces if needed

Using the solved blob forces and local adjoint maps, the simulation may recover generalised-force quantities associated with prescribed kinematic DOFs.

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