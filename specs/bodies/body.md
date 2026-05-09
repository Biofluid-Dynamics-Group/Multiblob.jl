# Abstract Body Interface

This specification defines what it means to be a body in the constrained multiblob system. A body provides the local physical structure needed by the global solver, while retaining ownership of its own material state.

## Purpose

Bodies are the bridge between physical modeling and global linear algebra.

A body knows:
- what its own state means (its motion function),
- how its blobs are positioned in the material configuration,
- how its phase velocities induce blob velocities (kinematic tensor),
- how blob forces induce generalised forces (adjoint kinematic tensor).

The solver does not need to know the internal details of a body. It only needs the body to provide the required local actions.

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
- how many phase DOFs it contributes,
- a deterministic local ordering for both.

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

### Adjoint kinematics
The body must be able to apply the local adjoint map:

$$
\mathbf{Q}_{\text{local}} = \mathbf{K}_{\text{local}}^T \mathbf{\Lambda}_{\text{local}}.
$$

This action **accumulates** (`+=`) into the local generalised-force buffer, for the same reason
as the kinematic map: the caller zeroes the buffer once before calling `apply_adjoint_kinematics!`
and accumulates across however many components the body has.

This action produces generalised forces associated with the body’s local phase DOFs.

The action is **selective**: callers pass the index set of *unknown* (u-type) local
DOFs alongside the buffer, and the body must compute only the entries the solver
will consume. For the saddle-point operator, only u-DOF rows of $\mathbf{K}_u^T
\mathbf{\Lambda}$ enter the residual; computing the prescribed-DOF (k-type) rows
would be wasted work in mixed-DOF problems and a hot-path cost in larger systems.
The selective contract lets the body skip blob-level computations whose results
target only the discarded rows. An empty unknown set is permitted: the body must
return without modifying the output buffer.

### Boundary-condition data
The body must expose which local phase DOFs are:
- unknown phase velocities with prescribed generalised force,
- prescribed phase velocities.

It must also expose the corresponding local prescribed values, evaluated at a given
simulation time $t$. The prescribed-value queries take the form

$$
    \dot{\boldsymbol{\psi}}_k(\text{body}, t),
    \qquad
    \mathbf{Q}_u(\text{body}, t),
$$

so prescribed data may depend on simulation time, on the body's persistent phase
state, or both. Constant prescriptions are a degenerate case: they ignore both
arguments. The simulation evaluates these queries once per timestep, at the time
$t$ at the start of the step (explicit-Euler convention — `simulation_loop.md`).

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
- `rigid_body.md`
- `simulation_loop.md`