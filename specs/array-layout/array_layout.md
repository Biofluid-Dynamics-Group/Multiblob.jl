# Array Layout

This specification defines the runtime array model used by the solver. It complements the logical indexing rules from `indexing_and_state.md` by describing how the large global vectors are treated during setup, solve, and time stepping.

## Purpose

The code must support two views of the same system:

- a body-centered physical view,
- a solver-centered global array view.

This file defines the global array view. These are spatial configuration variables.

## Core Idea

Large runtime data are stored in contiguous global arrays owned by the simulation or solver workspace.

Bodies do not own separate mutable runtime arrays for current blob positions, blob velocities, or blob forces. Instead, each body or atomic component reads from and writes to its assigned contiguous ranges inside the global arrays.

## Canonical Global Arrays

The implementation must provide contiguous mutable storage for the following large runtime quantities:

- blob positions,
- blob forces,
- blob velocities,
- packed right-hand side vectors,
- packed solver vectors.

For a system with $N$ blobs and $d_u$ unknown phase-velocity DOFs, the main global vectors are:

$$
\mathbf{x} \in \mathbb{R}^{3N},
\qquad
\mathbf{\Lambda} \in \mathbb{R}^{3N},
\qquad
\mathbf{v} \in \mathbb{R}^{3N},
\qquad
\mathbf{u}_{\mathrm{solve}} \in \mathbb{R}^{3N + d_u},
\qquad
\mathbf{f} \in \mathbb{R}^{3N + d_u}.
$$

The packed solve vector has block structure:

$$
\mathbf{u}_{\mathrm{solve}} =
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}_u
\end{pmatrix}.
$$

## Local Versus Global Representation

For performance, the implementation should distinguish between:

### Local small quantities
These include:
- 3-vectors,
- small local phase velocity vectors (material),
- small local generalised force vectors (material),
- local DOF masks.

In CPU implementations, these should use fixed-size, type-stable representations where appropriate.

### Global large quantities
These include:
- all blob data (spatial),
- packed solver vectors,
- RHS vectors.

These should use contiguous mutable arrays.

## Ownership

### Bodies own their material configuration
- persistent physical state,
- reference geometry,
- local reference to prescribed data.

### Simulation/workspace owns the spatial configuration and computational requirements
- global runtime arrays,
- solver buffers,
- RHS buffers,
- reusable temporary arrays associated with the global solve.

This ownership model avoids duplicated mutable state and repeated gather/scatter of large arrays.

## Data Flow

A typical timestep uses the arrays in the following order.

### 1. Geometry update
Bodies write their current blob positions into their assigned ranges of the global position vector $\mathbf{x}$.

### 2. RHS assembly
Bodies use their local prescribed data and assigned ranges to contribute to the packed right-hand side $\mathbf{f}$.

### 3. Linear solve
The saddle-point operator acts on the packed solve vector to obtain:
- blob forces,
- unknown phase velocities.

### 4. Post-solve recovery
The solved unknown phase velocities are combined with prescribed known phase velocities to recover complete local phase-velocity data an generalised force data where needed.

### 5. Time integration
Bodies update their persistent state using the recovered local phase velocities.

## Performance Notes

This file does not require one exact concrete array type, but it does require:

- contiguous mutable storage for all large global vectors,
- reuse of allocated solver buffers across timesteps,
- zero allocation in hot operator application paths,
- fixed and cheap access to body-local ranges in global arrays.

The architecture assumes that large vectors are treated as bulk numerical data, while small local body-level quantities may be treated with more specialized representations.

## References

- `indexing_and_state.md`
- `body.md`
- `saddle_point_operator.md`
- `simulation_loop.md`