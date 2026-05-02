# Matrix-Free Saddle-Point Operator

This specification defines the matrix-free operator used in the constrained solve.

## Purpose

The saddle-point operator couples:

- the global spatial mobility action on blob forces,
- the body-local kinematic maps from phase velocities to blob velocities,
- the adjoint maps from blob forces to generalized forces.

It is the central bridge between the spatial global arrays and the body-local material descriptions.

## Core Idea

At each timestep, the solver acts on the unknown vector

$$
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}_u
\end{pmatrix},
$$

where:

- $\mathbf{\Lambda}$ is the global blob-force vector,
- $\dot{\mathbf{\psi}}_u$ is the packed vector of unknown phase velocities.

The operator applies

$$
\mathcal{A}
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}_u
\end{pmatrix}
=
\begin{pmatrix}
\mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u \dot{\mathbf{\psi}}_u \\
-\mathbf{K}_u^T \mathbf{\Lambda}
\end{pmatrix}.
$$

This action is matrix-free. No dense matrix $\mathbf{M}$ or $\mathcal{A}$ is assembled.

## Data and Ownership

The operator acts on simulation-owned global solve vectors and global spatial blob arrays.

It uses body-owned material information only through body interfaces such as:
- writing spatial blob positions,
- applying local kinematic actions,
- applying local adjoint kinematic actions.

The operator does not own persistent body state. It reads the current configuration and local metadata needed for the current solve.

## Structural Metadata

The operator depends on structural indexing metadata that identifies:

- body and component blob ranges,
- body and component phase ranges,
- packed unknown-DOF ranges.

This metadata is part of the global system structure. It is reused across timesteps unless topology or constraint structure changes. The exact storage format of this metadata is not fixed here, but it must be deterministic, cheap to access, and compatible with zero-allocation operator application.

## Action

Given an input packed vector, the operator computes two outputs.

### 1. Velocity Residual block

The first block is the global blob-velocity residual:

$$
\mathbf{Y}_1 = \mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u \dot{\mathbf{\psi}}_u.
$$

This is computed by:

1. applying the global mobility action in the current spatial configuration,
2. subtracting the body contributions associated with unknown phase velocities.

### 2. Generalised force block

The second block is the generalized-force residual on the unknown phase-velocity set:

$$
\mathbf{Y}_2 = -\mathbf{K}_u^T \mathbf{\Lambda}.
$$

This is computed by applying the local adjoint kinematic maps and packing only the entries corresponding to unknown phase velocities.

## Hierarchy and Dependency

Bodies may be atomic or composite.

The operator must respect the global indexing induced by the body hierarchy. A composite body may contain components whose velocities depend on parent-body state or parent-body phase variables. For this reason, the operator is not defined as a collection of independent unrelated atomic blocks. Instead, it applies the local body/component actions according to the hierarchy-preserving indexing structure defined in `specs/array-layout/`.

The result is still a contiguous global packed operator action.

## Performance Notes

The saddle-point operator is a hot path and must be allocation-free.

Future implementations should ensure:

- contiguous access to global vectors,
- reusable structural metadata,
- no heap allocation during operator application,
- deterministic iteration order when required.

This specification does not prescribe one exact concrete implementation strategy, but any implementation must preserve the global packed solve layout and the body-local meaning of the kinematic and adjoint actions.

## References

- `indexing_and_state.md`
- `array_layout.md`
- `body.md`
- `abstract_mobility.md`
- `simulation_loop.md`