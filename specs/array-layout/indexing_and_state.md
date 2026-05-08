# Indexing and State Layout

This specification defines the logical structure of the global system: how bodies, components, blobs, and phase variables are ordered, and how that ordering connects body-local physics to global solver arrays.

## Purpose

The solver works on large global vectors, but the kinematics is defined body by body. This file defines the shared indexing rules that make those two views consistent. These rules are part of the architecture and must be stable across implementations.

## Core Idea

Each simulation contains a collection of top-level bodies. A body may be atomic or composite.

Global indexing is defined by a deterministic traversal of this body structure. Every body contributes:

- a contiguous blob range,
- a contiguous phase velocity range.

If a body is composite, its internal components occupy contiguous subranges inside the parent body ranges. This preserves the physical hierarchy while still inducing a single global indexing for the solver.

This distinction matters because a composite body is not necessarily a collection of independent atomic units. A child component may have kinematics that depend not only on its own local phase variables, but also on the phase variables of its parent body. The global indexing must therefore preserve hierarchical ownership even though the final solver vectors are contiguous.

## Global Ordering

The global ordering is deterministic and hierarchy-preserving.

- Top-level bodies are ordered first.
- Within each body, local ordering is defined by that body.
- If a body is composite, its components are ordered deterministically within the parent.
- Blob order follows this traversal.
- Phase order follows this traversal.

As a result, every body owns a contiguous global blob range and a contiguous global phase range. Composite bodies additionally contain contiguous subranges for their internal components.

If atomic unit $j$ has:
- $N_j$ blobs,
- $d_j$ phase degrees of freedom,

then the global totals are:

$$
N = \sum_j N_j,
\qquad
d = \sum_j d_j.
$$

This induces four important global vectors:

$$
\mathbf{\Lambda} \in \mathbb{R}^{3N},
\qquad
\mathbf{v} \in \mathbb{R}^{3N},
\qquad
\dot{\mathbf{\psi}} \in \mathbb{R}^{d},
\qquad
\mathbf{Q} \in \mathbb{R}^{d}.
$$

Here:
- $\mathbf{\Lambda}$ is the global blob-force vector,
- $\mathbf{v}$ is the global blob-velocity vector,
- $\dot{\mathbf{\psi}}$ is the global phase-velocity vector,
- $\mathbf{Q}$ is the global generalised-force vector.

## Ranges and Offsets

Each body is assigned:

- a contiguous blob range in the global blob ordering,
- a contiguous phase range in the global phase ordering.

If a body is composite, each of its components is assigned contiguous subranges within the parent ranges. These ranges are structural metadata. They are computed once from the body hierarchy and reused across timesteps unless the topology changes. This allows the solver to work on contiguous global arrays while body implementations retain hierarchical structure and parent-child kinematic dependencies.

## Known and Unknown Phase Conditions

At any timestep, each local phase DOF belongs to exactly one of two sets:

- the **unknown-velocity set** $u$, where generalised force is prescribed,
- the **known-velocity set** $k$, where phase velocity is prescribed.

This partition is local to each atomic unit, but the unknown phase velocities are packed into a global reduced vector of size $d_u$.

The saddle-point solve acts on:

$$
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}_u
\end{pmatrix}.
$$

The full phase velocity field is reconstructed only after combining:
- the solved unknown block $\dot{\mathbf{\psi}}_u$,
- the prescribed known block $\dot{\mathbf{\psi}}_k$.

## Persistent State Versus Solve-Time State

This distinction is fundamental.

### Bodies own persistent state
Examples:
- position,
- orientation,
- internal shape variables,
- local prescribed data.

### The simulation/workspace owns solve-time state
Examples:
- global blob positions,
- global blob forces,
- global blob velocities,
- packed solver vectors,
- right-hand side vectors.

Bodies do not own separate mutable copies of the large global blob arrays.

## Determinism

The ordering of atomic units, blobs, and phase variables must be fixed and deterministic. All specs that build on this one must preserve that ordering. If a mobility implementation requires pairwise accumulation, it must use a deterministic traversal order when deterministic execution is requested.

## Performance Notes

This specification defines logical indexing, not one exact storage format. However, it imposes two important performance constraints:

- each atomic unit must map to contiguous global ranges,
- indexing metadata must be reusable across timesteps.

These requirements allow body-local physics to be implemented cleanly while keeping the global solver efficient.

## References

- `array_layout.md`
- `body.md`
- `saddle_point_operator.md`
- `simulation_loop.md`