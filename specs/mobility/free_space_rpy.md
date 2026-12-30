# Free-Space RPY Mobility

This specification defines the free-space Rotne-Prager-Yamakawa mobility model used in matrix-free form.

## Purpose

This mobility model computes hydrodynamic coupling between blobs in an unbounded fluid domain explicitly. 

## Core Idea

The free-space RPY operator is applied directly as a matrix-free action. No dense mobility matrix is assembled. Instead, the action is computed by traversing blob interactions in the current spatial configuration and accumulating their contributions into the output blob-velocity vector.

## Scope

This specification covers:

- free-space hydrodynamics only,
- the RPY blob interaction model,
- matrix-free action on global spatial blob arrays.

It does not cover:

- periodic domains,
- wall-bounded domains

## Reported Settings

For the run file the mobility reports `"method" => "Rotne-Prager-Yamakawa"` and
`"blob_radius" => 1` ([abstract_mobility.md](abstract_mobility.md) §Interface).

## Spatial Role

The RPY action depends only on the current spatial configuration. It does not depend on body-local material descriptions directly. Any body hierarchy or material geometry has already been resolved into the global spatial position array before the mobility action is called. This is an important architectural point: the mobility kernel acts on spatial blob data only.

## Pairwise Interaction Structure

For each pair of blobs $\alpha$ and $\beta$, the RPY model defines a $3 \times 3$ mobility block

$$
\mathbf{M}^{\alpha\beta}.
$$

The global action is the accumulated sum of all such pairwise contributions:

$$
\mathbf{v}^\alpha = \sum_\beta \mathbf{M}^{\alpha\beta} \boldsymbol{\lambda}^\beta.
$$

The exact analytical formulas belong to the theory notes and are not repeated here. This specification governs how those formulas are used computationally.

## Self Interaction

The implementation must define the self-mobility contribution consistently with the RPY model (see `theory/mobility/rpy.md` §2.1). This self term is part of the mobility action and must be treated explicitly rather than left implicit or assumed away.

## Numerical Expectations

The mobility action should preserve the standard numerical properties of the RPY model to floating-point tolerance.

In particular:

- the pair interaction is symmetric under blob exchange,
- the resulting mobility action should be numerically consistent with a symmetric positive semidefinite operator,
- the implementation should behave consistently under deterministic traversal order,
- the mobility implementation should converge to an Oseen-Burgers tensor at long distances.

These properties are important both for correctness and for stable Krylov solves.

## Determinism

When deterministic execution is requested, the pair traversal and accumulation order must be fixed. This matters because the mobility action is built from many floating-point additions, and floating-point summation is order-dependent. The implementation should therefore define a deterministic interaction ordering when reproducibility is required.

## Performance Notes

The mobility action is a hot kernel.

Future implementations should assume:

- large contiguous global blob arrays,
- repeated invocation inside the iterative solve,
- zero allocation during the action,
- careful control of traversal and accumulation order.

This specification does not prescribe one exact low-level implementation strategy. Different execution backends may satisfy the same physical contract, including:

- CPU serial implementations,
- CPU threaded implementations,
- GPU implementations.

However, all such implementations must preserve the same mobility semantics.

## References

- `abstract_mobility.md`
- `array_layout.md`
- [../foundations/nondimensionalisation.md](../foundations/nondimensionalisation.md)
- theory notes for RPY mobility