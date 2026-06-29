# Half-Space Rotne-Prager-Blake Mobility

This specification defines the wall-bounded Rotne-Prager-Blake mobility model used in matrix-free form. It mirrors [free_space_rpy.md](free_space_rpy.md) — every choice the free-space spec settles applies here too, unless explicitly overridden.

## Purpose

This mobility model computes hydrodynamic coupling between blobs in a half-space Stokes flow with a no-slip plane at $z = 0$. The fluid domain is $\mathbb{R} \times \mathbb{R} \times [0, \infty)$. Cilia-on-a-plane simulations and other near-wall problems use this mobility instead of the free-space RPY.

## Core Idea

The RPB tensor is the Blake half-space Green's function regularised for finite-radius spherical blobs, in exact analogy with how RPY regularises the Oseen-Burgers tensor in free space. Its matrix-free action is computed by traversing pairs of blobs in the current spatial configuration and accumulating contributions from (i) the free-space RPY block and (ii) the image system that enforces the no-slip boundary condition at $z = 0$.

## Scope

This specification covers:

- wall-bounded half-space hydrodynamics,
- the RPB blob interaction model,
- matrix-free action on global spatial blob arrays.

It does not cover:

- the analytical RPB kernel itself — see [theory/mobility/rpb.md](../../theory/mobility/rpb.md),
- body initial-condition validation (rejecting blobs with $z < a$),
- periodic domains.

## Spatial Role

Identical to free-space RPY: the RPB action depends only on the current spatial configuration. Body hierarchy is already resolved into the global spatial position array before the mobility action is called. The wall position is fixed structurally by the type (`HalfSpace` is a singleton) — it is not carried as runtime data and does not appear in the function signature.

## Pairwise Interaction Structure

For each pair of blobs $\alpha$ and $\beta$, the RPB model defines a $3 \times 3$ mobility block

$$
\mathbf{M}^{\alpha\beta}_{\text{RPB}}.
$$

The global action is the accumulated sum of all such pairwise contributions:

$$
\mathbf{v}^\alpha = \sum_\beta \mathbf{M}^{\alpha\beta}_{\text{RPB}} \boldsymbol{\lambda}^\beta.
$$

The exact analytical formula is given in [theory/mobility/rpb.md](../../theory/mobility/rpb.md) and is not repeated here. This specification governs how that formula is used computationally.

## Self Interaction

The self-mobility block $\mathbf{M}^{\alpha\alpha}_{\text{RPB}}$ includes the free-space RPY self term plus the wall correction induced by the blob's own image system. The implementation must define this self term consistently with [theory/mobility/rpb.md](../../theory/mobility/rpb.md) §2.1 — it cannot be left implicit, because near-wall self-mobility differs from the free-space value at leading order.

## Numerical Expectations

The mobility action should preserve the following properties to floating-point tolerance:

- the pair interaction is symmetric under blob exchange,
- the resulting mobility action is numerically consistent with a symmetric positive semidefinite operator (where the model is PSD — see theory §3),
- the implementation behaves consistently under deterministic traversal order,
- in the limit of large blob–wall distance ($z^\alpha, z^\beta \gg a$ and $\|x^\alpha - x^\beta\| \gg z^\alpha + z^\beta$), the RPB action reduces to the free-space RPY action — the image contributions vanish and the wall correction goes to zero.

The far-from-wall RPY limit is the single most important regression check and is the canonical first kernel-fill test (see backlog item A6.2).

## Determinism

Same contract as free-space RPY: when deterministic execution is requested, pair traversal and accumulation order must be fixed.

## Performance Notes

Same contract as free-space RPY: hot kernel, zero allocation per action, designed for repeated invocation inside GMRES. The image system roughly doubles the per-pair work relative to RPY (one free-space block + one image-system block per pair), but the asymptotic complexity is unchanged.

Future implementations should assume:

- large contiguous global blob arrays,
- repeated invocation inside GMRES,
- zero allocation during the action,
- careful control of traversal and accumulation order.

CPU serial, CPU threaded, and GPU backends are all permitted as long as they preserve the semantic contract above.

## Implementation Status

The current `RPBMobility{T}` ships only the type and the dispatch wiring through `PhysicsConfig`. The `apply_mobility!` method errors with the grep-able stub `"RPB kernel not yet implemented; awaiting analytical formula"`. The kernel itself, the analytical formula in [theory/mobility/rpb.md](../../theory/mobility/rpb.md), and the correctness tests in `test/test_rpb_pair.jl` are deferred to a follow-up pass — see backlog item A6.2.

## References

- `abstract_mobility.md`
- `free_space_rpy.md`
- `array_layout.md`
- `nondimensionalisation.md`
- [theory/mobility/rpb.md](../../theory/mobility/rpb.md) — analytical RPB tensor.
- [theory/mobility/rpy.md](../../theory/mobility/rpy.md) — free-space limit.
- [simulation_builder.md](../interface/simulation_builder.md) — `domain = HalfSpace()` selector.
