# Half-Space Rotne-Prager-Blake Mobility

This specification defines the wall-bounded Rotne-Prager-Blake mobility model used in matrix-free form. It mirrors [free_space_rpy.md](free_space_rpy.md) — every choice the free-space spec settles applies here too, unless explicitly overridden.

## Purpose

This mobility model computes hydrodynamic coupling between blobs in a half-space Stokes flow with a no-slip plane at $z = 0$. The fluid domain is $\mathbb{R} \times \mathbb{R} \times [0, \infty)$. Cilia-on-a-plane simulations and other near-wall problems use this mobility instead of the free-space RPY.

## Core Idea

The RPB tensor is the Blake half-space Green's function regularised for finite-radius spherical blobs, in exact analogy with how RPY regularises the Oseen-Burgers tensor in free space. Its matrix-free action is computed by traversing pairs of blobs in the current spatial configuration and accumulating contributions from (i) the free-space RPY block and (ii) the image system that enforces the no-slip boundary condition at $z = 0$.

## Nondimensionalisation

The kernel works in the same nondimensional units as the free-space RPY kernel: $a = \mu = 1$ — see [specs/foundations/nondimensionalisation.md](../foundations/nondimensionalisation.md) for the scale choices. The analytical formulas in [theory/mobility/rpb.md](../../theory/mobility/rpb.md) are dimensional; this section records their reduced form, which is what the implementation computes.

**Self-mobility** (theory §2.1) for a blob at height $h = z^\alpha$ reduces to a diagonal block with two distinct coefficients:

$$
\boldsymbol{M}_{\mathrm{RPB}}^{\alpha\alpha}
= \frac{1}{6\pi} \operatorname{diag}\left( \mu_\parallel, \mu_\parallel, \mu_\perp \right),
\qquad
\mu_\parallel = 1 - \frac{9}{16h} + \frac{1}{8h^3} - \frac{1}{16h^5},
\qquad
\mu_\perp = 1 - \frac{9}{8h} + \frac{1}{2h^3} - \frac{1}{8h^5} \text{.}
$$

**Cross-mobility** (theory §1, §2.2) for a pair $(\alpha, \beta)$:

$$
\mathbf{M}^{\mathrm{RPB}}_{\alpha\beta}
= \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{x}^\alpha - \boldsymbol{x}^\beta)
- \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{R})
+ \left(2y_3^2 + \frac{2}{3}\right)\boldsymbol{D}(\boldsymbol{R})
- 2y_3\boldsymbol{S}(\boldsymbol{R})
- \frac{2}{3}\boldsymbol{S}_{,3}(\boldsymbol{R})
- \frac{2}{9}\boldsymbol{D}_{,3,3}(\boldsymbol{R}) \text{,}
$$

with $\boldsymbol{R} = \boldsymbol{x}^\alpha - \boldsymbol{P}\boldsymbol{x}^\beta$ the vector from the image of $\beta$ to $\alpha$, $y_3 = x_3^\beta$, $\boldsymbol{P} = \boldsymbol{I} - 2\boldsymbol{e}_3 \otimes \boldsymbol{e}_3$ the reflection, and $\boldsymbol{D}$, $\boldsymbol{S}$, $\boldsymbol{S}_{,3}$, $\boldsymbol{D}_{,3,3}$ the tensors of theory §0–§1 at $\mu = 1$. This is theory §1's $\boldsymbol{B}_{\mathrm{RPB}}$ at $a = 1$ once the $\boldsymbol{D}_{,3}$ terms of $\Delta\boldsymbol{D}_{\mathrm{RPY}}$ and $\Delta\boldsymbol{S}_{\mathrm{RPY}}$ cancel.

## Kernel Structure

The action follows the free-space RPY kernel's traversal exactly (outer blob $\alpha$, inner blob $\beta$, flat-array layout per `array_layout.md`), with two structural differences:

- the self term is the wall-corrected diagonal block above, not $\frac{1}{6\pi}\boldsymbol{I}$;
- each cross pair accumulates the free-space RPY contribution (both its $r < 2$ and $r \geq 2$ branches, shared with the RPY kernel implementation) **plus** the image contribution, the remaining terms above, which needs no piecewise branch — physical blobs cannot penetrate the wall, so the image distance always exceeds $2a$ (theory §1). The image Stokeslet $-\boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{R})$ reuses the RPY pair kernel at the image point $\boldsymbol{P}\boldsymbol{x}^\beta$.

The image contribution is applied as an action on the force vector via dot products: the trailing reflection of $\boldsymbol{D}$, $\boldsymbol{S}$, $\boldsymbol{S}_{,3}$ and $\boldsymbol{D}_{,3,3}$ is applied to the force first, $\boldsymbol{g} = \boldsymbol{P}\boldsymbol{f}$, and dyads act as e.g. $(\boldsymbol{R} \otimes \boldsymbol{e}_3)\boldsymbol{g} = g_3\,\boldsymbol{R}$; no $3 \times 3$ matrices are materialised.

## Preconditions

The kernel assumes every blob satisfies $z > 0$ (strictly inside the fluid domain); it does not guard against wall penetration itself — the action stays a branch-free hot loop. Positive semidefiniteness of the resulting operator is guaranteed for $z > a$ (theory §3.5).

## Validation

Initial conditions are validated once, at `Simulation` construction: when the simulation's mobility is `RPBMobility`, every blob of the initial configuration must satisfy $z \geq a$ ($= 1$ nondimensionally). A violation throws an `ArgumentError` naming the body index, the blob index within the body, and the offending $z$ value. The grouped constructor validates before it opens the I/O writer, so a rejected configuration creates no run directory. Validation dispatches on the mobility type, not on `AbstractDomain` — the domain selector is already resolved into a mobility by `PhysicsConfig`, and the mobility is what fixes the Green's function.

Runtime wall-penetration monitoring (blobs crossing $z = a$ during a run) is out of scope here; it belongs to the blob-overlap diagnostic design (backlog item A6.8).

## Scope

This specification covers:

- wall-bounded half-space hydrodynamics,
- the RPB blob interaction model,
- matrix-free action on global spatial blob arrays.

It does not cover:

- the analytical RPB kernel itself — see [theory/mobility/rpb.md](../../theory/mobility/rpb.md),
- periodic domains.

## Reported Settings

For the run file the mobility reports `"method" => "Rotne-Prager-Blake"` and
`"blob_radius" => 1` ([abstract_mobility.md](abstract_mobility.md) §Interface).
The wall's position is reported by the domain, `HalfSpace`.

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

The self-mobility block $\mathbf{M}^{\alpha\alpha}_{\text{RPB}}$ includes the free-space RPY self term plus the wall correction induced by the blob's own image system. The implementation must define this self term consistently with [theory/mobility/rpb.md](../../theory/mobility/rpb.md) §2.1 — it cannot be left implicit, because near-wall self-mobility differs from the free-space value at leading order. The reduced coefficients are given in §Nondimensionalisation above; both mobilities are strictly below the free-space value $\frac{1}{6\pi}$ and the perpendicular one is the smaller of the two.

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

Same contract as free-space RPY: hot kernel, zero allocation per action, designed for repeated invocation inside the iterative solve. The image system roughly doubles the per-pair work relative to RPY (one free-space block + one image-system block per pair), but the asymptotic complexity is unchanged.

Future implementations should assume:

- large contiguous global blob arrays,
- repeated invocation inside the iterative solve,
- zero allocation during the action,
- careful control of traversal and accumulation order.

CPU serial, CPU threaded, and GPU backends are all permitted as long as they preserve the semantic contract above.

## Implementation Status

Implemented: `RPBMobility{T}` dispatches through `PhysicsConfig(domain = HalfSpace())`, and `apply_mobility!` computes the matrix-free RPB action described above (`src/mobility/rpb_mobility.jl`). The free-space RPY pair block is shared with the RPY kernel implementation rather than duplicated. Correctness tests live in `test/test_rpb_pair.jl` (self-mobility coefficients, cross block against an independent image reference, self block as the limit of the cross block, far-from-wall RPY limit, symmetry/PSD including a near-wall cluster, $xy$ invariance, continuity at $r = 2a$, zero-allocation action).

## References

- `abstract_mobility.md`
- `free_space_rpy.md`
- `array_layout.md`
- [../foundations/nondimensionalisation.md](../foundations/nondimensionalisation.md)
- [theory/mobility/rpb.md](../../theory/mobility/rpb.md) — analytical RPB tensor.
- [theory/mobility/rpy.md](../../theory/mobility/rpy.md) — free-space limit.
- [simulation_builder.md](../interface/simulation_builder.md) — `domain = HalfSpace()` selector.
