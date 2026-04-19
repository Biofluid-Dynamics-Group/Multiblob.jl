# Free-Space RPY Mobility (Matrix-Free)

## Scope

- Domain: unbounded free-space only.
- Blob interaction model: Rotne-Prager-Yamakawa (RPY).
- Execution model: action-only (no dense mobility matrix assembly).

## Operator Contract

Given stacked blob forces $\mathbf{\Lambda} \in \mathbb{R}^{3N}$, compute
$\mathbf{v} = \mathbf{M}\mathbf{\Lambda}$ by pairwise accumulation over blob pairs.

For blob pair $(m,n)$ with displacement
$\boldsymbol{r}_{mn} = \boldsymbol{x}_m - \boldsymbol{x}_n$ and
$r_{mn} = \|\boldsymbol{r}_{mn}\|$,
the pair tensor $\mathbf{M}_{mn}$ follows the RPY form in nondimensional variables.

## Required Theory Input

`theory/mobility/` must provide the canonical piecewise RPY expression selected for v0,
including:

- Self-mobility term.
- Near-field overlap regime handling.
- Far-field expression.
- Symmetry and positive-definiteness assumptions used by tests.

## Numerical Contracts

- Pair accumulation order is deterministic.
- $\mathbf{M}$ action is symmetric under index exchange to within floating-point tolerance.
- For any test vector $\mathbf{z}$, $\mathbf{z}^T\mathbf{M}\mathbf{z} \ge 0$ numerically.

## Complexity Targets

- Baseline v0 cost: $O(N^2)$ per mobility action.
- Target regime: hundreds of blobs.
- Kernel specialization and cache-aware optimization are permitted once fidelity baseline
  is met.
