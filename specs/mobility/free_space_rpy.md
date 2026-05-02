# Free-Space RPY Mobility (Matrix-Free)

## 1. Scope

- Domain: unbounded free-space only.
- Blob interaction model: Rotne-Prager-Yamakawa (RPY).
- Execution model: action-only (no dense mobility matrix assembly).

## 2. Operation

Given stacked blob forces $\mathbf{\Lambda} \in \mathbb{R}^{3N}$, compute
$\mathbf{v} = \mathbf{M}\mathbf{\Lambda}$ by pairwise accumulation over blob pairs.

For blob pair $(\alpha, \beta)$ the pair tensor $\mathbf{M}^{\alpha\beta}$ follows the RPY form in nondimensional variables. See `./theory/mobility/rpy.md` for the mathematical definition.

## 3. Numerical Constraints

- Pair accumulation order is deterministic.
- $\mathbf{M}$ action is symmetric under index exchange to within floating-point tolerance.
- For any test vector $\mathbf{z}$, $\mathbf{z}^T\mathbf{M}\mathbf{z} \ge 0$ numerically.

## Performance

## References

### Specifications

### Theory
