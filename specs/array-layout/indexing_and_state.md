# Indexing and State Layout

## Entities

- Number of top-level bodies: $B$.
- Body $i$ may be atomic or composite.
- Composite body $i$ has $C_i$ components, with component index $c=1,\dots,C_i$.
- Component $(i,c)$ has $N_{ic}$ blobs and phase dimension $d_{ic}$.

Global totals:

$$
N = \sum_{i=1}^{B}\sum_{c=1}^{C_i} N_{ic},
\quad
d = \sum_{i=1}^{B}\sum_{c=1}^{C_i} d_{ic}.
$$

For rigid bodies, $d_{ic}=6$ (3 translational + 3 rotational rates).

## Matrix-Free Saddle-Point Operator

The operator acts on $(\mathbf{\Lambda}, \dot{\mathbf{\psi}})$:

$$
\mathcal{A}
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}
\end{pmatrix}
=
\begin{pmatrix}
\mathbf{M}\mathbf{\Lambda} - \mathbf{K}\dot{\mathbf{\psi}} \\
-\mathbf{K}^{T}\mathbf{\Lambda}
\end{pmatrix}.
$$

No dense assembly of $\mathbf{M}$ or $\mathcal{A}$ is allowed, we will use the action of linear operators.

## Determinism Requirements

- Fixed ordering of all pair interactions in mobility action.
- Stable summation policy for pairwise accumulation.
- Solver stopping criteria based on explicit norms and deterministic tolerances.

## Extensibility Notes

- New body models fit into framework, solver indexing logic remains unchanged.

## Performance

## References

### Specifications

### Theory
