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

For rigid components in v0, $d_{ic}=6$ (3 translational + 3 rotational rates).

## Global Ordering

- Blob order: contiguous by body, then component, then local blob index.
- Phase order: contiguous by body, then component, then local phase component.
- Top-level body metadata stores contiguous ranges for all component blob and phase slices.

Global stacked vectors:

$$
\mathbf{\Lambda} \in \mathbb{R}^{3N},
\quad
\mathbf{v} \in \mathbb{R}^{3N},
\quad
\dot{\boldsymbol{\psi}} \in \mathbb{R}^{d},
\quad
\mathbf{Q} \in \mathbb{R}^{d}.
$$

## Matrix-Free Block Operator

The constrained operator acts on $(\mathbf{\Lambda}, \dot{\boldsymbol{\psi}})$:

$$
\mathcal{A}
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\boldsymbol{\psi}}
\end{pmatrix}
=
\begin{pmatrix}
\mathbf{M}\mathbf{\Lambda} - \mathbf{K}\dot{\boldsymbol{\psi}} \\
-\mathbf{K}^{T}\mathbf{\Lambda}
\end{pmatrix}.
$$

No dense assembly of $\mathbf{M}$ or $\mathcal{A}$ is allowed in the v0 production
pipeline.

## Data Layout Requirements

Chosen strategy for large blob counts (hundreds to thousands): kernel-first SoA with
StructArrays interface adapter.

- Canonical numerical buffers are three contiguous arrays:
  $\mathbf{X}\in\mathbb{R}^{3\times N}$ (positions),
  $\mathbf{V}\in\mathbb{R}^{3\times N}$ (velocities), and
  $\mathbf{\Lambda}\in\mathbb{R}^{3\times N}$ (blob forces).
- Kernels receive these arrays by reference and update in place.
- A `StructArray` logical adapter is provided at model/interface boundaries to preserve
  readable entity-centric code without changing kernel memory layout.
- Mobility and kinematic kernels operate on the canonical arrays directly.
- Body/component metadata owns index ranges into global blob and phase vectors.
- Quaternion state per rigid component is stored separately from phase-rate vectors and
  normalized after each accepted time step.

Rationale:

- This matches legacy pass-by-reference field-array style and minimizes data-motion costs.
- 3-by-$N$ arrays are straightforward for vector algebra and cache-friendly pair loops.
- `StructArrays.jl` remains the extensibility/readability layer for collections of
  physical entities.

## Determinism Requirements

- Fixed ordering of all pair interactions in mobility action.
- Stable summation policy for pairwise accumulation.
- Solver stopping criteria based on explicit norms and deterministic tolerances.

## Extensibility Notes

- Composite and atomic bodies share the same global indexing contracts.
- New body models register component-level phase and blob layouts only; solver indexing
  logic remains unchanged.
