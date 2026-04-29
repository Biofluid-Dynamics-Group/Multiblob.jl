# Rotne-Prager-Yamakawa (RPY) Matrix in Free Space

This note defines the free-space Rotne-Prager-Yamakawa mobility matrix. We follow the classical formulation presented in _Microhydrodynamics, Brownian Motion and Complex Fluids_ (Graham, 2018) for identical spherical blobs of hydrodynamic radius $a$. The RPY matrix is the result of creating a mobility matrix with the RPY approximation of the Oseen-Burgers tensor.

---

## 1. Rotne-Prager-Yamakawa approximation of the Green's function

The Green's function for the Stokes equation $\boldsymbol{G}$ (the Oseen-Burgers tensor) is approximated by $\boldsymbol{G}_{\mathrm{RPY}}$, defined as
$$
  \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{x}) = \begin{cases}
    \frac{1}{6\pi \mu a} \left( A \boldsymbol{I} + B \frac{1}{\lVert \boldsymbol{x} \rVert^2} \boldsymbol{x} \otimes \boldsymbol{x} \right) & \lVert \boldsymbol{x} \rVert < 2a \\
    \frac{1}{8\pi \mu \lVert \boldsymbol{x} \rVert} \left( C \boldsymbol{I} + D \frac{1}{\lVert \boldsymbol{x} \rVert^2} \boldsymbol{x} \otimes \boldsymbol{x} \right) & \lVert \boldsymbol{x} \rVert \geq 2a
\end{cases}
$$
where
$$
  A = 1 - \frac{9 \lVert \boldsymbol{x} \rVert}{32 a} \text{,}
$$
$$
  B = \frac{3 \lVert \boldsymbol{x} \rVert}{32 a} \text{,}
$$
$$
  C = 1 + \frac{2 a^2}{3 \lVert \boldsymbol{x} \rVert^2} \; \text{and}
$$
$$
  D = 1 - \frac{2 a^2}{\lVert \boldsymbol{x} \rVert^2} \text{.}
$$

## 2. Explicit RPY Tensor

The translational RPY mobility is defined block-wise. Every blob with index $\alpha$ generates a $3 \times 3$ matrix.

### 2.1 Self-mobility

$$
	\boldsymbol{M}_{\mathrm{RPY}}^{\alpha\alpha} = \frac{1}{6\pi\mu a} \boldsymbol{I}.
$$

### 2.2 Cross-mobility

$$
	\boldsymbol{M}_{\mathrm{RPY}}^{\alpha\beta} = \boldsymbol{G}_{\mathrm{RPY}}\left(\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \right).
$$

## 3. Structural Properties

For the block mobility matrix $\mathbf{M} \in \mathbb{R}^{3N \times 3N}$ with
blocks $\boldsymbol{M}_{\mathrm{RPY}}^{\alpha\beta}$:

1. Symmetry: $\boldsymbol{M}_{\mathrm{RPY}}^{\alpha\beta} = (\boldsymbol{M}_{\mathrm{RPY}}^{\beta\alpha})^T$.
2. Reciprocal invariance: blocks depend only on relative separation
	 $\lVert \boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \rVert$.
3. Far-field consistency: as $\lVert \boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \rVert/a \to \infty$, the interaction reduces to the Oseen-Burgers mobility
  $$
    \boldsymbol{M}_{\mathrm{Oseen-Burgers}}^{\alpha\beta} = \boldsymbol{G}\left(\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \right)
  $$
4. Positive semidefiniteness: for any stacked force vector
	 $\mathbf{f} \in \mathbb{R}^{3N}$,
	 $$
		 \mathbf{f}^T \mathbf{M} \mathbf{f} \geq 0.
	 $$
5. Positive definiteness for non-overlapping blobs: if $\forall \alpha, \beta$ it holds that $\lVert \boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \rVert \geq 2a$ then for any stacked force vector
	 $\mathbf{f} \in \mathbb{R}^{3N}$,
	 $$
		 \mathbf{f}^T \mathbf{M} \mathbf{f} > 0.
	 $$