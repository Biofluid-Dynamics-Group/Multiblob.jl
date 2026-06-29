# Rotne-Prager-Blake (RPB) Matrix in a Half-Space

This note defines the Rotne-Prager-Blake mobility matrix for Stokes flow in the half-space $\mathbb{R} \times \mathbb{R} \times [0, \infty)$ with a no-slip plane at $z = 0$. The RPB tensor is the Blake half-space Green's function regularised for spherical blobs of hydrodynamic radius $a$, exactly as RPY is the Oseen-Burgers Green's function regularised for the same blobs in [theory/mobility/rpy.md](rpy.md).

This file is a scaffold. The analytical formulas in §1 and §2 are TODO placeholders awaiting the explicit form to be supplied by the user; the section structure mirrors [theory/mobility/rpy.md](rpy.md) so the two notes can be read side by side.

---

## 0. Blake's half-space Stokeslet

Blake's solution gives the Green's function for a point force $\boldsymbol{f}$ applied at position $\boldsymbol{y} = (y_1, y_2, h)$ with $h > 0$ in a half-space bounded by a no-slip plane at $z = 0$. It is constructed by an image system: the standard free-space Stokeslet at $\boldsymbol{y}$ plus a counter-system at the mirror point $\boldsymbol{y}^* = (y_1, y_2, -h)$ that enforces $\boldsymbol{u} = 0$ on $z = 0$.

Define the Blake tensor

$$
\boldsymbol{G}_{\text{Blake}}(\boldsymbol{x}; \boldsymbol{y}) =
\boldsymbol{G}_{\text{Stokeslet}}(\boldsymbol{x} - \boldsymbol{y}) +
\boldsymbol{G}_{\text{img}}(\boldsymbol{x}; \boldsymbol{y})
$$

where $\boldsymbol{G}_{\text{Stokeslet}}$ is the unbounded Oseen-Burgers tensor (Stokeslet) and $\boldsymbol{G}_{\text{img}}$ is the image contribution constructed from a Stokeslet, a Stokes doublet, and a potential source-dipole at the mirror point, with image-charge magnitudes chosen to cancel the velocity on $z = 0$. The explicit form of $\boldsymbol{G}_{\text{img}}$ is the content of Blake's classical 1971 result.

**TODO** — write out $\boldsymbol{G}_{\text{img}}$ in component form here. Use the same $\boldsymbol{x} \otimes \boldsymbol{x}$ notation as [rpy.md](rpy.md) §1 for consistency.

---

## 1. Rotne-Prager-Blake approximation of the Green's function

The Blake Green's function is approximated by $\boldsymbol{G}_{\text{RPB}}$, defined as the convolution of $\boldsymbol{G}_{\text{Blake}}$ with the same finite-radius regularisation kernel that gives RPY from Oseen-Burgers in [rpy.md](rpy.md) §1. The result is a piecewise formula in $\lVert \boldsymbol{x} - \boldsymbol{y} \rVert$ analogous to RPY's, with additional terms reflecting the image-blob contributions.

**TODO** — write out the piecewise RPB tensor here. Suggested structure mirroring [rpy.md](rpy.md):

$$
\boldsymbol{G}_{\text{RPB}}(\boldsymbol{x}, \boldsymbol{y}) =
\boldsymbol{G}_{\text{RPY}}(\boldsymbol{x} - \boldsymbol{y}) +
\boldsymbol{G}_{\text{img,RPB}}(\boldsymbol{x}, \boldsymbol{y})
$$

with $\boldsymbol{G}_{\text{img,RPB}}$ the regularised image contribution. Define the coefficient functions (analogues of $A, B, C, D$ in [rpy.md](rpy.md) §1) as the formula requires.

---

## 2. Explicit RPB Tensor

The translational RPB mobility is defined block-wise. Every blob with index $\alpha$ at position $\boldsymbol{x}^\alpha$ in the open half-space generates a $3 \times 3$ matrix.

### 2.1 Self-mobility

The self-mobility includes the free-space RPY self term plus the wall correction from the blob's own image system. Schematically,

$$
\boldsymbol{M}_{\text{RPB}}^{\alpha\alpha} =
\boldsymbol{M}_{\text{RPY}}^{\alpha\alpha} +
\Delta\boldsymbol{M}^{\alpha\alpha}_{\text{wall}}(z^\alpha)
$$

where $\Delta\boldsymbol{M}^{\alpha\alpha}_{\text{wall}}(z^\alpha) \to \boldsymbol{0}$ as $z^\alpha \to \infty$.

**TODO** — explicit form of $\Delta\boldsymbol{M}^{\alpha\alpha}_{\text{wall}}$.

### 2.2 Cross-mobility

$$
\boldsymbol{M}_{\text{RPB}}^{\alpha\beta} =
\boldsymbol{G}_{\text{RPB}}\!\left(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta\right).
$$

**TODO** — substitute the explicit RPB tensor from §1, separating the free-space block (identical to [rpy.md](rpy.md) §2.2) from the image-system block.

---

## 3. Structural Properties

For the block mobility matrix $\mathbf{M}_{\text{RPB}} \in \mathbb{R}^{3N \times 3N}$ with blocks $\boldsymbol{M}_{\text{RPB}}^{\alpha\beta}$:

1. **Symmetry**: $\boldsymbol{M}_{\text{RPB}}^{\alpha\beta} = (\boldsymbol{M}_{\text{RPB}}^{\beta\alpha})^T$ — inherited from the symmetry of the Blake Green's function under exchange of source and field point (Lorentz reciprocity).
2. **No translational invariance along $z$**: blocks depend on $z^\alpha$ and $z^\beta$ separately, not only on $\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha$. This is the structural difference from free-space RPY.
3. **Translational invariance in the $xy$ plane**: blocks depend on $(x^\beta - x^\alpha, y^\beta - y^\alpha, z^\alpha, z^\beta)$ only.
4. **Far-from-wall limit**: as $z^\alpha, z^\beta \to \infty$ with $\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha$ fixed, the image-system contributions vanish and
   $$
     \boldsymbol{M}_{\text{RPB}}^{\alpha\beta} \to \boldsymbol{M}_{\text{RPY}}^{\alpha\beta}.
   $$
   This limit is the canonical regression check — see backlog item A6.2.
5. **Positive semidefiniteness**: for non-overlapping blobs strictly inside the half-space ($z^\alpha > a$ for every $\alpha$, $\lVert \boldsymbol{x}^\beta - \boldsymbol{x}^\alpha \rVert \geq 2a$),
   $$
     \mathbf{f}^T \mathbf{M}_{\text{RPB}} \mathbf{f} \geq 0
   $$
   for any stacked force $\mathbf{f} \in \mathbb{R}^{3N}$.

**TODO** — confirm PSD regime once the explicit formula is in place; cross-check against literature (e.g. Swan & Brady 2007).

---

## References

- [rpy.md](rpy.md) — Free-space RPY, the kernel without an image system; the far-from-wall limit of RPB.
- Blake, J. R. (1971). "A note on the image system for a stokeslet in a no-slip boundary." *Proc. Camb. Phil. Soc.* 70, 303-310.
- **TODO** — add citations for the regularised half-space tensor (Swan & Brady 2007, or whichever derivation the user works from).
