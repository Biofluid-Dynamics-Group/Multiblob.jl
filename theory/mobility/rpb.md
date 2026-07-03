# Rotne-Prager-Blake (RPB) Matrix in a Half-Space

This note defines the Rotne-Prager-Blake mobility matrix for Stokes flow in the half-space $\mathbb{R} \times \mathbb{R} \times [0, \infty)$ with a no-slip plane at $z = 0$. The RPB tensor is the Blake half-space Green's function regularised for spherical blobs of hydrodynamic radius $a$, exactly as RPY is the Oseen-Burgers Green's function regularised for the same blobs in [theory/mobility/rpy.md](rpy.md).

---

## 0. Blake's tensor

The Blake tensor is the Stokes equation's Green's function for a half-space with Dirichlet boundary conditions. We standardise the half-space as an infinite no-slip wall at $x_3 = 0$. It loses translational invariance and thus needs to be expressed with respect to its positional argument $\boldsymbol{x}$ and the position of the source $\boldsymbol{y}$. It is constructed through an image system correction to the Oseen-Burgers tensor.
$$
    \boldsymbol{B}\left(\boldsymbol{x}, \boldsymbol{y}\right) = \boldsymbol{G}(\boldsymbol{x} - \boldsymbol{y}) + \Delta \boldsymbol{G}\left(\boldsymbol{x}, \boldsymbol{y}\right) \text{.}
$$
whose expression is given in _Boundary Integral and Sigularity Methods for Linearized Viscous Flow_ (Pozrikidis, 1992) or Blake's original 1971 paper.

---

## 1. Rotne-Prager-Blake approximation of the Green's function

The Green's function for the Stokes equation bounded by a plane no-slip wall at $x_3 = 0$ (the Blake tensor) is approximated by $\boldsymbol{G}_{\mathrm{RPB}}$, defined as
$$
\boldsymbol{G}_{\mathrm{RPB}}(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta) = \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha) + \Delta\boldsymbol{G}_{\mathrm{RPB}}(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta)
$$
where $\boldsymbol{G}_{\mathrm{RPY}}$ is the free-space Rotne-Prager-Yamakawa tensor and $\Delta\boldsymbol{G}_{\mathrm{RPB}}$ is the wall-induced correction. This is computed through the procedure outlined in Wajnryb et al. (2013), assuring an SPD mobility matrix. It lacks the higher-order terms from Swan & Brady (2007) by construction via a mathematically generalisable approximation to the Blake tensor.

Because physical particles cannot penetrate the wall, the distance to the image singularity is always strictly greater than $2a$, meaning the wall correction does not require a piecewise definition. Let $h_\alpha = x_3^\alpha$ and $h_\beta = x_3^\beta$ be the vertical distances of the respective particles to the wall. We introduce the reflection tensor $\boldsymbol{M} = \boldsymbol{I} - 2\boldsymbol{e}_3 \otimes \boldsymbol{e}_3$. The vector from the image of particle $\beta$ to particle $\alpha$ is $\boldsymbol{R} = \boldsymbol{x}^\alpha - \boldsymbol{M}\boldsymbol{x}^\beta$, with magnitude $R = \lVert \boldsymbol{R} \rVert$ and vertical component $R_3 = h_\alpha + h_\beta$. Defining the reflected image vector as $\boldsymbol{R}^* = \boldsymbol{M}\boldsymbol{R}$, the explicit correction is:
$$
\Delta\boldsymbol{G}_{\mathrm{RPB}}(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta) = \boldsymbol{T}' + \frac{a^2}{6} \boldsymbol{T}''
$$
where the base image tensor $\boldsymbol{T}'$ is
$$\boldsymbol{T}' = -\frac{1}{8\pi\mu R} \left( \boldsymbol{I} + \frac{1}{R^2} \boldsymbol{R} \otimes \boldsymbol{R} \right) - \frac{h_\alpha h_\beta}{4\pi\mu R^3} \left( \boldsymbol{M} - \frac{3}{R^2} \boldsymbol{R} \otimes \boldsymbol{R}^* \right) + \frac{h_\beta}{4\pi\mu R^3} \left( \boldsymbol{R} \otimes \boldsymbol{e}_3 + \boldsymbol{e}_3 \otimes \boldsymbol{R}^* \right) \text{,}
$$
and the finite-size Laplacian correction $\boldsymbol{T}''$ is
$$
\boldsymbol{T}'' = \frac{1}{8\pi\mu R^3} \left[ -4\boldsymbol{I} + \frac{6}{R^2}(\boldsymbol{R}\otimes\boldsymbol{R} + \boldsymbol{R}^*\otimes\boldsymbol{R}^*) + \frac{12 R_3^2}{R^2}\boldsymbol{M} - \frac{60 R_3^2}{R^4}\boldsymbol{R}\otimes\boldsymbol{R}^* + \frac{12 R_3}{R^2}(\boldsymbol{e}_3\otimes\boldsymbol{R}^* - \boldsymbol{R}\otimes\boldsymbol{e}_3) \right] \text{.}
$$

## 2. Explicit RPB Mobility

The translational RPB mobility is defined block-wise. Every blob with index $\alpha$ generates a $3 \times 3$ matrix.

### 2.1 Self-mobility
$$
\boldsymbol{M}_{\mathrm{RPB}}^{\alpha\alpha} = \frac{1}{6\pi\mu a} \boldsymbol{I} - \frac{1}{8\pi\mu h_\alpha} \left[ \left( \frac{3}{4} - \frac{a^2}{6 h_\alpha^2} \right) \boldsymbol{I} + \left( \frac{3}{4} - \frac{a^2}{2 h_\alpha^2} \right) \boldsymbol{e}_3 \otimes \boldsymbol{e}_3 \right] \text{.}
$$

### 2.2 Cross-mobility
$$
\boldsymbol{M}_{\mathrm{RPB}}^{\alpha\beta} = \boldsymbol{G}_{\mathrm{RPB}}\left(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta \right) \text{.}
$$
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
5. **Positive semidefiniteness**: for blobs strictly inside the half-space ($z^\alpha > a$ for every $\alpha$),
   $$
     \mathbf{f}^T \mathbf{M}_{\text{RPB}} \mathbf{f} \geq 0
   $$
   for any stacked force $\mathbf{f} \in \mathbb{R}^{3N}$.

---

## References

- [rpy.md](rpy.md) — Free-space RPY, the kernel without an image system; the far-from-wall limit of RPB.
- Blake, J. R. (1971). "A note on the image system for a stokeslet in a no-slip boundary." *Proc. Camb. Phil. Soc.* 70, 303-310.
- Wajnryb, E., Mizerski, K.A., Zuk, P.J., Szymczak, P., 2013. Generalization of the Rotne–Prager–Yamakawa mobility and shear disturbance tensors. Journal of Fluid Mechanics 731, R3. https://doi.org/10.1017/jfm.2013.402
- Swan, J.W., Brady, J.F., 2007. Simulation of hydrodynamically interacting particles near a no-slip boundary. Physics of Fluids 19, 113306. https://doi.org/10.1063/1.2803837
