# Rotne-Prager-Blake (RPB) Matrix in a Half-Space

This note defines the Rotne-Prager-Blake mobility matrix for Stokes flow in the half-space $\mathbb{R} \times \mathbb{R} \times [0, \infty)$ with a no-slip plane at $x_3 = 0$. The RPB tensor is the Blake half-space Green's function regularised for spherical blobs of hydrodynamic radius $a$, exactly as RPY is the Oseen-Burgers Green's function regularised for the same blobs in [theory/mobility/rpy.md](rpy.md).

---

## 0. Blake's tensor

The Blake tensor is the Stokes equation's Green's function for a half-space with Dirichlet boundary conditions. We standardise the half-space as an infinite no-slip wall at $x_3 = 0$. It loses translational invariance and thus needs to be expressed with respect to its positional argument $\boldsymbol{x}$ and the position of the source $\boldsymbol{y}$. It is constructed through an image system correction to the Oseen-Burgers tensor $\boldsymbol{G}$ (Blake, 1971; Pozrikidis, 1992),
$$
\boldsymbol{B}(\boldsymbol{x}, \boldsymbol{y}) = \boldsymbol{G}(\boldsymbol{x} - \boldsymbol{y}) + \Delta\boldsymbol{G}(\boldsymbol{x}, \boldsymbol{y}) \text{,}
$$
$$
\Delta\boldsymbol{G}(\boldsymbol{x}, \boldsymbol{y}) = -\boldsymbol{G}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) + 2y_3^2\boldsymbol{D}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) - 2y_3\boldsymbol{S}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) \text{,}
$$
where $\boldsymbol{P} = \boldsymbol{I} - 2\boldsymbol{e}_3 \otimes \boldsymbol{e}_3$ is the reflection about the wall, so that $\boldsymbol{P}\boldsymbol{y}$ is the image of the source, and $\boldsymbol{D}$ and $\boldsymbol{S}$ are the Stokes potential dipole and the Stokeslet doublet,
$$
\boldsymbol{D}(\boldsymbol{x}) = \frac{1}{8\pi\mu}\left(\frac{1}{\|\boldsymbol{x}\|^3}\boldsymbol{I} - \frac{3}{\|\boldsymbol{x}\|^5}\boldsymbol{x} \otimes \boldsymbol{x}\right)\boldsymbol{P} \text{,}
$$
$$
\boldsymbol{S}(\boldsymbol{x}) = x_3\boldsymbol{D}(\boldsymbol{x}) + \frac{1}{8\pi\mu\|\boldsymbol{x}\|^3}\left(\boldsymbol{x} \otimes \boldsymbol{e}_3 - \boldsymbol{e}_3 \otimes \boldsymbol{x}\right)\boldsymbol{P} \text{.}
$$

---

## 1. Rotne-Prager-Blake approximation of the Green's function

The Green's function for the Stokes equation bounded by a plane no-slip wall at $x_3 = 0$ (the Blake tensor) is approximated by $\boldsymbol{B}_{\mathrm{RPB}}$, defined as
$$
\boldsymbol{B}_{\mathrm{RPB}}(\boldsymbol{x}, \boldsymbol{y}) = \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{x} - \boldsymbol{y}) - \boldsymbol{G}_{\mathrm{RPY}}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) + \Delta\boldsymbol{D}_{\mathrm{RPY}}(\boldsymbol{x}, \boldsymbol{y}) + \Delta\boldsymbol{S}_{\mathrm{RPY}}(\boldsymbol{x}, \boldsymbol{y})
$$
where $\boldsymbol{G}_{\mathrm{RPY}}$ is the free-space Rotne-Prager-Yamakawa tensor and the remaining terms are the wall-induced correction. This is computed through the procedure outlined in Wajnryb et al. (2013), which applies the Faxén operator $1 + \frac{a^2}{6}\Delta$ to both arguments of the Blake tensor and coincides with Swan & Brady (2007). The result is the average of the Blake tensor over the surfaces of both blobs, which assures an SPD mobility matrix for blobs inside the half-space. The Faxén-corrected potential dipole and Stokeslet doublet are
$$
\Delta\boldsymbol{D}_{\mathrm{RPY}}(\boldsymbol{x}, \boldsymbol{y}) = 2y_3^2\boldsymbol{D}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) + \frac{2a^2}{3}\boldsymbol{D}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) + \frac{4a^2y_3}{3}\boldsymbol{D}_{,3}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) \text{,}
$$
$$
\Delta\boldsymbol{S}_{\mathrm{RPY}}(\boldsymbol{x}, \boldsymbol{y}) = -2y_3\boldsymbol{S}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) - \frac{4a^2y_3}{3}\boldsymbol{D}_{,3}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) - \frac{2a^2}{3}\boldsymbol{S}_{,3}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) - \frac{2a^4}{9}\boldsymbol{D}_{,3,3}(\boldsymbol{x} - \boldsymbol{P}\boldsymbol{y}) \text{,}
$$
where $_{,3}$ denotes differentiation with respect to $x_3$. The $\boldsymbol{D}_{,3}$ terms cancel in $\boldsymbol{B}_{\mathrm{RPB}}$, so only
$$
\boldsymbol{S}_{,3}(\boldsymbol{x}) = \frac{1}{8\pi\mu}\left(\left(\frac{1}{\|\boldsymbol{x}\|^3} - \frac{3x_3^2}{\|\boldsymbol{x}\|^5}\right)\boldsymbol{I} + \left(\frac{-3}{\|\boldsymbol{x}\|^5} + \frac{15x_3^2}{\|\boldsymbol{x}\|^7}\right)\boldsymbol{x} \otimes \boldsymbol{x} - \frac{6x_3}{\|\boldsymbol{x}\|^5}\boldsymbol{x} \otimes \boldsymbol{e}_3\right)\boldsymbol{P}
$$
and
$$
\boldsymbol{D}_{,3,3}(\boldsymbol{x}) = \frac{1}{8\pi\mu}\left(\left(\frac{-3}{\|\boldsymbol{x}\|^5} + \frac{15x_3^2}{\|\boldsymbol{x}\|^7}\right)\boldsymbol{I} - \frac{6}{\|\boldsymbol{x}\|^5}\boldsymbol{e}_3 \otimes \boldsymbol{e}_3 + \frac{30x_3}{\|\boldsymbol{x}\|^7}\left(\boldsymbol{x} \otimes \boldsymbol{e}_3 + \boldsymbol{e}_3 \otimes \boldsymbol{x}\right) + \left(\frac{15}{\|\boldsymbol{x}\|^7} - \frac{105x_3^2}{\|\boldsymbol{x}\|^9}\right)\boldsymbol{x} \otimes \boldsymbol{x}\right)\boldsymbol{P}
$$
are needed.

Because physical particles cannot penetrate the wall, the distance to the image singularity is always strictly greater than $2a$, meaning the wall correction does not require a piecewise definition.

## 2. Explicit RPB Mobility

The translational RPB mobility is defined block-wise. Every pair of blobs with indices $\alpha$ and $\beta$ generates a $3 \times 3$ matrix,
$$
\mathbf{M}^{\mathrm{RPB}}_{\alpha\beta} = \begin{cases} \boldsymbol{B}^{\mathrm{self}}_{\mathrm{RPB}}(\boldsymbol{x}^\alpha) & \alpha = \beta \text{,} \\ \boldsymbol{B}_{\mathrm{RPB}}(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta) & \alpha \neq \beta \text{.} \end{cases}
$$

### 2.1 Self-mobility
$$
\boldsymbol{B}^{\mathrm{self}}_{\mathrm{RPB}}(\boldsymbol{x}) = \frac{1}{6\pi\mu a}\left(\boldsymbol{I} - \frac{1}{16}\left(\frac{9a}{x_3} - \frac{2a^3}{x_3^3} + \frac{a^5}{x_3^5}\right)\left(\boldsymbol{I} - \boldsymbol{e}_3 \otimes \boldsymbol{e}_3\right) - \frac{1}{8}\left(\frac{9a}{x_3} - \frac{4a^3}{x_3^3} + \frac{a^5}{x_3^5}\right)\boldsymbol{e}_3 \otimes \boldsymbol{e}_3\right) \text{.}
$$

### 2.2 Cross-mobility
$$
\mathbf{M}^{\mathrm{RPB}}_{\alpha\beta} = \boldsymbol{B}_{\mathrm{RPB}}\left(\boldsymbol{x}^\alpha, \boldsymbol{x}^\beta \right) \text{.}
$$
---

## 3. Structural Properties

For the block mobility matrix $\mathbf{M}^{\mathrm{RPB}} \in \mathbb{R}^{3N \times 3N}$ with blocks $\mathbf{M}^{\mathrm{RPB}}_{\alpha\beta}$:

1. **Symmetry**: $\mathbf{M}^{\mathrm{RPB}}_{\alpha\beta} = (\mathbf{M}^{\mathrm{RPB}}_{\beta\alpha})^T$ — inherited from the symmetry of the Blake Green's function under exchange of source and field point (Lorentz reciprocity).
2. **No translational invariance along $x_3$**: blocks depend on $x_3^\alpha$ and $x_3^\beta$ separately, not only on $\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha$. This is the structural difference from free-space RPY.
3. **Translational invariance parallel to the wall**: blocks depend on $(x_1^\beta - x_1^\alpha, x_2^\beta - x_2^\alpha, x_3^\alpha, x_3^\beta)$ only.
4. **Far-from-wall limit**: as $x_3^\alpha, x_3^\beta \to \infty$ with $\boldsymbol{x}^\beta - \boldsymbol{x}^\alpha$ fixed, the image-system contributions vanish and
   $$
     \mathbf{M}^{\mathrm{RPB}}_{\alpha\beta} \to \mathbf{M}^{\mathrm{RPY}}_{\alpha\beta}.
   $$
   This limit is the canonical regression check — see backlog item A6.2.
5. **Positive semidefiniteness**: for blobs strictly inside the half-space ($x_3^\alpha > a$ for every $\alpha$),
   $$
     \mathbf{f}^T \mathbf{M}^{\mathrm{RPB}} \mathbf{f} \geq 0
   $$
   for any stacked force $\mathbf{f} \in \mathbb{R}^{3N}$.

---

## References

- [rpy.md](rpy.md) — Free-space RPY, the kernel without an image system; the far-from-wall limit of RPB.
- Blake, J. R. (1971). "A note on the image system for a stokeslet in a no-slip boundary." *Proc. Camb. Phil. Soc.* 70, 303-310.
- Wajnryb, E., Mizerski, K.A., Zuk, P.J., Szymczak, P., 2013. Generalization of the Rotne–Prager–Yamakawa mobility and shear disturbance tensors. Journal of Fluid Mechanics 731, R3. https://doi.org/10.1017/jfm.2013.402
- Swan, J.W., Brady, J.F., 2007. Simulation of hydrodynamically interacting particles near a no-slip boundary. Physics of Fluids 19, 113306. https://doi.org/10.1063/1.2803837
