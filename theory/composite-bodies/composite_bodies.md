# Composite Bodies

Some bodies should be _composed_ of smaller bodies attached to each other. The main example of this is a ciliated swimmer, typically modelled as cilia (each with their own DOFs) attached to a rigid body. Composite bodies are not implemented yet; this note is their theory. Notation follows [theory/constrained_multiblob_method.md](../constrained_multiblob_method.md).

## 1. Parent and child

First, consider a *parent* body $\mathcal{M}_p$ with phase $\boldsymbol{\psi}_p$ and motion $\tilde{\boldsymbol{\varphi}}_p(\boldsymbol{X}, \boldsymbol{\psi}_p)$. Its kinematic tensor is $\boldsymbol{K}_p \coloneqq \frac{\partial \tilde{\boldsymbol{\varphi}}_p}{\partial \boldsymbol{\psi}_p}$. Now, we consider a *child* body $\mathcal{M}_c$ with respective phase, motion and kinematic tensor $\boldsymbol{\psi}_c$, $\tilde{\boldsymbol{\varphi}}_c$ and $\boldsymbol{K}_c$. What we want is to derive the kinematic relations for the dynamics of a body which is comprised of the parent body and the child body, where the child's movement is dependent on the parent's. In doing so we are saying that the composite body's phase is $\boldsymbol{\psi} = (\boldsymbol{\psi}_p, \boldsymbol{\psi}_c)$. To attach the child to the parent, we say that the composite body's reference configuration shares the frame of the parent's reference configuration (we embed $\mathcal{M}_p \subset \Omega^s(0)$), and in such a frame, the child is located at a position $\boldsymbol{X}_{pc}$ and oriented by $\boldsymbol{R}(\boldsymbol{q}_{pc}) \in SO(3)$ where $\boldsymbol{q}_{pc} \in \mathbb{H}_1$ is the quaternion representation of the rotation. Thus, the *local* child's frame $\mathcal{M}_c$ admits a mapping $\boldsymbol{\varphi}^p_c : \mathcal{M}_c \to \Omega^s(0)$ such that
$$
\boldsymbol{\varphi}^p_c(\boldsymbol{Y}) = \boldsymbol{X}_{pc} + \boldsymbol{R}(\boldsymbol{q}_{pc})\boldsymbol{Y} \text{.} \tag{48}
$$

For every $\boldsymbol{X}$ in the composite body $\Omega^s(0)$, it is either in the parent or the child. If it is in the parent, then
$$
\boldsymbol{V}(\boldsymbol{X}, \boldsymbol{\psi}) = \boldsymbol{K}_p(\boldsymbol{X}, \boldsymbol{\psi}_p)\dot{\boldsymbol{\psi}}_p \text{.} \tag{49}
$$
If $\boldsymbol{X}$ is in the child with respective $\boldsymbol{Y} \in \mathcal{M}_c$, then its position is
$$
\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) = \tilde{\boldsymbol{\varphi}}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p) + \boldsymbol{R}(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p))\boldsymbol{R}(\boldsymbol{q}_{pc})\tilde{\boldsymbol{\varphi}}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c) \tag{50}
$$
where $\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p) \in \mathbb{H}_1$ is the local reorientation at $\boldsymbol{X}_{pc}$ in the parent frame. Thus, its velocity is
$$
\begin{aligned}
\boldsymbol{V}(\boldsymbol{X}, \boldsymbol{\psi}) = {} & \boldsymbol{K}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p)\dot{\boldsymbol{\psi}}_p + \left(\frac{\partial \boldsymbol{R}(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p))}{\partial \boldsymbol{\psi}_p}\dot{\boldsymbol{\psi}}_p\right)\boldsymbol{R}(\boldsymbol{q}_{pc})\tilde{\boldsymbol{\varphi}}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c) \\
& + \boldsymbol{R}(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p))\boldsymbol{R}(\boldsymbol{q}_{pc})\boldsymbol{K}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c)\dot{\boldsymbol{\psi}}_c \text{.}
\end{aligned} \tag{51}
$$
The previous expression is still linear in $\dot{\boldsymbol{\psi}}_p$ and $\dot{\boldsymbol{\psi}}_c$. Let
$$
P_{p,ij}\left(\boldsymbol{Y}; \boldsymbol{X}_{pc}, \boldsymbol{\psi}_p, \boldsymbol{q}_{pc}, \boldsymbol{\psi}_c\right) \coloneqq \sum_{k,l=1}^{3} \frac{\partial R_{ik}\left(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p)\right)}{\partial \psi_{p,j}} \, R_{kl}(\boldsymbol{q}_{pc}) \, \tilde{\varphi}_{c,l}(\boldsymbol{Y}, \boldsymbol{\psi}_c) \text{,} \tag{52}
$$
where, on orientation coordinates, $\partial/\partial\psi_{p,j}$ is the derivative along the $j$-th generator of the trivialisation that defines $\dot{\boldsymbol{\psi}}_p$, so the full kinematic tensor is then
$$
\boldsymbol{V}(\boldsymbol{X}, \boldsymbol{\psi}) = \begin{pmatrix} \underbrace{\boldsymbol{K}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p) + \boldsymbol{P}_p(\boldsymbol{Y}; \boldsymbol{X}_{pc}, \boldsymbol{\psi}_p, \boldsymbol{q}_{pc}, \boldsymbol{\psi}_c)}_{\boldsymbol{K}_{pp}(\boldsymbol{Y}; \boldsymbol{X}_{pc}, \boldsymbol{\psi}_p, \boldsymbol{q}_{pc}, \boldsymbol{\psi}_c)} & \boldsymbol{R}(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p))\boldsymbol{R}(\boldsymbol{q}_{pc})\boldsymbol{K}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c) \end{pmatrix} \begin{pmatrix} \dot{\boldsymbol{\psi}}_p \\ \dot{\boldsymbol{\psi}}_c \end{pmatrix} \text{.} \tag{53}
$$
By separately treating the parent and child's material, this is succinctly written as the actual composite body's kinematic relationship
$$
\underbrace{\begin{pmatrix} \boldsymbol{V}(\boldsymbol{X}_p, \boldsymbol{\psi}) \\ \boldsymbol{V}(\boldsymbol{X}_c, \boldsymbol{\psi}) \end{pmatrix}}_{\boldsymbol{V}} = \underbrace{\begin{pmatrix} \boldsymbol{K}_p(\boldsymbol{X}_p, \boldsymbol{\psi}_p) & \boldsymbol{0} \\ \boldsymbol{K}_{pp}(\boldsymbol{Y}; \boldsymbol{X}_{pc}, \boldsymbol{\psi}_p, \boldsymbol{q}_{pc}, \boldsymbol{\psi}_c) & \boldsymbol{R}(\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p))\boldsymbol{R}(\boldsymbol{q}_{pc})\boldsymbol{K}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c) \end{pmatrix}}_{\boldsymbol{K}} \underbrace{\begin{pmatrix} \dot{\boldsymbol{\psi}}_p \\ \dot{\boldsymbol{\psi}}_c \end{pmatrix}}_{\dot{\boldsymbol{\psi}}} \text{.} \tag{54}
$$
In the process of discretisation, the above decomposition will always occur in principle, and thus we know that discretising the lower triangular kinematic tensor gives the correct discretisation of the composite body's kinematic tensor. Note that this can be inductively done to create arbitrary composite bodies. As another consequence, this allows for arbitrary suspensions in Stokes flow: any free-floating dynamical body can be thought of as a composite body of a rigid parent with a single (or no) blob(s) composed with the actual body being simulated.

## 2. Example: a rigid body with cilia

Let the parent be the rigid body of [theory/constrained_multiblob_method.md](../constrained_multiblob_method.md) §1.1, with $\boldsymbol{\psi}_p = (\boldsymbol{x}_0, \boldsymbol{q})$, $\tilde{\boldsymbol{\varphi}}_p(\boldsymbol{X}, \boldsymbol{\psi}_p) = \boldsymbol{x}_0 + \boldsymbol{R}(\boldsymbol{q})\boldsymbol{X}$ and phase velocity $\dot{\boldsymbol{\psi}}_p = (\boldsymbol{v}_0, \boldsymbol{\omega})$, $\boldsymbol{\omega}$ in the spatial frame, so that
$$
\boldsymbol{K}_p(\boldsymbol{X}, \boldsymbol{\psi}_p) = \begin{pmatrix} \boldsymbol{I} & \left[\times \boldsymbol{R}(\boldsymbol{q})\boldsymbol{X}\right] \end{pmatrix} \text{.}
$$
A rigid body rotates all its points alike, so $\boldsymbol{q}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p) = \boldsymbol{q}$. Let each child be a cilium with phase $\boldsymbol{\psi}_c$ and motion $\tilde{\boldsymbol{\varphi}}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c)$ in its own frame (for the Fourier-type beat, $\boldsymbol{Y} = \tilde{s}$ and $\tilde{\boldsymbol{\varphi}}_c = L\hat{\boldsymbol{\xi}}(\tilde{s}, \psi)$, [theory/cilia/fourier_beat_cilium.md](../cilia/fourier_beat_cilium.md) §1), attached at $\boldsymbol{X}_{pc}$ with orientation $\boldsymbol{q}_{pc}$.

Since $\boldsymbol{\omega}$ is spatial, $\left(\frac{\partial \boldsymbol{R}(\boldsymbol{q})}{\partial \boldsymbol{\psi}_p}\dot{\boldsymbol{\psi}}_p\right)\boldsymbol{u} = \boldsymbol{\omega} \times \boldsymbol{R}(\boldsymbol{q})\boldsymbol{u}$ for every $\boldsymbol{u}$, and (52) is
$$
\boldsymbol{P}_p = \begin{pmatrix} \boldsymbol{0} & \left[\times \boldsymbol{R}(\boldsymbol{q})\boldsymbol{R}(\boldsymbol{q}_{pc})\tilde{\boldsymbol{\varphi}}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c)\right] \end{pmatrix} \text{.}
$$
By (50), $\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) - \boldsymbol{x}_0 = \boldsymbol{R}(\boldsymbol{q})\boldsymbol{X}_{pc} + \boldsymbol{R}(\boldsymbol{q})\boldsymbol{R}(\boldsymbol{q}_{pc})\tilde{\boldsymbol{\varphi}}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c)$, and $[\times\,\cdot\,]$ is linear, so
$$
\boldsymbol{K}_{pp} = \boldsymbol{K}_p(\boldsymbol{X}_{pc}, \boldsymbol{\psi}_p) + \boldsymbol{P}_p = \begin{pmatrix} \boldsymbol{I} & \left[\times\left(\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) - \boldsymbol{x}_0\right)\right] \end{pmatrix} \text{:}
$$
the rigid body's own kinematic tensor, evaluated at the cilium point's current position. The composite kinematic tensor (54) is therefore
$$
\boldsymbol{K} = \begin{pmatrix} \boldsymbol{I} & \left[\times\left(\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}_p, \boldsymbol{\psi}) - \boldsymbol{x}_0\right)\right] & \boldsymbol{0} \\ \boldsymbol{I} & \left[\times\left(\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}_c, \boldsymbol{\psi}) - \boldsymbol{x}_0\right)\right] & \boldsymbol{R}(\boldsymbol{q})\boldsymbol{R}(\boldsymbol{q}_{pc})\boldsymbol{K}_c(\boldsymbol{Y}, \boldsymbol{\psi}_c) \end{pmatrix} \text{,}
$$
with one child column block per cilium. Its parent columns are the rigid body's own kinematic tensor applied to every blob, and its adjoint gives the parent the total force, and the total torque about $\boldsymbol{x}_0$, that the body and all its cilia exert on the fluid ([theory/constrained_multiblob_method.md](../constrained_multiblob_method.md) §1.3).

## References

- H. Su, T. A. Westwood, and E. E. Keaveny. Emergent coordination and propulsion of a model spherical ciliate. arXiv:2607.12436, 2026. Transcribed from the bibliography of the late-stage review this note is adapted from.
- [theory/constrained_multiblob_method.md](../constrained_multiblob_method.md) §1.1, §1.3, §2 — motion, kinematic tensor, generalised force, saddle-point system.
- [theory/cilia/fourier_beat_cilium.md](../cilia/fourier_beat_cilium.md) §1–§2 — the cilium used as the child.
