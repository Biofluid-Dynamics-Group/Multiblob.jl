# Bead-Spring Dumbbell

This note is a summary of a bead-spring dumbbell, one of the types of constrained motion that we use, and the first with an elastic energy. A bead-spring dumbbell consists of two beads of hydrodynamic radius $a$ joined by a massless linear spring with spring constant $k > 0$ and resting length $l_0 > 0$. The spatial positions of the bead centres $\boldsymbol{x}_1, \boldsymbol{x}_2 \in \mathcal{S}$ are related by
$$
    \boldsymbol{x}_2 = \boldsymbol{x}_1 + l \, \boldsymbol{e}(\boldsymbol{q}) \text{,}
$$
where $l > 0$ is the current spring length and $\boldsymbol{e}(\boldsymbol{q}) = \boldsymbol{R}(\boldsymbol{q}) \hat{\boldsymbol{e}}$ is the unit direction from the first bead to the second, with $\boldsymbol{q} \in \mathbb{H}_1$ a unit quaternion acting on the fixed reference direction $\hat{\boldsymbol{e}} = \hat{\boldsymbol{x}} = \boldsymbol{e}_1$. This is the dumbbell example of `theory/constrained_multiblob_method.md` §1.1.

## 1. Phase Variables

- Spatial position of the first bead: $\boldsymbol{x}_1 \in \mathbb{R}^3$.
- Direction quaternion: $\boldsymbol{q} \in \mathbb{H}_1$. The direction is given by $\boldsymbol{e}(\boldsymbol{q}) = \boldsymbol{R}(\boldsymbol{q}) \hat{\boldsymbol{e}}$.
- Spring length: $l > 0$.

The body phase state is $\boldsymbol{\psi} = (\boldsymbol{x}_1, \boldsymbol{q}, l)$ — 8 state scalars, 6 independent dimensions.

## 2. Phase Velocities

We write the phase velocities using the first bead's spatial translational velocity, the spring's angular velocity about the first bead, and the spring length rate:

$$
\dot{\boldsymbol{\psi}} = (\boldsymbol{v}_1, \boldsymbol{\omega}, \dot{l}),
\quad
\boldsymbol{v}_1, \boldsymbol{\omega} \in \mathbb{R}^3, \quad \dot{l} \in \mathbb{R}.
$$

There are 7 phase velocity degrees of freedom. The quaternion evolves from $\boldsymbol{\omega}$ exactly as for a rigid body with the first bead as its centre — theory/quaternions/quaternion_time_integration.md §1 (exponential map).

## 3. Kinematic Matrix

Differentiating $\boldsymbol{x}_2 = \boldsymbol{x}_1 + l \boldsymbol{e}$ and using $\dot{\boldsymbol{e}} = \boldsymbol{\omega} \times \boldsymbol{e}$:

$$
\boldsymbol{v}^1 = \boldsymbol{v}_1,
\qquad
\boldsymbol{v}^2 = \boldsymbol{v}_1 + l \, (\boldsymbol{\omega} \times \boldsymbol{e}) + \dot{l} \, \boldsymbol{e}.
$$

Hence the two block rows of $\mathbf{K}$ are

$$
\mathbf{K}^1 = \begin{pmatrix} \mathbf{I}_3 & \mathbf{0} & \mathbf{0} \end{pmatrix},
\qquad
\mathbf{K}^2 = \begin{pmatrix} \mathbf{I}_3 & l [\times \boldsymbol{e}] & \boldsymbol{e} \end{pmatrix},
$$

where $[\times \boldsymbol{e}] \boldsymbol{\omega} = \boldsymbol{\omega} \times \boldsymbol{e}$ — the convention of `theory/constrained_multiblob_method.md` §1.1.

## 4. Generalised Force

With the forces $\boldsymbol{\lambda}^1, \boldsymbol{\lambda}^2$ that the two beads exert on the fluid, the adjoint map $\mathbf{Q} = \mathbf{K}^T \mathbf{\Lambda}$ gives

$$
\boldsymbol{Q}_1 = \boldsymbol{\lambda}^1 + \boldsymbol{\lambda}^2,
\qquad
\boldsymbol{Q}_2 = l \, \boldsymbol{e} \times \boldsymbol{\lambda}^2,
\qquad
Q_3 = \boldsymbol{e} \cdot \boldsymbol{\lambda}^2,
$$

using $(l [\times \boldsymbol{e}])^T \boldsymbol{\lambda}^2 = l [\boldsymbol{e} \times] \boldsymbol{\lambda}^2 = l \, \boldsymbol{e} \times \boldsymbol{\lambda}^2$. These are the discrete counterparts of the boundary integrals in `theory/constrained_multiblob_method.md` §1.3 (dumbbell example).

## 5. Elastic Energy

The spring stores the elastic energy

$$
W(\boldsymbol{\psi}) = \frac{1}{2} k (l - l_0)^2 \text{,}
$$

which depends on the phase only through $l$. The elastic generalised force is therefore

$$
\boldsymbol{Q}_{\text{elastic}} = -\frac{\partial W}{\partial \boldsymbol{\psi}} = \left(\boldsymbol{0}, \boldsymbol{0}, -k (l - l_0)\right) \text{,}
$$

and the generalised force balance of `theory/constrained_multiblob_method.md` §1.3 reads

$$
\mathbf{K}^T \mathbf{\Lambda} = \boldsymbol{Q} = \boldsymbol{Q}_{\text{active}} + \boldsymbol{Q}_{\text{elastic}} \text{.}
$$

A stretched spring ($l > l_0$) with no active forcing yields $\boldsymbol{\lambda}^2 = -k(l - l_0)\boldsymbol{e}$ (see §7): the beads pull together, as they must.

## 6. Null Direction and Gauge

The parameterisation carries one redundant rotational degree of freedom: spin about the axis $\boldsymbol{e}$. Since $[\times \boldsymbol{e}] \boldsymbol{e} = \boldsymbol{e} \times \boldsymbol{e} = \boldsymbol{0}$, the kinematic matrix annihilates the direction

$$
\boldsymbol{n} = (\boldsymbol{0}, \boldsymbol{e}, 0), \qquad \mathbf{K} \boldsymbol{n} = \boldsymbol{0},
$$

so $\mathbf{K}$ (6×7) has rank 6 and $\mathbf{K}^T\mathbf{K}$ has a structural zero singular value. The same holds for any body whose blobs are collinear with its rotation axis (e.g. a rigid rod of collinear blobs).

This redundancy is handled implicitly by the formulation; no gauge fixing is required:

1. **Unobservability.** Blob positions depend on $\boldsymbol{q}$ only through $\boldsymbol{e}(\boldsymbol{q})$; the spin component of $\boldsymbol{\omega}$ moves no blob and enters no hydrodynamic quantity.
2. **The adjoint never produces spin torque.** $\boldsymbol{Q}_2 = l \boldsymbol{e} \times \boldsymbol{\lambda}^2$ is orthogonal to $\boldsymbol{e}$ identically, so the conjugate force along $\boldsymbol{n}$ vanishes for every $\mathbf{\Lambda}$.
3. **Solvability.** The saddle-point system (`theory/saddle-point/resistance_mobility.md` §3) remains consistent provided the *prescribed* active torque satisfies $\boldsymbol{e} \cdot \boldsymbol{\tau}_{\text{active}} = 0$; the zero prescription always does. Under that condition the singular symmetric system is consistent, and a Krylov solve started from an initial guess with zero spin component keeps the spin component of the solution at zero: the Krylov space generated from a residual in the operator's range stays in the range.
4. **Discrete drift is a gauge artifact.** Across timesteps the solved $\boldsymbol{\omega}$ acquires only round-off spin plus an $O(\Delta t^2)$-per-step geometric term from the rotation of $\boldsymbol{e}$ between solves (the first-order term is a triple product with a repeated vector and cancels). Over a run this leaves an $O(T \Delta t)$ axial-spin offset in the stored quaternion only — unobservable, and vanishing under timestep refinement.

The quaternion trajectory is therefore defined up to the spin gauge; any two trajectories differing by spin about $\boldsymbol{e}$ describe the same physical motion.

## 7. Closed-Form Relaxation (validation target)

Consider a dumbbell in free space with no active forcing ($\boldsymbol{Q}_{\text{active}} = \boldsymbol{0}$, all degrees of freedom governed by the force balance). The balance $\mathbf{K}^T \mathbf{\Lambda} = \boldsymbol{Q}_{\text{elastic}}$ determines the blob forces exactly:

$$
\boldsymbol{\lambda}^1 + \boldsymbol{\lambda}^2 = \boldsymbol{0}, \qquad
l \boldsymbol{e} \times \boldsymbol{\lambda}^2 = \boldsymbol{0}, \qquad
\boldsymbol{e} \cdot \boldsymbol{\lambda}^2 = -k(l - l_0)
$$

$$
\implies \quad \boldsymbol{\lambda}^2 = -k (l - l_0) \, \boldsymbol{e}, \qquad \boldsymbol{\lambda}^1 = -\boldsymbol{\lambda}^2 \text{.}
$$

With the free-space RPY mobility (`theory/mobility/rpy.md` §2) and equal bead radii, $\boldsymbol{M}^{11} = \boldsymbol{M}^{22}$ and $\boldsymbol{M}^{12} = \boldsymbol{M}^{21}$, so the bead velocities are

$$
\boldsymbol{v}^1 = (\boldsymbol{M}^{12} - \boldsymbol{M}^{11}) \boldsymbol{\lambda}^2 = -\boldsymbol{v}^2 \text{:}
$$

the midpoint is stationary. Because the pair separation lies along $\boldsymbol{e}$, the RPY cross-mobility is axisymmetric about $\boldsymbol{e}$ and $\boldsymbol{M}^{12}\boldsymbol{e} \parallel \boldsymbol{e}$, so $\boldsymbol{v}^2 - \boldsymbol{v}^1 \parallel \boldsymbol{e}$: the direction $\boldsymbol{e}$ is constant and $\boldsymbol{\omega} = \boldsymbol{0}$ (up to the §6 gauge). The only evolving coordinate is the length:

$$
\dot{l} = \boldsymbol{e} \cdot (\boldsymbol{v}^2 - \boldsymbol{v}^1)
        = -2 k (l - l_0) \left( \mu_{\text{self}} - \mu_{\parallel}(l) \right) \text{,}
$$

where $\mu_{\text{self}} = 1/(6 \pi \mu a)$ is the self-mobility (`theory/mobility/rpy.md` §2.1) and $\mu_{\parallel}(l) = \boldsymbol{e} \cdot \boldsymbol{M}^{12}(l \boldsymbol{e}) \, \boldsymbol{e}$ is the parallel component of the RPY cross-mobility at separation $l$ (`theory/mobility/rpy.md` §2.2). Since the RPY mobility is positive definite, $\mu_{\text{self}} > \mu_{\parallel}(l)$ and the spring relaxes monotonically to $l_0$. This scalar ODE is the analytic regression target for the discrete implementation.

## 8. As a composite body

The dumbbell is a composite body ([theory/composite-bodies/composite_bodies.md](../composite-bodies/composite_bodies.md)) of a rigid parent and a *bead spring* child. The parent is a rigid body whose single blob, the first bead, sits at its reference point: $\boldsymbol{\psi}_p = (\boldsymbol{x}_1, \boldsymbol{q})$. The child carries the second bead on the spring: $\boldsymbol{\psi}_c = l$, $\tilde{\boldsymbol{\varphi}}_c = l\hat{\boldsymbol{e}}$ and $\boldsymbol{K}_c = \hat{\boldsymbol{e}}$, with the elastic energy $W$ of §5. With $\boldsymbol{X}_{pc} = \boldsymbol{0}$ and $\boldsymbol{q}_{pc} = 1$, the composite kinematic tensor (54) has the block rows of §3: the parent block at the second bead is the rigid-body kinematic tensor at $\boldsymbol{x}_2$, $\begin{pmatrix} \mathbf{I}_3 & l[\times \boldsymbol{e}] \end{pmatrix}$, and the child block is $\boldsymbol{R}(\boldsymbol{q})\hat{\boldsymbol{e}} = \boldsymbol{e}$.
