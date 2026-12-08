# Rigid Body

This note is a summary of a rigid body, one of the types of constrained motion that we use. Let $\mathcal{M}$ be the material configuration and $\mathcal{S}$ the spatial configuration. We say that a solid $\Omega^s(0) \subseteq \mathcal{M}$ is a rigid body if its motion is of the form
$$
    \boldsymbol{\varphi}(\boldsymbol{X}, t) = \boldsymbol{R}(t) \boldsymbol{X} + \boldsymbol{x}_0(t) \quad \forall (\boldsymbol{X}, t) \in \Omega^s(0) \times \R_0^+ \text{,}
$$
where $\boldsymbol{R} : \R_0^+ \to SO(3)$ with $\boldsymbol{R}(0) = \boldsymbol{I}$ is the rotation and $\boldsymbol{x}_0 : \R_0^+ \to \mathcal{S}$ is the translation.

## 1. Phase Variables

- Spatial position of material reference point: $\boldsymbol{x}_{0} \in \mathbb{R}^3$.
- Orientation quaternion: $\boldsymbol{q} \in \mathbb{H}_1$. The rotation is given by the equivalent $SO(3)$ element.

The body phase state is $\boldsymbol{\psi} = (\boldsymbol{x}_{0}, \boldsymbol{q})$.

## 2. Phase Velocities

We write the phase velocities using spatial translational velocity and angular velocity:

$$
\dot{\boldsymbol{\psi}}_i = (\boldsymbol{v}_{0}, \boldsymbol{\omega}),
\quad
\boldsymbol{v}_{0}, \boldsymbol{\omega} \in \mathbb{R}^3.
$$

## 3. Kinematic Matrix

For material blob $\boldsymbol{X}^{\alpha}$ and its spatial position
$\boldsymbol{x}^{\alpha}$:

$$
\boldsymbol{v}^{\alpha}
=
\boldsymbol{v}_{0}
+
\boldsymbol{\omega} \times (\boldsymbol{x}^{\alpha} - \boldsymbol{x}_{0}).
$$

Hence each rigid-body block row of $\mathbf{K}$ is

$$
\mathbf{K}^{\alpha} = \begin{pmatrix} \mathbf{I}_3 & [\times(\boldsymbol{x}^{\alpha}-\boldsymbol{x}_{0})] \end{pmatrix}.
$$

## 4. Generalised Force

Generalised force is represented in the spatial configuration and corresponds to the total force, and the total torque about $\boldsymbol{x}_0$, that the blobs exert on the fluid:

$$
\mathbf{Q} = (\boldsymbol{F}, \boldsymbol{T}) \text{,}
$$
$$
\boldsymbol{F} = \sum_\alpha \boldsymbol{\lambda}^\alpha \, \text{and}
$$
$$
\boldsymbol{T} = \sum_\alpha (\boldsymbol{x}^{\alpha} - \boldsymbol{x}_{0}) \times \boldsymbol{\lambda}^\alpha \text{.}
$$
