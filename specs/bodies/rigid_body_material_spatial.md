# Rigid Body: Material and Spatial Contract

## Phase Variables

For body $i$:

- Spatial position of material reference point: $\boldsymbol{x}_{0,i} \in \mathbb{R}^3$.
- Orientation quaternion: $\boldsymbol{q}_i \in \mathbb{H}_1$.

The body phase state is $\boldsymbol{\psi}_i = (\boldsymbol{x}_{0,i}, \boldsymbol{q}_i)$.

## Phase Rates

Generalized velocity uses spatial translational velocity and angular velocity:

$$
\dot{\boldsymbol{\psi}}_i = (\boldsymbol{v}_{0,i}, \boldsymbol{\omega}_i),
\quad
\boldsymbol{v}_{0,i}, \boldsymbol{\omega}_i \in \mathbb{R}^3.
$$

## Kinematic Map

For blob material coordinate $\boldsymbol{X}_i^{\alpha}$ and current spatial coordinate
$\boldsymbol{x}_i^{\alpha}$:

$$
\boldsymbol{v}_i^{\alpha}
=
\boldsymbol{v}_{0,i}
+
\boldsymbol{\omega}_i \times (\boldsymbol{x}_i^{\alpha} - \boldsymbol{x}_{0,i}).
$$

Hence each rigid-body block row of $\mathbf{K}_i$ is

$$
\mathbf{K}_{i}^{\alpha} = \begin{pmatrix} \mathbf{I}_3 & [\times(\boldsymbol{x}_i^{\alpha}-\boldsymbol{x}_{0,i})] \end{pmatrix}.
$$

## Generalized Force Convention

Generalized force is represented in material configuration:

$$
\mathbf{Q}_i^{\text{mat}} = (\boldsymbol{F}_i^{\text{mat}}, \boldsymbol{T}_i^{\text{mat}}).
$$

The rigid-body constrained solve uses the spatial-frame operator but consumes and returns
generalized force components through explicit material-to-spatial mapping rules provided
by quaternion theory notes.

## Open Theory Dependency (Blocking)

The exact map between material and spatial torque/rotation-rate representations must be
fixed by `theory/quaternions/` before implementation. Required decisions:

- Left or right quaternion action convention.
- Material vs spatial angular velocity embedding in quaternion derivative.
- Normalization policy and local truncation error implications.

## Required Tests

- Pure translation case: $\boldsymbol{\omega}=\boldsymbol{0}$ gives equal blob velocities.
- Pure rotation case: $\boldsymbol{v}_0=\boldsymbol{0}$ gives rigid rotational field.
- Adjoint consistency: $\langle \mathbf{K}\dot{\boldsymbol{\psi}}, \mathbf{\Lambda} \rangle =
  \langle \dot{\boldsymbol{\psi}}, \mathbf{K}^{T}\mathbf{\Lambda} \rangle$.
- Quaternion norm remains within tolerance after each accepted step.
