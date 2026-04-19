# Matrix-Free Constrained Operator

## Linear System

Solve for blob forces and phase rates:

$$
\begin{pmatrix}
\mathbf{M} & -\mathbf{K} \\
-\mathbf{K}^T & \mathbf{0}
\end{pmatrix}
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\boldsymbol{\psi}}
\end{pmatrix}
=
\begin{pmatrix}
\mathbf{0} \\
-\mathbf{Q}
\end{pmatrix}.
$$

## Action API (Conceptual)

Given trial vector $(\mathbf{\Lambda},\dot{\boldsymbol{\psi}})$, compute:

1. $\mathbf{y}_1 = \mathbf{M}\mathbf{\Lambda} - \mathbf{K}\dot{\boldsymbol{\psi}}$.
2. $\mathbf{y}_2 = -\mathbf{K}^T\mathbf{\Lambda}$.

Return $(\mathbf{y}_1,\mathbf{y}_2)$ without assembling block matrices.

## Fidelity and Invariants

- Discrete power consistency check on solved state:
  $\mathbf{\Lambda}\cdot\mathbf{v} = \mathbf{Q}\cdot\dot{\boldsymbol{\psi}}$.
- Constraint residual norm and force-balance residual norm are both monitored.
- Dimension checks are hard errors, never silent reshapes.

## Extensibility Constraint

The operator does not depend on a specific body class or mobility class. It consumes only:

- A mobility-action provider.
- A kinematic-action provider and adjoint provider.
- State and index metadata.
