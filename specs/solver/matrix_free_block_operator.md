# Matrix-Free Constrained Operator

## Linear Action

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

## Extensibility Constraint

The operator does not depend on a specific body class or mobility class. It uses only:

- A mobility-action.
- A kinematic-action and its adjoint.
- State and index metadata.
