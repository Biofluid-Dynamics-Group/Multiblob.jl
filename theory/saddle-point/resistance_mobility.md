# Resistance, Mobility, and Mixed Problems

This note elaborates on the discrete saddle-point system introduced in the multiblob method description. Specifically, it details how the system is partitioned and solved depending on which degrees of freedom (DOFs) are prescribed and which are unknown.

Recall the core discrete saddle-point system:
$$
\begin{pmatrix}
  \mathbf{M} & -\mathbf{K} \\
  -\mathbf{K}^T & \mathbf{0}
\end{pmatrix} \begin{pmatrix}
  \mathbf{\Lambda} \\ \dot{\mathbf{\psi}}
\end{pmatrix} = \begin{pmatrix}
  \mathbf{0} \\ -\mathbf{Q}
\end{pmatrix} \text{.}
$$
Here, $\mathbf{M}$ is the grand mobility matrix, $\mathbf{K}$ is the grand kinematic matrix, $\mathbf{\Lambda}$ contains the forces the blobs exert on the fluid, $\dot{\mathbf{\psi}}$ contains the phase velocities (kinematic DOFs), and $\mathbf{Q}$ contains the generalised forces.

For every phase variable, we must prescribe either its velocity $\dot{\psi}_k$ or its corresponding generalised force $Q_k$. We categorise the global problem into three cases based on these prescriptions.

---

## 1. The Mobility Problem (Prescribed Forces)

In the pure mobility problem, all generalised forces $\mathbf{Q}$ are known (prescribed), and all phase velocities $\dot{\mathbf{\psi}}$ are unknown. This represents bodies driven by prescribed internal forcing.

The system remains exactly as the base formulation:
$$
\begin{pmatrix}
  \mathbf{M} & -\mathbf{K} \\
  -\mathbf{K}^T & \mathbf{0}
\end{pmatrix} \begin{pmatrix}
  \mathbf{\Lambda} \\ \dot{\mathbf{\psi}}
\end{pmatrix} = \begin{pmatrix}
  \mathbf{0} \\ -\mathbf{Q}
\end{pmatrix} \text{.}
$$

We solve this system directly for the unknown blob forces $\mathbf{\Lambda}$ and phase velocities $\dot{\mathbf{\psi}}$. 

---

## 2. The Resistance Problem (Prescribed Velocities)

In the pure resistance problem, all phase velocities $\dot{\mathbf{\psi}}$ are known (prescribed), and all generalised forces $\mathbf{Q}$ are unknown. This represents bodies whose kinematics are fully determined, and we wish to find the hydrodynamic and generalised forces required to sustain that motion.

Because $\dot{\mathbf{\psi}}$ is known, the top block row of the saddle-point system becomes an equation for $\mathbf{\Lambda}$:
$$
  \mathbf{M} \mathbf{\Lambda} - \mathbf{K} \dot{\mathbf{\psi}} = \mathbf{0} \implies \mathbf{M} \mathbf{\Lambda} = \mathbf{K} \dot{\mathbf{\psi}} \text{.}
$$

Since the mobility matrix $\mathbf{M}$ is symmetric positive-definite (SPD), we can solve this linear system iteratively for the unknown blob forces $\mathbf{\Lambda}$.

Once $\mathbf{\Lambda}$ is found, the unknown generalised forces $\mathbf{Q}$ are computed directly via the second block row (the adjoint kinematic relation):
$$
  \mathbf{Q} = \mathbf{K}^T \mathbf{\Lambda} \text{.}
$$

---

## 3. The Mixed Problem

A composite body or multiple bodies might have prescribed generalised forces in some variables but prescribed phase velocities in others. Our canonical example is a ciliated swimmer that is held fixed: its cilia are driven by generalised forces but the rigid body of the swimmer is held fixed with prescribed zero linear and angular velocity.

Let us partition the degrees of freedom into two sets:
- **Unknown dynamics ($u$)**: DOFs where the generalised force $\mathbf{Q}_u$ is known, and $\dot{\mathbf{\psi}}_u$ is unknown. Let $d_u$ be the number of these DOFs.
- **Known dynamics ($k$)**: DOFs where the phase velocity $\dot{\mathbf{\psi}}_k$ is known, and $\mathbf{Q}_k$ is unknown. Let $d_k$ be the number of these DOFs.

We formalise this partition by introducing projection matrices $\mathbf{P}_u \in \mathbb{R}^{d_u \times d}$ and $\mathbf{P}_k \in \mathbb{R}^{d_k \times d}$ (where $d = d_u + d_k$ is the total dimension of the phase). These matrices act as boolean selectors mapping the global $d$-dimensional space to the reduced subspaces. Each row contains exactly one $1$ at the column index corresponding to the DOF belonging to that set, and $0$ otherwise. 

They logically satisfy $\mathbf{P}_u \mathbf{P}_u^T = \mathbf{I}_{d_u}$, $\mathbf{P}_k \mathbf{P}_k^T = \mathbf{I}_{d_k}$, $\mathbf{P}_u \mathbf{P}_k^T = \mathbf{0}$, and $\mathbf{P}_u^T \mathbf{P}_u + \mathbf{P}_k^T \mathbf{P}_k = \mathbf{I}_d$. The sub-vectors are extracted by projection:
$$
  \dot{\mathbf{\psi}}_u = \mathbf{P}_u \dot{\mathbf{\psi}} \text{,} \quad \mathbf{Q}_u = \mathbf{P}_u \mathbf{Q}
$$
and the full vectors decompose as:
$$
  \dot{\mathbf{\psi}} = \mathbf{P}_u^T \dot{\mathbf{\psi}}_u + \mathbf{P}_k^T \dot{\mathbf{\psi}}_k \text{,} \quad
  \mathbf{Q} = \mathbf{P}_u^T \mathbf{Q}_u + \mathbf{P}_k^T \mathbf{Q}_k \text{.}
$$
We then define the partitioned kinematic blocks by restricting the columns of the grand kinematic matrix $\mathbf{K}$:
$$
  \mathbf{K}_u = \mathbf{K} \mathbf{P}_u^T \text{,} \quad \mathbf{K}_k = \mathbf{K} \mathbf{P}_k^T \text{.}
$$

Expanding the top row of the saddle-point system yields:
$$
  \mathbf{M} \mathbf{\Lambda} - \mathbf{K}_u \dot{\mathbf{\psi}}_u - \mathbf{K}_k \dot{\mathbf{\psi}}_k = \mathbf{0} \text{.}
$$
Since $\dot{\mathbf{\psi}}_k$ is known, we move this term to the right-hand side. We also apply $\mathbf{P}_u$ to the second block row, leaving only the equations for the known forces $-\mathbf{Q}_u$. The saddle-point system for the unknowns $(\mathbf{\Lambda}, \dot{\mathbf{\psi}}_u)$ becomes:
$$
\begin{pmatrix}
  \mathbf{M} & -\mathbf{K}_u \\
  -\mathbf{K}_u^T & \mathbf{0}
\end{pmatrix} \begin{pmatrix}
  \mathbf{\Lambda} \\ \dot{\mathbf{\psi}}_u
\end{pmatrix} = \begin{pmatrix}
  \mathbf{K}_k \dot{\mathbf{\psi}}_k \\ -\mathbf{Q}_u
\end{pmatrix} \text{.}
$$

This reduced saddle-point system is solved iteratively to find the blob forces $\mathbf{\Lambda}$ and the unknown phase velocities $\dot{\mathbf{\psi}}_u$. 

Finally, the unknown generalised forces $\mathbf{Q}_k$ required to maintain the prescribed known velocities are recovered by projecting the remaining block row of the original system:
$$
  \mathbf{Q}_k = \mathbf{K}_k^T \mathbf{\Lambda} \text{.}
$$
This is the total generalised force on the known DOFs. Since $\mathbf{K}^T\mathbf{\Lambda} = \boldsymbol{Q}_{\text{active}} + \boldsymbol{Q}_{\text{elastic}}$ (`theory/constrained_multiblob_method.md` §2), the active forcing that sustains the prescribed motion is
$$
  \boldsymbol{Q}_{\text{active},k} = \mathbf{K}_k^T \mathbf{\Lambda} - \boldsymbol{Q}_{\text{elastic},k} \text{.}
$$
