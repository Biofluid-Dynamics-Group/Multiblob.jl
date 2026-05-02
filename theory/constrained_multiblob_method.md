# Multiblob Method with Constrained Motion

This note is a brief introduction to the fluid-structure interaction scenario that we model and approximate using this codebase. It concerns scenarios where the motion of the solids is determined by Lagrangian mechanics and the fluid motion is determined by the Stokes equation. Section 2 deals with the actual discretisation and how we use **blobs**.

In the continuum, we try to abide by the convention that capital letters correspond to material configuration objects and lowercase letters correspond to spatial configuration objects. We let $\mathcal{M} \subset \R^3$ be the material configuration and $\mathcal{S} \subset \R^3$ be the spatial configuration.

---

## 1. Problem Statement

We want an efficient solver for the dynamics of solid bodies in a Stokesian fluid. Our models use constrained motion (finite degrees of freedom).

### 1.1 Lagrangian mechanics for the solids

We use constrained motion to model the movement of solids. That is, the solid is considered as a body $\Omega^s(0) \subset \mathcal{M}$ that moves into a configuration $\Omega^s(t) \subset \mathcal{S}$ on time $t \geq 0$. We know a motion function $\tilde{\boldsymbol{\varphi}}$ such that all particles $\boldsymbol{X} \in \Omega^s(0)$ can be mapped to their positions $\boldsymbol{\varphi}_t(\boldsymbol{X}) \in \mathcal{S}$ at time $t$ via
$$
  \boldsymbol{\varphi}_t(\boldsymbol{X}) = \tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}(t))  \text{,}
$$
where $\boldsymbol{\psi}$ is their phase, defined on a finite-dimensional phase space $\boldsymbol{\Psi}$. We define a type of solid via their phase and motion function.

The Lagrangian velocities of the solids can then be written as
$$
  \boldsymbol{V}(\boldsymbol{X}, t) = \boldsymbol{K}(\boldsymbol{X}, \boldsymbol{\psi}(t)) \dot{\boldsymbol{\psi}}(t)
$$
where
$$
  \boldsymbol{K} \coloneqq \frac{\partial \tilde{\boldsymbol{\varphi}}}{\partial \boldsymbol{\psi}}
$$
is called the kinematic tensor. We can therefore compute all velocities of the solid via the phase velocities $\dot{\boldsymbol{\psi}}$.

#### Example: A rigid body

For a rigid body, the phase encodes both the centre-of-mass position and the orientation. Concretely, we write $\boldsymbol{\psi}(t) = (\vec{x}_0(t), \boldsymbol{q}(t))$ where $\boldsymbol{x}_0(t) \in \mathcal{S}$ is the position of the centre of mass and $\boldsymbol{q}(t) \in \mathbb{H}_1$ is the orientation as a unit quaternion. The motion function is
$$
  \tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) = \boldsymbol{x}_0 + \boldsymbol{R}(\boldsymbol{q})\boldsymbol{X}
$$
where $\boldsymbol{R}(\boldsymbol{q}) \in SO(3)$ is the rotation corresponding to $\boldsymbol{q} \in \mathbb{H}_1$. If we write the phase velocity as $(\boldsymbol{v}_0, \boldsymbol{\omega})$ where $\boldsymbol{v}_0$ is the linear velocity of the centre of mass and $\boldsymbol{\omega}$ is the body's angular velocity, the kinematic tensor is
$$
  \boldsymbol{K}(\boldsymbol{X}, \boldsymbol{\psi}) = \begin{pmatrix}
        \boldsymbol{I} & \left[\times\left(\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) - \boldsymbol{x}_0 \right) \right]
    \end{pmatrix}
$$
where $[\times \cdot]$ denotes the skew-symmetric matrix representation of the cross product. The phase has 6 degrees of freedom (3 translational + 3 rotational).

#### Example: A bead-spring dumbbell

A bead-spring dumbbell consists of two beads with an effective radius connected by a massless spring. We choose the phase
$$
  \boldsymbol{\psi}(t) = (\boldsymbol{x}_0(t), \boldsymbol{q}(t), l(t))
$$
where $\boldsymbol{x}_0(t) \in \mathcal{S}$ is the current position of the centre of the first bead, $\boldsymbol{q}(t) \in \mathbb{H}_1$ is the unit quaternion that encodes the relative direction of the second bead with respect to the first, and $l(t) > 0$ is the current length of the spring.

There are only two possible particles in a bead-spring dumbbell (as opposed to a continuum body), the first bead $\boldsymbol{X}_1$ and the second bead $\boldsymbol{X}_2$. Their positions $\boldsymbol{x}_1$ and $\boldsymbol{x}_2$ are related by the equation
$$
  \boldsymbol{x}_2 = \boldsymbol{x}_1 + l \boldsymbol{e}(\boldsymbol{q}) \text{,}
$$
where $\boldsymbol{e}(\boldsymbol{q})$ is the unit direction encoded by the quaternion. If we write the phase velocity as $(\boldsymbol{v}_0, \boldsymbol{\omega}, \dot{l})$ where $\boldsymbol{v}_0$ is the first bead's linear velocity, $\boldsymbol{\omega}$ is the spring's angular velocity when considering the first bead as its centre and $\dot{l}$ is the rate of change of the spring length, then the kinematic tensor becomes
$$
  \boldsymbol{K} = \begin{pmatrix}
    \boldsymbol{I} & \boldsymbol{0} & \boldsymbol{0} \\
    \boldsymbol{I} & l [\times \boldsymbol{e}]^T & \boldsymbol{e}
  \end{pmatrix} \text{.}
$$

### 1.2 Stokes equation for the fluid and viscous dissipation

We consider a domain $\Omega \subset \mathcal{S}$ that is split into a fluid domain $\Omega^f(t)$ and a solid domain $\Omega^s(t)$ where the fluid domain is dependent on time as well as the solid displaces fluid. The fluid is considered to be Newtonian with zero Reynolds number, and we introduce a no-slip condition at all solid boundaries.

If we consider all energy exchanges to occur on the fluid-structure interface $\Gamma(t) = \partial\Omega^s(t) \cap \partial \Omega^f(t)$, then the system's rate of change of energy is well-defined as
$$\begin{align*}
  \mathcal{R} &= \int_{\Gamma} \boldsymbol{u} \cdot -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}\boldsymbol{x}
  &= \int_{\Gamma} \boldsymbol{K}\dot{\boldsymbol{\psi}} \cdot -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}\boldsymbol{x}
  &= \dot{\boldsymbol{\psi}} \cdot \boldsymbol{K}^T \left(-\boldsymbol{\sigma} \boldsymbol{n}\right)
\end{align*}$$
with $\boldsymbol{u}$ the fluid's velocity, $\boldsymbol{\sigma}$ the fluid's Cauchy stress tensor and $\boldsymbol{n}$ the fluid's outward unit normal at the boundary. Note that the last equation does not have an integral as we passed from an inner product in the vector-valued function space $\boldsymbol{L}^2(\Gamma(t))$ to an inner product in the finite dimensional tangent phase space by a duality pairing. We can define a generalised force $\boldsymbol{Q}$ conjugate to the phase $\boldsymbol{\psi}$ as
$$
  \frac{\partial \mathcal{R}}{\partial \dot{\boldsymbol{\psi}}} = \boldsymbol{K}^T \left(-\boldsymbol{\sigma} \boldsymbol{n}\right) = \boldsymbol{Q} \text{.}
$$
We also note that the adjoint kinematic tensor $\boldsymbol{K}^T$ maps solid stress on the bondary $-\boldsymbol{\sigma} \boldsymbol{n}$ to the generalised force $\boldsymbol{Q}$ by definition.

#### Example: A rigid body

In the case of a rigid body, the generalised force collects the total force and the total torque. In detail, $\boldsymbol{Q} = (\boldsymbol{F}, \boldsymbol{T})$ where
$$
  \boldsymbol{F} \coloneqq \int_{\Gamma(t)} -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s
$$
and
$$
  \boldsymbol{T} \coloneqq \int_{\Gamma(t)} \boldsymbol{x} \times -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s \text{.}
$$

#### Example: A bead-spring dumbbell

Let $\Gamma_1(t)$ be the boundary of the first dumbbell and $\Gamma_2(t)$ the boundary of the second. Then its generalised force's first component is simply the total force,
$$
  \boldsymbol{Q}_1 = \int_{\Gamma_1(t)} -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s + \int_{\Gamma_2(t)} -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s \text{.}
$$
The second component is the torque about the first bead, which can be written as
$$
  \boldsymbol{Q}_2 = 2 \boldsymbol{q}^{-1} \bullet \left(0, l\boldsymbol{e}(\boldsymbol{q})\times \int_{\Gamma_2(t)} -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s\right) \text{,}
$$
where $\bullet$ is the Hamilton product. The third component is simply the force on the second bead and the generalised force representation of the elastic spring force,
$$
  \boldsymbol{Q}_3 = \boldsymbol{e}(\boldsymbol{q}) \cdot \int_{\Gamma_2(t)} -\boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}s - k (l - l_0) \text{,}
$$
where $k > 0$ is the spring constant and $l_0 > 0$ is the spring's resting length.

### 1.3 The complete continuum setting

By linearity of the Stokes equations, there exists an SPD linear operator $\mathcal{M}(\boldsymbol{\psi})$ called _the generalised mobility tensor_ which maps the generalised forces to the phase velocities.

Thus, the problems that we will want to solve stem from the boundary-value problem
$$\begin{align*}
  -\mu \Delta \boldsymbol{u}(\boldsymbol{x}) + \nabla p(\boldsymbol{x}) = \boldsymbol{0} &\quad& \forall \boldsymbol{x} \in \Omega^f(t) \\
  \operatorname{div}(\boldsymbol{u})(\boldsymbol{x}) = \boldsymbol{0} &\quad& \forall \boldsymbol{x} \in \Omega^f(t) \\
  \boldsymbol{u}(\boldsymbol{x}) = \boldsymbol{K}\left(\boldsymbol{\varphi}_t^{-1}(\boldsymbol{x}), \boldsymbol{\psi}(t)\right) \dot{\boldsymbol{\psi}}(t) &\quad& \forall \boldsymbol{x} \in \Gamma(t)
\end{align*}$$
the dynamical system
$$
  \dot{\boldsymbol{\psi}} = \mathcal{M}(\boldsymbol{\psi}) \boldsymbol{Q} \text{,}
$$
and the relationship
$$
  \boldsymbol{Q} = \boldsymbol{K}^T \left( -\boldsymbol{\sigma} \boldsymbol{n} \right) \text{.}
$$

## 2. Multiblobs and the Discrete problem

The multiblob method discretises the solids in the fluid by representing them with a finite amount of **blobs**, which are considered to be spheres with a hydrodynamic radius $a$.

The radius represents their hydrodynamic importance and is not an actual size (the method allows spheres to intersect, in principle, although for computational reasons it should be avoided).

Consider a number $B$ of solids in the fluid, each one discretised with a number of blobs $N_{i}$ for $i = 1, \dots, B$. The spatial positions of the blobs in the $i$-th body are $\{\boldsymbol{x}_i^\alpha(t)\}_{\alpha = 1}^{N_i} \subset \mathbb{R}^3$. Their velocities will be represented by $\{\boldsymbol{v}_i^\alpha(t)\}_{\alpha = 1}^{N_i}$. We will treat the stress the fluid causes on the solid by integrating it on every blob, generating a hydrodynamic force which we list as $\{\boldsymbol{\lambda}_i^\alpha(t)\}_{\alpha = 1}^{N_i}$.

For each body, we can collect its positions in a vector and define its velocities,
$$
  \mathbf{x}_i(t) = \begin{pmatrix}
    \boldsymbol{x}_i^1(t) \\ \vdots \\ \boldsymbol{x}_i^{N_i}(t)
  \end{pmatrix} \text{,}
$$
and
$$
  \mathbf{v}_i(t) \coloneqq \frac{\mathrm{d} \mathbf{x}_i}{\mathrm{d} t} \text{.}
$$

We can do the same for the forces,
$$
  \mathbf{\Lambda}_i(t) = \begin{pmatrix}
    \boldsymbol{\lambda}_i^1(t) \\ \vdots \\ \boldsymbol{\lambda}_i^{N_i}(t)
  \end{pmatrix} \text{.}
$$

We can construct a kinematic matrix that represents the kinematic tensor of the $i$-th body by evaluating at the blob positions. It is defined block-wise as
$$
  \mathbf{K}_i = \begin{pmatrix}
    \boldsymbol{K} \left(\boldsymbol{\varphi}_t^{-1}(\boldsymbol{x}_i^1), \boldsymbol{\psi}(t) \right) \\
    \vdots \\
    \boldsymbol{K} \left(\boldsymbol{\varphi}_t^{-1}(\boldsymbol{x}_i^{N_i}), \boldsymbol{\psi}(t) \right)
  \end{pmatrix} \text{.}
$$

By stacking now for all bodies, we can talk about the grand kinematic matrix
$$
  \mathbf{K} = \begin{pmatrix}
    \mathbf{K}_1 & \dots & \mathbf{0} \\
    \vdots & \ddots & \vdots \\
    \mathbf{0} & \dots & \mathbf{K}_B
  \end{pmatrix}
$$
and, stacking the velocities and phase velocities,
$$
  \mathbf{v} = \begin{pmatrix}
    \mathbf{v}_1 \\ \vdots \\ \mathbf{v}_B
  \end{pmatrix} \quad \text{and} \quad \dot{\mathbf{\psi}} = \begin{pmatrix}
    \dot{\boldsymbol{\psi}_1} \\ \vdots \\ \dot{\boldsymbol{\psi}_B}
  \end{pmatrix} \text{,}
$$
we can state the kinematic relation
$$
  \mathbf{K} \dot{\mathbf{\psi}} = \mathbf{v} \text{.}
$$

For the mobility, we recognise that now the interactions between the parts of the solids are reduced to interactions between spherical particles. There is thus a mobility relation with a mobility matrix $\mathbf{M}$,
$$
  \mathbf{v} = \mathbf{M} \mathbf{\Lambda} \equiv \mathbf{v}_i = \mathbf{M}_{ij} \mathbf{\Lambda}_j
$$
where
$$
  \mathbf{\Lambda}_j \coloneqq \begin{pmatrix}
    \mathbf{\lambda}_j^1 \\ \vdots \\ \mathbf{\lambda}_j^{N_j}
  \end{pmatrix} \quad \text{and} \quad \mathbf{M}_{ij} = \begin{pmatrix}
    \boldsymbol{M}_{ij}^{11} & \cdots & \boldsymbol{M}_{ij}^{1 N_j} \\
      \vdots & \ddots & \vdots \\
      \boldsymbol{M}_{ij}^{N_i 1} & \cdots & \boldsymbol{M}_{ij}^{N_i N_j}
  \end{pmatrix}
$$
is the sub-mobility matrix between blobs in the $i$-th body and the $j$-th body and $\boldsymbol{M}_{ij}^{\alpha \beta}$ is the mobility tensor that gives the contribution of the force exerted by the $\beta$-th blob in the $j$-th body to the velocity of the $\alpha$-th blob in the $i$-th body.

The action of the mobility between two spherical particles depends on the domain, and can be approximated by different methods.

We get to the actual discrete saddle-point relationship that governs the time derivatives:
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

For each degree of freedom (phase variable), we need to choose to prescribe either the corresponding generalised force or its rate of change. With that, the linear system becomes solvable. If the phase velocities are the unknowns, then the system is solved as-is. Solving the system gives the phase velocities. If the generalised forces are the unknowns, then the prescribed phase velocities pass on to the right-hand-side of the system with their corresponding kinematic matrix relation. See `theory/saddle-point/resistance_mobility.md` for details on the final system.

The system can be advanced in time by time-integrating the phase velocities.

Notice that we reduced the fluid-structure interaction problem to a dynamical system where "solving the PDE" has been tucked away in the action of the mobility matrix, and that we can compute the positions, velocities and forces on every blob, along with the phases of the system.
