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
is called the kinematic tensor. We can therefore compute all velocities of the solid via the phase velocities $\dot{\boldsymbol{\psi}}$. We note that should the phase space $\boldsymbol{\Psi}$ and the corresponding representation $\tilde{\boldsymbol{\varphi}}$ be a good model for the movement, the mapping from phase velocities to linear velocities should be injective.

We build on the framework of Lagrangian mechanics of active systems, in which this reduction to a finite-dimensional phase space will generate conjugate generalised forces that drive motion. This is why we say we use Lagrangian mechanics for the solids.

#### Example: A rigid body

For a rigid body, the phase encodes both the position of a reference point and the orientation. Concretely, we write $\boldsymbol{\psi}(t) = (\boldsymbol{x}_0(t), \boldsymbol{q}(t))$ where $\boldsymbol{x}_0(t) \in \mathcal{S}$ is the position of the reference point (the origin of the body frame) and $\boldsymbol{q}(t) \in \mathbb{H}_1$ is the orientation as a unit quaternion. The motion function is
$$
  \tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) = \boldsymbol{x}_0 + \boldsymbol{R}(\boldsymbol{q})\boldsymbol{X}
$$
where $\boldsymbol{R}(\boldsymbol{q}) \in SO(3)$ is the rotation corresponding to $\boldsymbol{q} \in \mathbb{H}_1$. If we write the phase velocity as $(\boldsymbol{v}_0, \boldsymbol{\omega})$ where $\boldsymbol{v}_0$ is the linear velocity of the reference point and $\boldsymbol{\omega}$ is the body's angular velocity in the spatial frame, the kinematic tensor is
$$
  \boldsymbol{K}(\boldsymbol{X}, \boldsymbol{\psi}) = \begin{pmatrix}
        \boldsymbol{I} & \left[\times\left(\tilde{\boldsymbol{\varphi}}(\boldsymbol{X}, \boldsymbol{\psi}) - \boldsymbol{x}_0 \right) \right]
    \end{pmatrix}
$$
where $[\times \cdot]$ denotes the left skew-symmetric matrix representation of the cross product. That is, $[\times \boldsymbol{u}] \boldsymbol{v} = \boldsymbol{v} \times \boldsymbol{u}$. We note the associated notation $[\boldsymbol{u} \times ] = [\times \boldsymbol{u}]^T = - [\times \boldsymbol{u}]$. The phase has 6 degrees of freedom (3 translational + 3 rotational).

#### Example: A bead-spring dumbbell

A bead-spring dumbbell consists of two beads with an effective radius connected by a massless spring. We choose the phase
$$
  \boldsymbol{\psi}(t) = (\boldsymbol{x}_1(t), \boldsymbol{q}(t), l(t))
$$
where $\boldsymbol{x}_1(t) \in \mathcal{S}$ is the current position of the centre of the first bead, $\boldsymbol{q}(t) \in \mathbb{H}_1$ is the unit quaternion that encodes the relative direction of the second bead with respect to the first, and $l(t) > 0$ is the current length of the spring.

The spatial positions of the centres of the beads $\boldsymbol{x}_1$ and $\boldsymbol{x}_2$ are related by the equation
$$
  \boldsymbol{x}_2 = \boldsymbol{x}_1 + l \boldsymbol{e}(\boldsymbol{q}) \text{,}
$$
where $\boldsymbol{e}(\boldsymbol{q})$ is the unit direction encoded by the quaternion. If we write the phase velocity as $(\boldsymbol{v}_0, \boldsymbol{\omega}, \dot{l})$ where $\boldsymbol{v}_0$ is the first bead's linear velocity, $\boldsymbol{\omega}$ is the spring's angular velocity when considering the first bead as its centre and $\dot{l}$ is the rate of change of the spring length, then the kinematic tensor becomes
$$
  \boldsymbol{K} = \begin{pmatrix}
    \boldsymbol{I} & \boldsymbol{0} & \boldsymbol{0} \\
    \boldsymbol{I} & l [\times \boldsymbol{e}] & \boldsymbol{e}
  \end{pmatrix} \text{.}
$$

### 1.2 Stokes equation for the fluid

We consider a domain $\Omega \subset \mathcal{S}$ that is split into a fluid domain $\Omega^f(t)$ and a solid domain $\Omega^s(t)$ where the fluid domain is dependent on time as well as the solid displaces fluid. The fluid is considered to be Newtonian with zero Reynolds number, incompressible, and we introduce a no-slip condition at all solid boundaries. The fluid-structure interaction interface is denoted as $\Gamma(t) = \partial\Omega^s(t) \cap \partial \Omega^f(t)$.

The stress tensor for the fluid is then given by
$$
  \boldsymbol{\sigma} = 2\mu \boldsymbol{d} - p \boldsymbol{I}
$$
where the deformation rate tensor $\boldsymbol{d}$ is defined as
$$
  \boldsymbol{d} = \frac{1}{2} \left( \nabla \boldsymbol{u} + \nabla \boldsymbol{u}^T \right) \text{,}
$$
with $p$ being the fluid pressure and $\boldsymbol{u}$ the fluid velocity.

Balance of mass and linear momentum are given by null divergence of the stress tensor and of the velocity field. In this setting, we can compute the rate of work of the fluid's movement as
$$
  \int_{\Omega^f(t)} \boldsymbol{\sigma} : \boldsymbol{d} \, \mathrm{d}\boldsymbol{x}
$$
where integration by parts coupled with no-slip conditions on the entire fluid boundary (assuming null conditions in $\partial \Omega^f \setminus \Gamma(t)$), can be rewritten as
$$
  \int_{\Gamma(t)} \boldsymbol{u} \cdot \boldsymbol{\sigma} \boldsymbol{n} \, \mathrm{d}\boldsymbol{s} = \int_{\Gamma(t)} -\boldsymbol{t} \cdot \boldsymbol{v} \, \mathrm{d}\boldsymbol{s} \text{,}
$$
where $\boldsymbol{n}$ is the outward unit normal of $\Omega^f(t)$, $\boldsymbol{t} \coloneqq -\boldsymbol{\sigma}\boldsymbol{n}$ is the traction the fluid exerts on the solid, and $\boldsymbol{v}$ is the movement of the fluid-structure interface $\Gamma(t)$, which is the Eulerian form of the solid velocity $\boldsymbol{V}$ at those points. We recognise this as the viscous dissipation of the Stokesian fluid. The Rayleigh dissipation function is half of it,
$$
  \mathcal{R}(\boldsymbol{\psi}, \dot{\boldsymbol{\psi}}, t) = \frac{1}{2}\int_{\Gamma(t)} -\boldsymbol{t} \cdot \boldsymbol{v} \, \mathrm{d}\boldsymbol{s} \text{.}
$$

### 1.3 Energy balance and generalised forces

Now, consider the solids to be able to hold some elastic energy $W(\boldsymbol{\psi})$ that depends on their configuration, and to be able to contribute some energy from coarse-grained active internal mechanisms. These internal mechanisms contribute to movement in some active movement in phase space with a conjugate generalised force $\boldsymbol{Q}_{\text{active}}$. A principle of instantaneous power balance can be stated by saying that the following equation must hold for all admissible generalised velocity variations $\delta \dot{\boldsymbol{\psi}}$
$$
  \frac{\partial \mathcal{R}}{\partial \dot{\boldsymbol{\psi}}} \cdot \delta \dot{\boldsymbol{\psi}} + \frac{\partial W}{\partial \boldsymbol{\psi}} \cdot \delta\dot{\boldsymbol{\psi}} - \boldsymbol{Q}_{\text{active}} \cdot \delta \dot{\boldsymbol{\psi}} = 0
$$
which translates to
$$
  \frac{\partial \mathcal{R}}{\partial \dot{\boldsymbol{\psi}}} + \frac{\partial W}{\partial \boldsymbol{\psi}} - \boldsymbol{Q}_{\text{active}} = 0 \text{.}
$$
Now, note that the traction depends linearly on the phase velocities. By linearity of the Stokes equations there is a mobility $\boldsymbol{M}$, SPD on volume-preserving motions, mapping $\boldsymbol{\sigma}\boldsymbol{n}$ to $\boldsymbol{u}|_{\Gamma(t)}$, so the no-slip condition gives $\boldsymbol{K}\dot{\boldsymbol{\psi}} = \boldsymbol{M}(\boldsymbol{\sigma}\boldsymbol{n}) = -\boldsymbol{M}\boldsymbol{t}$ and
$$\begin{align*}
  \mathcal{R} &= \frac{1}{2}\int_{\Gamma} -\boldsymbol{t} \cdot \boldsymbol{K}\dot{\boldsymbol{\psi}} \, \mathrm{d}\boldsymbol{s} \\
  &= \frac{1}{2}\,\dot{\boldsymbol{\psi}} \cdot \boldsymbol{K}^T \boldsymbol{M}^{-1} \boldsymbol{K} \dot{\boldsymbol{\psi}}
\end{align*}$$
so, cleanly
$$
  \frac{\partial \mathcal{R}}{\partial \dot{\boldsymbol{\psi}}} = \boldsymbol{K}^T \boldsymbol{M}^{-1} \boldsymbol{K} \dot{\boldsymbol{\psi}} = -\boldsymbol{K}^T \boldsymbol{t} \text{.}
$$
We recognise that the adjoint kinematic tensor then maps the fluid's stresses into a corresponding generalised force and therefore the balance that we wrote is a generalised force balance where generalised forces conjugate to the generalised velocities appear either as elastic terms or as active internal terms. Explicitly,
if $-\frac{\partial W}{\partial \boldsymbol{\psi}} = \boldsymbol{Q}_{\text{elastic}}$,
$$
  -\boldsymbol{K}^T \boldsymbol{t} = \boldsymbol{Q}_{\text{active}} + \boldsymbol{Q}_{\text{elastic}} = \boldsymbol{Q}
$$
and this equation is an identity in the cotangent phase space. We use this as our balance equation for the solid. Note then that we can obtain the terms of the generalised force conjugate to the $i$-th generalised coordinate by differentiating the Rayleigh dissipation function with respect to $\dot{\psi_i}$ and the elastic energy with respect to $\psi_i$.

#### Example: A rigid body

In the case of a rigid body, the generalised force collects the total force and the total torque about $\boldsymbol{x}_0$ that the body exerts on the fluid, both in the spatial frame. In detail, $\boldsymbol{Q} = (\boldsymbol{F}, \boldsymbol{T})$ where
$$
  \boldsymbol{F} \coloneqq \int_{\Gamma(t)} -\boldsymbol{t} \, \mathrm{d}s
$$
and
$$
  \boldsymbol{T} \coloneqq \int_{\Gamma(t)} (\boldsymbol{x} - \boldsymbol{x}_0) \times (-\boldsymbol{t}) \, \mathrm{d}s \text{.}
$$

#### Example: A bead-spring dumbbell

Let $\Gamma_1(t)$ be the boundary of the first bead and $\Gamma_2(t)$ the boundary of the second. Then its generalised force conjugate to the first generalised coordinate,
$$
  \boldsymbol{Q}_1 = \int_{\Gamma_1(t)} -\boldsymbol{t} \, \mathrm{d}s + \int_{\Gamma_2(t)} -\boldsymbol{t} \, \mathrm{d}s \text{.}
$$
The one conjugate to the second is the torque about the first bead, which can be written as
$$
  \boldsymbol{Q}_2 = l\boldsymbol{e}(\boldsymbol{q})\times \int_{\Gamma_2(t)} -\boldsymbol{t} \, \mathrm{d}s  \text{.}
$$
The one conjugate to the third is the axial component of the force exerted by the second bead,
$$
  Q_3 = \boldsymbol{e}(\boldsymbol{q}) \cdot \int_{\Gamma_2(t)} -\boldsymbol{t} \, \mathrm{d}s \text{.}
$$
This is the coordinate that carries the elastic contribution: taking $W = \frac{1}{2} k (l - l_0)^2$, where $k > 0$ is the spring constant and $l_0 > 0$ is the spring's resting length, gives $Q_{\text{elastic},3} = -\partial W / \partial l = -k (l - l_0)$. Thus this term appears in the final balance in the third coordinate of the generalised force vector.

### 1.4 The complete continuum setting

By linearity of the Stokes equations, there exists an SPD linear operator $\boldsymbol{\mathcal{M}}(\boldsymbol{\psi})$ called _the generalised mobility tensor_ which maps the generalised forces to the phase velocities.

Thus, the problems that we will want to solve stem from the boundary-value problem
$$\begin{align*}
  -\mu \Delta \boldsymbol{u}(\boldsymbol{x}) + \nabla p(\boldsymbol{x}) = \boldsymbol{0} &\quad& \forall \boldsymbol{x} \in \Omega^f(t) \\
  \operatorname{div}(\boldsymbol{u})(\boldsymbol{x}) = \boldsymbol{0} &\quad& \forall \boldsymbol{x} \in \Omega^f(t) \\
  \boldsymbol{u}(\boldsymbol{x}) = \boldsymbol{K}\left(\boldsymbol{\varphi}_t^{-1}(\boldsymbol{x}), \boldsymbol{\psi}(t)\right) \dot{\boldsymbol{\psi}}(t) &\quad& \forall \boldsymbol{x} \in \Gamma(t)
\end{align*}$$
the dynamical system
$$
  \dot{\boldsymbol{\psi}} = \boldsymbol{\mathcal{M}}(\boldsymbol{\psi}) \boldsymbol{Q} \text{,}
$$
and the relationship
$$
  \boldsymbol{Q} = -\boldsymbol{K}^T \boldsymbol{t} \text{.}
$$

## 2. Multiblobs and the Discrete problem

The multiblob method discretises the solids in the fluid by representing them with a finite amount of **blobs**, which are considered to be spheres with a hydrodynamic radius $a$.

The radius represents their hydrodynamic importance and is not an actual size (the method allows spheres to intersect, in principle, although for computational reasons it should be avoided).

Consider a number $B$ of solids in the fluid, each one discretised with a number of blobs $N_{i}$ for $i = 1, \dots, B$. The spatial positions of the blobs in the $i$-th body are $\{\boldsymbol{x}_i^\alpha(t)\}_{\alpha = 1}^{N_i} \subset \mathbb{R}^3$. Their velocities will be represented by $\{\boldsymbol{v}_i^\alpha(t)\}_{\alpha = 1}^{N_i}$. We will treat the traction by integrating $-\boldsymbol{t}$ on every blob, generating the force that each blob exerts on the fluid, which we list as $\{\boldsymbol{\lambda}_i^\alpha(t)\}_{\alpha = 1}^{N_i}$.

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

The action of the mobility between two spherical particles depends on the domain, and can be approximated by different methods. Averaging the domain's Green's function over the surfaces of both blobs gives the RPY matrix in free space and the RPB matrix in a half-space (`theory/mobility/rpy.md`, `theory/mobility/rpb.md`), both SPD for blobs inside the domain.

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
