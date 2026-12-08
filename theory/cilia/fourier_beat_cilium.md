# Fourier-Type Beat Cilium

This note describes a prescribed-shape cilium whose shape is a
prescribed function of a single phase coordinate through a truncated Fourier
series. It is the constrained-motion body used for the Fulford & Blake beat
[Fulford and Blake, 1986; Ito et al., 2019] and is the first body in the
codebase whose configuration is parametrised by an intrinsic scalar phase.

## 1. The reference beat

A cilium is a curve parametrised by a material coordinate $\tilde{s} \in
[0, 1]$, with $\tilde{s} = 0$ the base (attached to a surface) and $\tilde{s}
= 1$ the tip. Its shape in a body-fixed reference frame is a function of the
scalar phase $\psi$ alone. The position of a particle at coordinate $\tilde{s}$ and phase $\psi$ is given as

$$
    \boldsymbol{\Xi}(\tilde{s}, \psi)
    = \begin{pmatrix}
        \hat{\xi}_1(\tilde{s}, \psi) \\
        \hat{\xi}_2(\tilde{s}, \psi) \\
        0
    \end{pmatrix},
$$

so the beat lies in the body-frame $\boldsymbol{X}_1$–$\boldsymbol{X}_2$
plane. Each component is a truncated Fourier series in $\psi$ with
polynomial-in-$\tilde{s}$ coefficients:

$$
    \hat{\xi}_i(\tilde{s}, \psi)
    = \sum_{m=1}^{M_0} \sum_{n=0}^{N_0} \tilde{s}^{\,m}
      \left( A^{(i)}_{mn} \cos(n\psi) + B^{(i)}_{mn} \sin(n\psi) \right),
    \qquad i = 1, 2.
$$

The truncation orders $M_0, N_0$ and the constant coefficients $A^{(i)}_{mn},
B^{(i)}_{mn}$ define the beat. This note keeps them general; a *particular*
beat is a particular choice of $(M_0, N_0)$ and coefficient tables.

Because the polynomial sum starts at $m = 1$, we have $\hat{\boldsymbol{\xi}}(0,
\psi) = \boldsymbol{0}$ for every $\psi$: **the base $\tilde{s} = 0$ is a fixed
point of the beat**, independent of phase. This fact drives the discretisation
decision of §6.

### The Fulford & Blake beat

The Fulford & Blake cilium beat takes $M_0 = N_0 = 3$ with the coefficients
[Fulford and Blake, 1986; Ito et al., 2019]:

$$
A^{(1)} = \begin{pmatrix}
-0.327 & 0.393 & -0.097 & 0.079 \\
0.3935 & -1.516 & 0.032 & -0.302 \\
0.101 & 0.716 & -0.118 & 0.142
\end{pmatrix},
\quad
A^{(2)} = \begin{pmatrix}
0.9475 & -0.018 & 0.158 & 0.01 \\
-0.276 & -0.126 & -0.341 & 0.035 \\
0.048 & 0.263 & 0.186 & -0.067
\end{pmatrix},
$$

$$
B^{(1)} = \begin{pmatrix}
0 & 0.284 & 0.006 & -0.059 \\
0 & 1.045 & 0.317 & 0.226 \\
0 & -1.017 & -0.276 & -0.196
\end{pmatrix},
\quad
B^{(2)} = \begin{pmatrix}
0 & 0.192 & -0.05 & 0.012 \\
0 & -0.499 & 0.423 & 0.138 \\
0 & 0.339 & -0.327 & -0.114
\end{pmatrix},
$$

with rows indexed by $m = 1, 2, 3$ and columns by $n = 0, 1, 2, 3$. The
$n = 0$ column of $B^{(i)}$ is identically zero because $\sin(0) = 0$.

## 2. Attachment to the surface

A physical cilium has a characteristic length $L$ (in nondimensional units,
$L$ is a multiple of the blob radius $a = 1$; see
[specs/foundations/nondimensionalisation.md](../../specs/foundations/nondimensionalisation.md)).
The body-frame beat must be scaled by $L$, rotated into the surface frame via $\boldsymbol{R}(\boldsymbol{q}_0) \in SO(3)$, and
translated to the attachment point. Let $\boldsymbol{x}_0 \in \mathcal{S}$ be
the spatial point at which the base attaches to the surface. The motion function of the cilium is then

$$
    \tilde{\boldsymbol{\varphi}}(\tilde{s}, \psi)
    = \boldsymbol{x}_0 + L \boldsymbol{R}(\boldsymbol{q}_0) \hat{\boldsymbol{\xi}}(\tilde{s}, \psi).
$$

## 3. Phase and kinematics

The phase space is one-dimensional: $\boldsymbol{\psi} = (\psi)$, with $\psi
\in S^1$ the beat phase, and a single phase velocity $\dot{\psi}$. The shape is
$2\pi$-periodic in $\psi$, so the phase is stored as its lift to $\mathbb{R}$,
which keeps the beat count; it is reduced modulo $2\pi$ only where a periodic
quantity is evaluated. This
is the case of [theory/constrained_multiblob_method.md](../constrained_multiblob_method.md)
§1.1 with a scalar phase.

The kinematic tensor is the phase derivative of the motion function
([theory/constrained_multiblob_method.md](../constrained_multiblob_method.md)
§1.1, $\boldsymbol{K} = \partial \tilde{\boldsymbol{\varphi}} / \partial
\boldsymbol{\psi}$). At a material point $\tilde{s}$,

$$
    \boldsymbol{K}(\tilde{s}, \psi)
    = \frac{\partial \tilde{\boldsymbol{\varphi}}}{\partial \psi}(\tilde{s}, \psi)
    = L\, \boldsymbol{R}(\boldsymbol{q}_0)\, \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \psi}(\tilde{s}, \psi)
    \in \mathbb{R}^{3 \times 1}.
$$

Differentiating the Fourier series of §1 term by term gives

$$
    \frac{\partial \hat{\xi}_i}{\partial \psi}(\tilde{s}, \psi)
    = \sum_{m=1}^{M_0} \sum_{n=1}^{N_0} n\, \tilde{s}^{\,m}
      \left( B^{(i)}_{mn} \cos(n\psi) - A^{(i)}_{mn} \sin(n\psi) \right),
    \qquad i = 1, 2.
$$

The velocity of a blob placed at $\tilde{s}$ is then

$$
    \boldsymbol{V}(\tilde{s}, \psi) = \boldsymbol{K}(\tilde{s}, \psi)\, \dot{\psi}.
$$

Evaluated at the $N-1$ discretisation nodes $\tilde{s}_2, \dots, \tilde{s}_N$
of §6, the block kinematic matrix $\mathbf{K}$ is $3(N-1) \times 1$.

## 4. Arclength and the non-arclength parametrisation

The parameter $\tilde{s} \in [0, 1]$ is **not** the scaled arclength of the
filament. The physical length of the beat at phase $\psi$ is

$$
    \mathcal{L}(\psi) = \int_0^1 \left\| \frac{\partial (L\hat{\boldsymbol{\xi}})}{\partial \tilde{s}}(\tilde{s}, \psi) \right\| \mathrm{d}\tilde{s}
    = L \int_0^1 \left\| \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \tilde{s}}(\tilde{s}, \psi) \right\| \mathrm{d}\tilde{s},
$$

and, because the Fourier truncation is a finite approximation of an observed
motion, $\mathcal{L}(\psi)$ is not constant in $\psi$: for the Fulford & Blake
beat it varies by a few percent over a cycle, with a phase-averaged value

$$
    \overline{\mathcal{L}} = \frac{1}{2\pi} \int_0^{2\pi} \mathcal{L}(\psi)\, \mathrm{d}\psi
    \approx 0.9747\, L,
$$

rather than $L$ itself. Moreover $\tilde{s} = f$ does not mark the point at
length fraction $f$ along the filament: in general $\int_0^f \|\partial
\hat{\boldsymbol{\xi}} / \partial \tilde{s}\| \mathrm{d}\tilde{s} \neq f \int_0^1
\|\partial \hat{\boldsymbol{\xi}} / \partial \tilde{s}\| \mathrm{d}\tilde{s}$.

To resolve hydrodynamic interactions along the filament we want blobs spaced at
equal arclength. Let $\tilde{s}_{f}(\psi)$ solve

$$
    \int_0^{\tilde{s}_f} \left\| \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \tilde{s}}(\tilde{s}, \psi) \right\| \mathrm{d}\tilde{s}
    = f \int_0^1 \left\| \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \tilde{s}}(\tilde{s}, \psi) \right\| \mathrm{d}\tilde{s}
$$

for the length fraction $f$ (the length scale $L$ cancels, so the node solve is
independent of $L$). If the node coordinates vary with the
phase, $\tilde{s}_n = \tilde{s}_n(\psi)$, then a "blob" ceases to be a material
point: its velocity acquires a reparametrisation term

$$
    \frac{\mathrm{d}}{\mathrm{d}t} \tilde{\boldsymbol{\varphi}}(\tilde{s}_n(\psi), \psi)
    = \frac{\partial \tilde{\boldsymbol{\varphi}}}{\partial \tilde{s}}\, \dot{\tilde{s}}_n(\psi)
    + \frac{\partial \tilde{\boldsymbol{\varphi}}}{\partial \psi}\, \dot{\psi}.
$$

**Instead we fix the nodes at a reference phase.** We choose a reference phase
$\psi_{\text{ref}}$ (e.g. $\psi_{\text{ref}} = 0$) and solve the equation above
once, at $\psi = \psi_{\text{ref}}$, for the fixed material coordinates
$\tilde{s}_n = \tilde{s}_{f_n}(\psi_{\text{ref}})$ with $f_n = (n-1)/(N-1)$. The
blobs are then genuine material points at fixed $\tilde{s}_n$, and $\boldsymbol{K}
= L\boldsymbol{R}\,\partial \hat{\boldsymbol{\xi}} / \partial \psi$ holds
exactly. The equal-arclength spacing is then exact only at $\psi_{\text{ref}}$
and drifts by the same few percent over the cycle — this drift is the accepted
approximation, and it is the price of a clean Lagrangian kinematic map.

## 5. The base blob and rank

Placing a blob at the base $\tilde{s} = 0$ is problematic. Since
$\hat{\boldsymbol{\xi}}(0, \psi) = \boldsymbol{0}$ (§1), the base blob sits at
$\boldsymbol{x}_0$ for all phases and its kinematic row vanishes,
$\boldsymbol{K}(0, \psi) = \boldsymbol{0}$. We therefore **skip the base node**
and discretise the filament with $N - 1$ blobs at $\tilde{s}_2, \dots,
\tilde{s}_N$; $\boldsymbol{x}_0$ remains a geometric anchor, not a blob.

The reason to skip is **not** a rank deficiency. With the single phase DOF the
block matrix $\mathbf{K}$ is $3(N-1) \times 1$; a zero row does not reduce its
column rank, and $\mathbf{K}^\top \mathbf{M}^{-1} \mathbf{K}$ (a positive
scalar) stays nonsingular as long as any node moves. The decisive reasons are
physical and numerical:

1. **Wall guard.** The base attaches at the surface, so a base blob would sit
   at $z \approx 0 < a$, violating the RPB precondition $z \geq a$
   ([specs/mobility/half_space_rpb.md](../../specs/mobility/half_space_rpb.md)
   §Validation) and driving the near-wall self-mobility singular
   ([theory/mobility/rpb.md](../mobility/rpb.md) §2.1).
2. **Wasted coupling.** A base blob is stationary and contributes nothing to
   the kinematics ($\boldsymbol{K}(0,\psi) = \boldsymbol{0}$), yet it would add
   a $3 \times 3$ block to the mobility system and a constraint that it stay
   pinned — cost with no modelling value.

Skipping the base blob shifts the burden to the *first retained* node: the
blob at $\tilde{s}_2$ must clear the wall, $z(\tilde{s}_2, \psi) \geq a$ for all
$\psi$. This is a joint constraint on the blob count $N$, the length $L$, and
the beat shape near the base; the construction-time guard of §Validation
rejects a configuration that violates it.

## 6. Tuning and the emergent problem

The cilium's active drive is supplied through the prescription system
([specs/data-handling/prescriptions.md](../../specs/data-handling/prescriptions.md)):
the phase DOF is either **k-type** (phase velocity $\dot{\psi}$ prescribed,
generalised force solved) or **u-type** (generalised force $Q$ prescribed,
phase velocity solved). The two are related by a calibration.

**Tuning (reference problem).** A single cilium is attached to the
infinite wall and its phase is prescribed to advance at an intrinsic rate
$\dot{\psi} = \omega$ (k-type). Solving the saddle-point system
([theory/constrained_multiblob_method.md](../constrained_multiblob_method.md)
§2) and recovering the conjugate force gives

$$
    Q(\psi) = \omega \mathbf{K}^T (\psi)\, \mathbf{M}^{-1}(\psi)\, \mathbf{K}(\psi),
$$

the generalised force that sustains the prescribed beat. Because
$\dot{\psi} = \omega$ is constant, $\psi = \omega t$ over the calibration run,
and $Q$ is recorded as a function of the phase $\psi$ over one period $[0,
2\pi)$. Being a periodic function of $\psi$, it is stored as a periodic cubic
spline.

**Emergent problem.** In the emergent regime the recorded $Q(\psi)$ is imposed
as a u-type generalised force and the phase velocity $\dot{\psi}$ is solved
from the dynamics. For a single cilium this reproduces the calibrated beat. For
$M$ cilia on the wall, each cilium $m$ is driven by $Q(\psi_m)$ evaluated at
its *own* phase $\psi_m$; the cilia couple hydrodynamically, their phases desynchronise, and metachronal coordination
can emerge from the tuning of the single-cilium law $Q(\psi)$. Tabulating $Q$
against the phase $\psi$ is what allows
each cilium to read the same intrinsic law at a different phase.

This is the assumption of identical, load-independent cilia [Solovev and
Friedrich, 2022]: one scalar law $Q(\psi)$ shared by every cilium.

## 7. Future work

- **Generalised elastic cilium coordinate.** A restoring energy $W$ on a
  body-owned coordinate (e.g. a base-twist or bending amplitude) contributes
  $Q_{\text{elastic}} = -\partial W / \partial \boldsymbol{\psi}$ through the
  elastic-force interface ([specs/bodies/body.md](../../specs/bodies/body.md)
  §Elastic generalised force). This coordinate is planned to be shared across
  all cilium beats (the tangent-angle beat's base-twist $\psi_2$ is its first
  instance) and is the reason the body — not the beat — owns the phase-space
  coupling.

## References

The four external references below are transcribed; verify
them against the primary sources before relying on them elsewhere.

- G. R. Fulford and J. R. Blake. Muco-ciliary transport in the lung. *Journal
  of Theoretical Biology*, 121(4):381–402, 1986.
- H. Ito, T. Omori, and T. Ishikawa. Swimming mediated by ciliary beating:
  comparison with a squirmer model. *Journal of Fluid Mechanics*,
  874:774–796, 2019.
- A. Solovev and B. M. Friedrich. Lagrangian mechanics of active systems.
  *The European Physical Journal E*, 44(4):49, 2021.
- A. Solovev and B. M. Friedrich. Synchronization in cilia carpets: multiple
  metachronal waves are stable, but one wave dominates. *New Journal of
  Physics*, 24(1):013015, 2022.
- [theory/constrained_multiblob_method.md](../constrained_multiblob_method.md)
  §1.1–§1.4, §2 — motion function, kinematic tensor, generalised force,
  saddle-point system.
- [theory/mobility/rpb.md](../mobility/rpb.md) — half-space wall mobility.
