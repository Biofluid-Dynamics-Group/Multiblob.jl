# Quaternions

This note defines the unit quaternion representation of three-dimensional rotations and
orientations, summarises the associated algebraic structure, and describes the Lie algebra
approach to time integration. We follow the formulation of _Allen and Tildesley_ (1989),
_Dunn and Parberry_ (2011) and _Vince_ (2011), as presented in the supplemental material of _Westwood and Keaveny_ (2021).

---

## 1. Motivation

Three common representations of rotation each carry practical disadvantages:

- **Axis-angle / Euler angles**: minimal (3 DOF) but successive rotations are not easily
  composed; Euler angles additionally suffer from **gimbal lock**.
- **Rotation matrices**: composition is trivial via matrix multiplication, but storage is
  redundant (9 entries for 3 DOF) and re-orthogonalisation after accumulated numerical
  error is expensive.

**Unit quaternions** resolve both issues: they use 4 scalars, compose via a single product
rule, and renormalisation is cheap.

## 2. Quaternion Algebra

A quaternion $\boldsymbol{q} \in \mathbb{H} \cong \mathbb{R}^4$ is a pair
$$
\boldsymbol{q} = (q_0,\, \boldsymbol{q}_v) \in \mathbb{R}^4,
$$
where $q_0 \in \mathbb{R}$ is the scalar part and $\boldsymbol{q}_v \in \mathbb{R}^3$ is
the vector part. A **unit quaternion** (belonging to $\mathbb{H}_1$) additionally satisfies
$$
\lVert \boldsymbol{q} \rVert^2 = q_0^2 + \boldsymbol{q}_v \cdot \boldsymbol{q}_v = 1.
$$

### 2.1 Hamilton Product

Two quaternions are combined via the **Hamilton product**
$$
\boldsymbol{p} \bullet \boldsymbol{q} = (p_0 q_0 - \boldsymbol{p}_v \cdot \boldsymbol{q}_v, p_0 \boldsymbol{q}_v + q_0 \boldsymbol{p}_v + \boldsymbol{p}_v \times \boldsymbol{q}_v).
$$
Key properties:
- **Associative**, but **non-commutative**.
- Closed on unit quaternions: if $\lVert\boldsymbol{p}\rVert = \lVert\boldsymbol{q}\rVert = 1$ then
  $\lVert\boldsymbol{p} \bullet \boldsymbol{q}\rVert = 1$.
- **Identity**: $(1, \boldsymbol{0})$.
- **Inverse for UNIT quaternions**: $\boldsymbol{q}^{-1} = (q_0, -\boldsymbol{q}_v)$.

Under the Hamilton product, the unit quaternions form a **group**.

## 3. Encoding a Rotation

### 3.1 Axis-Angle to Quaternion

An anti-clockwise rotation by $\theta$ radians about a unit axis $\hat{\boldsymbol{e}}$
is encoded as
$$
\boldsymbol{q} = \left(\cos\frac{\theta}{2},\; \sin\frac{\theta}{2}\,\hat{\boldsymbol{e}}\right).
$$

### 3.2 Rotating a Vector

The image $\boldsymbol{x}'$ of $\boldsymbol{x} \in \mathbb{R}^3$ under this rotation is
given by
$$
(0, \boldsymbol{x}') = \boldsymbol{q} \bullet (0, \boldsymbol{x}) \bullet \boldsymbol{q}^{-1}.
$$

### 3.3 Equivalent Rotation Matrix

The same rotation can be written as a matrix multiplication $\boldsymbol{x}' =
R(\boldsymbol{q})\,\boldsymbol{x}$, where

$$
R(\boldsymbol{q}) = (2q_0^2 - 1)\boldsymbol{I}
                 + 2\boldsymbol{q}_v\boldsymbol{q}_v^T
                 + 2q_0[\boldsymbol{q}_v\times],
$$

and $[\boldsymbol{q}_v\times]$ is the skew-symmetric matrix satisfying
$[\boldsymbol{q}_v\times]\boldsymbol{v} = \boldsymbol{q}_v \times \boldsymbol{v}$ for all
$\boldsymbol{v} \in \mathbb{R}^3$. Note also that $[\times\boldsymbol{q}_v] =
-[\boldsymbol{q}_v\times] = [\boldsymbol{q}_v\times]^T$.

### 3.4 Composition of Rotations

Rotating first by $\boldsymbol{q}$ and then by $\boldsymbol{p}$ is described by the
single unit quaternion $\boldsymbol{p} \bullet \boldsymbol{q}$, consistent with
$$
R(\boldsymbol{p} \bullet \boldsymbol{q}) = R(\boldsymbol{p})\,R(\boldsymbol{q}).
$$

## 4. Orientation

The orientation of a body is its angular displacement relative to a frame of reference. It can be described by the rotation that causes that displacement. Therefore, any orientation can be represented by a unit quaternion that corresponds to that rotation.

## 5. Angular kinematic ODE

If a body with orientation $\boldsymbol{q}(t)$ rotates with angular velocity
$\boldsymbol{\Omega}(t)$, the quaternion satisfies

$$
\frac{\mathrm{d}\boldsymbol{q}}{\mathrm{d}t} = \boldsymbol{\Psi}\,\boldsymbol{\Omega},
$$

where $\boldsymbol{\Psi}$ is the $4 \times 3$ matrix

$$
\boldsymbol{\Psi} = \frac{1}{2}
\begin{bmatrix}
  -\boldsymbol{q}_v^T \\
  q_0 \boldsymbol{I} + [\times\boldsymbol{q}_v]
\end{bmatrix}.
$$

Direct linear numerical integration of this ODE will generally violate the unit-norm constraint,
requiring an expensive projection step.

## 6. Lie Algebra Integration

To avoid norm drift, numerical integration is performed in the **Lie algebra** of the unit-quaternion
group before updating $\boldsymbol{q}$ multiplicatively. Following Iserles et al. (2000)
and Faltinsen et al. (2001), one introduces the Lie algebra element
$\boldsymbol{u} \in \mathfrak{so}(3) \cong \mathbb{R}^3$ satisfying
$$
\frac{\mathrm{d}\boldsymbol{u}}{\mathrm{d}t} = \boldsymbol{D}_{\boldsymbol{u}}^{-1}\,\boldsymbol{\Omega},
\qquad \boldsymbol{u}(0) = \boldsymbol{0},
$$
where
$$
\boldsymbol{D}_{\boldsymbol{u}}^{-1} = \boldsymbol{I}
  - \frac{1}{2}[\boldsymbol{u}\times]
  - \frac{1}{2|\boldsymbol{u}|^2}
    \left(|\boldsymbol{u}|\cot\frac{|\boldsymbol{u}|}{2} - 2\right)
    [\boldsymbol{u}\times]^2.
$$
is called the dexpinv matrix. Given initial condition $\boldsymbol{q}(0) = \boldsymbol{q}_0$, the orientation is
recovered as

$$
\boldsymbol{q}(t) = \left(\cos\frac{|\boldsymbol{u}(t)|}{2},\;
\sin\frac{|\boldsymbol{u}(t)|}{2}\,\frac{\boldsymbol{u}(t)}{|\boldsymbol{u}(t)|}\right)
\bullet\, \boldsymbol{q}_0,
$$

which is a unit quaternion for all $t$. Since the Lie algebra is closed under addition, standard additive numerical integration schemes can be formulated for the $\boldsymbol{u}$ equation; for multistep methods, this requires the re-centering procedure described in `quaternion_time_integration.md`.

## 7. Summary of Conventions

| Quantity | Symbol | Space |
|---|---|---|
| Unit quaternion | $\boldsymbol{q} = (q_0, \boldsymbol{q}_v)$ | $\mathbb{H}_1 \cong \mathbb{R}^4$, $\lVert\boldsymbol{q}\rVert=1$ |
| Hamilton product | $\boldsymbol{p} \bullet \boldsymbol{q}$ | Non-commutative |
| Rotation matrix | $R(\boldsymbol{q})$ | $\mathrm{SO}(3)$ |
| Angular kinematic matrix | $\boldsymbol{\Psi}$ | $\mathbb{R}^{4\times 3}$ |
| Lie algebra element | $\boldsymbol{u}$ | $\mathfrak{so}(3) \cong \mathbb{R}^3$ |
| dexpinv matrix | $\boldsymbol{D}_{\boldsymbol{u}}^{-1}$ | $\mathbb{R}^{3\times 3}$ |