# Orientation

This specification defines the `Orientation` type used to represent rigid-body rotation. The codebase uses a custom quaternion implementation rather than an external rotation package.

## Purpose

`Orientation` is the body-local rotation object used by rigid bodies and any future body type requiring 3D rotational state.

It must support:

- efficient rotation of body-frame vectors into spatial-frame vectors,
- efficient composition of rotations,
- efficient update from angular velocity,
- allocation-free small-object arithmetic in hot local code.

This type is part of the persistent body-owned state.

## Core Idea

The implementation uses unit quaternions. This is an explicit architectural choice.

A quaternion-based orientation is compact, avoids singular parameterizations, and supports efficient composition and Lie-algebra-based timestep updates.

The repository provides its own quaternion implementation because:

- the code needs a small, predictable, allocation-free local rotation type,
- the multiplication and rotation conventions must remain fully under project control,
- time integration requires direct access to Lie-algebra-based operations,
- the implementation must fit naturally into the local-static / global-dynamic architecture.

## Representation

The orientation type is a custom immutable value type:

```julia
struct Orientation{T <: AbstractFloat}
    q0::T
    qv::SVector{3,T}
end
```

- scalar part $q_0$,
- vector part $\boldsymbol{q}_v \in \mathbb{R}^3$.

Together they define the quaternion

$$
\boldsymbol{q} = (q_0, \boldsymbol{q}_v).
$$

The quaternion represents a unit rotation, so the invariant is:

$$
q_0^2 + \boldsymbol{q}_v \cdot \boldsymbol{q}_v = 1.
$$

This invariant must be preserved up to floating-point tolerance. This is a consequence of the Lie algebra time integration, see `theory/quaternions/quaternion_time_integration.md`. The intended implementation is a small immutable value type using fixed-size local storage.

## Construction

The orientation type must support the following conceptual constructors.

### Identity rotation

The identity orientation is the unit quaternion with:

$$
q_0 = 1,
\qquad
\boldsymbol{q}_v = \boldsymbol{0}.
$$

### Explicit quaternion data

An orientation may be constructed from scalar and vector parts, provided the result is normalized to represent a unit rotation.

### Axis-angle data

An orientation may also be constructed from an angle $\theta$ and a unit axis $\boldsymbol{e}$ using the standard formula

$$
\boldsymbol{q}
=
\left(
\cos \frac{\theta}{2},
\sin \frac{\theta}{2}\,\boldsymbol{e}
\right).
$$

Public constructors must always produce a valid unit quaternion.

### Frame (rotation-matrix) construction

`orientation_from_frame(rotation)` converts a $3 \times 3$ rotation matrix to
the unit quaternion whose `rotate` action reproduces it: the columns of
`rotation` are the images of the body basis vectors, so
$\text{rotate}(\text{orientation\_from\_frame}(\mathbf{R}), \boldsymbol{e}_i) =
\mathbf{R}\,\boldsymbol{e}_i$. The conversion uses Shepperd's method (select the
largest-magnitude quaternion component to avoid cancellation), and the result is
normalized. `rotation` must be a proper rotation (orthonormal columns,
determinant $+1$). This is the constructor used to build a body's fixed
attachment orientation from an explicit orthonormal frame — e.g. a cilium's
$[\hat{\boldsymbol{t}} \mid \hat{\boldsymbol{n}} \mid \hat{\boldsymbol{t}} \times
\hat{\boldsymbol{n}}]$ (specs/bodies/fourier_cilium.md §Constructor).

## Algebraic Operations

The following operations are required.

### Hamilton product

Quaternion composition is implemented using the Hamilton product.

For two quaternions

$$
\boldsymbol{p} = (p_0, \boldsymbol{p}_v),
\qquad
\boldsymbol{q} = (q_0, \boldsymbol{q}_v),
$$

their product is

$$
\boldsymbol{p} \bullet \boldsymbol{q}
=
\left(
p_0 q_0 - \boldsymbol{p}_v \cdot \boldsymbol{q}_v,\;
p_0 \boldsymbol{q}_v + q_0 \boldsymbol{p}_v + \boldsymbol{p}_v \times \boldsymbol{q}_v
\right).
$$

This operation defines orientation composition and must be efficient and allocation-free.

### Inverse

For a unit quaternion, the inverse is the conjugate:

$$
\mathbf{q}^{-1} = (q_0, -\mathbf{q}_v).
$$

### Vector rotation

The orientation must support rotating single vector into the orientation defined by the quaternion.

### Rotation matrix conversion

It is acceptable to provide a conversion to the associated rotation matrix for debugging, validation, or non-hot-path use. However, the normal rigid-body geometry path should not depend on building an intermediate dense rotation matrix.

## Lie Algebra Operations

The custom quaternion implementation must expose the Lie algebra operations needed by the timestep integrator and related local rotational calculations.

The Lie algebra variable is represented by a 3-vector

$$
\boldsymbol{u} \in \mathbb{R}^3,
$$

representing a local rotation increment.

### Exponential map

The exponential map sends a Lie algebra increment to a unit quaternion:

$$
\exp(\boldsymbol{u})
=
\left(
\cos\frac{|\boldsymbol{u}|}{2},\;
\sin\frac{|\boldsymbol{u}|}{2}\frac{\boldsymbol{u}}{|\boldsymbol{u}|}
\right).
$$

This operation is central to orientation updates in time integration.

For small $|\boldsymbol{u}|$, the implementation must use a stable series expansion to avoid loss of accuracy and division by zero. In particular,

$$
\frac{\sin(|\boldsymbol{u}|/2)}{|\boldsymbol{u}|}
\approx
\frac{1}{2} - \frac{|\boldsymbol{u}|^2}{48}.
$$

### Inverse differential of the exponential map

The implementation must also provide the inverse differential of the exponential map, commonly written as $\mathrm{dexp}^{-1}$.

For a rotation increment $\boldsymbol{u}$, this is the linear map needed in Lie-algebra-based update formulas and related rotational calculations.

Its matrix form is

$$
\mathbf{D}_{\boldsymbol{u}}^{-1}
=
\mathbf{I}
-
\frac{1}{2}[\boldsymbol{u}\times]
-
\frac{1}{2|\boldsymbol{u}|^2}
\left(
|\boldsymbol{u}|\cot\frac{|\boldsymbol{u}|}{2} - 2
\right)
[\boldsymbol{u}\times]^2,
$$

where $[\boldsymbol{u}\times]$ is the skew-symmetric cross-product matrix of $\boldsymbol{u}$.

For small $|\boldsymbol{u}|$, the implementation must use a stable expansion of the coefficient. In particular,

$$
\frac{1}{2|\boldsymbol{u}|^2}
\left(
|\boldsymbol{u}|\cot\frac{|\boldsymbol{u}|}{2} - 2
\right)
\approx
-\frac{1}{12} - \frac{|\boldsymbol{u}|^2}{720}.
$$

## State Validity

`Orientation` is persistent body-owned state, so numerical validity matters across many timesteps. Quaternion updates must preserve unit norm to numerical tolerance. The time-integration must be defined so that this happens automatically, according to `theory/quaternions/quaternion_time_integration.md`. This should be tested.

A `is_unit_quaternion(q, tol)` utility must be available to check the invariant after long-running integrations. It returns `true` when

$$
\left| q_0^2 + \boldsymbol{q}_v \cdot \boldsymbol{q}_v - 1 \right| < \mathrm{tol},
$$

with the default tolerance scaled to the floating-point type. This utility is the operational form of the invariant in tests and runtime checks.

## Performance Notes

`Orientation` is a small local numerical object and is performance-critical.

The implementation must satisfy the following:

- it is a compact immutable value type,
- Hamilton products are allocation-free,
- inversion is allocation-free,
- vector rotation is allocation-free,
- the exponential map is allocation-free,
- the inverse differential of the exponential map is allocation-free,
- all operations are type-stable.

The intended CPU implementation uses fixed-size local vectors and matrices for these operations.

## Why a Custom Implementation

A custom implementation gives:

- full control over conventions,
- compact and predictable storage,
- efficient Hamilton products,
- direct access to Lie-algebra tools,
- clean integration with rigid-body geometry and timestep updates.

## References

- `rigid_body.md`
- `explicit_euler.md`
- `theory/quaternions/quaternions.md`
- `theory/quaternions/quaternion_time_integration.md`