# Specification: Orientation Quaternions

This document specifications the implementation of `Orientation`, a custom structure for unit quaternions.

## 1. Data Structure

To ensure maximum performance, non-allocating math, and stack-allocation (adhering to Julia numerical computing best practices), the quaternion is implicitly backed by `StaticArrays`.

```julia
using StaticArrays

struct Orientation{T <: AbstractFloat}
    q0::T
    qv::SVector{3, T}
end
```

### Constraints & Invariants
- `q0^2 + dot(qv, qv) ≈ 1.0` (Unit norm is strictly maintained).
- `T` should be constrained to `AbstractFloat` to ensure type stability and avoid mixed-precision promotion issues during runtime.

## 2. Constructors

- **Identity**: `Orientation{T}()` $\to (1.0, \boldsymbol{0})$.
- **From Explicit Values**: `Orientation(q0::T, qv::SVector{3,T})` normalising inputs upon creation if they are not already unit length.
- **From Axis-Angle**: `Orientation(theta::T, axis::SVector{3,T})` returning $\left(\cos(\theta/2), \sin(\theta/2)\text{axis}\right)$.

## 3. Algebraic Operations

Operations on `Orientation` must return new `Orientation` or `SVector` objects. They must not allocate on the heap.

- **Hamilton Product (`*`)**: 
  $$ \boldsymbol{p} * \boldsymbol{q} = (p_0 q_0 - \boldsymbol{p}_v \cdot \boldsymbol{q}_v,\ p_0 \boldsymbol{q}_v + q_0 \boldsymbol{p}_v + \boldsymbol{p}_v \times \boldsymbol{q}_v) $$
- **Inverse (`inv`)**:
  For unit quaternions, the inverse is the conjugate: $\boldsymbol{q}^{-1} = (q_0, -\boldsymbol{q}_v)$.
- **Vector Rotation**:
  `rotate(q::Orientation, x::SVector{3})` implementing the action $\boldsymbol{q} \bullet (0, \boldsymbol{x}) \bullet \boldsymbol{q}^{-1}$.
- **Rotation Matrix (`RotationMatrix(q)`):**
  Construct a $3 \times 3$ `SMatrix` without allocation.

## 4. Lie Algebra Integration Methods

Because $\boldsymbol{u} \in \mathfrak{so}(3)$ maps to local parameterizations over single integration steps, vectors in the Lie algebra are simply represented as `SVector{3, T}`.

### 4.1 Exponential Map

```julia
function exp_map(u::SVector{3, T})::Orientation{T} where {T <: AbstractFloat}
```
Converts a Lie algebra vector $\boldsymbol{u}$ into an `Orientation`.
- **Small Angle Approximation**: When `norm(u) < sqrt(eps(T))`, use the Taylor expansion to prevent division by zero (0/0 limits):
  $$ \frac{\sin(|\boldsymbol{u}|/2)}{|\boldsymbol{u}|} \approx \frac{1}{2} - \frac{|\boldsymbol{u}|^2}{48} $$

### 4.2 Dexpinv Matrix

```julia
function dexpinv(u::SVector{3, T})::SMatrix{3, 3, T, 9} where {T <: AbstractFloat}
```
Constructs the $\boldsymbol{D}_{\boldsymbol{u}}^{-1}$ matrix.
- Evaluated as: $\boldsymbol{I} - \frac{1}{2}[\boldsymbol{u}\times] - \frac{1}{2|\boldsymbol{u}|^2} \left(|\boldsymbol{u}|\cot\frac{|\boldsymbol{u}|}{2} - 2\right) [\boldsymbol{u}\times]^2$.
- **Small Angle Approximation**: When `norm(u)` is small, Taylor expand the associated $\cot$ term coefficient to avoid catastrophic cancellation:
  $$ \frac{1}{2|u|^2}\left(|u|\cot\frac{|u|}{2} - 2\right) \approx -\frac{1}{12} - \frac{|u|^2}{720} $$

## Performance

- All functions take and return `StaticArrays` types.
- Apply `@inline` to critical small operations (Hamilton product, inverse, rotation).
- No heap allocations (0 bytes allocated in `@btime`).
- Fully type-stable (verifiable via `@code_warntype` or `JET.jl`).

## References

### Specifications

### Theory
- [`quaternions/quaternions.md`](../theory/quaternions/quaternions.md): Mathematical quaternion properties.
- [`quaternions/quaternion_time_integration.md`](../theory/quaternions/quaternion_time_integration.md): Relation to the Lie algebra.
