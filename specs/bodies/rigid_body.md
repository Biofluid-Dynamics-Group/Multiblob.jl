# Rigid Body Specification

A `RigidBody` is a solid structure characterized by a global translation and rotation. This specification translates the theoretical framework into a computational structure suitable for high-performance Julia implementations.

## 1. Abstract Hierarchy and Types

Leveraging Julia's multiple dispatch and type system, we subtype the core body types defined in `body.md`. Specific rigid geometries (such as spheres, cubes, or composite bodies) will subtype `AbstractRigidBody`.

```julia
abstract type AbstractRigidBody <: AbstractBody end
```

## 2. Phase Variables and State
Based on the dynamical formulation, a rigid body's state is defined by its position $\boldsymbol{x}_0$ and orientation quaternion $\boldsymbol{q}$. Its phase velocities are the translational velocity $\boldsymbol{v}_0$ and angular velocity $\boldsymbol{\omega}$. 

We employ `StaticArrays.jl` for allocation-free definitions:
```julia
using StaticArrays

struct RigidBodyState{T} <: AbstractBodyPhase
    x_0::SVector{3, T}
    q::SVector{4, T} # Representing the quaternion
end

struct RigidBodyVelocity{T} <: AbstractBodyVelocity
    v_0::SVector{3, T}
    ω::SVector{3, T}
end
```

## 3. Kinematic Matrix

The relationship between the body velocities and the individual material blob velocities constitutes the kinematic matrix $\mathbf{K}$. For a given blob $\alpha$ at spatial coordinate $\boldsymbol{x}^\alpha$, the constraint is $\boldsymbol{v}^\alpha = \boldsymbol{v}_0 + \boldsymbol{\omega} \times (\boldsymbol{x}^\alpha - \boldsymbol{x}_0)$.

The corresponding kinematic matrix block is:
$$ \mathbf{K}^{\alpha} = \begin{pmatrix} \mathbf{I}_{3 \times 3} & [\times(\boldsymbol{x}^{\alpha}-\boldsymbol{x}_{0})] \end{pmatrix} $$

## 4. Generalized Forces
The total generalized force on the rigid body aggregates the force $\boldsymbol{F}$ and torque $\boldsymbol{T}$ acting on the object:
```julia
struct RigidBodyForce{T} <: AbstractBodyForce
    F::SVector{3, T}
    T::SVector{3, T}
end
```
