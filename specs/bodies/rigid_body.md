# Rigid Body Specification

This specification defines the `RigidBody` type, representing an undeformable object submerged in the fluid. This implements the `AbstractBody` interface defined in `body.md`.

## 1. Type Definition

A rigid body is characterised by a reference configuration of points (material blobs) and a spatial frame representing its current configuration.

```julia
struct RigidBody{T <: AbstractFloat} <: AbstractBody
    # Material reference points (e.g. Vector{SVector{3, T}})
    reference_blobs::Vector{SVector{3, T}}
    
    # State: Translation and Orientation
    position::SVector{3, T}
    orientation::Orientation{T}
    
    # Optional constraints / prescribed forces
    prescribed_force::SVector{3, T}
    prescribed_torque::SVector{3, T}
end
```

*Note: The actual implementation may use `StructVector` or `StaticArrays` for optimal layout.*

## 2. Interface Fulfillment

- **Number of DOFs:** 6 (3 translation + 3 rotation).
- **Blob Positions:** The spatial position $\boldsymbol{x}^\alpha$ of a blob $\alpha$ with reference position $\boldsymbol{X}^\alpha$ is computed as:
  $$ \boldsymbol{x}^\alpha = \boldsymbol{x}_0 + \boldsymbol{R}(\boldsymbol{q}) \boldsymbol{X}^\alpha $$
  where $\boldsymbol{R}(\boldsymbol{q})$ is the rotation operator related to the quaternion.
  
## 3. Kinematic Map $\mathbf{K}$

The phase velocity $\dot{\boldsymbol{\psi}}$ consists of the translational velocity $\boldsymbol{v}_0$ and the angular velocity $\boldsymbol{\omega}$.
The kinematic map relates these to the blob velocities $\mathbf{v}$:
$$ \boldsymbol{v}^\alpha = \boldsymbol{v}_0 + \boldsymbol{\omega} \times (\boldsymbol{x}^\alpha - \boldsymbol{x}_0) $$

```julia
# Conceptual action:
for α in blobs
    r_alpha = x[α] - x_0
    v[α] = v_0 + cross(ω, r_alpha)
end
```

## 4. Adjoint Map $\mathbf{K}^T$

The adjoint map relates the blob forces $\mathbf{\Lambda}$ to the total generalized force $\mathbf{Q} = (\boldsymbol{F}, \boldsymbol{T})$ on the body:
$$ \boldsymbol{F} = \sum_{\alpha} \boldsymbol{\lambda}^\alpha $$
$$ \boldsymbol{T} = \sum_{\alpha} (\boldsymbol{x}^\alpha - \boldsymbol{x}_0) \times \boldsymbol{\lambda}^\alpha $$

```julia
# Conceptual action:
F = zero(SVector{3, Float64})  # or Float32
T = zero(SVector{3, Float64})  # or Float32
for α in blobs
    F += Λ[α]
    r_alpha = x[α] - x_0
    T += cross(r_alpha, Λ[α])
end
Q[1:3] = F
Q[4:6] = T
```

## 5. Storage Notes

To avoid repeated computation of spatial positions $\boldsymbol{x}^\alpha$ during the iterative solve (which requires them in the mobility tensor), the solver loop should eagerly compute and store them into the global `x` array *once* per time step before assembling the operator. The application of rotations can be made more efficient using our quaternion representation, do not compute an intermediate rotation matrix.
