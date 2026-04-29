# Matrix-Free Constrained Block Operator Specification

This document defines the `ConstrainedBlockOperator` implementing the linear operator $\mathcal{A}$ in `IterativeSolvers.jl` matrix-free format. It maps a stacked block vector $[\mathbf{\Lambda}, \dot{\boldsymbol{\psi}}]$ to the residual vector $y = [\mathbf{M}\mathbf{\Lambda} - \mathbf{K}\dot{\boldsymbol{\psi}}, -\mathbf{K}^T\mathbf{\Lambda}]$.

## 1. Interface

```julia
struct ConstrainedBlockOperator{T, M<:AbstractMobilityType, V<:AbstractVector, B<:AbstractVector{<:AbstractBody}}
    mob_type::M
    X::V
    bodies::B
    n_blobs::Int
    n_dofs::Int
end
```

## 2. Linear Action

The core method for `IterativeSolvers.jl` is `mul!(y, op::ConstrainedBlockOperator, x)`. 

### State Layout Slicing

Let $N$ be `op.n_blobs` and $d$ be `op.n_dofs`. The lengths are:
- `x` and `y` are `Vector{Float64}` of length $3N + d$.

The vectors are sliced into:
- $\mathbf{\Lambda}$ view `x[1:3N]`
- $\dot{\boldsymbol{\psi}}$ view `x[3N+1:3N+d]`
- $\mathbf{y}_1$ view `y[1:3N]`
- $\mathbf{y}_2$ view `y[3N+1:3N+d]`

### 3. Implementation Steps

Given an input block vector $x = [\mathbf{\Lambda}, \dot{\boldsymbol{\psi}}]$, the `mul!` method computes the following into $y = [\mathbf{y}_1, \mathbf{y}_2]$:

1. **Mobility Action:** Calculate $\mathbf{y}_1 \leftarrow \mathbf{M} \mathbf{\Lambda}$.
   - Delegate to `mobility!(y1, op.mob_type, op.X, Λ)`.
   - This applies the RPY (or other) tensor directly to the forces.

2. **Kinematic Action (Negative):** Update $\mathbf{y}_1 \leftarrow \mathbf{y}_1 - \mathbf{K} \dot{\boldsymbol{\psi}}$.
   - Iterate through `op.bodies`. For each body $i$:
     - Extract its slice $\dot{\boldsymbol{\psi}}_i$ from the full phase velocity vector $\dot{\boldsymbol{\psi}}$.
     - Compute the contribution of this phase velocity to the blob velocities of the body.
     - Subtract this contribution from the corresponding slice in $\mathbf{y}_1$.

3. **Adjoint Kinematic Action (Negative):** Calculate $\mathbf{y}_2 \leftarrow -\mathbf{K}^T \mathbf{\Lambda}$.
   - Iterate through `op.bodies`. For each body $i$:
     - Extract its slice of blob forces $\mathbf{\Lambda}_i$ from the full force vector $\mathbf{\Lambda}$.
     - Compute the generalized force $-\mathbf{Q}_i$ exerted by these blob forces.
     - Store this generalized force into the corresponding slice in $\mathbf{y}_2$.

## 4. Zero Allocation Requirement

The `mul!` operation must be completely non-allocating. All slices should use `view` and `reinterpret` internally, and iterative operations should update elements in place.

## 5. Construction

A constructor for this operator calculates $N$ and $d$ and creates the necessary structs without allocating large intermediate memory blocks. The operator is designed to be recreated or updated at each time step because it depends on the instantaneous blob positions `X`.

```julia
function ConstrainedBlockOperator(mob_type::AbstractMobilityType, X::AbstractVector, bodies::AbstractVector{<:AbstractBody})
    # Compute n_blobs and n_dofs from bodies
    # Return constructed operator
end
```
