# Matrix-Free Saddle-Point Operator Specification

This document defines the `SaddlePointOperator` implementing the linear operator $\mathcal{A}$ in `IterativeSolvers.jl` matrix-free format. It maps a stacked block vector $[\mathbf{\Lambda}, \dot{\boldsymbol{\psi}}_u]$ to the vector $y = [\mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u\dot{\boldsymbol{\psi}}_u, -\mathbf{K}_u^T\mathbf{\Lambda}]$.

This formulation seamlessly supports pure mobility ($d_u = d$), pure resistance ($d_u = 0$, where it operates solely on $\mathbf{\Lambda}$), and mixed problems by operating only on the unknown degrees of freedom.

## 1. Interface

```julia
struct SaddlePointOperator{T, M<:AbstractMobilityType, V<:AbstractVector, B<:AbstractVector{<:AbstractBody}}
    mob_type::M
    X::V
    bodies::B
    n_blobs::Int
    n_dofs_u::Int
end
```

## 2. Linear Action

The core method for `IterativeSolvers.jl` is `mul!(y, op::SaddlePointOperator, x)`. 

### State Layout Slicing

Let $N$ be `op.n_blobs` and $d_u$ be `op.n_dofs_u`. The lengths are:
- `x` and `y` are `Vector{T}` of length $3N + d_u$.

The vectors are sliced into:
- $\mathbf{\Lambda}$ view `x[1:3N]`
- $\dot{\boldsymbol{\psi}}_u$ view `x[3N+1:3N+d_u]` (empty if pure resistance)
- $\mathbf{y}_1$ view `y[1:3N]`
- $\mathbf{y}_2$ view `y[3N+1:3N+d_u]` (empty if pure resistance)

### 3. Implementation Steps

Given an input block vector $x = [\mathbf{\Lambda}, \dot{\boldsymbol{\psi}}_u]$, the `mul!` method computes the following into $y = [\mathbf{y}_1, \mathbf{y}_2]$:

1. **Mobility Action:** Calculate $\mathbf{y}_1 \leftarrow \mathbf{M} \mathbf{\Lambda}$.
   - Delegate to `apply_mobility!(y1, op.mob_type, op.X, Λ)`.
   - This applies the RPY (or other) tensor directly to the forces.

2. **Kinematic Action (Negative):** Update $\mathbf{y}_1 \leftarrow \mathbf{y}_1 - \mathbf{K}_u \dot{\boldsymbol{\psi}}_u$.
   - *(Skip if $d_u = 0$ / Pure Resistance)*
   - Iterate through `op.bodies`. For each body $i$:
     - Extract its slice $\dot{\boldsymbol{\psi}}_{u, i}$ from the unknown phase velocity vector $\dot{\boldsymbol{\psi}}_u$, respecting its specific DOF constraint masks.
     - Compute the contribution of this phase velocity to the blob velocities of the body.
     - Subtract this contribution from the corresponding slice in $\mathbf{y}_1$.

3. **Adjoint Kinematic Action (Negative):** Calculate $\mathbf{y}_2 \leftarrow -\mathbf{K}_u^T \mathbf{\Lambda}$.
   - *(Skip if $d_u = 0$ / Pure Resistance)*
   - Iterate through `op.bodies`. For each body $i$:
     - Extract its slice of blob forces $\mathbf{\Lambda}_i$ from the full force vector $\mathbf{\Lambda}$.
     - Compute the generalized force $-\mathbf{Q}_{u, i}$ exerted by these blob forces on its *unknown* DOFs, respecting the DOF constraint masks.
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
