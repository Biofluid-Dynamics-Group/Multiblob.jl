# Matrix-Free Saddle-Point Operator Specification

This document defines the `SaddlePointOperator` implementing the linear operator $\mathcal{A}$ in `IterativeSolvers.jl` matrix-free format. It maps a stacked block vector $[\mathbf{\Lambda}, \dot{\mathbf{\psi}}_u]$ to the vector $y = [\mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u\dot{\mathbf{\psi}}_u, -\mathbf{K}_u^T\mathbf{\Lambda}]$.

This formulation seamlessly supports pure mobility ($d_u = d$), pure resistance ($d_u = 0$, where it operates solely on $\mathbf{\Lambda}$), and mixed problems by operating only on the unknown degrees of freedom.

## 1. Interface

```julia
struct SaddlePointOperator{T, M<:AbstractMobilityType, x<:AbstractVector, B<:AbstractVector{<:AbstractBody}}
    mob_type::M
    x::x
    bodies::B
    n_blobs::Int
    n_dofs_u::Int
    
    # Pre-computed mapping for fast extraction during mul!
    # global_u_indices[i] gives the indices in the stacked u vector
    # local_dof_indices[i] gives the active dof indices for body i belonging to set u (unknown velocity, known force)
    global_u_indices::Vector{Vector{Int}}
    local_dof_indices::Vector{Vector{Int}}
end
```

## 2. Linear Action

The core method for `IterativeSolvers.jl` is `mul!(y, op::SaddlePointOperator, x)`. 

### State Layout Slicing

Let $N$ be `op.n_blobs` and $d_u$ be `op.n_dofs_u`. The lengths are:
- `x` and `y` are `Vector{T}` of length $3N + d_u$.

The vectors are sliced into:
- $\mathbf{\Lambda}$ view `x[1:3N]`
- $\dot{\mathbf{\psi}}_u$ view `x[3N+1:3N+d_u]` (empty if pure resistance)
- $\mathbf{y}_1$ view `y[1:3N]`
- $\mathbf{y}_2$ view `y[3N+1:3N+d_u]` (empty if pure resistance)

## 3. Implementation Steps

Given an input block vector $x = [\mathbf{\Lambda}, \dot{\mathbf{\psi}}_u]$, the `mul!` method computes the following into $y = [\mathbf{y}_1, \mathbf{y}_2]$:

1. **Mobility Action:** Calculate $\mathbf{y}_1 \leftarrow \mathbf{M} \mathbf{\Lambda}$.
   - Delegate to `mobility_action!(y1, op.mob_type, op.x, Λ)`.
   - This applies the RPY (or other) tensor directly to the forces.

2. **Kinematic Action (Negative):** Update $\mathbf{y}_1 \leftarrow \mathbf{y}_1 - \mathbf{K}_u \dot{\mathbf{\psi}}_u$.
   - *(Skip if $d_u = 0$ / Pure Resistance)*
   - Iterate through `op.bodies`. For each body $i$:
     - Use `op.global_u_indices[i]` and `op.local_dof_indices[i]` to extract $\dot{\mathbf{\psi}}_{u, i}$.
     - Reconstruct the full phase velocity `SVector` (missing DOFs are set to 0, since their prescribed values are handled in the RHS of the linear system).
     - Compute the contribution of this reconstructed phase velocity to the blob velocities via `kinematic_action!`.
     - Subtract this contribution from the corresponding slice in $\mathbf{y}_1$.

3. **Adjoint Kinematic Action (Negative):** Calculate $\mathbf{y}_2 \leftarrow -\mathbf{K}_u^T \mathbf{\Lambda}$.
   - *(Skip if $d_u = 0$ / Pure Resistance)*
   - Iterate through `op.bodies`. For each body $i$:
     - Compute the *full* generalized force $\mathbf{Q}_i$ exerted by its blob forces $\mathbf{\Lambda}_i$ via `adjoint_kinematic_action!`.
     - Extract *only* the generalized forces corresponding to the unknown phase velocities using `op.local_dof_indices[i]`.
     - Store $\mathbf{-Q}_{u, i}$ into `op.global_u_indices[i]` within $\mathbf{y}_2$.

## 4. Zero Allocation Requirement

The `mul!` operation must be completely non-allocating. All slices should use `view` and `reinterpret` internally, and iterative operations should update elements in place.

## 5. Construction

A constructor for this operator calculates $N$ and $d_{u}$ and creates the necessary structs without allocating large intermediate memory blocks. The operator is designed to be recreated or updated at each time step because it depends on the instantaneous blob positions `X`.

```julia
function SaddlePointOperator(mob_type::AbstractMobilityType, X::AbstractVector, bodies::AbstractVector{<:AbstractBody})
    n_blobs = sum(num_blobs, bodies)
    
    global_u_indices = Vector{Vector{Int}}(undef, length(bodies))
    local_dof_indices = Vector{Vector{Int}}(undef, length(bodies))
    
    current_u_idx = 1
    for (i, body) in enumerate(bodies)
        mask = unknown_dofs_mask(body)
        active_locals = findall(mask)
        n_active = length(active_locals)
        
        local_dof_indices[i] = active_locals
        global_u_indices[i] = collect(current_u_idx:(current_u_idx + n_active - 1))
        
        current_u_idx += n_active
    end
    
    n_dofs_u = current_u_idx - 1
    
    return SaddlePointOperator(mob_type, X, bodies, n_blobs, n_dofs_u, global_u_indices, local_dof_indices)
end
```

## Performance

## References

### Specifications

### Theory
