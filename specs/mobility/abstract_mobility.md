# Abstract Mobility Interface Specification

The mobility operator $\mathbf{M}$ maps the hydrodynamic forces on the blobs $\mathbf{\Lambda}$ to their resulting velocities $\mathbf{v}$ via the relation:
$$
  \mathbf{v} = \mathbf{M} \mathbf{\Lambda}
$$

To enforce the deep module principle and ensure zero-allocation matrix-free solves with `IterativeSolvers.jl`, the mobility interface is split into two components: 
1. **Physical Mobility Types**: Types that define the physics (e.g., free space, periodic, confined) independent of the blob states.
2. **Matrix-Free Linear Operators**: Wrapper types that bind a physical mobility type to an instantaneous configuration of blobs $\mathbf{x}$ to satisfy the standard `LinearAlgebra` and `IterativeSolvers.jl` interfaces.

---

## 1. Physical Mobility Types

All mobility formulations must subtype `AbstractMobilityType`. A mobility struct should contain *only* problem definitions (e.g. domain boundaries). It must **not** store or cache the instantaneous positions $\mathbf{x}$ of the blobs.

```julia
abstract type AbstractMobilityType end
```

### Core Method: `mobility_action!`

Every concrete type must implement the deep core function `mobility_action!`. This function computes the action of the mobility operator and writes the result in-place.

```julia
"""
    mobility_action!(V::AbstractVector, mob_type::AbstractMobilityType, X::AbstractVector, Λ::AbstractVector)

Compute the action of the mobility type on the forces `Λ` given the blob positions `x`, 
and store the resulting velocities in `v`. 

This operation must be completely allocation-free (`@allocated` == 0) to support high-performance iterative solves.
"""
function mobility_action!(v::AbstractVector, mob_type::AbstractMobilityType, x::AbstractVector, Λ::AbstractVector)
    # ... Implementation goes here ...
end
```

*Design Note (General vs. Special):* Using `AbstractVector` instead of hardcoding `StructVector{SVector{3, Float64}}` ensures flexibility for precision and hardware. The solver is strictly 3D, but this interface allows the underlying arrays to seamlessly use single precision (`Float32`) or double precision (`Float64`), and to reside on the CPU (`Vector`) or GPU (`CuArray`, `ROCArray`, etc.) without changing the physics code.

---

## 2. Iterative Solver Interface

`IterativeSolvers.jl` algorithms (like `gmres`) expect a linear operator $A$ that supports `mul!(y, A, x)`, `Base.size(A)`, and `Base.eltype(A)`. 

Because the mobility matrix depends on the instantaneous positions $\mathbf{x}$, we provide a standard adapter `MobilityOperator` that closes over the positions for the duration of a single timestep solve.

```julia
import LinearAlgebra: mul!

"""
    MobilityOperator{T, M<:AbstractMobilityType, x<:AbstractVector}

A matrix-free linear operator that binds a `mob_type` to a specific 3D configuration `x`.
Acts as the matrix `A` in `IterativeSolvers.jl`.
"""
struct MobilityOperator{T, M<:AbstractMobilityType, x<:AbstractVector}
    mob_type::M
    x::x
    n_dofs::Int
end

# Constructor infers the degrees of freedom for a strictly 3D solver.
# Assuming x contains 3D entities (e.g., SVector{3, T}).
function MobilityOperator(mob_type::AbstractMobilityType, x::AbstractVector)
    n_dofs = length(x) * 3
    T = eltype(eltype(x)) # Extracts precision (Float32/Float64) from e.g., SVector{3, Float32}
    return MobilityOperator{T, typeof(mob_type), typeof(x)}(mob_type, x, n_dofs)
end

Base.size(op::MobilityOperator) = (op.n_dofs, op.n_dofs)
Base.size(op::MobilityOperator, d::Int) = op.n_dofs
Base.eltype(::MobilityOperator{T}) where {T} = T

"""
    mul!(v, op::MobilityOperator, Λ)

Adapter for `IterativeSolvers.jl`. Delegates to the core `mobility!` function.
"""
function mul!(v::AbstractVector, op::MobilityOperator, Λ::AbstractVector)
    mobility_action!(v, op.mob_type, op.x, Λ)
    return v
end

# Standard Base.* for convenience outside of hot loops
Base.:*(op::MobilityOperator, Λ::AbstractVector) = mul!(similar(Λ), op, Λ)
```

## Extensibility & Cognitive Load

This split design strictly adheres to the principle of **Information Hiding**:
- The linear solver (`IterativeSolvers.jl`) knows nothing about physics, boundaries, or positions. It only sees a `MobilityOperator` that implements `mul!`.
- The physical types (`AbstractMobilityType`) know nothing about Krylov subspaces or GMRES state caching. They only map 3D positions and forces to velocities. 
- The user handles the temporal decomposition: Create mobility type once $\to$ at each timestep, wrap `MobilityOperator(mob_type, X)` $\to$ solve. There are no hidden caching bugs or unknown unknowns regarding when `X` updates.

## Performance


## References

### Specifications

### Theory
