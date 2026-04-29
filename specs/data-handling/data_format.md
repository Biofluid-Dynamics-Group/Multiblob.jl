# Data Format and Array Layout

This specification details the global data arrays used to represent the phase variables and their derivatives in a matrix-free solver loop, adhering to the SoA and zero-allocation requirements.

## 1. Global System Arrays

To represent the full state of $N$ blobs, the global arrays must support optimal memory layout for vectorised/SIMD operations (especially in the `MobilityOperator`).

The canonical layout for hot loops (e.g., `IterativeSolvers.jl`) is a dense `Vector{Float64}` of size $3N$.
To maintain logical entity structures without changing the memory layout, `StructArrays.jl` combined with `reinterpret` is used.

### Array Declarations

```julia
# 1. Base storage for linear algebra solver
Λ_flat = zeros(Float64, 3 * N)
v_flat = zeros(Float64, 3 * N)
X_flat = zeros(Float64, 3 * N)

# 2. Reinterpret for vector algebra
Λ_SVec = reinterpret(SVector{3, Float64}, Λ_flat)
v_SVec = reinterpret(SVector{3, Float64}, v_flat)
X_SVec = reinterpret(SVector{3, Float64}, X_flat)

# 3. StructArrays adapter (optional but useful for abstraction)
struct Blob
    position::SVector{3, Float64}
    velocity::SVector{3, Float64}
    force::SVector{3, Float64}
end

blobs = StructArray{Blob}(position=X_SVec, velocity=v_SVec, force=Λ_SVec)
```

## 2. Solver State Layout

The iterative solver acts on a combined state vector containing both the forces $\mathbf{\Lambda}$ and the phase velocities $\dot{\boldsymbol{\psi}}$.

Let $d$ be the total number of degrees of freedom.

The stacked block vector for GMRES is `Vector{Float64}` of size $3N + d$.

```julia
x_gmres = Vector{Float64}(undef, 3*N + d)

# Slicing views
Λ_view = view(x_gmres, 1:3N)
ψ_dot_view = view(x_gmres, 3N+1:3N+d)
```

This ensures that the GMRES iterations do not allocate any additional memory, operating directly on the block-vector representation.

## 3. Data Flow

1. **Initialization:**
   - Allocate `X`, `Λ`, `v`, and `x_gmres` arrays.
2. **Setup per Step:**
   - Eagerly populate `X` with the current spatial positions of all blobs using `update_blob_positions!`.
   - Setup the right-hand side `b = [0, -Q]` mapping the generalized forces from the bodies.
3. **Linear Solve:**
   - Use `GMRES` on the `ConstrainedBlockOperator` acting on `x_gmres`.
4. **Time Integration:**
   - Update body states using the resulting $\dot{\boldsymbol{\psi}}$ slice from `x_gmres`.
