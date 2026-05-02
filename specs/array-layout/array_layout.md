# Array Layout

This specification details the global data arrays used to represent the phase variables and their derivatives in a matrix-free solver loop, adhering to the SoA and zero-allocation requirements.

## 1. Global Ordering

To construct the global arrays, a deterministic ordering is required:
- **Blob order**: contiguous by body ($i$), then component ($c$), then local blob index ($\alpha$).
- **Phase order**: contiguous by body ($i$), then component ($c$), then local phase component ($p$).

This ordering maps directly to the global vectors:
$$
\mathbf{\Lambda} \in \mathbb{R}^{3N}, \quad \mathbf{v} \in \mathbb{R}^{3N}, \quad \dot{\mathbf{\psi}} \in \mathbb{R}^{d}, \quad \mathbf{Q} \in \mathbb{R}^{d}.
$$

## 2. Global System Arrays

To represent the full state of $N$ blobs, the global arrays must support optimal memory layout for vectorised/SIMD operations (especially in the mobility operator).

The canonical layout for hot loops (e.g., `IterativeSolvers.jl`) is a dense `SVector{3N, T} where T <: AbstractFloat` of size $3N$.
To maintain logical entity structures without changing the memory layout, `StructArrays.jl` combined with `reinterpret` is used.

### Array Declarations

```julia
# T can be Float32 or Float64 based on user preference
T = Float64 # or Float32

# 1. Base storage for linear algebra solver
Λ_flat = zeros(T, 3 * N)
v_flat = zeros(T, 3 * N)
x_flat = zeros(T, 3 * N)

# 2. Reinterpret for vector algebra
Λ_SVec = reinterpret(SVector{3, T}, Λ_flat)
v_SVec = reinterpret(SVector{3, T}, v_flat)
x_SVec = reinterpret(SVector{3, T}, x_flat)

# 3. StructArrays adapter (optional but useful for abstraction)
struct Blob{T<:AbstractFloat}
    position::SVector{3, T}
    velocity::SVector{3, T}
    force::SVector{3, T}
end

blobs = StructArray{Blob{T}}((position=X_SVec, velocity=v_SVec, force=Λ_SVec))
```

## 3. Solver State Layout

The iterative solver acts on a combined state vector containing both the forces $\mathbf{\Lambda}$ and the unknown phase velocities $\dot{\mathbf{\psi}}_u$.

Let $d_u$ be the number of unknown phase velocity DOFs (degrees of freedom where the generalised force $\mathbf{Q}_u$ is prescribed).

The stacked block vector for GMRES is `Vector{T}` of size $3N + d_u$.

```julia
x_gmres = Vector{T}(undef, 3*N + d_u)

# Slicing views
Λ_view = view(x_gmres, 1:3N)
ψ_dot_u_view = view(x_gmres, 3N+1:3N+d_u)
```

This ensures that the GMRES iterations do not allocate any additional memory, operating directly on the block-vector representation.

## 4. Data Flow

1. **Initialization:**
   - Allocate `x`, `Λ`, `v`, and `x_gmres` arrays.
2. **Setup per Step:**
   - Eagerly populate `x` with the current spatial positions of all blobs using `communicate_blob_positions!`.
   - Traverse all bodies and construct the right-hand side vector `b = [K_k * ψ_dot_k, -Q_u]`. This includes projecting the known prescribed velocities $\dot{\mathbf{\psi}}_k$ through the kinematic block $\mathbf{K}_k$ and stacking the known prescribed forces $-\mathbf{Q}_u$.
3. **Linear Solve:**
   - Use `GMRES` on the `SaddlePointOperator` acting on `x_gmres` to find $\mathbf{\Lambda}$ and $\dot{\mathbf{\psi}}_u$.
4. **Post-Solve:**
   - Recover the unknown reaction forces $\mathbf{Q}_k$ corresponding to the prescribed velocities using $\mathbf{Q}_k = \mathbf{K}_k^T \mathbf{\Lambda}$.
5. **Time Integration:**
   - Update body states by advancing the phase variables using the combined phase velocity field (composed of the newly solved $\dot{\mathbf{\psi}}_u$ and the prescribed $\dot{\mathbf{\psi}}_k$).

## Performance

## References

### Specifications

### Theory
