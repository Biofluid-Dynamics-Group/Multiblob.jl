"""
    RPYMobility{T<:AbstractFloat} <: AbstractMobility

Free-space Rotne-Prager-Yamakawa mobility in nondimensional form (a = μ = 1).
Matrix-free: action computed by O(N²) pairwise blob traversal — theory/mobility/rpy.md.
"""
struct RPYMobility{T<:AbstractFloat} <: AbstractMobility end

"""
    apply_mobility!(blob_velocities, ::RPYMobility{T}, blob_positions, blob_forces) -> Nothing

Overwrite `blob_velocities` with the RPY mobility action on `blob_forces`.

Flat array layout: blob α occupies indices 3α−2, 3α−1, 3α — specs/array-layout/array_layout.md.
Nondimensional RPY kernel (a = μ = 1) — theory/mobility/rpy.md §2:
  - self:        M^αα = (1/6π) I
  - far-field  (r ≥ 2): M^αβ = (1/8πr)[(1 + 2/3r²)I + (1 − 2/r²) r̂⊗r̂]
  - overlapping (r < 2): M^αβ = (1/6π)[(1 − 9r/32)I + (3r/32) r̂⊗r̂]
"""
function apply_mobility!(
    blob_velocities::AbstractVector,
    ::RPYMobility{T},
    blob_positions::AbstractVector,
    blob_forces::AbstractVector
) where {T<:AbstractFloat}
    n_blobs = length(blob_positions) ÷ 3
    self_coeff = T(1) / (6 * T(π))
    fill!(blob_velocities, zero(T))
    for α in 1:n_blobs
        α1 = 3α - 2
        x_α = SVector{3,T}(blob_positions[α1], blob_positions[α1+1], blob_positions[α1+2])
        f_α = SVector{3,T}(blob_forces[α1], blob_forces[α1+1], blob_forces[α1+2])
        v_α = self_coeff * f_α
        for β in 1:n_blobs
            β == α && continue
            β1 = 3β - 2
            x_β = SVector{3,T}(blob_positions[β1], blob_positions[β1+1], blob_positions[β1+2])
            f_β = SVector{3,T}(blob_forces[β1], blob_forces[β1+1], blob_forces[β1+2])
            r     = x_β - x_α
            r_sq  = dot(r, r)
            r_norm = sqrt(r_sq)
            if r_norm >= 2
                # far-field RPY — theory/mobility/rpy.md §2.2, r ≥ 2a
                inv_r   = 1 / r_norm
                c1 = (1 + T(2)/T(3) / r_sq) * inv_r / (8 * T(π))
                c2 = (1 - T(2) / r_sq) * inv_r / (r_sq * 8 * T(π))
                v_α += c1 * f_β + c2 * dot(r, f_β) * r
            else
                # overlapping RPY — theory/mobility/rpy.md §2.2, r < 2a
                c1 = (1 - T(9) * r_norm / T(32)) * self_coeff
                # c2 * (r ⊗ r) f_β = (3r/32·self_coeff/r²) dot(r,f_β) r; safe when r_norm=0 (c2=0)
                c2 = r_sq > 0 ? T(3) * r_norm / T(32) * self_coeff / r_sq : zero(T)
                v_α += c1 * f_β + c2 * dot(r, f_β) * r
            end
        end
        blob_velocities[α1]   = v_α[1]
        blob_velocities[α1+1] = v_α[2]
        blob_velocities[α1+2] = v_α[3]
    end
    return nothing
end
