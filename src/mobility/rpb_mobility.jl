raw"""
    RPBMobility{T<:AbstractFloat} <: AbstractMobility

Rotne-Prager-Blake mobility for half-space Stokes flow with a no-slip
plane at $z = 0$. The Blake tensor regularised for spherical blobs of
hydrodynamic radius `a`, analogous to how RPY regularises the
Oseen-Burgers tensor — theory/mobility/rpb.md, specs/mobility/half_space_rpb.md.

The wall position is fixed by the domain; this mobility carries no
field. Type parameter `T` propagates the floating-point element type
through the system.
"""
struct RPBMobility{T<:AbstractFloat} <: AbstractMobility end

"""
    _validate_initial_blob_positions!(workspace, ::RPBMobility{T}) -> Nothing

Half-space initial-condition guard — specs/mobility/half_space_rpb.md
§Validation: every initial blob must satisfy z ≥ a (= 1 nondimensionally).
Writes the initial spatial blob positions into `workspace.blob_positions`
as a side effect (they are recomputed every timestep anyway) and throws an
`ArgumentError` naming the body, the blob, and the offending height on the
first violation. Runs once at `Simulation` construction; the kernel itself
stays branch-free.
"""
function _validate_initial_blob_positions!(
    workspace, ::RPBMobility{T},
) where {T<:AbstractFloat}
    for i in eachindex(workspace.bodies)
        blob_indices = workspace.body_blob_ranges[i]
        write_blob_positions!(
            workspace.blob_positions, workspace.bodies[i], blob_indices,
        )
        for (local_blob, global_blob) in enumerate(blob_indices)
            z = workspace.blob_positions[3 * global_blob]
            if z < 1
                throw(ArgumentError(
                    "HalfSpace initial condition violated: body $i, blob " *
                    "$local_blob sits at z = $z below the blob radius a = 1. " *
                    "Every blob must start inside the half-space with z ≥ a — " *
                    "specs/mobility/half_space_rpb.md §Validation.",
                ))
            end
        end
    end
    return nothing
end

"""
    _rpb_image_velocity(x_α, x_β, f_β) -> SVector{3,T}

Wall image-system action [T' + (1/6)T''] f_β for one blob pair, in
nondimensional units (a = μ = 1) — theory/mobility/rpb.md §1, in the
matrix-free form of specs/mobility/half_space_rpb.md §Kernel Structure.

R = x_α - M x_β is the vector from the image of blob β to blob α, with
R₃ = h_α + h_β and R* = M R (M the reflection tensor). No piecewise
branch: physical blobs cannot penetrate the wall, so R > 2a always.
"""
@inline function _rpb_image_velocity(
    x_α::SVector{3,T}, x_β::SVector{3,T}, f_β::SVector{3,T},
) where {T<:AbstractFloat}
    h_α = x_α[3]
    h_β = x_β[3]
    R = SVector{3,T}(x_α[1] - x_β[1], x_α[2] - x_β[2], h_α + h_β)
    R_sq = dot(R, R)
    R_norm = sqrt(R_sq)
    R_star = SVector{3,T}(R[1], R[2], -R[3])
    e_3 = SVector{3,T}(0, 0, 1)
    Mf = SVector{3,T}(f_β[1], f_β[2], -f_β[3])
    R_dot_f = dot(R, f_β)
    Rs_dot_f = dot(R_star, f_β)
    inv_8π = T(1) / (8 * T(π))
    inv_4π = T(1) / (4 * T(π))
    inv_R = 1 / R_norm
    inv_R3 = inv_R / R_sq
    # T' — theory/mobility/rpb.md §1, base image tensor
    v = -inv_8π * inv_R * (f_β + R_dot_f / R_sq * R)
    v -= h_α * h_β * inv_4π * inv_R3 * (Mf - 3 * Rs_dot_f / R_sq * R)
    v += h_β * inv_4π * inv_R3 * (f_β[3] * R + Rs_dot_f * e_3)
    # (1/6) T'' — theory/mobility/rpb.md §1, finite-size Laplacian correction
    R_3 = R[3]
    v += inv_8π * inv_R3 / 6 * (
        -4 * f_β + 6 / R_sq * (R_dot_f * R + Rs_dot_f * R_star) +
        12 * R_3^2 / R_sq * Mf - 60 * R_3^2 / R_sq^2 * Rs_dot_f * R +
        12 * R_3 / R_sq * (Rs_dot_f * e_3 - f_β[3] * R)
    )
    return v
end

"""
    apply_mobility!(
        blob_velocities, ::RPBMobility{T}, blob_positions, blob_forces,
    ) -> Nothing

Overwrite `blob_velocities` with the RPB mobility action on `blob_forces`.

Flat array layout: blob α occupies indices
3α-2, 3α-1, 3α — specs/array-layout/array_layout.md.
Nondimensional RPB kernel (a = μ = 1) — theory/mobility/rpb.md §2,
specs/mobility/half_space_rpb.md §Nondimensionalisation:
  - self:  M^αα = (1/6π) diag(μ_∥, μ_∥, μ_⊥) with
      μ_∥ = 1 - 9/(16h) + 1/(8h³),  μ_⊥ = 1 - 9/(8h) + 1/(2h³),  h = z_α
  - cross: M^αβ = free-space RPY (`_rpy_pair_velocity`) + wall image
    system (`_rpb_image_velocity`).

Assumes every blob satisfies z > 0; positive semidefiniteness holds for
z > a — specs/mobility/half_space_rpb.md §Preconditions.
"""
function apply_mobility!(
    blob_velocities::AbstractVector,
    ::RPBMobility{T},
    blob_positions::AbstractVector,
    blob_forces::AbstractVector,
) where {T<:AbstractFloat}
    n_blobs = length(blob_positions) ÷ 3
    self_coeff = T(1) / (6 * T(π))
    fill!(blob_velocities, zero(T))
    for α in 1:n_blobs
        rα = blob_range(α)
        x_α = SVector{3,T}(@view(blob_positions[rα]))
        f_α = SVector{3,T}(@view(blob_forces[rα]))
        # wall-corrected self-mobility — theory/mobility/rpb.md §2.1
        h = x_α[3]
        μ_par = self_coeff * (1 - T(9) / (16 * h) + 1 / (8 * h^3))
        μ_perp = self_coeff * (1 - T(9) / (8 * h) + 1 / (2 * h^3))
        v_α = SVector{3,T}(μ_par * f_α[1], μ_par * f_α[2], μ_perp * f_α[3])
        for β in 1:n_blobs
            β == α && continue
            rβ = blob_range(β)
            x_β = SVector{3,T}(@view(blob_positions[rβ]))
            f_β = SVector{3,T}(@view(blob_forces[rβ]))
            v_α += _rpy_pair_velocity(x_α, x_β, f_β)
            v_α += _rpb_image_velocity(x_α, x_β, f_β)
        end
        @views blob_velocities[rα] .= v_α
    end
    return nothing
end
