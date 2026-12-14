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

# specs/mobility/half_space_rpb.md §Reported Settings; the wall is the domain's.
parameters(::RPBMobility{T}) where {T} =
    Dict{String,Any}("method" => "Rotne-Prager-Blake", "blob_radius" => one(T))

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

Wall image action [B_RPB(x_α, x_β) − G_RPY(x_α − x_β)] f_β for one blob pair, in
nondimensional units (a = μ = 1) — theory/mobility/rpb.md §1, in the matrix-free
form of specs/mobility/half_space_rpb.md §Kernel Structure:

    −G_RPY(R) + (2y₃² + 2/3) D(R) − 2y₃ S(R) − (2/3) S,₃(R) − (2/9) D,₃,₃(R)

with R = x_α − P x_β the vector from the image of blob β to blob α, y₃ the height
of blob β and P the reflection about the wall; the D,₃ terms of ΔD_RPY and ΔS_RPY
cancel. D, S, S,₃ and D,₃,₃ end in P, so they act on g = P f_β. No piecewise
branch: physical blobs cannot penetrate the wall, so ‖R‖ > 2a always.
"""
@inline function _rpb_image_velocity(
    x_α::SVector{3,T}, x_β::SVector{3,T}, f_β::SVector{3,T},
) where {T<:AbstractFloat}
    y_3 = x_β[3]
    image = SVector{3,T}(x_β[1], x_β[2], -y_3)
    R = x_α - image
    R_3 = R[3]
    g = SVector{3,T}(f_β[1], f_β[2], -f_β[3])
    g_3 = g[3]
    e_3 = SVector{3,T}(0, 0, 1)
    R_dot_g = dot(R, g)
    inv_R2 = 1 / dot(R, R)
    inv_R3 = inv_R2 * sqrt(inv_R2)
    inv_R5 = inv_R3 * inv_R2
    inv_R7 = inv_R5 * inv_R2
    inv_8π = T(1) / (8 * T(π))
    # D(R)g and S(R)g — theory/mobility/rpb.md §0
    D_g = inv_8π * (inv_R3 * g - 3 * R_dot_g * inv_R5 * R)
    S_g = R_3 * D_g + inv_8π * inv_R3 * (g_3 * R - R_dot_g * e_3)
    # S,₃(R)g and D,₃,₃(R)g — theory/mobility/rpb.md §1
    S3_g = inv_8π * (
        (inv_R3 - 3 * R_3^2 * inv_R5) * g +
        (15 * R_3^2 * inv_R7 - 3 * inv_R5) * R_dot_g * R -
        6 * R_3 * inv_R5 * g_3 * R
    )
    D33_g = inv_8π * (
        (15 * R_3^2 * inv_R7 - 3 * inv_R5) * g - 6 * inv_R5 * g_3 * e_3 +
        30 * R_3 * inv_R7 * (g_3 * R + R_dot_g * e_3) +
        (15 - 105 * R_3^2 * inv_R2) * inv_R7 * R_dot_g * R
    )
    # B_RPB − G_RPY(x_α − x_β) — theory/mobility/rpb.md §1; the image
    # Stokeslet reuses the RPY pair kernel at the image point
    return -_rpy_pair_velocity(x_α, image, f_β) +
        (2 * y_3^2 + T(2) / 3) * D_g - 2 * y_3 * S_g -
        T(2) / 3 * S3_g - T(2) / 9 * D33_g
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
  - self:  M^αα = (1/6π) diag(μ_∥, μ_∥, μ_⊥) with h = z_α and
      μ_∥ = 1 - 9/(16h) + 1/(8h³) - 1/(16h⁵),  μ_⊥ = 1 - 9/(8h) + 1/(2h³) - 1/(8h⁵)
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
        μ_par = self_coeff * (1 - T(9) / (16 * h) + 1 / (8 * h^3) - 1 / (16 * h^5))
        μ_perp = self_coeff * (1 - T(9) / (8 * h) + 1 / (2 * h^3) - 1 / (8 * h^5))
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
