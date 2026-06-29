raw"""
    RPBMobility{T<:AbstractFloat} <: AbstractMobility

Rotne-Prager-Blake mobility for half-space Stokes flow with a no-slip
plane at $z = 0$. The Blake tensor regularised for spherical blobs of
hydrodynamic radius `a`, analogous to how RPY regularises the
Oseen-Burgers tensor — theory/mobility/rpb.md, specs/mobility/half_space_rpb.md.

The wall position is fixed by the domain; this mobility carries no
field. Type parameter `T` propagates the floating-point element type
through the system.

The analytical kernel is not yet implemented; calling `apply_mobility!`
errors with a grep-able stub message. The kernel ships in a follow-up
pass.
"""
struct RPBMobility{T<:AbstractFloat} <: AbstractMobility end

"""
    apply_mobility!(
        blob_velocities, ::RPBMobility{T}, blob_positions, blob_forces,
    ) -> Nothing

Stub: errors with `"RPB kernel not yet implemented; awaiting analytical formula"`.
The error message is the bookmark for the kernel-fill pass —
specs/mobility/half_space_rpb.md.
"""
function apply_mobility!(
    ::AbstractVector,
    ::RPBMobility{T},
    ::AbstractVector,
    ::AbstractVector,
) where {T<:AbstractFloat}
    error("RPB kernel not yet implemented; awaiting analytical formula")
end
