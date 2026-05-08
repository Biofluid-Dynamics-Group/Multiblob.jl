"""
    _fibonacci_sphere(num_blobs::Int, sphere_radius::T) -> Vector{SVector{3,T}}

Generate `num_blobs` approximately uniformly distributed reference blob positions
on a sphere of radius `sphere_radius` using the Fibonacci lattice.

The construction is deterministic for fixed inputs — specs/bodies/rigid_sphere.md
§Discretisation.
"""
function _fibonacci_sphere(num_blobs::Int, sphere_radius::T) where {T<:AbstractFloat}
    reference_blobs = Vector{SVector{3,T}}(undef, num_blobs)
    azimuthal_step = T(2π) * (sqrt(T(5)) - 1) / 2   # 2π/φ, golden angle
    for i in 1:num_blobs
        polar_angle = acos(T(1) - T(2) * (i - 1) / num_blobs)
        azimuthal_angle = azimuthal_step * (i - 1)
        reference_blobs[i] = sphere_radius * SVector{3,T}(
            sin(polar_angle) * cos(azimuthal_angle),
            sin(polar_angle) * sin(azimuthal_angle),
            cos(polar_angle)
        )
    end
    return reference_blobs
end

"""
    RigidSphere(
        num_blobs, sphere_radius, center_position, orientation,
        prescribed_mask, prescribed_velocity_values, prescribed_force_values
    ) -> RigidBody

Construct a rigid body with Fibonacci-sphere reference blobs.

Wraps constant prescription vectors in `Base.Returns` for type-stable callable storage;
see the `RigidBody` docstring for the type-parameter rationale.
"""
function RigidSphere(
    num_blobs::Int,
    sphere_radius::T,
    center_position::SVector{3,T},
    orientation::Orientation{T},
    prescribed_mask::SVector{6,Bool},
    prescribed_velocity_values::SVector{6,T},
    prescribed_force_values::SVector{6,T}
) where {T<:AbstractFloat}
    return RigidBody(
        center_position,
        orientation,
        _fibonacci_sphere(num_blobs, sphere_radius),
        prescribed_mask,
        Returns(prescribed_velocity_values),
        Returns(prescribed_force_values)
    )
end