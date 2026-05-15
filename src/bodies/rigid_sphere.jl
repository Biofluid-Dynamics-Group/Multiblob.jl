"""
    _fibonacci_sphere(num_blobs::Int, sphere_radius::T) -> Vector{SVector{3,T}}

Generate `num_blobs` approximately uniformly distributed reference blob positions
on a sphere of radius `sphere_radius` using the Fibonacci lattice.

The construction is deterministic for fixed inputs — specs/bodies/rigid_sphere.md
§Discretisation.
"""
function _fibonacci_sphere(num_blobs::Int, sphere_radius::T) where {T<:AbstractFloat}
    reference_blobs = Vector{SVector{3,T}}(undef, num_blobs)
    azimuthal_step = T(2π) * (sqrt(T(5)) - 1) / 2  # 2π/φ, golden angle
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
        num_blobs, sphere_radius, centre_position, orientation, prescriptions
    ) -> RigidBody

Construct a rigid body with Fibonacci-sphere reference blobs and a populated
`body_parameters` dictionary — specs/data-handling/prescriptions.md §Body Parameters
and Validation. The `prescriptions` argument is the per-DOF prescription tuple
(length 6).

## Refinement and blob density

Nearest-neighbour distance on a Fibonacci sphere of radius `sphere_radius` with
`num_blobs` blobs scales approximately as `sphere_radius / sqrt(num_blobs)`.
In nondimensional units (blob hydrodynamic radius `a = 1`, see
specs/foundations/nondimensionalisation.md), non-overlapping blobs require this
distance to be at least `2`. The "maximal density" refinement strategy used in
the Stokes drag benchmarks (specs/validation/stokes_drag_benchmarks.md) sets
`sphere_radius ≈ r_factor * sqrt(num_blobs)` with `r_factor ≈ 0.6`, so blobs
sit just at non-overlap as `num_blobs` grows.
"""
function RigidSphere(
    num_blobs::Int,
    sphere_radius::T,
    centre_position::SVector{3,T},
    orientation::Orientation{T},
    prescriptions::NTuple{6,AbstractPrescription}
) where {T<:AbstractFloat}
    parameters = Dict{String,Any}(
        "kind" => "RigidSphere",
        "num_blobs" => num_blobs,
        "radius" => sphere_radius,
        "seeding" => "fibonacci",
    )
    return RigidBody(
        centre_position,
        orientation,
        _fibonacci_sphere(num_blobs, sphere_radius),
        prescriptions,
        parameters
    )
end
