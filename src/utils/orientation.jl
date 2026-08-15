"""
    Orientation{T<:AbstractFloat}

Unit quaternion orientation stored as scalar part `q0` and vector part `qv`.

Fields:
- q0: scalar part
- qv: vector part (SVector{3,T})

Invariant: q0^2 + dot(qv, qv) == 1 (within tolerance).
"""
struct Orientation{T<:AbstractFloat}
    q0::T
    qv::SVector{3,T}

    function Orientation(q0::T, qv::SVector{3,T}) where {T<:AbstractFloat}
        norm_q = sqrt(q0 * q0 + dot(qv, qv))
        if norm_q == zero(T)
            throw(ArgumentError("Quaternion norm is zero."))
        end
        return new{T}(q0 / norm_q, qv / norm_q)
    end

    function Orientation(q0::T, qv::SVector{3,T}, ::Val{:unit}) where {T<:AbstractFloat}
        return new{T}(q0, qv)
    end
end

import Base: *, inv

"""
    Orientation{T}() -> Orientation{T}

Return identity orientation.
"""
function Orientation{T}() where {T<:AbstractFloat}
    return Orientation(one(T), SVector{3,T}(zero(T), zero(T), zero(T)), Val(:unit))
end

"""
    orientation_from_unit_quaternion(q0::T, qv::SVector{3,T}) -> Orientation{T}

Construct without normalization. Use only when `q0` and `qv` already form a
unit quaternion (e.g., exp map and quaternion products) to avoid unnecessary
renormalization in time integration.
"""
function orientation_from_unit_quaternion(q0::T, qv::SVector{3,T}) where {T<:AbstractFloat}
    return Orientation(q0, qv, Val(:unit))
end

"""
    Orientation(axis::SVector{3,T}, angle::T) -> Orientation{T}

Construct a unit quaternion from axis-angle data.
"""
function Orientation(axis::SVector{3,T}, angle::T) where {T<:AbstractFloat}
    axis_norm = norm(axis)
    if axis_norm == zero(T)
        throw(ArgumentError("Axis norm is zero."))
    end
    axis_unit = axis / axis_norm
    half_angle = angle / 2
    return orientation_from_unit_quaternion(cos(half_angle), sin(half_angle) * axis_unit)
end

"""
    orientation_from_frame(rotation::SMatrix{3,3,T}) -> Orientation{T}

Convert a rotation matrix to the unit quaternion for which `rotate` reproduces
its action: `rotate(orientation_from_frame(R), v) == R * v`, so the columns of
`R` are the images of the body basis vectors. Uses Shepperd's method (select the
largest-magnitude quaternion component to avoid cancellation) —
specs/foundations/orientation.md §Frame construction.

`R` must be a proper rotation (orthonormal columns, determinant +1); the result
is normalised by the `Orientation` constructor.
"""
function orientation_from_frame(rotation::SMatrix{3,3,T}) where {T<:AbstractFloat}
    r11 = rotation[1, 1]
    r22 = rotation[2, 2]
    r33 = rotation[3, 3]
    trace = r11 + r22 + r33
    if trace > zero(T)
        s = sqrt(trace + one(T)) * T(2)
        q0 = T(0.25) * s
        qx = (rotation[3, 2] - rotation[2, 3]) / s
        qy = (rotation[1, 3] - rotation[3, 1]) / s
        qz = (rotation[2, 1] - rotation[1, 2]) / s
    elseif r11 >= r22 && r11 >= r33
        s = sqrt(one(T) + r11 - r22 - r33) * T(2)
        q0 = (rotation[3, 2] - rotation[2, 3]) / s
        qx = T(0.25) * s
        qy = (rotation[1, 2] + rotation[2, 1]) / s
        qz = (rotation[1, 3] + rotation[3, 1]) / s
    elseif r22 >= r33
        s = sqrt(one(T) + r22 - r11 - r33) * T(2)
        q0 = (rotation[1, 3] - rotation[3, 1]) / s
        qx = (rotation[1, 2] + rotation[2, 1]) / s
        qy = T(0.25) * s
        qz = (rotation[2, 3] + rotation[3, 2]) / s
    else
        s = sqrt(one(T) + r33 - r11 - r22) * T(2)
        q0 = (rotation[2, 1] - rotation[1, 2]) / s
        qx = (rotation[1, 3] + rotation[3, 1]) / s
        qy = (rotation[2, 3] + rotation[3, 2]) / s
        qz = T(0.25) * s
    end
    return Orientation(q0, SVector{3,T}(qx, qy, qz))
end

"""
    rotate(orientation::Orientation{T}, vector::SVector{3,T}) -> SVector{3,T}

Rotate `vector` by `orientation`.
"""
function rotate(orientation::Orientation{T}, vector::SVector{3,T}) where {T<:AbstractFloat}
    t = T(2) * cross(orientation.qv, vector)
    return vector + orientation.q0 * t + cross(orientation.qv, t)
end

"""
    *(left::Orientation{T}, right::Orientation{T}) -> Orientation{T}

Hamilton product for orientation composition.
"""
function *(left::Orientation{T}, right::Orientation{T}) where {T<:AbstractFloat}
    q0 = left.q0 * right.q0 - dot(left.qv, right.qv)
    qv = left.q0 * right.qv + right.q0 * left.qv + cross(left.qv, right.qv)
    return orientation_from_unit_quaternion(q0, qv)
end

"""
    inv(orientation::Orientation{T}) -> Orientation{T}

Return inverse (conjugate) of a unit quaternion.
"""
function inv(orientation::Orientation{T}) where {T<:AbstractFloat}
    return orientation_from_unit_quaternion(orientation.q0, -orientation.qv)
end

"""
    is_unit_quaternion(q::Orientation{T}, tol::T = T(10) * eps(T)) -> Bool

Check whether `q` satisfies `|q0² + ‖qv‖² − 1| < tol`. The struct invariant
declares unit norm; this utility verifies it after long-running integrations
where Lie-algebra updates accumulate numerical drift —
specs/foundations/orientation.md §State Validity.
"""
function is_unit_quaternion(
    q::Orientation{T}, tol::T = T(10) * eps(T)
) where {T<:AbstractFloat}
    return abs(q.q0 * q.q0 + dot(q.qv, q.qv) - one(T)) < tol
end

"""
    orientation_exp(u::SVector{3,T}) -> Orientation{T}

Quaternion exponential map for rotation increment `u`.
"""
function orientation_exp(u::SVector{3,T}) where {T<:AbstractFloat}
    angle_sq = dot(u, u)
    angle_sq == zero(T) && return Orientation{T}()
    angle = sqrt(angle_sq)
    half_angle = angle / 2
    small_angle = sqrt(eps(T))
    if angle < small_angle
        sinc = T(0.5) - angle_sq / T(48)
        q0 = cos(half_angle)
    else
        sinc = sin(half_angle) / angle
        q0 = cos(half_angle)
    end
    qv = sinc * u
    return orientation_from_unit_quaternion(q0, qv)
end

"""
    orientation_dexp_inv(u::SVector{3,T}) -> SMatrix{3,3,T}

Inverse differential of the exponential map at `u`.
"""
function orientation_dexp_inv(u::SVector{3,T}) where {T<:AbstractFloat}
    angle_sq = dot(u, u)
    if angle_sq == zero(T)
        return _orientation_identity(T)
    end
    angle = sqrt(angle_sq)
    half_angle = angle / 2
    small_angle = sqrt(eps(T))
    if angle < small_angle
        coeff = -T(1) / 12 - angle_sq / 720
    else
        cot_half = cos(half_angle) / sin(half_angle)
        coeff = (angle * cot_half - T(2)) / (T(2) * angle_sq)
    end
    skew_u = _orientation_skew(u)
    return _orientation_identity(T) - T(0.5) * skew_u - coeff * (skew_u * skew_u)
end

function _orientation_identity(::Type{T}) where {T<:AbstractFloat}
    return @SMatrix [
        one(T) zero(T) zero(T);
        zero(T) one(T) zero(T);
        zero(T) zero(T) one(T)
    ]
end

function _orientation_skew(u::SVector{3,T}) where {T<:AbstractFloat}
    return @SMatrix [
        zero(T) -u[3] u[2];
        u[3] zero(T) -u[1];
        -u[2] u[1] zero(T)
    ]
end
