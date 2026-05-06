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
end
