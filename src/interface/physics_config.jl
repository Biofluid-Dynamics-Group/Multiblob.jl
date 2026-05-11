"""
    PhysicsConfig{Bodies,MobilityT}

Plain-data physics configuration — bodies and the mobility operator.

Maps the README "Future usage" steps 3 (number/type of solids), 4 (initial
conditions, folded into body construction), and 7 (mobility solver). The
free-space domain (steps 1-2) and preconditioner (step 8) are deferred to
the backlog and are not part of this struct.
"""
struct PhysicsConfig{Bodies<:Tuple, MobilityT<:AbstractMobility}
    bodies::Bodies
    mobility::MobilityT
end

"""
    PhysicsConfig(; bodies, mobility) -> PhysicsConfig

Keyword-style constructor for clarity at the call site.
"""
function PhysicsConfig(; bodies::Tuple, mobility::AbstractMobility)
    return PhysicsConfig{typeof(bodies), typeof(mobility)}(bodies, mobility)
end
