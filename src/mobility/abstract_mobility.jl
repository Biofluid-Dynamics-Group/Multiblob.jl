"""
    AbstractMobility

Abstract mobility operator interface.
"""
abstract type AbstractMobility end

"""
    apply_mobility!(
        blob_velocity::AbstractVector,
        mobility::AbstractMobility,
        blob_positions::AbstractVector,
        blob_forces::AbstractVector
    ) -> Nothing

Overwrite `blob_velocity` with the mobility action for the current configuration.
"""
function apply_mobility! end
