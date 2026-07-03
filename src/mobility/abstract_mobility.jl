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

"""
    _validate_initial_blob_positions!(workspace, mobility::AbstractMobility) -> Nothing

Mobility-specific validation of the initial blob configuration, called once
at `Simulation` construction. The generic mobility imposes no constraint;
wall-bounded mobilities override this to reject configurations outside their
domain — specs/mobility/half_space_rpb.md §Validation.
"""
_validate_initial_blob_positions!(workspace, ::AbstractMobility) = nothing
