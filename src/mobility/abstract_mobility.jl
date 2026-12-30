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
    runs_on_gpu(mobility::AbstractMobility) -> Bool

Whether `apply_mobility!` computes on a GPU. The solver then does its own part of
each product on the CPU at the same time —
specs/solver/saddle_point_operator.md §Order of the work.
"""
runs_on_gpu(::AbstractMobility) = false

"""
    parameters(mobility::AbstractMobility) -> Dict{String, Any}

The mobility's `"method"` and every setting that changes the result, for the run
file — specs/mobility/abstract_mobility.md §Interface. This default records a
mobility that reports nothing by its type name.
"""
parameters(mobility::AbstractMobility) =
    Dict{String,Any}("method" => string(nameof(typeof(mobility))))

"""
    _validate_initial_blob_positions!(workspace, mobility::AbstractMobility) -> Nothing

Mobility-specific validation of the initial blob configuration, called once
at `Simulation` construction. The generic mobility imposes no constraint;
wall-bounded mobilities override this to reject configurations outside their
domain — specs/mobility/half_space_rpb.md §Validation.
"""
_validate_initial_blob_positions!(workspace, ::AbstractMobility) = nothing
