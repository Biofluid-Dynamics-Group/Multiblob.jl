"""
    SaddlePointSystem

Placeholder matrix-free saddle-point operator.
"""
struct SaddlePointSystem
end

"""
    apply_saddle_point!(
        output::AbstractVector,
        system::SaddlePointSystem,
        input::AbstractVector
    ) -> Nothing

Apply the matrix-free saddle-point operator to `input` and write into `output`.
"""
function apply_saddle_point! end
