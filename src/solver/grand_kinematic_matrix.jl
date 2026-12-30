"""
    GrandKinematicMatrix{T, Block}
    GrandKinematicMatrix{T}(blob_ranges, first_columns, n_blobs, n_columns)

The columns K_u of the grand kinematic matrix that belong to the unknown phase
velocities: one dense block per body, zero elsewhere —
specs/solver/saddle_point_operator.md §Grand Kinematic Matrix.

The second form is filled with zeros. It keeps the two vectors it is given, not
copies of them.
"""
struct GrandKinematicMatrix{
    T<:AbstractFloat, Block<:AbstractMatrix{T},
} <: AbstractMatrix{T}
    # Per body: its kinematic matrix, unknown phase velocities only
    blocks::Vector{Block}
    # Per body: the blobs whose velocities are the rows of its block. Bodies may
    # share blobs.
    blob_ranges::Vector{UnitRange{Int}}
    # Per body: the first column of its block, in increasing order
    first_columns::Vector{Int}
    size::Tuple{Int,Int}
end

function GrandKinematicMatrix{T}(
    blob_ranges::Vector{UnitRange{Int}},
    first_columns::Vector{Int},
    n_blobs::Int,
    n_columns::Int,
) where {T<:AbstractFloat}
    heights = 3 .* length.(blob_ranges)
    widths = diff([first_columns; n_columns + 1])
    # One array for all blocks, so that a product reads memory in order.
    last_entries = cumsum(heights .* widths)
    entries = zeros(T, last(last_entries))
    blocks = map(heights, widths, last_entries) do height, width, last_entry
        first_entry = last_entry - height * width + 1
        return reshape(view(entries, first_entry:last_entry), height, width)
    end
    return GrandKinematicMatrix(
        blocks, blob_ranges, first_columns, (3 * n_blobs, n_columns),
    )
end

Base.size(K::GrandKinematicMatrix) = K.size

function Base.getindex(K::GrandKinematicMatrix{T}, i::Int, j::Int) where {T}
    @boundscheck checkbounds(K, i, j)
    # The last block that starts at or before j: the ones without columns that
    # start at the same column come before it.
    index = searchsortedlast(K.first_columns, j)
    block = K.blocks[index]
    row = i - first(_rows(K, index)) + 1
    return row in axes(block, 1) ? block[row, j - K.first_columns[index] + 1] : zero(T)
end

"The rows of `K` that the block with this index fills."
_rows(K::GrandKinematicMatrix, index::Int) =
    (3 * first(K.blob_ranges[index]) - 2):(3 * last(K.blob_ranges[index]))

# Tall blocks are handled this many rows at a time, so that the same rows of all
# their columns stay in the cache together.
const _ROWS_AT_A_TIME = 512

"`mul!(v, K, ψ̇, α, β)` computes v ← αKψ̇ + βv."
function LinearAlgebra.mul!(
    blob_velocities::AbstractVector,
    K::GrandKinematicMatrix,
    phase_velocities::AbstractVector,
    α::Number,
    β::Number,
)
    _check_product_size(K, blob_velocities, phase_velocities)
    _scale!(blob_velocities, β)
    for (index, block) in enumerate(K.blocks)
        body_velocities = view(blob_velocities, _rows(K, index))
        column_offset = K.first_columns[index] - 1
        for rows in Iterators.partition(axes(block, 1), _ROWS_AT_A_TIME)
            for column in axes(block, 2)
                factor = α * phase_velocities[column_offset + column]
                @inbounds @simd for row in rows
                    body_velocities[row] += block[row, column] * factor
                end
            end
        end
    end
    return blob_velocities
end

"`mul!(Q, K', Λ, α, β)` computes Q ← αKᵀΛ + βQ."
function LinearAlgebra.mul!(
    generalised_forces::AbstractVector,
    K_adjoint::Adjoint{<:Any,<:GrandKinematicMatrix},
    blob_forces::AbstractVector,
    α::Number,
    β::Number,
)
    K = parent(K_adjoint)
    _check_product_size(K, blob_forces, generalised_forces)
    _scale!(generalised_forces, β)
    for (index, block) in enumerate(K.blocks)
        body_forces = view(blob_forces, _rows(K, index))
        column_offset = K.first_columns[index] - 1
        for rows in Iterators.partition(axes(block, 1), _ROWS_AT_A_TIME)
            for column in axes(block, 2)
                total = zero(eltype(block))
                @inbounds @simd for row in rows
                    total += block[row, column] * body_forces[row]
                end
                generalised_forces[column_offset + column] += α * total
            end
        end
    end
    return generalised_forces
end

function _check_product_size(K, blob_vector, phase_vector)
    (length(blob_vector), length(phase_vector)) == size(K) || throw(DimensionMismatch(
        "the grand kinematic matrix is $(size(K, 1)) × $(size(K, 2)), but the blob " *
        "vector has $(length(blob_vector)) entries and the phase vector " *
        "$(length(phase_vector))",
    ))
    return nothing
end

# β = 0 overwrites, whatever the vector held (NaN included).
_scale!(y, β) = iszero(β) ? fill!(y, zero(eltype(y))) : isone(β) ? y : rmul!(y, β)
