"""
    blob_range(α::Int) -> UnitRange{Int}

Return the flat-array index range for global blob α: `(3α-2, 3α-1, 3α)`.
Centralises the blob-to-flat-index mapping — specs/array-layout/array_layout.md.
"""
@inline blob_range(α::Int) = 3α - 2 : 3α
