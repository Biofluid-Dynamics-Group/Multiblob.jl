# Rigid Sphere Specification

## 1. Physical and Geometrical properties
A `RigidSphere` is defined as a specific concrete subtype of the `AbstractRigidBody` structure. Due to the symmetry and simplicity of a sphere:
- The discretisation of the rigid sphere takes place exclusively on its **surface**.
- The position vector $\mathbf{x}_0$ of the sphere corresponds strictly to its **centre**.

## 2. Discretisation Layer: Icosahedral Meshing
To discretise the boundary of the sphere uniformly with computational nodes or "blobs", we employ an icosahedral meshing algorithm. The mathematical algorithm proceeds as follows:
1. Form a base standard regular icosahedron.
2. Consecutively refine the faces of the icosahedron by subdividing the triangular elements recursively up to a given `depth`.
3. Normalize the resulting coordinates to securely project the meshed vertices strictly onto the sphere's surface. 

### Reference Julia Implementation
According to our high-performance standard implementations for Julia (`julia` and `julia-numerical-computing`), we map out the subdivision scheme explicitly leveraging **immutability** via `StaticArrays.jl` to prevent allocations acting on vertex arrays inside loops, and `LinearAlgebra.jl` to efficiently project norms. 

```julia
using LinearAlgebra
using StaticArrays

"""
    icosahedron_vertices() -> Vector{SVector{3, Float64}}

Generate the 12 vertices of a regular icosahedron utilizing `SVector` for allocation-free operations.
"""
function icosahedron_vertices()
    ϕ = (1.0 + sqrt(5.0)) / 2.0
    return SVector{3, Float64}[
        SVector(-1.0,  ϕ, 0.0), SVector( 1.0,  ϕ, 0.0),
        SVector(-1.0, -ϕ, 0.0), SVector( 1.0, -ϕ, 0.0),
        SVector( 0.0, -1.0,  ϕ), SVector( 0.0,  1.0,  ϕ),
        SVector( 0.0, -1.0, -ϕ), SVector( 0.0,  1.0, -ϕ),
        SVector(  ϕ, 0.0, -1.0), SVector(  ϕ, 0.0,  1.0),
        SVector( -ϕ, 0.0, -1.0), SVector( -ϕ, 0.0,  1.0)
    ]
end

"""
    icosahedron_faces() -> Vector{NTuple{3, Int}}

Return the 20 triangular faces of the icosahedron mapped as Julia's 1-based indices.
"""
function icosahedron_faces()
    return NTuple{3, Int}[
        (1, 12, 6),  (1, 6, 2),   (1, 2, 8),   (1, 8, 11),  (1, 11, 12),
        (2, 6, 10),  (6, 12, 5),  (12, 11, 3), (11, 8, 7),  (8, 2, 9),
        (4, 10, 5),  (4, 5, 3),   (4, 3, 7),   (4, 7, 9),   (4, 9, 10),
        (5, 10, 6),  (3, 5, 12),  (7, 3, 11),  (9, 7, 8),   (10, 9, 2)
    ]
end

"""
    subdivide_triangle(p1::SVector{3, Float64}, p2::SVector{3, Float64}, p3::SVector{3, Float64}, depth::Int) -> Vector{SVector{3, Float64}}

Recursively subdivide an initial triangle defined by `p1`, `p2`, `p3` up to a recursion target `depth`.
"""
function subdivide_triangle(p1::SVector{3, Float64}, p2::SVector{3, Float64}, p3::SVector{3, Float64}, depth::Int)
    if depth == 0
        return SVector{3, Float64}[p1, p2, p3]
    end
    
    # Precompute edge midpoints
    m1 = (p1 + p2) / 2.0
    m2 = (p2 + p3) / 2.0
    m3 = (p3 + p1) / 2.0

    triangles = SVector{3, Float64}[]
    append!(triangles, subdivide_triangle(p1, m1, m3, depth - 1))
    append!(triangles, subdivide_triangle(m1, p2, m2, depth - 1))
    append!(triangles, subdivide_triangle(m3, m2, p3, depth - 1))
    append!(triangles, subdivide_triangle(m1, m2, m3, depth - 1))

    return triangles
end

"""
    generate_icosahedral_grid(depth::Int) -> Vector{SVector{3, Float64}}

Generate an icosahedral grid on the unit sphere via surface projection, ensuring nodes are symmetrically distributed. Returns unique point projections.
"""
function generate_icosahedral_grid(depth::Int)
    vertices = icosahedron_vertices()
    faces = icosahedron_faces()
    
    triangles = SVector{3, Float64}[]
    for face in faces
        p1 = vertices[face[1]]
        p2 = vertices[face[2]]
        p3 = vertices[face[3]]
        # Populate arrays from refined points
        append!(triangles, subdivide_triangle(p1, p2, p3, depth))
    end
    
    # Process the surface properties: filter repeated points and perform normalized vector projections onto the boundary 
    unique_surface_blobs = unique(triangles)
    
    return [normalize(v) for v in unique_surface_blobs]
end
```
