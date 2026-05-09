using Test

@testset "ConstrainedMultiblob" begin
    include("test_orientation.jl")
    include("test_rigid_body.jl")
    include("test_stokes_drag.jl")
end
