using Test

@testset "ConstrainedMultiblob" begin
    include("test_orientation.jl")
    include("test_rigid_body.jl")
    include("test_simulation.jl")
    include("test_rpy_pair.jl")
    include("test_stokes_drag.jl")
    include("test_mixed_dof.jl")
    include("test_type_stability.jl")
end
