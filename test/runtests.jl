using Test

@testset "Multiblob" begin
    include("test_orientation.jl")
    include("test_rigid_body.jl")
    include("test_bead_spring_dumbbell.jl")
    include("test_simulation.jl")
    include("test_rpy_pair.jl")
    include("test_rpb_pair.jl")
    include("test_domain.jl")
    include("test_stokes_drag.jl")
    include("test_mixed_dof.jl")
    include("test_type_stability.jl")
    include("test_adams_bashforth_2.jl")
    include("test_io.jl")
    include("test_logging.jl")
    include("test_simulation_builder.jl")
    include("test_multi_body.jl")
    include("test_prescriptions.jl")
    include("test_frame_consistency.jl")
    include("test_calibration_emergent_loop.jl")
end
