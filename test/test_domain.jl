using Test
using Multiblob

# Domain types — specs/interface/simulation_builder.md §Configuration Structs.

@testset "AbstractDomain types" begin
    @testset "FreeSpace constructs" begin
        d = FreeSpace()
        @test d isa AbstractDomain
        @test d isa FreeSpace
    end

    @testset "HalfSpace constructs" begin
        d = HalfSpace()
        @test d isa AbstractDomain
        @test d isa HalfSpace
    end

    @testset "HalfSpace is a singleton — no parameter exposed" begin
        # The wall is fixed at z = 0; HalfSpace carries no field —
        # specs/mobility/half_space_rpb.md.
        @test fieldcount(HalfSpace) == 0
    end
end
