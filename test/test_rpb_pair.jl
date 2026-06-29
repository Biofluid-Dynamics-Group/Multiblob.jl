using Test
using Multiblob

# RPB skeleton — specs/mobility/half_space_rpb.md.
#
# The analytical kernel is deferred to a follow-up pass; this file
# pins the API surface and the error-stub contract so a kernel-fill
# pass can flip these tests from RED to GREEN by replacing the stub
# body. Correctness tests (self / cross / far-from-wall RPY limit) land
# alongside the kernel implementation.

@testset "RPBMobility skeleton" begin
    T = Float64

    @testset "RPBMobility{T} is fieldless and constructable" begin
        m = RPBMobility{T}()
        @test m isa RPBMobility{T}
        @test m isa AbstractMobility
        @test fieldcount(RPBMobility) == 0
    end

    @testset "apply_mobility! errors with the awaiting-formula stub" begin
        m = RPBMobility{T}()
        x = zeros(T, 6)
        f = zeros(T, 6)
        v = zeros(T, 6)
        # The exact substring is the bookmark for the kernel-fill pass.
        @test_throws ErrorException apply_mobility!(v, m, x, f)
        err = try
            apply_mobility!(v, m, x, f)
        catch e
            e
        end
        @test occursin("RPB kernel not yet implemented", sprint(showerror, err))
    end
end
