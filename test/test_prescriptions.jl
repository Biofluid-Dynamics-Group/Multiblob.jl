using StaticArrays
using Test

using ConstrainedMultiblob

# Unit tests for the prescription system —
# specs/data-handling/prescriptions.md.

@testset "Prescriptions" begin

    @testset "ConstantSource evaluates independently of axes and time" begin
        T = Float64
        source = ConstantSource(T(2.5))
        empty_axes = SVector{0,T}()
        @test evaluate(source, empty_axes, zero(T)) == T(2.5)
        @test evaluate(source, empty_axes, T(100)) == T(2.5)
        @test evaluate(source, empty_axes, -T(7.2)) == T(2.5)
    end

    @testset "AnalyticSource forwards (axes, time) to the callable" begin
        T = Float64
        source = AnalyticSource((axes, time) -> sin(time))
        empty_axes = SVector{0,T}()
        for time in (T(0), T(π / 3), T(π / 2), T(2.7))
            @test evaluate(source, empty_axes, time) ≈ sin(time)
        end
    end

    @testset "TabulatedSource 1D-in-time reproduces a sampled sinusoid" begin
        T = Float64
        time_axis = range(zero(T), T(2π); length=129)
        values = [sin(t) for t in time_axis]
        source = TabulatedSource(values, time_axis)
        empty_axes = SVector{0,T}()
        # Cubic spline on a dense grid: query off-grid points and compare to truth.
        for time in (T(0.137), T(1.041), T(3.42), T(5.91))
            @test isapprox(evaluate(source, empty_axes, time), sin(time); atol=T(1e-4))
        end
    end

    @testset "TabulatedSource throws on out-of-grid queries" begin
        T = Float64
        time_axis = range(zero(T), T(1); length=33)
        values = [t for t in time_axis]
        source = TabulatedSource(values, time_axis)
        empty_axes = SVector{0,T}()
        @test_throws Exception evaluate(source, empty_axes, T(1.5))
        @test_throws Exception evaluate(source, empty_axes, T(-0.1))
    end

    @testset "default_prescriptions(body; phase_velocity) builds k-type tuple" begin
        T = Float64
        zero_source = ConstantSource(zero(T))
        seed_prescriptions = ntuple(
            _ -> PrescribedGeneralisedForce(zero_source), Val(6)
        )
        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            seed_prescriptions
        )
        phase_velocity = SVector{6,T}(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
        result = default_prescriptions(body; phase_velocity=phase_velocity)
        @test length(result) == 6
        for j in 1:6
            @test result[j] isa PrescribedPhaseVelocity{ConstantSource{T}}
            @test result[j].source.value == phase_velocity[j]
        end
    end

    @testset "default_prescriptions(body; generalised_force) builds u-type tuple" begin
        T = Float64
        zero_source = ConstantSource(zero(T))
        seed_prescriptions = ntuple(
            _ -> PrescribedGeneralisedForce(zero_source), Val(6)
        )
        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            seed_prescriptions
        )
        generalised_force = SVector{6,T}(-1.0, 0.0, 1.0, 0.5, -0.5, 0.25)
        result = default_prescriptions(body; generalised_force=generalised_force)
        @test length(result) == 6
        for j in 1:6
            @test result[j] isa PrescribedGeneralisedForce{ConstantSource{T}}
            @test result[j].source.value == generalised_force[j]
        end
    end

    @testset "default_prescriptions rejects both / neither kwarg" begin
        T = Float64
        zero_source = ConstantSource(zero(T))
        body = RigidSphere(
            5, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            ntuple(_ -> PrescribedGeneralisedForce(zero_source), Val(6))
        )
        @test_throws ArgumentError default_prescriptions(body)
        @test_throws ArgumentError default_prescriptions(
            body;
            phase_velocity=SVector{6,T}(0, 0, 0, 0, 0, 0),
            generalised_force=SVector{6,T}(0, 0, 0, 0, 0, 0)
        )
    end
end
