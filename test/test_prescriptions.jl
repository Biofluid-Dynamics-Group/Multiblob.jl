using HDF5
using StaticArrays
using Test
using TOML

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

    @testset "save_prescriptions round-trips ConstantSource entries" begin
        T = Float64
        prescriptions_tuple = (
            PrescribedPhaseVelocity(ConstantSource(T(2.5))),
            PrescribedGeneralisedForce(ConstantSource(T(-1.0))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
        )
        body = RigidSphere(
            8, T(2),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "constant.h5")
        save_prescriptions(path, body, time_axis)

        HDF5.h5open(path, "r") do file
            @test read(HDF5.attributes(file["body"])["type"]) == "RigidBody"
            params = TOML.parse(read(HDF5.attributes(file["body"])["parameters"]))
            @test params["kind"] == "RigidSphere"
            @test params["num_blobs"] == 8
            @test read(HDF5.attributes(file["body"])["phase_dof_count"]) == 6
            @test read(HDF5.attributes(file["body"])["prescription_axis_count"]) == 0

            @test read(HDF5.attributes(file["dof_1"])["kind"]) == "phase_velocity"
            @test read(HDF5.attributes(file["dof_1"])["source_type"]) == "constant"
            @test read(HDF5.attributes(file["dof_1"])["value"]) == T(2.5)

            @test read(HDF5.attributes(file["dof_2"])["kind"]) == "generalised_force"
            @test read(HDF5.attributes(file["dof_2"])["source_type"]) == "constant"
            @test read(HDF5.attributes(file["dof_2"])["value"]) == T(-1.0)
        end
    end

    @testset "save_prescriptions round-trips TabulatedSource entries" begin
        T = Float64
        sample_axis = range(zero(T), T(2π); length = 33)
        sample_values = [sin(t) for t in sample_axis]
        tabulated_source = TabulatedSource(sample_values, sample_axis)
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = (
            PrescribedPhaseVelocity(tabulated_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        body = RigidSphere(
            6, T(1.5),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "tabulated.h5")
        save_prescriptions(path, body, time_axis)

        HDF5.h5open(path, "r") do file
            @test read(HDF5.attributes(file["dof_1"])["source_type"]) == "tabulated"
            @test read(HDF5.attributes(file["dof_1"])["original"]) == "user_tabulated"
            @test read(HDF5.attributes(file["dof_1"])["live_axes"]) == ["time"]
            stored_axis = read(file["dof_1"]["axes"]["1"])
            stored_values = read(file["dof_1"]["values"])
            @test stored_axis ≈ collect(sample_axis)
            @test stored_values ≈ sample_values
        end
    end

    @testset "save_prescriptions samples AnalyticSource onto time_axis" begin
        T = Float64
        analytic_source = AnalyticSource((axes, t) -> cos(t))
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = (
            PrescribedPhaseVelocity(analytic_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        body = RigidSphere(
            6, T(1),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(π); length = 17)
        path = joinpath(mktempdir(), "analytic.h5")
        save_prescriptions(path, body, time_axis)

        HDF5.h5open(path, "r") do file
            @test read(HDF5.attributes(file["dof_1"])["source_type"]) == "analytic_sampled"
            @test read(HDF5.attributes(file["dof_1"])["original"]) == "analytic"
            @test read(HDF5.attributes(file["dof_1"])["live_axes"]) == ["time"]
            stored_axis = read(file["dof_1"]["axes"]["1"])
            stored_values = read(file["dof_1"]["values"])
            @test stored_axis ≈ collect(time_axis)
            @test stored_values ≈ [cos(t) for t in time_axis]
        end
    end

    @testset "load_prescriptions round-trips ConstantSource entries" begin
        T = Float64
        prescriptions_tuple = (
            PrescribedPhaseVelocity(ConstantSource(T(2.5))),
            PrescribedGeneralisedForce(ConstantSource(T(-1.0))),
            PrescribedGeneralisedForce(ConstantSource(T(0.25))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
            PrescribedPhaseVelocity(ConstantSource(T(-3.0))),
            PrescribedGeneralisedForce(ConstantSource(zero(T))),
        )
        body = RigidSphere(
            8, T(2),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "constant.h5")
        save_prescriptions(path, body, time_axis)

        loaded = load_prescriptions(path, body_parameters(body))

        @test length(loaded) == 6
        @test loaded[1] isa PrescribedPhaseVelocity{ConstantSource{T}}
        @test loaded[2] isa PrescribedGeneralisedForce{ConstantSource{T}}
        @test loaded[5] isa PrescribedPhaseVelocity{ConstantSource{T}}
        for j in 1:6
            @test loaded[j].source.value == prescriptions_tuple[j].source.value
        end
    end

    @testset "load_prescriptions round-trips TabulatedSource entries" begin
        T = Float64
        sample_axis = range(zero(T), T(2π); length = 33)
        sample_values = [sin(t) for t in sample_axis]
        tabulated_source = TabulatedSource(sample_values, sample_axis)
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = (
            PrescribedPhaseVelocity(tabulated_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        body = RigidSphere(
            6, T(1.5),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "tabulated.h5")
        save_prescriptions(path, body, time_axis)

        loaded = load_prescriptions(path, body_parameters(body))

        @test length(loaded) == 6
        @test loaded[1] isa PrescribedPhaseVelocity{
            <:TabulatedSource{1, Tuple{TimeAxis}}
        }
        @test loaded[2] isa PrescribedGeneralisedForce{ConstantSource{T}}
        empty_axes = SVector{0,T}()
        # In-grid query points; round-trip is identity at Float64 noise floor.
        for query_time in (T(0.137), T(1.041), T(3.42), T(5.91))
            @test isapprox(
                evaluate(loaded[1].source, empty_axes, query_time),
                evaluate(tabulated_source, empty_axes, query_time);
                atol = T(1e-14),
            )
        end
    end

    @testset "load_prescriptions raises ArgumentError on parameter mismatch" begin
        T = Float64
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = ntuple(
            _ -> PrescribedGeneralisedForce(zero_source), Val(6)
        )
        body = RigidSphere(
            8, T(2),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "mismatch.h5")
        save_prescriptions(path, body, time_axis)

        corrupted = copy(body_parameters(body))
        corrupted["radius"] = T(7)
        @test_throws ArgumentError load_prescriptions(path, corrupted)
    end
end
