using Test
using HDF5
using StaticArrays
using ConstrainedMultiblob

# Tests for the simulation I/O layer — specs/data-handling/io.md.

@testset "IOConfig" begin
    @testset "Construction with defaults" begin
        config = IOConfig("run_a"; stride=2, fields=(:blob_positions, :blob_forces))
        @test config.simulation_name == "run_a"
        @test config.stride == 2
        @test config.fields == (:blob_positions, :blob_forces)
        @test config.output_directory == "./data"
        @test config.overwrite == false
    end

    @testset "Construction with explicit output directory" begin
        config = IOConfig(
            "run_b";
            output_directory="/tmp/cmb_io_test",
            stride=5,
            fields=(:blob_positions,)
        )
        @test config.output_directory == "/tmp/cmb_io_test"
        @test config.stride == 5
    end

    @testset "Rejects unknown field names" begin
        @test_throws ArgumentError IOConfig(
            "bad"; stride=1, fields=(:not_a_real_field,)
        )
    end

    @testset "Rejects non-positive stride" begin
        @test_throws ArgumentError IOConfig(
            "bad"; stride=0, fields=(:blob_positions,)
        )
    end
end

function _build_io_test_workspace(::Type{T}) where {T<:AbstractFloat}
    num_blobs = 12
    sphere_radius = T(0.6) * sqrt(T(num_blobs))
    zero_source = ConstantSource(zero(T))
    prescriptions_tuple = (
        PrescribedGeneralisedForce(ConstantSource(one(T))),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
        PrescribedGeneralisedForce(zero_source),
    )
    body = RigidSphere(
        num_blobs, sphere_radius,
        SVector{3,T}(0, 0, 0), Orientation{T}(),
        prescriptions_tuple
    )
    workspace = SystemWorkspace((body,), T)
    return body, workspace
end

@testset "HDFXDMFWriter" begin
    T = Float64

    @testset "Construction creates run directory and opens HDF5 file" begin
        base_directory = mktempdir()
        config = IOConfig(
            "test_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_forces)
        )
        _, workspace = _build_io_test_workspace(T)

        writer = HDFXDMFWriter(config, workspace)
        @test isdir(joinpath(base_directory, "test_run"))
        @test isfile(joinpath(base_directory, "test_run", "simulation.h5"))
        close(writer)
    end

    @testset "Rejects existing run directory unless overwrite=true" begin
        base_directory = mktempdir()
        mkdir(joinpath(base_directory, "existing_run"))
        config = IOConfig(
            "existing_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,)
        )
        _, workspace = _build_io_test_workspace(T)
        @test_throws ErrorException HDFXDMFWriter(config, workspace)

        config_overwrite = IOConfig(
            "existing_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,),
            overwrite = true
        )
        writer = HDFXDMFWriter(config_overwrite, workspace)
        @test isfile(joinpath(base_directory, "existing_run", "simulation.h5"))
        close(writer)
    end

    @testset "write_frame! appends to chunked datasets" begin
        base_directory = mktempdir()
        config = IOConfig(
            "frames";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_forces)
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)

        n_blobs = workspace.n_blobs

        # Frame 0
        fill!(workspace.blob_positions, T(1.5))
        fill!(workspace.blob_forces, T(0.25))
        write_frame!(writer, T(0))

        # Frame 1
        fill!(workspace.blob_positions, T(2.5))
        fill!(workspace.blob_forces, T(0.50))
        write_frame!(writer, T(0.1))

        close(writer)

        HDF5.h5open(joinpath(base_directory, "frames", "simulation.h5"), "r") do file
            @test "blob_positions" in keys(file)
            @test "blob_forces" in keys(file)
            @test "time" in keys(file)
            @test size(file["blob_positions"]) == (3 * n_blobs, 2)
            @test size(file["blob_forces"]) == (3 * n_blobs, 2)
            @test size(file["time"]) == (2,)
            @test all(file["blob_positions"][:, 1] .≈ T(1.5))
            @test all(file["blob_positions"][:, 2] .≈ T(2.5))
            @test all(file["blob_forces"][:, 1] .≈ T(0.25))
            @test all(file["blob_forces"][:, 2] .≈ T(0.50))
            @test file["time"][1] ≈ T(0)
            @test file["time"][2] ≈ T(0.1)
        end
    end

    @testset ":generalised_forces field round-trips through HDF5" begin
        base_directory = mktempdir()
        _, workspace = _build_io_test_workspace(T)
        config = IOConfig(
            "gforces";
            output_directory = base_directory,
            stride = 1,
            fields = (:generalised_forces,)
        )
        writer = HDFXDMFWriter(config, workspace)
        d_total = workspace.total_phase_dof_count

        # Frame 0 — write a known pattern into the assembled buffer.
        workspace.assembled_generalised_forces .= T.(1:d_total)
        write_frame!(writer, T(0))

        # Frame 1 — different pattern.
        workspace.assembled_generalised_forces .= T.((1:d_total) .* 10)
        write_frame!(writer, T(0.05))

        close(writer)

        HDF5.h5open(joinpath(base_directory, "gforces", "simulation.h5"), "r") do file
            @test "generalised_forces" in keys(file)
            @test size(file["generalised_forces"]) == (d_total, 2)
            @test file["generalised_forces"][:, 1] ≈ T.(1:d_total)
            @test file["generalised_forces"][:, 2] ≈ T.((1:d_total) .* 10)
        end
    end

    @testset "XDMF emits numeric Time values matching simulation times" begin
        base_directory = mktempdir()
        config = IOConfig(
            "time_values";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,)
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)
        recorded_times = T[0, 0.25, 0.7]
        for t in recorded_times
            write_frame!(writer, t)
        end
        close(writer)

        xmf_path = joinpath(base_directory, "time_values", "simulation.xmf")
        xmf_contents = read(xmf_path, String)
        time_value_matches = collect(
            eachmatch(r"<Time Value=\"([^\"]+)\"", xmf_contents)
        )
        @test length(time_value_matches) == length(recorded_times)
        for (match, expected) in zip(time_value_matches, recorded_times)
            parsed = tryparse(Float64, match.captures[1])
            @test parsed !== nothing
            @test parsed ≈ Float64(expected)
        end
    end
end
