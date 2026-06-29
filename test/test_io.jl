using Test
using HDF5
using StaticArrays
using Multiblob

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

    @testset "write_frame! writes one dataset per frame per blob field" begin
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
            # Each blob field is an HDF5 group holding one fixed-size
            # `(3, n_blobs)` dataset per frame, named `frame_<zeros>`;
            # presents to VTK as on-disk `(n_blobs, 3)` — the per-frame
            # `Uniform` DataItem pattern, specs/data-handling/io.md.
            @test sort(keys(file["blob_positions"])) ==
                ["frame_00000", "frame_00001"]
            @test sort(keys(file["blob_forces"])) ==
                ["frame_00000", "frame_00001"]
            @test size(file["blob_positions/frame_00000"]) == (3, n_blobs)
            @test size(file["blob_positions/frame_00001"]) == (3, n_blobs)
            @test size(file["time"]) == (2,)
            # Frame f lands in its own dataset `frame_<f-1>`.
            @test all(file["blob_positions/frame_00000"][:, :] .≈ T(1.5))
            @test all(file["blob_positions/frame_00001"][:, :] .≈ T(2.5))
            @test all(file["blob_forces/frame_00000"][:, :] .≈ T(0.25))
            @test all(file["blob_forces/frame_00001"][:, :] .≈ T(0.50))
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

    @testset "write_frame! per-frame allocation budget" begin
        # Per-frame HDF5 dataset-creation handles (dataspace + dataset per
        # blob field) are the only expected allocation; the reshape and the
        # source data are zero-alloc. Layout changes have historically
        # regressed this — pin the ceiling so a 10× blow-up flips RED.
        # Observed median on the per-frame-dataset layout (4 fields,
        # n_blobs = 12): ~3.2 KB per frame; 8 KB ceiling keeps ~2.5× headroom.
        # See specs/data-handling/io.md §Performance.
        base_directory = mktempdir()
        config = IOConfig(
            "alloc_budget";
            output_directory = base_directory,
            stride = 1,
            fields = (
                :blob_positions, :blob_velocities, :blob_forces,
                :generalised_forces,
            ),
            # Measure the lean HDF5 write path only; the ParaView VTK export
            # writes a whole `.vtp` per frame (inherently allocating) and is
            # exercised separately by the `.pvd` export test.
            paraview_vtk = false,
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)

        # Warm up JIT, chunk cache, first-chunk allocation.
        for k in 1:5
            write_frame!(writer, T(k * 0.01))
        end
        # Median of many steady-state frames.
        allocs = Int[]
        for k in 6:25
            push!(allocs, @allocated write_frame!(writer, T(k * 0.01)))
        end
        close(writer)
        median_bytes = sort(allocs)[length(allocs) ÷ 2 + 1]
        @test median_bytes <= 8000
    end

    @testset "XDMF is VTK-readable: Center spelling and Uniform DataItems" begin
        # XDMF 3.0 attribute centring attribute is `Center` (US spelling);
        # `centre` is rejected by every ParaView reader. Per-frame data is
        # a plain `Uniform` `DataItem` pointing at that frame's own dataset
        # — no `HyperSlab`, which fails across ParaView 6.1.0 readers. See
        # specs/data-handling/io.md.
        base_directory = mktempdir()
        config = IOConfig(
            "vtk_compat";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_velocities, :blob_forces)
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)
        for t in T[0, 0.1]
            write_frame!(writer, t)
        end
        close(writer)

        xmf_path = joinpath(base_directory, "vtk_compat", "simulation.xmf")
        xmf_contents = read(xmf_path, String)

        # US spelling required by the XDMF spec.
        @test occursin("Center=\"Node\"", xmf_contents)
        @test !occursin("centre=\"Node\"", xmf_contents)

        # No HyperSlab anywhere — the per-frame `Uniform` DataItem pattern
        # replaces it for ParaView compatibility.
        @test !occursin("HyperSlab", xmf_contents)

        # Each frame references its own per-frame HDF5 dataset directly.
        @test occursin("simulation.h5:/blob_positions/frame_00000", xmf_contents)
        @test occursin("simulation.h5:/blob_velocities/frame_00001", xmf_contents)

        # The non-standard slice pseudo-syntax must be gone.
        @test !occursin("blob_positions[:,", xmf_contents)
        @test !occursin("blob_velocities[:,", xmf_contents)
        @test !occursin("blob_forces[:,", xmf_contents)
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

    @testset "ParaView-native .pvd + .vtp export" begin
        # ParaView 6.1.0's XDMF reader is unreliable (it crashes on HDF5+XDMF
        # — confirmed our files read fine under libhdf5 1.14). Alongside the
        # HDF5+XDMF data store, the writer emits a ParaView-native VTK time
        # series: `simulation.pvd` referencing one `paraview/frame_<i>.vtp`
        # per frame, read by ParaView's native (reliable) PVD/VTP reader.
        # See specs/data-handling/io.md.
        base_directory = mktempdir()
        config = IOConfig(
            "pv";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_velocities)
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)
        fill!(workspace.blob_positions, T(1.0))
        write_frame!(writer, T(0))
        fill!(workspace.blob_positions, T(2.0))
        write_frame!(writer, T(0.1))
        close(writer)

        run_dir = joinpath(base_directory, "pv")
        pvd_path = joinpath(run_dir, "simulation.pvd")
        @test isfile(pvd_path)
        pvd = read(pvd_path, String)

        # One <DataSet> per frame, with the recorded timesteps.
        timesteps = collect(eachmatch(r"timestep=\"([^\"]+)\"", pvd))
        @test length(timesteps) == 2
        @test tryparse(Float64, timesteps[1].captures[1]) ≈ 0.0
        @test tryparse(Float64, timesteps[2].captures[1]) ≈ 0.1

        # Each referenced per-frame .vtp file exists (paths relative to .pvd).
        vtp_files = [m.captures[1] for m in eachmatch(r"file=\"([^\"]+)\"", pvd)]
        @test length(vtp_files) == 2
        for vtp in vtp_files
            @test isfile(joinpath(run_dir, vtp))
        end
    end

    @testset "HDF5 file uses a ParaView-compatible (oldest) format version" begin
        # HDF5_jll tracks bleeding-edge libhdf5 (2.x); its default on-disk
        # format is newer than the HDF5 bundled in ParaView 6.1.0, whose
        # XDMF readers then crash. The writer caps `libver_bounds` so the
        # file stays in the earliest, universally-readable format —
        # superblock version 0. This flips RED if the cap is dropped while
        # HDF5_jll is on 2.x. See specs/data-handling/io.md.
        base_directory = mktempdir()
        config = IOConfig(
            "compat";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,)
        )
        _, workspace = _build_io_test_workspace(T)
        writer = HDFXDMFWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)

        h5_path = joinpath(base_directory, "compat", "simulation.h5")
        # Byte at offset 8 (1-based index 9) is the superblock version; the
        # superblock sits at file offset 0 (no user block).
        superblock_version = read(h5_path)[9]
        @test superblock_version == 0x00
    end
end
