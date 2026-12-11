using Test
using HDF5
using LinearAlgebra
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

    @testset "Accepts :blob_phase" begin
        config = IOConfig(
            "run_c"; stride=1, fields=(:blob_positions, :blob_phase)
        )
        @test config.fields == (:blob_positions, :blob_phase)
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

"""
Dimensions of `dataset` in C order — the shape a VTK, Python, or MATLAB reader
sees on disk, which is the reverse of the Julia shape. Asserting against this
rather than against `size(dataset)` is what makes the orientation tests real:
`size` reports Julia dims, so comparing to Julia dims cannot catch a
transposition — specs/data-handling/io.md §On-disk orientation.
"""
function _disk_dims(dataset)
    space = HDF5.dataspace(dataset)
    dims, _ = HDF5.API.h5s_get_simple_extent_dims(space)
    return Tuple(Int.(dims))
end

function _io_test_sphere(::Type{T}, num_blobs::Int, centre) where {T<:AbstractFloat}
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
    return RigidSphere(
        num_blobs, sphere_radius, centre, Orientation{T}(), prescriptions_tuple,
    )
end

function _build_io_test_workspace(::Type{T}) where {T<:AbstractFloat}
    body = _io_test_sphere(T, 12, SVector{3,T}(0, 0, 0))
    return body, SystemWorkspace((body,), T)
end

# Two bodies of different blob counts, so the per-body index map and `body_id`
# have something non-trivial to describe.
function _build_multibody_io_workspace(::Type{T}) where {T<:AbstractFloat}
    body_a = _io_test_sphere(T, 8, SVector{3,T}(0, 0, 0))
    body_b = _io_test_sphere(T, 5, SVector{3,T}(10, 0, 0))
    return (body_a, body_b), SystemWorkspace((body_a, body_b), T)
end

# A cilium is the only shipped body with a one-dimensional prescription axis,
# so it is what exercises `blob_phase`. Geometry matches the wall-clearance
# validated pair (filament_length = 20, num_blobs = 8) used by the cilium
# regressions — test/test_cilium_calibration_emergent.jl.
function _io_test_cilium(
    ::Type{T}, initial_phase::Real, base_y::Real = 0,
) where {T<:AbstractFloat}
    return Cilium(
        fulford_blake_beat(T), T(20), SVector{3,T}(0, base_y, 0),
        SVector{3,T}(0, 0, 1), SVector{3,T}(1, 0, 0), 8;
        reference_phase = zero(T), initial_phase = T(initial_phase),
        prescriptions = (PrescribedPhaseVelocity(ConstantSource(one(T))),),
    )
end

const _VTKHDF_NAME = "simulation.vtkhdf"

@testset "SimulationWriter" begin
    T = Float64

    @testset "Construction creates run directory and opens the store" begin
        base_directory = mktempdir()
        config = IOConfig(
            "test_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions, :blob_forces),
        )
        _, workspace = _build_io_test_workspace(T)

        writer = SimulationWriter(config, workspace)
        @test isdir(joinpath(base_directory, "test_run"))
        @test isfile(joinpath(base_directory, "test_run", _VTKHDF_NAME))
        close(writer)
    end

    @testset "Rejects existing run directory unless overwrite=true" begin
        base_directory = mktempdir()
        mkdir(joinpath(base_directory, "existing_run"))
        config = IOConfig(
            "existing_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        @test_throws ErrorException SimulationWriter(config, workspace)

        config_overwrite = IOConfig(
            "existing_run";
            output_directory = base_directory,
            stride = 1,
            fields = (:blob_positions,),
            overwrite = true,
        )
        writer = SimulationWriter(config_overwrite, workspace)
        @test isfile(joinpath(base_directory, "existing_run", _VTKHDF_NAME))
        close(writer)
    end

    @testset "VTKHDF root attributes" begin
        base_directory = mktempdir()
        config = IOConfig(
            "attrs";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        writer = SimulationWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)

        HDF5.h5open(joinpath(base_directory, "attrs", _VTKHDF_NAME), "r") do file
            @test "VTKHDF" in keys(file)
            root = file["VTKHDF"]
            @test read(HDF5.attributes(root)["Version"]) == Int64[2, 0]
            @test read(HDF5.attributes(root)["Type"]) == "PolyData"

            # The `Type` attribute is a fixed-length ASCII string, matching the
            # reference writer rather than an HDF5 variable-length string.
            type_attribute = HDF5.open_attribute(root, "Type")
            type_id = HDF5.datatype(type_attribute).id
            @test HDF5.API.h5t_get_class(type_id) == HDF5.API.H5T_STRING
            @test HDF5.API.h5t_get_cset(type_id) == HDF5.API.H5T_CSET_ASCII
            @test HDF5.API.h5t_get_size(type_id) == length("PolyData")
        end
    end

    @testset "All four topology groups exist; only Vertices is populated" begin
        base_directory = mktempdir()
        config = IOConfig(
            "topology";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        n_blobs = workspace.n_blobs
        writer = SimulationWriter(config, workspace)
        for t in T[0, 0.1, 0.2]
            write_frame!(writer, t)
        end
        close(writer)

        HDF5.h5open(joinpath(base_directory, "topology", _VTKHDF_NAME), "r") do file
            root = file["VTKHDF"]
            # Mandatory for PolyData even when empty — a missing group is a
            # reader error, specs/data-handling/io.md §Schema.
            for name in ("Vertices", "Lines", "Polygons", "Strips")
                @test name in keys(root)
                for dataset in
                    ("NumberOfCells", "NumberOfConnectivityIds", "Offsets", "Connectivity")
                    @test dataset in keys(root[name])
                end
            end

            # Vertices: one Verts cell per blob, connectivity written once.
            @test read(root["Vertices"]["Offsets"]) == collect(Int64, 0:n_blobs)
            @test read(root["Vertices"]["Connectivity"]) == collect(Int64, 0:(n_blobs - 1))
            @test read(root["Vertices"]["NumberOfCells"]) == fill(Int64(n_blobs), 3)
            @test read(root["Vertices"]["NumberOfConnectivityIds"]) ==
                fill(Int64(n_blobs), 3)

            # Empty topologies still carry a one-element offsets array.
            for name in ("Lines", "Polygons", "Strips")
                @test read(root[name]["Offsets"]) == Int64[0]
                @test isempty(read(root[name]["Connectivity"]))
                @test read(root[name]["NumberOfCells"]) == zeros(Int64, 3)
            end
        end
    end

    @testset "Points and PointData: on-disk orientation and value round-trip" begin
        base_directory = mktempdir()
        config = IOConfig(
            "points";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :blob_velocities, :blob_forces),
        )
        _, workspace = _build_io_test_workspace(T)
        n_blobs = workspace.n_blobs
        writer = SimulationWriter(config, workspace)

        fill!(workspace.blob_positions, T(1.5))
        fill!(workspace.blob_velocities, T(-3))
        fill!(workspace.blob_forces, T(0.25))
        write_frame!(writer, T(0))

        fill!(workspace.blob_positions, T(2.5))
        fill!(workspace.blob_velocities, T(-6))
        fill!(workspace.blob_forces, T(0.50))
        write_frame!(writer, T(0.1))
        close(writer)

        HDF5.h5open(joinpath(base_directory, "points", _VTKHDF_NAME), "r") do file
            root = file["VTKHDF"]
            n_frames = 2

            # On disk this must be a flat list of 3D points, `(N*T, 3)`.
            @test _disk_dims(root["Points"]) == (n_blobs * n_frames, 3)
            @test size(root["Points"]) == (3, n_blobs * n_frames)
            @test read(root["NumberOfPoints"]) == fill(Int64(n_blobs), n_frames)

            points = read(root["Points"])
            @test all(points[:, 1:n_blobs] .≈ T(1.5))
            @test all(points[:, (n_blobs + 1):(2 * n_blobs)] .≈ T(2.5))

            point_data = root["PointData"]
            @test _disk_dims(point_data["blob_velocities"]) == (n_blobs * n_frames, 3)
            velocities = read(point_data["blob_velocities"])
            @test all(velocities[:, 1:n_blobs] .≈ T(-3))
            @test all(velocities[:, (n_blobs + 1):(2 * n_blobs)] .≈ T(-6))

            forces = read(point_data["blob_forces"])
            @test all(forces[:, 1:n_blobs] .≈ T(0.25))
            @test all(forces[:, (n_blobs + 1):(2 * n_blobs)] .≈ T(0.50))

            # `Points` reshapes to the analysis array with no copy or transpose.
            @test reshape(points, 3, n_blobs, n_frames)[:, :, 2] ≈
                fill(T(2.5), 3, n_blobs)
        end
    end

    @testset "blob_phase carries the owning body's phase to every blob" begin
        # Per-point phase colouring — specs/data-handling/io.md §Colouring.
        # The value is the body's prescription-axis state, which for a Cilium
        # is `mod2pi(ψ)`; that is deliberately the *wrapped* phase, because a
        # colourmap over [0, 2π) is what makes coordination legible, while the
        # unwrapped state scalar stays in `/multiblob/phase_state`.
        mktempdir() do base_directory
            cilium_a = _io_test_cilium(T, 0.3)
            cilium_b = _io_test_cilium(T, 2.1, 30)
            workspace = SystemWorkspace((cilium_a, cilium_b), T)
            config = IOConfig(
                "phase_points";
                output_directory = base_directory, stride = 1,
                fields = (:blob_positions, :blob_phase, :phase_state),
            )
            writer = SimulationWriter(config, workspace)
            n_blobs = workspace.n_blobs
            range_a = workspace.body_blob_ranges[1]
            range_b = workspace.body_blob_ranges[2]

            write_frame!(writer, T(0))
            # Push body a past one full turn so the wrap is actually exercised.
            cilium_a.phase = T(2π) + T(0.5)
            cilium_b.phase = T(4)
            write_frame!(writer, T(0.1))
            close(writer)

            run_directory = joinpath(base_directory, "phase_points")
            HDF5.h5open(joinpath(run_directory, _VTKHDF_NAME), "r") do file
                root = file["VTKHDF"]
                n_frames = 2
                dataset = root["PointData"]["blob_phase"]

                # One scalar per point per frame, flat — not a (3, ·) block.
                @test _disk_dims(dataset) == (n_blobs * n_frames,)
                phase = reshape(read(dataset), n_blobs, n_frames)

                @test all(phase[range_a, 1] .≈ T(0.3))
                @test all(phase[range_b, 1] .≈ T(2.1))
                @test all(phase[range_a, 2] .≈ T(0.5))
                @test all(phase[range_b, 2] .≈ T(4))

                # Streamed, so its offsets stride by n_blobs like the vectors.
                offsets = root["Steps"]["PointDataOffsets"]["blob_phase"]
                @test read(offsets) ==
                    collect(Int64, 0:(n_frames - 1)) .* n_blobs
            end

            # The unwrapped state scalar is untouched by the wrapping above.
            SimulationRun(run_directory) do run
                @test read_phase_state(run; body = 1)[1, :] ≈
                    T[0.3, 2π + 0.5]
                @test read_phase_state(run; body = 2)[1, :] ≈ T[2.1, 4]
            end
        end
    end

    @testset "blob_phase is NaN for bodies with no prescription axis" begin
        # `prescription_axis_state_vector` is empty for RigidBody and
        # BeadSpringDumbbell: they have state, but no cyclic phase to colour
        # by. NaN renders in ParaView's NaN colour, which reads as "not
        # applicable" rather than as a spurious zero.
        mktempdir() do base_directory
            cilium = _io_test_cilium(T, 1.0)
            sphere = _io_test_sphere(T, 5, SVector{3,T}(40, 0, 0))
            workspace = SystemWorkspace((cilium, sphere), T)
            config = IOConfig(
                "phase_nan";
                output_directory = base_directory, stride = 1,
                fields = (:blob_positions, :blob_phase),
            )
            writer = SimulationWriter(config, workspace)
            write_frame!(writer, T(0))
            close(writer)

            store = joinpath(base_directory, "phase_nan", _VTKHDF_NAME)
            HDF5.h5open(store, "r") do file
                phase = read(file["VTKHDF"]["PointData"]["blob_phase"])
                @test all(phase[workspace.body_blob_ranges[1]] .≈ T(1))
                @test all(isnan, phase[workspace.body_blob_ranges[2]])
            end
        end
    end

    @testset "Steps offsets index each frame" begin
        base_directory = mktempdir()
        config = IOConfig(
            "steps";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :blob_velocities),
        )
        _, workspace = _build_io_test_workspace(T)
        n_blobs = workspace.n_blobs
        writer = SimulationWriter(config, workspace)
        recorded_times = T[0, 0.25, 0.7, 1.4]
        for t in recorded_times
            write_frame!(writer, t)
        end
        close(writer)

        HDF5.h5open(joinpath(base_directory, "steps", _VTKHDF_NAME), "r") do file
            steps = file["VTKHDF"]["Steps"]
            n_frames = length(recorded_times)

            @test read(HDF5.attributes(steps)["NSteps"]) == n_frames
            @test read(steps["Values"]) ≈ recorded_times
            @test read(steps["PartOffsets"]) == collect(Int64, 0:(n_frames - 1))
            @test read(steps["NumberOfParts"]) == ones(Int64, n_frames)
            @test read(steps["PointOffsets"]) ==
                collect(Int64, 0:(n_frames - 1)) .* n_blobs

            # `(NSteps, NTopologies)` on disk; NTopologies = 4 for PolyData.
            @test _disk_dims(steps["CellOffsets"]) == (n_frames, 4)
            @test _disk_dims(steps["ConnectivityIdOffsets"]) == (n_frames, 4)
            @test all(read(steps["CellOffsets"]) .== 0)
            @test all(read(steps["ConnectivityIdOffsets"]) .== 0)

            offsets = steps["PointDataOffsets"]
            @test read(offsets["blob_velocities"]) ==
                collect(Int64, 0:(n_frames - 1)) .* n_blobs
            # Static arrays are re-read from offset 0 at every step.
            @test read(offsets["body_id"]) == zeros(Int64, n_frames)
        end
    end

    @testset "Static arrays are written once, not per frame" begin
        base_directory = mktempdir()
        config = IOConfig(
            "static";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        bodies, workspace = _build_multibody_io_workspace(T)
        writer = SimulationWriter(config, workspace)
        for t in T[0, 0.1, 0.2, 0.3, 0.4]
            write_frame!(writer, t)
        end
        close(writer)

        HDF5.h5open(joinpath(base_directory, "static", _VTKHDF_NAME), "r") do file
            root = file["VTKHDF"]
            n_blobs = workspace.n_blobs

            # `body_id` stays length N however many frames were written.
            body_id = read(root["PointData"]["body_id"])
            @test length(body_id) == n_blobs
            @test eltype(body_id) == Int32
            @test body_id[workspace.body_blob_ranges[1]] == fill(Int32(1), blob_count(bodies[1]))
            @test body_id[workspace.body_blob_ranges[2]] == fill(Int32(2), blob_count(bodies[2]))

            # Connectivity likewise.
            @test length(read(root["Vertices"]["Connectivity"])) == n_blobs
            @test length(read(root["Vertices"]["Offsets"])) == n_blobs + 1
        end
    end

    @testset "Per-body index map describes the flat datasets" begin
        base_directory = mktempdir()
        config = IOConfig(
            "index_map";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :phase_state, :generalised_forces),
        )
        bodies, workspace = _build_multibody_io_workspace(T)
        writer = SimulationWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)

        HDF5.h5open(joinpath(base_directory, "index_map", _VTKHDF_NAME), "r") do file
            @test "multiblob" in keys(file)
            group = file["multiblob"]
            @test read(HDF5.attributes(group)["n_bodies"]) == length(bodies)
            @test read(HDF5.attributes(group)["n_blobs"]) == workspace.n_blobs

            phase_state_first = 1
            generalised_force_first = 1
            for (index, body) in enumerate(bodies)
                body_group = group["bodies"]["body_$(index)"]
                attributes = HDF5.attributes(body_group)
                @test read(attributes["kind"]) == string(nameof(typeof(body)))
                @test read(attributes["blob_first"]) ==
                    first(workspace.body_blob_ranges[index])
                @test read(attributes["blob_last"]) ==
                    last(workspace.body_blob_ranges[index])

                # Row blocks are recorded, not left to be re-derived.
                @test read(attributes["phase_state_first"]) == phase_state_first
                @test read(attributes["phase_state_count"]) == phase_state_count(body)
                @test read(attributes["generalised_force_first"]) ==
                    generalised_force_first
                @test read(attributes["phase_dof_count"]) == phase_dof_count(body)

                phase_state_first += phase_state_count(body)
                generalised_force_first += phase_dof_count(body)
            end
        end
    end

    @testset ":generalised_forces and :phase_state round-trip" begin
        base_directory = mktempdir()
        _, workspace = _build_io_test_workspace(T)
        config = IOConfig(
            "flat";
            output_directory = base_directory, stride = 1,
            fields = (:generalised_forces, :phase_state),
        )
        writer = SimulationWriter(config, workspace)
        d_total = workspace.total_phase_dof_count

        workspace.assembled_generalised_forces .= T.(1:d_total)
        write_frame!(writer, T(0))
        workspace.assembled_generalised_forces .= T.((1:d_total) .* 10)
        write_frame!(writer, T(0.05))
        close(writer)

        HDF5.h5open(joinpath(base_directory, "flat", _VTKHDF_NAME), "r") do file
            group = file["multiblob"]
            @test size(group["generalised_forces"]) == (d_total, 2)
            @test group["generalised_forces"][:, 1] ≈ T.(1:d_total)
            @test group["generalised_forces"][:, 2] ≈ T.((1:d_total) .* 10)
            @test size(group["phase_state"], 2) == 2
            @test read(group["time"]) ≈ T[0, 0.05]
        end
    end

    @testset "write_frame! per-frame allocation budget" begin
        # The VTKHDF layout creates every dataset once at construction, so a
        # frame is a pure extend-and-assign: the only expected allocation is
        # the handles libhdf5/HDF5.jl build for dataspace selection, about
        # 670 B per append. This configuration appends 7 data and 19 index
        # entries per frame (measured median 17.4 KB). Pin the ceiling so a
        # layout change that reintroduces per-frame dataset creation flips
        # RED — specs/data-handling/io.md §Performance.
        base_directory = mktempdir()
        config = IOConfig(
            "alloc_budget";
            output_directory = base_directory,
            stride = 1,
            fields = (
                :blob_positions, :blob_velocities, :blob_forces,
                :blob_phase, :generalised_forces,
            ),
        )
        _, workspace = _build_io_test_workspace(T)
        writer = SimulationWriter(config, workspace)

        # Warm up JIT, chunk cache, first-chunk allocation.
        for k in 1:5
            write_frame!(writer, T(k * 0.01))
        end
        allocations = Int[]
        for k in 6:25
            push!(allocations, @allocated write_frame!(writer, T(k * 0.01)))
        end
        close(writer)
        median_bytes = sort(allocations)[length(allocations) ÷ 2 + 1]
        @test median_bytes <= 24000
    end

    @testset "Store uses a ParaView-compatible (oldest) HDF5 format version" begin
        # HDF5_jll tracks bleeding-edge libhdf5 (2.x); its default on-disk
        # format is newer than the HDF5 ParaView bundles, and an older library
        # cannot read a newer file. The writer caps `libver_bounds` so the file
        # stays superblock version 0 — specs/data-handling/io.md.
        base_directory = mktempdir()
        config = IOConfig(
            "compat";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        writer = SimulationWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)

        store_path = joinpath(base_directory, "compat", _VTKHDF_NAME)
        # Byte at offset 8 (1-based index 9) is the superblock version; the
        # superblock sits at file offset 0 (no user block).
        @test read(store_path)[9] == 0x00
    end

    @testset "I/O stays a small fraction of run wall clock" begin
        # The headline requirement: I/O must never become the bottleneck.
        # benchmark/io_write.jl measures 0.01–0.06% on multi-body
        # configurations; the 20% ceiling here is ~300x that, so it is a guard
        # against a structural regression (per-frame dataset creation, an
        # uncached chunk shape) rather than a timing-sensitive assertion —
        # specs/data-handling/io.md §Performance.
        base_directory = mktempdir()
        zero_source = ConstantSource(zero(T))
        prescriptions_tuple = ntuple(
            j -> PrescribedGeneralisedForce(
                j == 3 ? ConstantSource(one(T)) : zero_source,
            ),
            Val(6),
        )
        bodies = ntuple(3) do index
            RigidSphere(
                20, T(2), SVector{3,T}(5 * (index - 1), 0, 0), Orientation{T}(),
                prescriptions_tuple,
            )
        end
        simulation = Simulation(
            PhysicsConfig(bodies = bodies, domain = FreeSpace()),
            SolverConfig{T}(gmres_reltol = T(1e-8), gmres_maxiter = 200),
            TimeConfig(ExplicitEulerIntegrator(), T(0.01)),
            IOConfig(
                "io_fraction";
                output_directory = base_directory, stride = 1,
                fields = (
                    :blob_positions, :blob_velocities, :blob_forces,
                    :phase_state, :generalised_forces,
                ),
            ),
        )
        started_ns = time_ns()
        run!(simulation, T(0.1); show_progress = false)
        total_ns = time_ns() - started_ns
        write_ns = simulation.io.write_wall_clock_ns

        @test write_ns > 0                      # the accumulator is wired up
        @test write_ns < 0.20 * total_ns
    end

    @testset "export_hdf5 writes plain contiguous arrays" begin
        base_directory = mktempdir()
        config = IOConfig(
            "exported";
            output_directory = base_directory, stride = 1,
            fields = (
                :blob_positions, :blob_velocities, :blob_forces,
                :phase_state, :phase_velocities, :generalised_forces,
            ),
        )
        bodies, workspace = _build_multibody_io_workspace(T)
        n_blobs = workspace.n_blobs
        writer = SimulationWriter(config, workspace)
        for (frame, t) in enumerate(T[0, 0.1, 0.2])
            fill!(workspace.blob_positions, T(frame))
            fill!(workspace.blob_forces, T(10 * frame))
            write_frame!(writer, t)
        end
        close(writer)

        run_directory = joinpath(base_directory, "exported")
        export_path = export_hdf5(run_directory)
        @test export_path == joinpath(run_directory, "simulation.h5")
        @test isfile(export_path)

        HDF5.h5open(export_path, "r") do file
            n_frames = 3
            # The point of the export: three-index arrays, no reshape needed.
            @test size(file["blob_positions"]) == (3, n_blobs, n_frames)
            @test size(file["blob_velocities"]) == (3, n_blobs, n_frames)
            @test size(file["blob_forces"]) == (3, n_blobs, n_frames)
            @test read(file["time"]) ≈ T[0, 0.1, 0.2]
            @test all(read(file["blob_positions"])[:, :, 2] .≈ T(2))
            @test all(read(file["blob_forces"])[:, :, 3] .≈ T(30))
            @test size(file["generalised_forces"]) ==
                (workspace.total_phase_dof_count, n_frames)
            @test size(file["phase_velocities"]) ==
                (workspace.total_phase_dof_count, n_frames)
            @test size(file["phase_state"], 2) == n_frames

            # The index map travels with the export.
            for (index, body) in enumerate(bodies)
                attributes = HDF5.attributes(file["bodies"]["body_$(index)"])
                @test read(attributes["kind"]) == string(nameof(typeof(body)))
                @test read(attributes["phase_dof_count"]) == phase_dof_count(body)
                @test read(attributes["blob_first"]) ==
                    first(workspace.body_blob_ranges[index])
            end

            # Older HDF5 layers (MATLAB, bundled readers) must be able to open it.
            @test read(file["blob_positions"]) ≈ SimulationRun(run_directory) do run
                read_blob_field(run, :positions)
            end
        end
        @test read(export_path)[9] == 0x00
    end

    @testset "export_hdf5 omits fields the run did not record" begin
        base_directory = mktempdir()
        config = IOConfig(
            "sparse_export";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        writer = SimulationWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)

        export_path = export_hdf5(joinpath(base_directory, "sparse_export"))
        HDF5.h5open(export_path, "r") do file
            @test "blob_positions" in keys(file)
            @test !("blob_velocities" in keys(file))
            @test !("phase_state" in keys(file))
            @test !("phase_velocities" in keys(file))
            @test !("generalised_forces" in keys(file))
        end
    end

    @testset "close is idempotent" begin
        base_directory = mktempdir()
        config = IOConfig(
            "idempotent";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions,),
        )
        _, workspace = _build_io_test_workspace(T)
        writer = SimulationWriter(config, workspace)
        write_frame!(writer, T(0))
        close(writer)
        @test close(writer) === nothing
    end

    @testset "Every frame leaves a complete index on disk (crash safety)" begin
        # A killed run never reaches `close`. A copy of the store taken between
        # frames is exactly what a kill would leave on disk, so every Steps
        # table and NumberOf* count must already cover every written frame —
        # specs/data-handling/io.md §Crash safety.
        base_directory = mktempdir()
        config = IOConfig(
            "crash_safe";
            output_directory = base_directory, stride = 1,
            fields = (:blob_positions, :blob_forces),
        )
        _, workspace = _build_io_test_workspace(T)
        n = workspace.n_blobs
        writer = SimulationWriter(config, workspace)
        for k in 1:3
            write_frame!(writer, T(k))
        end
        snapshot = joinpath(base_directory, "snapshot.vtkhdf")
        cp(joinpath(base_directory, "crash_safe", _VTKHDF_NAME), snapshot)

        table(group, name) = haskey(group, name) ? read(group[name]) : nothing
        HDF5.h5open(snapshot, "r") do file
            root = file["VTKHDF"]
            steps = root["Steps"]
            attributes = HDF5.attributes(steps)
            @test haskey(attributes, "NSteps") && read(attributes["NSteps"]) == 3
            @test table(steps, "Values") == T[1, 2, 3]
            @test table(steps, "PartOffsets") == [0, 1, 2]
            @test table(steps, "NumberOfParts") == [1, 1, 1]
            @test table(steps, "PointOffsets") == [0, n, 2n]
            @test table(steps, "CellOffsets") == zeros(Int64, 4, 3)
            @test table(steps, "ConnectivityIdOffsets") == zeros(Int64, 4, 3)
            @test table(root, "NumberOfPoints") == [n, n, n]
            for name in ("Vertices", "Lines", "Polygons", "Strips")
                count = name == "Vertices" ? n : 0
                @test table(root[name], "NumberOfCells") == fill(count, 3)
                @test table(root[name], "NumberOfConnectivityIds") == fill(count, 3)
            end
            offsets = steps["PointDataOffsets"]
            @test table(offsets, "blob_forces") == [0, n, 2n]
            @test table(offsets, "body_id") == [0, 0, 0]
        end
        close(writer)
    end
end

# A free sphere with one velocity-prescribed (k-type) DOF and five
# force-prescribed (u-type) DOFs, one of them a torque, so both halves of ψ̇
# are non-trivial and the sphere spins.
function _mixed_dof_sphere(::Type{T}) where {T<:AbstractFloat}
    zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
    return RigidSphere(
        42, T(0.6) * sqrt(T(42)), SVector{3,T}(0, 0, 0), Orientation{T}(),
        (
            PrescribedPhaseVelocity(ConstantSource(T(0.5))),     # V_x
            PrescribedGeneralisedForce(ConstantSource(T(10))),   # F_y
            zero_force, zero_force, zero_force,
            PrescribedGeneralisedForce(ConstantSource(T(100))),  # τ_z
        ),
    )
end

function _run_mixed_dof_sphere(::Type{T}, name, fields) where {T<:AbstractFloat}
    base_directory = mktempdir()
    sphere = _mixed_dof_sphere(T)
    simulation = Simulation(
        PhysicsConfig(bodies = (sphere,), domain = FreeSpace()),
        SolverConfig{T}(gmres_reltol = T(1e-10)),
        TimeConfig(ExplicitEulerIntegrator(), T(0.1)),
        IOConfig(name; output_directory = base_directory, stride = 1, fields = fields),
    )
    run!(simulation, T(0.3); show_progress = false)
    return simulation, sphere, joinpath(base_directory, name)
end

@testset "Recorded velocities" begin
    T = Float64

    @testset "blob_velocities records the blob velocities Kψ̇ of the solution" begin
        # The last frame is written right after the last solve, so the solved
        # ψ̇ and the body state still in memory describe that frame. For a rigid
        # body Kψ̇ gives every blob V + ω × (x - x₀).
        simulation, sphere, run_directory = _run_mixed_dof_sphere(
            T, "kinematic_velocities", (:blob_positions, :blob_velocities),
        )
        phase_velocity_u = simulation.workspace.phase_velocity_u
        V = SVector{3,T}(0.5, phase_velocity_u[1], phase_velocity_u[2])
        ω = SVector{3,T}(phase_velocity_u[3], phase_velocity_u[4], phase_velocity_u[5])
        @test norm(ω) > 1e-2                     # the torque really spins it

        recorded, positions = SimulationRun(run_directory) do run
            read_blob_field(run, :velocities), read_blob_field(run, :positions)
        end
        last_frame = size(recorded, 3)
        expected = similar(recorded, 3, size(recorded, 2))
        for blob in axes(expected, 2)
            arm = SVector{3,T}(positions[:, blob, last_frame]) - sphere.centre_position
            expected[:, blob] = V + cross(ω, arm)
        end
        @test isapprox(recorded[:, :, last_frame], expected; rtol = 1e-12)
    end

    @testset "phase_velocities records the solution's ψ̇" begin
        simulation, _, run_directory = _run_mixed_dof_sphere(
            T, "phase_velocities", (:phase_state, :phase_velocities),
        )
        recorded = SimulationRun(run_directory) do run
            read_phase_velocities(run; body = 1)
        end
        @test size(recorded) == (6, 4)           # initial frame + three steps
        @test all(recorded[1, :] .== T(0.5))     # k-type row: the prescription
        @test recorded[2:6, end] == simulation.workspace.phase_velocity_u
    end
end
