using Test
using HDF5
using LinearAlgebra
using StaticArrays
using TOML
using Multiblob

# Tests for the run file and its writer — specs/data-handling/io.md.

const _RUN_FILE = "simulation.vtkhdf"

function _io_sphere(
    ::Type{T}, num_blobs::Int, centre;
    force_x = PrescribedGeneralisedForce(ConstantSource(one(T))),
) where {T<:AbstractFloat}
    zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
    return RigidSphere(
        num_blobs, T(0.6) * sqrt(T(num_blobs)), SVector{3,T}(centre), Orientation{T}(),
        (force_x, zero_force, zero_force, zero_force, zero_force, zero_force),
    )
end

# Cilium geometry of the wall-clearance validated pair (filament_length = 20,
# 8 nodes) used by the cilium regressions, driven at ψ̇ = 1.
function _io_cilium(
    ::Type{T}, initial_phase::Real, base_y::Real = 0,
) where {T<:AbstractFloat}
    return Cilium(
        fulford_blake_beat(T), T(20), SVector{3,T}(0, base_y, 0),
        SVector{3,T}(0, 0, 1), SVector{3,T}(1, 0, 0), 8;
        reference_phase = zero(T), initial_phase = T(initial_phase),
        prescriptions = (PrescribedPhaseVelocity(ConstantSource(one(T))),),
    )
end

# A free sphere with one velocity-prescribed DOF and five force-prescribed DOFs,
# one of them a torque, so both halves of ψ̇ are non-trivial and the sphere spins.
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

function _io_simulation(
    bodies::Tuple, directory::AbstractString;
    name = "run", domain = FreeSpace(), dt = 0.125,
    integrator = ExplicitEulerIntegrator(), max_iterations = 200, io_settings...,
)
    T = eltype(first(bodies))
    return Simulation(
        PhysicsConfig(bodies = bodies, domain = domain),
        SolverConfig{T}(; relative_tolerance = T(1e-10), max_iterations),
        TimeConfig(integrator, T(dt)),
        IOConfig(name; output_directory = directory, io_settings...);
        log = false,
    )
end

_run_file(sim) = joinpath(sim.io.run_directory, _RUN_FILE)

# Calls `f` on a copy of the run file: what a reader, or a kill, finds on disk
# while the writer still has the file open.
function _on_disk(f, sim)
    copy = cp(_run_file(sim), _run_file(sim) * ".copy"; force = true)
    return h5open(f, copy)
end

"""
Dimensions of `dataset` in C order — the shape a VTK, Python or MATLAB reader
sees on disk, the reverse of the Julia shape. Asserting against this rather than
against `size(dataset)` is what makes the orientation tests real —
specs/data-handling/io.md §Array order.
"""
function _disk_dims(dataset)
    dims, _ = HDF5.API.h5s_get_simple_extent_dims(HDF5.dataspace(dataset))
    return Tuple(Int.(dims))
end

_same_object(a, b) = HDF5.API.h5o_get_info(a).token == HDF5.API.h5o_get_info(b).token

function _packed(body)
    state = zeros(eltype(body), phase_state_count(body))
    pack_phase_state!(state, body, 0)
    return state
end

# Allocation is measured inside a function (the Julia 1.11 rule in CLAUDE.md).
_capture_bytes(writer, sim, metrics) = @allocated on_step!(writer, sim, metrics)
_batch_bytes(writer) = @allocated flush(writer)

@testset "IOConfig" begin
    @testset "Defaults" begin
        config = IOConfig("run_a")
        @test config.simulation_name == "run_a"
        @test config.output_directory == "./data"
        @test config.stride == 1
        @test config.blob_stride == 1
        @test config.exclude == ()
        @test config.existing == :error
    end

    @testset "The blob stride defaults to the stride" begin
        @test IOConfig("run_b"; stride = 3).blob_stride == 3
        @test IOConfig("run_b"; stride = 3, blob_stride = 6).blob_stride == 6
    end

    @testset "Rejects invalid settings" begin
        @test_throws ArgumentError IOConfig("bad"; stride = 0)
        @test_throws ArgumentError IOConfig("bad"; blob_stride = 0)
        @test_throws ArgumentError IOConfig("bad"; stride = 2, blob_stride = 3)
        # The phase state is always written: replay and resume need it.
        @test_throws ArgumentError IOConfig("bad"; exclude = (:phase_state,))
        @test_throws ArgumentError IOConfig("bad"; exclude = (:not_a_part,))
        @test_throws ArgumentError IOConfig("bad"; existing = :overwrite)
    end

    @testset "Rejects a name that is not one directory" begin
        # `existing = :replace` deletes the run directory, so its name must not
        # reach outside `output_directory`.
        for name in ("", ".", "..", "a/b", "a\\b")
            @test_throws ArgumentError IOConfig(name)
        end
    end
end

@testset "Group table" begin
    # Until composite bodies exist, every body is its own group —
    # specs/data-handling/io.md §Bodies and groups.
    T = Float64
    bodies = (_io_sphere(T, 5, (30, 0, 0)), _io_cilium(T, 0))
    @test Multiblob.body_groups(bodies) == ["body_1" => [1], "body_2" => [2]]
end

@testset "Phase-variable names are checked" begin
    # Names become HDF5 group names — specs/bodies/phase_variables.md §Declaration.
    check = Multiblob._check_phase_variable_names
    line = Multiblob.EuclideanSpace()
    @test check("Body", (PhaseVariable("length", line),)) === nothing
    @test_throws ArgumentError check("Body", (PhaseVariable("", line),))
    @test_throws ArgumentError check("Body", (PhaseVariable("a/b", line),))
    @test_throws ArgumentError check("Body", (PhaseVariable("längd", line),))
    @test_throws ArgumentError check(
        "Body", (PhaseVariable("x", line), PhaseVariable("x", line)),
    )
end

@testset "Run directory" begin
    T = Float64

    @testset "A run writes the run file and its copies" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            run!(sim, T(0.25); show_progress = false)
            run_directory = joinpath(directory, "run")
            @test isfile(joinpath(run_directory, _RUN_FILE))
            @test isfile(joinpath(run_directory, "metadata.toml"))
            @test isfile(joinpath(run_directory, "prescriptions", "body_1.h5"))
        end
    end

    @testset "existing = :error refuses an existing run directory" begin
        mktempdir() do directory
            mkdir(joinpath(directory, "run"))
            @test_throws ArgumentError _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory,
            )
        end
    end

    @testset "existing = :replace starts again" begin
        mktempdir() do directory
            mkpath(joinpath(directory, "run", "prescriptions"))
            stale = joinpath(directory, "run", "prescriptions", "body_9.h5")
            touch(stale)
            sim = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; existing = :replace,
            )
            @test !isfile(stale)
            @test isfile(_run_file(sim))
            close(sim.io)
        end
    end

    @testset "The run-start prescription record samples the counted steps" begin
        # 0.375 - 1e-12 is three steps of 0.125 up to round-off, so the run takes
        # three full steps, and an analytic prescription is recorded at the four
        # times they start and end on — specs/data-handling/prescriptions.md
        # §Run-Start Record.
        mktempdir() do directory
            force_x = PrescribedGeneralisedForce(AnalyticSource((axes, time) -> time))
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0); force_x),), directory)
            run!(sim, T(0.375) - 1e-12; show_progress = false)
            @test sim.step_counter[] == 3
            h5open(joinpath(directory, "run", "prescriptions", "body_1.h5")) do file
                @test read(file["dof_1/axes/1"]) == [0, 0.125, 0.25, 0.375]
            end
        end
    end
end

@testset "Frames" begin
    T = Float64

    @testset "At the start, on the stride and at the end" begin
        # Five steps with stride 2: steps 0, 2 and 4 are on the stride, and step
        # 5 ends the run — specs/data-handling/io.md §Frames and time.
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory; stride = 2)
            run!(sim, T(0.625); show_progress = false)
            h5open(_run_file(sim)) do file
                @test read(file["step"]) == [0, 2, 4, 5]
                @test read(file["time"]) ≈ [0, 0.25, 0.5, 0.625]
                @test eltype(file["time"]) == Float64
                @test size(file["bodies/body_1/phase_state"]) == (7, 1, 4)
            end
        end
    end

    @testset "Frame times come from the step count" begin
        # Summing 0.1 thrice gives 0.30000000000000004; step k ends at k * 0.1,
        # and the last step on t_end itself.
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory; dt = 0.1)
            run!(sim, T(0.3); show_progress = false)
            h5open(_run_file(sim)) do file
                @test read(file["time"]) == [0, 0.1, 0.2, 0.3]
            end
        end
    end

    @testset "No extra frame when the last step is on the stride" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            run!(sim, T(0.375); show_progress = false)
            h5open(_run_file(sim)) do file
                @test read(file["step"]) == [0, 1, 2, 3]
            end
        end
    end

    @testset "Blob frames: at the start, on the blob stride and at the end" begin
        mktempdir() do directory
            sim = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; stride = 2, blob_stride = 4,
            )
            run!(sim, T(0.625); show_progress = false)
            n_blobs = sim.workspace.n_blobs
            h5open(_run_file(sim)) do file
                @test read(file["step"]) == [0, 2, 4, 5]
                @test read(file["blobs/time"]) ≈ [0, 0.5, 0.625]
                @test read(HDF5.attributes(file["VTKHDF/Steps"])["NSteps"]) == 3
                @test size(file["blobs/positions"]) == (3, 3 * n_blobs)
            end
        end
    end

    @testset "A last frame on the stride gains its blob fields at the end" begin
        # Step 3 is a frame (stride 1) but not a blob frame (blob stride 2), so
        # the end of the run adds its blob fields alone.
        mktempdir() do directory
            sim = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; blob_stride = 2,
            )
            run!(sim, T(0.375); show_progress = false)
            h5open(_run_file(sim)) do file
                @test read(file["step"]) == [0, 1, 2, 3]
                @test read(file["blobs/time"]) ≈ [0, 0.25, 0.375]
            end
        end
    end
end

@testset "Bodies and groups" begin
    T = Float64

    @testset "Groups, variables and rows" begin
        mktempdir() do directory
            sphere = _io_sphere(T, 6, (30, 0, 0))
            cilium = _io_cilium(T, 0.5)
            sim = _io_simulation((sphere, cilium), directory)
            run!(sim, T(0.25); show_progress = false)
            h5open(_run_file(sim)) do file
                bodies = file["bodies"]
                @test read(HDF5.attributes(bodies)["n_bodies"]) == 2
                @test read(HDF5.attributes(bodies)["n_blobs"]) ==
                    blob_count(sphere) + blob_count(cilium)
                @test read(bodies["body_group"]) == ["body_1", "body_2"]
                @test read(bodies["body_member"]) == [1, 1]

                group = HDF5.attributes(bodies["body_1"])
                @test read(group["body_type"]) == "RigidBody"
                @test read(group["phase_state_names"]) == phase_state_names(sphere)
                @test read(group["phase_dof_names"]) == phase_dof_names(sphere)

                orientation = HDF5.attributes(bodies["body_1/variables/orientation"])
                @test read(orientation["space"]) == "RotationGroup"
                @test isequal(read(orientation["periods"]), fill(NaN, 4))
                @test read(orientation["state_rows"]) == [4, 7]
                @test read(orientation["dof_rows"]) == [4, 6]
                @test read(orientation["state_names"]) ==
                    ["orientation_q0", "orientation_q1", "orientation_q2", "orientation_q3"]
                @test read(orientation["dof_names"]) ==
                    ["orientation_x", "orientation_y", "orientation_z"]
                @test read(HDF5.attributes(bodies["body_1/variables/position"])["space"]) ==
                    "EuclideanSpace"

                phase = HDF5.attributes(bodies["body_2/variables/phase"])
                @test read(phase["space"]) == "Circle"
                @test read(phase["periods"]) == [2π]
                @test read(phase["state_rows"]) == [1, 1]
                @test read(phase["dof_rows"]) == [1, 1]
                @test read(HDF5.attributes(bodies["body_2"])["body_type"]) == "Cilium"
            end
        end
    end

    @testset "Body series, roles, blob ranges and parameters" begin
        mktempdir() do directory
            sphere = _mixed_dof_sphere(T)
            sim = _io_simulation((sphere,), directory)
            run!(sim, T(0.375); show_progress = false)
            workspace = sim.workspace
            packed = zeros(T, phase_state_count(sphere))
            pack_phase_state!(packed, sphere, 0)
            h5open(_run_file(sim)) do file
                group = file["bodies/body_1"]
                @test size(group["phase_state"]) == (7, 1, 4)
                @test size(group["phase_velocities"]) == (6, 1, 4)
                @test size(group["generalised_forces"]) == (6, 1, 4)
                # The last frame is written right after the last solve, so the
                # workspace still holds what it recorded.
                @test read(group["phase_state"])[:, 1, end] == packed
                @test read(group["phase_velocities"])[:, 1, end] ==
                    workspace.assembled_phase_velocities
                @test read(group["generalised_forces"])[:, 1, end] ==
                    workspace.assembled_generalised_forces

                @test read(group["dof_prescription"]) == reshape(
                    ["phase_velocity"; fill("generalised_force", 5)], 6, 1,
                )
                @test read(group["body_index"]) == [1]
                @test read(group["blob_first"]) == [1]
                @test read(group["blob_count"]) == [42]

                parameters = group["parameters"]
                @test read(parameters["kind"]) == ["RigidSphere"]
                @test read(parameters["num_blobs"]) == [42]
                @test read(parameters["radius"]) == [body_parameters(sphere)["radius"]]
            end
        end
    end

    @testset "Groups with several members" begin
        mktempdir() do directory
            cilia = (_io_cilium(T, 0.3), _io_cilium(T, 2.1, 30))
            workspace = SystemWorkspace(cilia, T)
            physics = PhysicsConfig(bodies = cilia, domain = FreeSpace())
            solver = SolverConfig{T}()
            time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.125))
            writer = SimulationWriter(
                IOConfig("pair"; output_directory = directory),
                physics, solver, time_config, workspace;
                groups = ["cilia" => [1, 2]],
            )
            sim = Simulation(
                workspace, physics.mobility, time_config.integrator;
                io = writer, dt = time_config.dt, solver_config = solver,
            )
            run!(sim, T(0.25); show_progress = false)
            h5open(_run_file(sim)) do file
                bodies = file["bodies"]
                @test read(bodies["body_group"]) == ["cilia", "cilia"]
                @test read(bodies["body_member"]) == [1, 2]
                phase_state = read(bodies["cilia/phase_state"])
                @test size(phase_state) == (1, 2, 3)
                @test phase_state[1, :, 1] ≈ [0.3, 2.1]
                @test phase_state[1, :, end] ≈ [0.55, 2.35]
                @test read(bodies["cilia/parameters/base_position"]) == [0 0; 0 30; 0 0]
                @test read(bodies["cilia/parameters/kind"]) == ["Cilium", "Cilium"]
                @test read(bodies["cilia/body_index"]) == [1, 2]
                @test read(bodies["cilia/blob_first"]) == [1, blob_count(cilia[1]) + 1]
                @test size(read(bodies["cilia/dof_prescription"])) == (1, 2)
            end
        end
    end

    @testset "Rejects a group table that does not fit the bodies" begin
        # Checked before anything touches disk.
        mktempdir() do directory
            cilia = (_io_cilium(T, 0), _io_cilium(T, 1, 30))
            sphere = _io_sphere(T, 5, (60, 0, 0))
            solver = SolverConfig{T}()
            time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.125))
            for (bodies, groups) in (
                ((cilia[1], sphere), ["mixed" => [1, 2]]),   # members differ
                (cilia, ["a" => [1]]),                       # body 2 in no group
                (cilia, ["a" => [1], "b" => [1, 2]]),        # body 1 twice
                (cilia, ["a" => [1, 3]]),                    # no body 3
            )
                @test_throws ArgumentError SimulationWriter(
                    IOConfig("table"; output_directory = directory),
                    PhysicsConfig(bodies = bodies, domain = FreeSpace()),
                    solver, time_config, SystemWorkspace(bodies, T);
                    groups = groups,
                )
                @test !isdir(joinpath(directory, "table"))
            end
        end
    end
end

@testset "Settings: run, physics, numerics and output" begin
    T = Float64
    iso_time = r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?Z$"

    mktempdir() do directory
        sim = _io_simulation(
            (_io_cilium(T, 0),), directory;
            domain = HalfSpace(), stride = 2, blob_stride = 4, exclude = (:colouring,),
        )
        run!(sim, T(0.25); show_progress = false)
        run_id = h5open(_run_file(sim)) do file
            run = HDF5.attributes(file["run"])
            @test read(run["name"]) == "run"
            @test occursin(
                r"^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$",
                read(run["run_id"]),
            )
            @test read(run["status"]) == "completed"
            @test occursin(iso_time, read(run["created"]))
            @test occursin(iso_time, read(run["finished"]))
            @test !occursin('/', read(run["script"]))

            launches = file["run/launches"]
            @test occursin(iso_time, only(read(launches["started_at"])))
            @test read(launches["first_frame"]) == [1]
            @test read(launches["t_end"]) == [0.25]
            @test read(launches["status"]) == ["completed"]
            @test read(launches["julia_version"]) == [string(VERSION)]
            @test read(launches["multiblob_version"]) == [string(pkgversion(Multiblob))]

            physics = HDF5.attributes(file["physics"])
            @test read(physics["viscosity"]) == 1
            @test read(physics["units"]) isa String
            domain = HDF5.attributes(file["physics/domain"])
            @test read(domain["name"]) == "half space"
            @test read(domain["wall"]) == Multiblob.parameters(HalfSpace())["wall"]

            @test read(HDF5.attributes(file["numerics"])["float_type"]) == "Float64"
            mobility = HDF5.attributes(file["numerics/mobility"])
            @test read(mobility["method"]) == "Rotne-Prager-Blake"
            @test read(mobility["blob_radius"]) == 1
            solver = HDF5.attributes(file["numerics/saddle_point_solver"])
            for (key, value) in Multiblob.parameters(sim.solver.settings)
                @test read(solver[key]) == value
            end
            integrator = HDF5.attributes(file["numerics/time_integrator"])
            @test read(integrator["method"]) == "explicit Euler"
            @test read(integrator["dt"]) == 0.125
            @test read(integrator["initial_time"]) == 0

            output = HDF5.attributes(file["output"])
            @test read(output["stride"]) == 2
            @test read(output["blob_stride"]) == 4
            @test read(output["excluded"]) == ["colouring"]
            read(run["run_id"])
        end

        # metadata.toml is a copy for reading by eye, from the same values.
        metadata = TOML.parsefile(joinpath(directory, "run", "metadata.toml"))
        @test metadata["run"]["run_id"] == run_id
        @test metadata["physics"]["domain"]["name"] == "half space"
        @test metadata["numerics"]["saddle_point_solver"] ==
            Multiblob.parameters(sim.solver.settings)
        @test metadata["numerics"]["time_integrator"]["dt"] == 0.125
        @test metadata["output"]["excluded"] == ["colouring"]
    end

    @testset "A mobility given directly leaves the domain unspecified" begin
        mktempdir() do directory
            bodies = (_io_sphere(T, 12, (0, 0, 0)),)
            physics = @test_deprecated PhysicsConfig(
                bodies = bodies, mobility = RPYMobility{T}(),
            )
            sim = Simulation(
                physics, SolverConfig{T}(), TimeConfig(ExplicitEulerIntegrator(), T(0.125)),
                IOConfig("run"; output_directory = directory);
                log = false,
            )
            close(sim.io)
            h5open(_run_file(sim)) do file
                @test read(HDF5.attributes(file["physics/domain"])["name"]) == "unspecified"
            end
        end
    end
end

@testset "A failed run says so" begin
    # The force table ends at t = 0.25, so the solve at t = 0.375 throws.
    T = Float64
    mktempdir() do directory
        table = TabulatedSource(ones(T, 3), range(T(0), T(0.25); length = 3))
        sphere = _io_sphere(
            T, 12, (0, 0, 0); force_x = PrescribedGeneralisedForce(table),
        )
        sim = _io_simulation((sphere,), directory)
        @test_throws BoundsError run!(sim, T(0.5); show_progress = false)
        @test !HDF5.isopen(sim.io.file)
        h5open(_run_file(sim)) do file
            run = HDF5.attributes(file["run"])
            status = read(run["status"])
            @test startswith(status, "failed: BoundsError")
            @test read(file["run/launches/status"]) == [status]
            @test read(run["finished"]) != ""
            # The frames before the failure are kept; no final frame is added.
            @test read(file["step"]) == [0, 1, 2]
        end
        @test startswith(
            TOML.parsefile(joinpath(directory, "run", "summary.toml"))["status"],
            "failed: BoundsError",
        )
    end
end

@testset "A run that fails before its first step is a failed launch" begin
    # The launch is recorded before anything that can fail —
    # specs/interface/simulation_builder.md §run! Driver.
    T = Float64

    @testset "In its priming solve" begin
        # The force table starts at t = 0.5, so the priming solve at t = 0 throws.
        mktempdir() do directory
            table = TabulatedSource(ones(T, 3), range(T(0.5), T(1); length = 3))
            force_x = PrescribedGeneralisedForce(table)
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0); force_x),), directory)
            @test_throws BoundsError run!(sim, T(1); show_progress = false)
            @test !HDF5.isopen(sim.io.file)
            h5open(_run_file(sim)) do file
                status = read(HDF5.attributes(file["run"])["status"])
                @test startswith(status, "failed: BoundsError")
                @test read(file["run/launches/status"]) == [status]
                @test isempty(read(file["time"]))
            end
            summary = TOML.parsefile(joinpath(directory, "run", "summary.toml"))
            @test summary["frames"] == 0
            @test startswith(summary["status"], "failed: BoundsError")
        end
    end

    @testset "With a zero dt" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory; dt = 0)
            @test_throws ArgumentError run!(sim, T(1); show_progress = false)
            @test !HDF5.isopen(sim.io.file)
            h5open(_run_file(sim)) do file
                status = read(HDF5.attributes(file["run"])["status"])
                @test startswith(status, "failed: ArgumentError")
            end
        end
    end
end

@testset "An error while ending a run" begin
    # A directory where summary.toml goes makes ending the launch fail.
    T = Float64

    @testset "never hides the error that ended it" begin
        # The force table ends at t = 0.25, so the solve at t = 0.375 throws.
        mktempdir() do directory
            table = TabulatedSource(ones(T, 3), range(T(0), T(0.25); length = 3))
            force_x = PrescribedGeneralisedForce(table)
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0); force_x),), directory)
            mkdir(joinpath(directory, "run", "summary.toml"))
            @test_logs (:error, r"^Ending the run failed") match_mode = :any begin
                @test_throws BoundsError run!(sim, T(0.5); show_progress = false)
            end
            @test !HDF5.isopen(sim.io.file)
        end
    end

    @testset "is thrown when the run itself completed" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            mkdir(joinpath(directory, "run", "summary.toml"))
            @test_throws SystemError run!(sim, T(0.25); show_progress = false)
            @test !HDF5.isopen(sim.io.file)
        end
    end
end

@testset "summary.toml copies the run summary from the run file" begin
    # No logger is attached — specs/data-handling/io.md §Run Directory.
    T = Float64
    mktempdir() do directory
        sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory; stride = 2)
        run!(sim, T(0.625); show_progress = false)
        summary = TOML.parsefile(joinpath(directory, "run", "summary.toml"))
        @test summary["status"] == "completed"
        @test summary["launches"] == 1
        @test summary["frames"] == 4
        @test summary["steps"] == 5
        @test summary["final_time"] == 0.625
        h5open(_run_file(sim)) do file
            diagnostics = file["diagnostics"]
            @test summary["solver_iterations"] ==
                sum(read(diagnostics["solver_iterations"]))
            @test summary["solver_residual_max"] ==
                maximum(read(diagnostics["solver_residual_max"]))
            for name in
                ("unconverged_steps", "mobility_seconds", "step_seconds", "write_seconds")
                @test summary[name] == sum(read(diagnostics[name]))
            end
        end
    end
end

@testset "Diagnostics" begin
    # Per frame, over the steps since the previous frame —
    # specs/data-handling/io.md §Diagnostics.
    T = Float64
    mktempdir() do directory
        sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory; stride = 2)
        run!(sim, T(0.625); show_progress = false)
        h5open(_run_file(sim)) do file
            diagnostics = file["diagnostics"]
            @test read(diagnostics["steps"]) == [0, 2, 2, 1]
            iterations = read(diagnostics["solver_iterations"])
            @test iterations[1] == 0
            @test all(>(0), iterations[2:end])
            residuals = read(diagnostics["solver_residual_max"])
            @test residuals[1] == 0
            @test all(>(0), residuals[2:end])
            for name in ("mobility_seconds", "step_seconds", "write_seconds")
                seconds = read(diagnostics[name])
                @test seconds[1] == 0
                @test all(>=(0), seconds)
            end
            @test all(>(0), read(diagnostics["step_seconds"])[2:end])
            @test sum(read(diagnostics["write_seconds"])) > 0
        end
    end

    @testset "Steps whose solve missed its tolerance are counted" begin
        # specs/solver/saddle_point_solver.md §Failure: the priming solve warns too,
        # but belongs to no step.
        for (max_iterations, counts) in ((200, [0, 0, 0, 0]), (2, [0, 2, 2, 1]))
            mktempdir() do directory
                sim = _io_simulation(
                    (_io_sphere(T, 12, (0, 0, 0)),), directory; stride = 2, max_iterations,
                )
                warnings = fill((:warn, r"missed its tolerance"), sum(counts) > 0 ? 6 : 0)
                @test_logs warnings... run!(sim, T(0.625); show_progress = false)
                h5open(_run_file(sim)) do file
                    @test read(file["diagnostics/unconverged_steps"]) == counts
                end
                summary = TOML.parsefile(joinpath(directory, "run", "summary.toml"))
                @test summary["unconverged_steps"] == sum(counts)
            end
        end
    end

    @testset "The start of a launch is in no window" begin
        # As the priming solve is in no step's time, the writer's start of a
        # launch (in a fresh session, its compilation too) is in no frame's
        # write time. With stride 1 the second frame's window then holds no
        # writing at all: a frame's own copy counts towards the next frame.
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            run!(sim, T(0.25); show_progress = false)
            write_seconds = h5open(_run_file(sim)) do file
                read(file["diagnostics/write_seconds"])
            end
            @test write_seconds[1:2] == [0, 0]
            @test write_seconds[3] > 0
        end
    end
end

@testset "The ParaView part" begin
    T = Float64

    @testset "Root, topology and index" begin
        mktempdir() do directory
            sim = _io_simulation(
                (_io_sphere(T, 8, (0, 0, 0)), _io_sphere(T, 5, (10, 0, 0))), directory,
            )
            run!(sim, T(0.375); show_progress = false)
            n = sim.workspace.n_blobs
            n_frames = 4
            h5open(_run_file(sim)) do file
                root = file["VTKHDF"]
                @test read(HDF5.attributes(root)["Version"]) == Int64[2, 0]
                @test read(HDF5.attributes(root)["Type"]) == "PolyData"
                # A fixed-length ASCII string, as the reference writer emits it.
                type_id = HDF5.datatype(HDF5.open_attribute(root, "Type")).id
                @test HDF5.API.h5t_get_class(type_id) == HDF5.API.H5T_STRING
                @test HDF5.API.h5t_get_cset(type_id) == HDF5.API.H5T_CSET_ASCII
                @test HDF5.API.h5t_get_size(type_id) == length("PolyData")

                # All four topology groups are mandatory; only Vertices is populated.
                for name in ("Vertices", "Lines", "Polygons", "Strips")
                    count = name == "Vertices" ? n : 0
                    @test read(root[name]["NumberOfCells"]) == fill(count, n_frames)
                    @test read(root[name]["NumberOfConnectivityIds"]) ==
                        fill(count, n_frames)
                end
                @test read(root["Vertices/Offsets"]) == collect(0:n)
                @test read(root["Vertices/Connectivity"]) == collect(0:(n - 1))
                for name in ("Lines", "Polygons", "Strips")
                    @test read(root[name]["Offsets"]) == [0]
                    @test isempty(read(root[name]["Connectivity"]))
                end

                @test _disk_dims(root["Points"]) == (n * n_frames, 3)
                @test read(root["NumberOfPoints"]) == fill(n, n_frames)
                point_data = root["PointData"]
                @test _disk_dims(point_data["velocities"]) == (n * n_frames, 3)
                @test _disk_dims(point_data["forces"]) == (n * n_frames, 3)
                body_index = read(point_data["body_index"])
                @test eltype(body_index) == Int32
                @test body_index == Int32[fill(1, 8); fill(2, 5)]

                steps = root["Steps"]
                @test read(HDF5.attributes(steps)["NSteps"]) == n_frames
                @test read(steps["Values"]) ≈ [0, 0.125, 0.25, 0.375]
                @test read(steps["PartOffsets"]) == collect(0:(n_frames - 1))
                @test read(steps["NumberOfParts"]) == ones(Int, n_frames)
                @test read(steps["PointOffsets"]) == collect(0:(n_frames - 1)) .* n
                @test _disk_dims(steps["CellOffsets"]) == (n_frames, 4)
                @test all(iszero, read(steps["CellOffsets"]))
                @test all(iszero, read(steps["ConnectivityIdOffsets"]))
                offsets = steps["PointDataOffsets"]
                @test read(offsets["velocities"]) == collect(0:(n_frames - 1)) .* n
                @test read(offsets["forces"]) == collect(0:(n_frames - 1)) .* n
                # Static arrays are written once and re-read at offset 0.
                @test read(offsets["body_index"]) == zeros(Int, n_frames)
            end
        end
    end

    @testset "/blobs gives the same datasets plain names" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            run!(sim, T(0.25); show_progress = false)
            h5open(_run_file(sim)) do file
                for (name, path) in (
                    "positions" => "VTKHDF/Points",
                    "velocities" => "VTKHDF/PointData/velocities",
                    "forces" => "VTKHDF/PointData/forces",
                    "body_index" => "VTKHDF/PointData/body_index",
                    "time" => "VTKHDF/Steps/Values",
                )
                    @test _same_object(file["blobs/" * name], file[path])
                end
            end
        end
    end

    @testset "Colouring arrays: one per periodic row, wrapped" begin
        mktempdir() do directory
            # Cilium 1 starts just below 2π, so its phase wraps during the run.
            cilia = (_io_cilium(T, 2π - 0.1), _io_cilium(T, 1.0, 30))
            sphere = _io_sphere(T, 5, (60, 0, 0))
            sim = _io_simulation((cilia..., sphere), directory)
            run!(sim, T(0.375); show_progress = false)
            workspace = sim.workspace
            n = workspace.n_blobs
            h5open(_run_file(sim)) do file
                point_data = file["VTKHDF/PointData"]
                # Only rows with a period get an array; the sphere's rows have none.
                @test sort(keys(point_data)) ==
                    ["body_index", "forces", "phase", "velocities"]
                dataset = point_data["phase"]
                @test eltype(dataset) == Float32
                @test _disk_dims(dataset) == (4 * n,)
                @test haskey(HDF5.attributes(dataset), "colouring_array")
                phase = reshape(read(dataset), n, 4)
                for (index, cilium) in enumerate(cilia)
                    unwrapped = read(file["bodies/body_$(index)/phase_state"])[1, 1, :]
                    for frame in 1:4
                        @test all(
                            ==(Float32(mod(unwrapped[frame], 2π))),
                            phase[workspace.body_blob_ranges[index], frame],
                        )
                    end
                end
                @test all(isnan, phase[workspace.body_blob_ranges[3], :])
                @test read(file["VTKHDF/Steps/PointDataOffsets/phase"]) ==
                    collect(0:3) .* n
            end
        end
    end

    @testset "exclude = (:colouring,) leaves them out" begin
        mktempdir() do directory
            sim = _io_simulation((_io_cilium(T, 0),), directory; exclude = (:colouring,))
            run!(sim, T(0.125); show_progress = false)
            h5open(_run_file(sim)) do file
                @test !haskey(file["VTKHDF/PointData"], "phase")
                @test !haskey(file["VTKHDF/Steps/PointDataOffsets"], "phase")
            end
        end
    end

    @testset "Leaving out blob positions removes the ParaView part" begin
        mktempdir() do directory
            sim = _io_simulation(
                (_io_cilium(T, 0),), directory; exclude = (:blob_positions, :blob_forces),
            )
            run!(sim, T(0.25); show_progress = false)
            n = sim.workspace.n_blobs
            h5open(_run_file(sim)) do file
                @test !haskey(file, "VTKHDF")
                blobs = file["blobs"]
                @test sort(keys(blobs)) == ["body_index", "time", "velocities"]
                @test size(blobs["velocities"]) == (3, 3n)
                @test read(blobs["time"]) ≈ [0, 0.125, 0.25]
                @test read(blobs["body_index"]) == fill(Int32(1), n)
            end
        end
    end
end

@testset "Excluding body series" begin
    T = Float64
    mktempdir() do directory
        sim = _io_simulation(
            (_io_sphere(T, 12, (0, 0, 0)),), directory;
            exclude = (:phase_velocities, :generalised_forces),
        )
        run!(sim, T(0.125); show_progress = false)
        h5open(_run_file(sim)) do file
            group = file["bodies/body_1"]
            @test haskey(group, "phase_state")
            @test !haskey(group, "phase_velocities")
            @test !haskey(group, "generalised_forces")
        end
    end
end

@testset "Batches" begin
    T = Float64

    @testset "Frames wait in memory until their batch is written" begin
        mktempdir() do directory
            sim = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; blob_stride = 2,
            )
            advance_timestep!(sim, sim.dt)
            flush(sim.io)
            advance_timestep!(sim, sim.dt)
            @test _on_disk(file -> length(file["time"]), sim) == 1
            flush(sim.io)
            @test _on_disk(file -> length(file["time"]), sim) == 2
            close(sim.io)
        end
    end

    @testset "A written batch is complete on disk (crash safety)" begin
        # A killed run never reaches `close`; a copy of the run file taken after
        # a batch write is what a kill would leave behind —
        # specs/data-handling/io.md §Crash safety.
        mktempdir() do directory
            sim = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; blob_stride = 2,
            )
            for _ in 1:3
                advance_timestep!(sim, sim.dt)
            end
            flush(sim.io)
            n = sim.workspace.n_blobs
            _on_disk(sim) do file
                @test read(file["step"]) == [1, 2, 3]
                for path in (
                    "bodies/body_1/phase_state", "bodies/body_1/phase_velocities",
                    "bodies/body_1/generalised_forces",
                )
                    @test size(file[path], 3) == 3
                end
                @test length(file["diagnostics/step_seconds"]) == 3
                steps = file["VTKHDF/Steps"]
                @test read(HDF5.attributes(steps)["NSteps"]) == 1
                @test read(steps["Values"]) ≈ [0.25]
                @test read(steps["PointOffsets"]) == [0]
                @test size(file["VTKHDF/Points"]) == (3, n)
                @test read(file["VTKHDF/NumberOfPoints"]) == [n]
            end
            close(sim.io)
        end
    end

    @testset "A batch older than a second is written at the next step" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            advance_timestep!(sim, sim.dt)
            flush(sim.io)
            advance_timestep!(sim, sim.dt)
            sleep(1.1)
            advance_timestep!(sim, sim.dt)
            @test _on_disk(file -> read(file["step"]), sim) == [1, 2, 3]
            close(sim.io)
        end
    end

    @testset "Capturing a frame allocates nothing" begin
        mktempdir() do directory
            sim = _io_simulation((_io_sphere(T, 12, (0, 0, 0)),), directory)
            advance_timestep!(sim, sim.dt)
            metrics = (;
                step = 2, time = T(0.25), dt = sim.dt, solver_iterations = 3,
                solver_residual = T(1e-11), solver_converged = true,
                mobility_wall_clock_seconds = 1e-4, total_wall_clock_seconds = 1e-3,
            )
            _capture_bytes(sim.io, sim, metrics)
            # An empty batch cannot be due, so the measured step only captures.
            flush(sim.io)
            @test _capture_bytes(sim.io, sim, merge(metrics, (; step = 3))) == 0
            # A batch write allocates only the handles HDF5.jl makes for each of
            # its ~30 appends (about 700 bytes each).
            @test _batch_bytes(sim.io) <= 40_000
            close(sim.io)
        end
    end

    @testset "Writing stays a small fraction of the run" begin
        # A guard against a structural regression (per-frame dataset creation,
        # an uncached chunk shape), not a timing-sensitive assertion.
        mktempdir() do directory
            bodies = ntuple(i -> _io_sphere(T, 20, (5 * (i - 1), 0, 0)), 3)
            sim = _io_simulation(bodies, directory)
            started_ns = time_ns()
            run!(sim, T(1.25); show_progress = false)
            total_ns = time_ns() - started_ns
            @test sim.io.write_wall_clock_ns > 0
            @test sim.io.write_wall_clock_ns < 0.20 * total_ns
        end
    end
end

@testset "The run file uses the oldest HDF5 format" begin
    # ParaView bundles an older libhdf5 than HDF5_jll, and an older library
    # cannot read a newer format — specs/data-handling/io.md §HDF5 format.
    mktempdir() do directory
        sim = _io_simulation((_io_sphere(Float64, 12, (0, 0, 0)),), directory)
        close(sim.io)
        # Byte 9 (offset 8) is the superblock version; there is no user block.
        @test read(_run_file(sim))[9] == 0x00
    end
end

@testset "close is idempotent" begin
    mktempdir() do directory
        sim = _io_simulation((_io_sphere(Float64, 12, (0, 0, 0)),), directory)
        close(sim.io)
        @test close(sim.io) === nothing
    end
end

@testset "close closes the run file even when its last batch fails" begin
    mktempdir() do directory
        sim = _io_simulation((_io_sphere(Float64, 12, (0, 0, 0)),), directory)
        advance_timestep!(sim, sim.dt)  # a frame waits in memory
        close(sim.io.time.dataset)      # so writing it fails
        @test_throws ErrorException close(sim.io)
        @test !HDF5.isopen(sim.io.file)
    end
end

@testset "Recorded velocities" begin
    T = Float64

    @testset "Blob velocities are the blob velocities Kψ̇ of the solution" begin
        # For a rigid body Kψ̇ gives every blob V + ω × (x - x₀).
        mktempdir() do directory
            sphere = _mixed_dof_sphere(T)
            sim = _io_simulation((sphere,), directory)
            run!(sim, T(0.375); show_progress = false)
            phase_velocity_u = sim.workspace.phase_velocity_u
            V = SVector{3,T}(0.5, phase_velocity_u[1], phase_velocity_u[2])
            ω = SVector{3,T}(phase_velocity_u[3], phase_velocity_u[4], phase_velocity_u[5])
            @test norm(ω) > 1e-2                     # the torque really spins it

            n = sim.workspace.n_blobs
            velocities, positions = h5open(_run_file(sim)) do file
                (
                    reshape(read(file["blobs/velocities"]), 3, n, :),
                    reshape(read(file["blobs/positions"]), 3, n, :),
                )
            end
            expected = similar(velocities, 3, n)
            for blob in 1:n
                arm = SVector{3,T}(positions[:, blob, end]) - sphere.centre_position
                expected[:, blob] = V + cross(ω, arm)
            end
            @test isapprox(velocities[:, :, end], expected; rtol = 1e-12)
        end
    end

    @testset "phase_velocities records the solution's ψ̇" begin
        mktempdir() do directory
            sim = _io_simulation((_mixed_dof_sphere(T),), directory)
            run!(sim, T(0.375); show_progress = false)
            recorded = h5open(_run_file(sim)) do file
                read(file["bodies/body_1/phase_velocities"])[:, 1, :]
            end
            @test size(recorded) == (6, 4)           # initial frame + three steps
            @test all(recorded[1, :] .== T(0.5))     # velocity-prescribed row
            @test recorded[2:6, end] == sim.workspace.phase_velocity_u
        end
    end
end

@testset "blob_series" begin
    # specs/data-handling/io.md §Julia layer.
    T = Float64
    mktempdir() do directory
        bodies = (_io_sphere(T, 8, (0, 0, 0)), _io_cilium(T, 0.5, 30))
        sim = _io_simulation(bodies, directory; blob_stride = 2, exclude = (:blob_forces,))
        run!(sim, T(0.375); show_progress = false)   # blob frames at steps 0, 2 and 3
        n = sim.workspace.n_blobs
        run_file = _run_file(sim)

        positions = blob_series(run_file, :positions)
        @test size(positions) == (3, n, 3)
        @test positions[:, :, end] == reshape(sim.workspace.blob_positions, 3, n)
        @test size(blob_series(run_file, :velocities)) == (3, n, 3)
        @test h5open(file -> blob_series(file, :positions), run_file) == positions
        @test_throws ArgumentError blob_series(run_file, :forces)   # left out
        @test_throws ArgumentError blob_series(run_file, :phase)    # not a blob field

        # After a kill the data can hold a batch more than the blob time says;
        # the blob time decides — specs/data-handling/io.md §Crash safety.
        killed = cp(run_file, joinpath(directory, "killed.vtkhdf"))
        h5open(killed, "r+") do file
            points = file["VTKHDF/Points"]
            HDF5.set_extent_dims(points, (3, size(points, 2) + n))
        end
        @test blob_series(killed, :positions) == positions
    end
end

@testset "load_frame!" begin
    # Replay: a saved frame's state, put back into body objects —
    # specs/data-handling/io.md §Julia layer.
    T = Float64
    make_bodies() = (_mixed_dof_sphere(T), _io_cilium(T, 0.5, 40))
    mktempdir() do directory
        sim = _io_simulation(make_bodies(), directory; blob_stride = 2)
        run!(sim, T(0.375); show_progress = false)   # frames at steps 0 to 3
        run_file = _run_file(sim)

        @testset "Restores a frame's state bit for bit and returns its time" begin
            bodies = make_bodies()
            @test load_frame!(bodies, run_file, 4) == 0.375
            for (body, simulated) in zip(bodies, sim.workspace.bodies)
                @test _packed(body) == _packed(simulated)
            end
            @test h5open(file -> load_frame!(bodies, file, 1), run_file) == 0
            @test _packed(bodies[1]) == _packed(_mixed_dof_sphere(T))
        end

        @testset "A replayed state gives what the run computed from it" begin
            # Frame 3 (step 2) is the second blob frame.
            bodies = make_bodies()
            workspace = SystemWorkspace(bodies, T)
            load_frame!(bodies, run_file, 3)
            for (index, body) in enumerate(bodies)
                write_blob_positions!(
                    workspace.blob_positions, body, workspace.body_blob_ranges[index],
                )
            end
            stored = blob_series(run_file, :positions)[:, :, 2]
            @test workspace.blob_positions == vec(stored)
        end

        @testset "Rejects bodies that are not the run's" begin
            sphere, cilium = make_bodies()
            longer = Cilium(
                fulford_blake_beat(T), T(25), SVector{3,T}(0, 40, 0),
                SVector{3,T}(0, 0, 1), SVector{3,T}(1, 0, 0), 8;
                initial_phase = T(0.5),
                prescriptions = (PrescribedPhaseVelocity(ConstantSource(one(T))),),
            )
            single = (_mixed_dof_sphere(Float32), _io_cilium(Float32, 0.5, 40))
            @test_throws ArgumentError load_frame!((sphere,), run_file, 1)
            @test_throws ArgumentError load_frame!((cilium, sphere), run_file, 1)
            @test_throws ArgumentError load_frame!((sphere, longer), run_file, 1)
            @test_throws ArgumentError load_frame!(single, run_file, 1)
            @test_throws ArgumentError load_frame!((sphere, cilium), run_file, 0)
            @test_throws ArgumentError load_frame!((sphere, cilium), run_file, 5)
        end
    end
end

@testset "Resume" begin
    # specs/data-handling/io.md §Resume. Every launch builds the job's bodies
    # afresh, as a job script run again would.
    T = Float64
    job_bodies() = (_io_sphere(T, 12, (0, 0, 0)), _io_cilium(T, 0.5, 40))

    @testset "A run continued by a second launch is the uninterrupted run" begin
        mktempdir() do directory
            whole = _io_simulation(job_bodies(), directory; name = "whole")
            run!(whole, T(1); show_progress = false)
            # With no run file yet, the first launch starts the run.
            first_part = _io_simulation(job_bodies(), directory; existing = :resume)
            run!(first_part, T(0.5); show_progress = false)
            second_part = _io_simulation(job_bodies(), directory; existing = :resume)
            @test second_part.step_counter[] == 4
            run!(second_part, T(1); show_progress = false)
            h5open(_run_file(whole)) do expected
                h5open(_run_file(second_part)) do resumed
                    @test read(resumed["step"]) == read(expected["step"])
                    @test read(resumed["time"]) == read(expected["time"])
                    for group in ("body_1", "body_2")
                        path = "bodies/$group/phase_state"
                        @test read(resumed[path]) ≈ read(expected[path]) rtol = 1e-9
                    end
                    @test read(resumed["run/launches/first_frame"]) == [1, 6]
                end
            end
        end
    end

    @testset "A killed run continues from its last complete frame" begin
        # A kill during a batch write can leave datasets a batch longer than
        # `time`, `time` a frame longer than `step`, and the blob time a blob
        # frame longer than the ParaView index — §Crash safety.
        mktempdir() do directory
            whole = _io_simulation(job_bodies(), directory; name = "whole")
            run!(whole, T(1); show_progress = false)
            killed = _io_simulation(job_bodies(), directory)
            run!(killed, T(0.5); show_progress = false)
            n = killed.workspace.n_blobs
            h5open(_run_file(killed), "r+") do file
                for (path, extra) in (
                    ("time", 1), ("bodies/body_1/phase_state", 1),
                    ("diagnostics/steps", 1), ("VTKHDF/Points", n),
                    ("VTKHDF/NumberOfPoints", 1), ("VTKHDF/Steps/Values", 1),
                )
                    dims = size(file[path])
                    longer = (dims[1:(end - 1)]..., dims[end] + extra)
                    HDF5.set_extent_dims(file[path], longer)
                end
            end

            resumed = _io_simulation(job_bodies(), directory; existing = :resume)
            @test resumed.step_counter[] == 4
            # Cut back on resuming, before any new frame could write over them.
            _on_disk(resumed) do file
                for path in ("time", "diagnostics/steps", "VTKHDF/Steps/Values")
                    @test length(file[path]) == 5
                end
                @test size(file["bodies/body_1/phase_state"], 3) == 5
                @test size(file["VTKHDF/Points"]) == (3, 5n)
                @test length(file["VTKHDF/NumberOfPoints"]) == 5
            end
            run!(resumed, T(1); show_progress = false)
            h5open(_run_file(whole)) do expected
                h5open(_run_file(resumed)) do file
                    @test read(file["step"]) == 0:8
                    @test read(file["blobs/time"]) == read(expected["blobs/time"])
                    @test read(file["bodies/body_1/phase_state"]) ≈
                        read(expected["bodies/body_1/phase_state"]) rtol = 1e-9
                    @test read(file["VTKHDF/Steps/PointOffsets"]) == (0:8) .* n
                end
            end
        end
    end

    @testset "AB2 continues with its history when the last frame is one step on" begin
        # With V_x(t) = t prescribed, x is the integrator's sum of it, so a
        # continuation with the history restored gives the uninterrupted run's x
        # bit for bit, where an Euler restart would not.
        zero_force = PrescribedGeneralisedForce(ConstantSource(zero(T)))
        driven() = (RigidSphere(
            12, T(0.6) * sqrt(T(12)), SVector{3,T}(0, 0, 0), Orientation{T}(),
            (
                PrescribedPhaseVelocity(AnalyticSource((axes, time) -> time)),
                zero_force, zero_force, zero_force, zero_force, zero_force,
            ),
        ),)
        launch(bodies, directory; settings...) = _io_simulation(
            bodies, directory; integrator = AdamsBashforth2Integrator(bodies, T),
            settings...,
        )
        mktempdir() do directory
            whole = driven()
            run!(launch(whole, directory; name = "whole"), T(1); show_progress = false)
            first_part = launch(driven(), directory; existing = :resume)
            run!(first_part, T(0.5); show_progress = false)
            resumed = driven()
            sim = launch(resumed, directory; existing = :resume)
            @test all(sim.integrator.has_history)
            run!(sim, T(1); show_progress = false)
            @test resumed[1].centre_position[1] == whole[1].centre_position[1]
        end
    end

    @testset "Refuses a job that describes another run" begin
        mktempdir() do directory
            run!(_io_simulation(job_bodies(), directory), T(0.25); show_progress = false)
            resume(bodies = job_bodies(); settings...) =
                _io_simulation(bodies, directory; existing = :resume, settings...)
            sphere, cilium = job_bodies()
            twice = PrescribedGeneralisedForce(ConstantSource(T(2)))
            pushed_twice = _io_sphere(T, 12, (0, 0, 0); force_x = twice)
            @test_throws "numerics/time_integrator/dt" resume(; dt = 0.25)
            @test_throws "body 2" resume((sphere, _io_cilium(T, 0.5, 30)))
            @test_throws "DOF 1" resume((pushed_twice, cilium))
        end
    end

    @testset "A run file without a frame starts the run again" begin
        mktempdir() do directory
            # The force table starts at t = 0.5, so the priming solve fails.
            late = TabulatedSource(ones(T, 3), range(T(0.5), T(1); length = 3))
            force_x = PrescribedGeneralisedForce(late)
            failed = _io_simulation((_io_sphere(T, 12, (0, 0, 0); force_x),), directory)
            @test_throws BoundsError run!(failed, T(0.25); show_progress = false)
            again = _io_simulation(
                (_io_sphere(T, 12, (0, 0, 0)),), directory; existing = :resume,
            )
            run!(again, T(0.25); show_progress = false)
            h5open(_run_file(again)) do file
                @test read(file["step"]) == [0, 1, 2]
                @test read(file["run/launches/status"]) == ["completed"]
            end
        end
    end
end
