using HDF5
using StaticArrays
using Test

using Multiblob

# Unit tests for the prescription system —
# specs/data-handling/prescriptions.md.

# Reading a run file directly — specs/data-handling/io.md §Reading.
_run_file(run_dir) = joinpath(run_dir, "simulation.vtkhdf")
_recorded_time(run_dir) = h5open(file -> read(file["time"]), _run_file(run_dir))
_recorded(run_dir, body_index, name) = h5open(_run_file(run_dir)) do file
    read(file["bodies/body_$(body_index)/$(name)"])[:, 1, :]
end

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
            # Plain datasets, so any language reads them.
            @test read(file["body/parameters/kind"]) == "RigidSphere"
            @test read(file["body/parameters/num_blobs"]) == 8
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
            @test read(HDF5.attributes(file["dof_1"])["origin"]) == "user_tabulated"
            @test read(HDF5.attributes(file["dof_1"])["description"]) == ""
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
            @test read(HDF5.attributes(file["dof_1"])["origin"]) == "analytic"
            @test read(HDF5.attributes(file["dof_1"])["live_axes"]) == ["time"]
            stored_axis = read(file["dof_1"]["axes"]["1"])
            stored_values = read(file["dof_1"]["values"])
            @test stored_axis ≈ collect(time_axis)
            @test stored_values ≈ [cos(t) for t in time_axis]
        end

        # Loaded back it is a table, and saved again it is still analytic.
        loaded = load_prescriptions(path, body_parameters(body))
        @test loaded[1].source.origin == "analytic"
        resaved = joinpath(mktempdir(), "resaved.h5")
        save_prescriptions(
            resaved,
            RigidSphere(6, T(1), SVector{3,T}(0, 0, 0), Orientation{T}(), loaded),
            time_axis,
        )
        HDF5.h5open(resaved, "r") do file
            @test read(HDF5.attributes(file["dof_1"])["origin"]) == "analytic"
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
        # Large, rough values: a spline evaluated at its own knots misses them in
        # the last digits, so only kept samples are written again unchanged.
        sample_values = [T(1.65e4) * sin(T(37) * t) + t^3 for t in sample_axis]
        tabulated_source = TabulatedSource(
            sample_values, sample_axis; origin = "measured", description = "a test",
        )
        zero_source = ConstantSource(zero(T))
        sphere(prescriptions_tuple) = RigidSphere(
            6, T(1.5), SVector{3,T}(0, 0, 0), Orientation{T}(), prescriptions_tuple,
        )
        body = sphere((
            PrescribedPhaseVelocity(tabulated_source),
            ntuple(_ -> PrescribedGeneralisedForce(zero_source), 5)...,
        ))
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "tabulated.h5")
        save_prescriptions(path, body, time_axis)

        loaded = load_prescriptions(path, body_parameters(body))

        @test length(loaded) == 6
        @test loaded[1] isa PrescribedPhaseVelocity{
            <:TabulatedSource{1, Tuple{TimeAxis}}
        }
        @test loaded[2] isa PrescribedGeneralisedForce{ConstantSource{T}}
        @test loaded[1].source.origin == "measured"
        @test loaded[1].source.description == "a test"
        @test loaded[1].source.values == sample_values
        empty_axes = SVector{0,T}()
        # In-grid query points; round-trip is identity at Float64 noise floor.
        for query_time in (T(0.137), T(1.041), T(3.42), T(5.91))
            @test evaluate(loaded[1].source, empty_axes, query_time) ==
                evaluate(tabulated_source, empty_axes, query_time)
        end

        # Saved again, as every run does at its start: nothing drifts.
        resaved = joinpath(mktempdir(), "resaved.h5")
        save_prescriptions(resaved, sphere(loaded), time_axis)
        HDF5.h5open(resaved, "r") do file
            @test read(HDF5.attributes(file["dof_1"])["origin"]) == "measured"
            @test read(HDF5.attributes(file["dof_1"])["description"]) == "a test"
            @test read(file["dof_1/values"]) == sample_values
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

    @testset "extract_prescriptions rejects unsupported axis sets" begin
        T = Float64
        run_dir = mktempdir()
        # File need not exist: the axes guard runs before any I/O. TimeAxis and
        # PhaseStateAxis{1} are supported; a mixed/multi-axis set is not.
        params = Dict{String, Any}("kind" => "RigidSphere")
        @test_throws ArgumentError extract_prescriptions(
            run_dir, 1, params; axes = (TimeAxis(), PhaseStateAxis{1}()),
        )
    end

    @testset "extract_prescriptions needs a run file" begin
        params = Dict{String, Any}("kind" => "RigidSphere")
        @test_throws ArgumentError extract_prescriptions(mktempdir(), 1, params)
    end

    # Shared helper for the extraction round-trip tests: configures a one-body
    # simulation, runs it for five steps of 0.001, and returns both the run
    # directory and the body so individual tests can replay the extraction step.
    function _extract_run_one_body(T::Type, run_name::AbstractString; stride = 1)
        base_directory = mktempdir()
        num_blobs = 12
        sphere_radius = T(0.6) * sqrt(T(num_blobs))
        zero_source = ConstantSource(zero(T))
        # DOF 1 prescribed (k-type), rest force-free (u-type). DOF 1's row in
        # generalised_forces will carry the recovered Q_k; the others carry the
        # cached u-type values (zero).
        prescriptions_tuple = (
            PrescribedPhaseVelocity(ConstantSource(T(0.5))),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        body = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            prescriptions_tuple,
        )
        physics = PhysicsConfig(bodies = (body,), domain = FreeSpace())
        solver = SolverConfig{T}(relative_tolerance = T(1e-8), max_iterations = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig(run_name; output_directory = base_directory, stride = stride)
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(0.005); show_progress = false)
        return base_directory, run_name, body
    end

    @testset "extract_prescriptions raises on body_parameters mismatch" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_mismatch")
        corrupted = copy(body_parameters(body))
        corrupted["radius"] = T(7)
        @test_throws ArgumentError extract_prescriptions(
            joinpath(base_directory, run_name), 1, corrupted,
        )
    end

    @testset "extract_prescriptions uses only frames on the stride" begin
        # Five steps with stride 2 record steps 0, 2, 4 and, at the end, 5.
        # The last is off the stride and would break the uniform sample grid —
        # specs/data-handling/prescriptions.md §Reaction-Force Recovery.
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(
            T, "extract_stride"; stride = 2,
        )
        run_dir = joinpath(base_directory, run_name)
        @test length(_recorded_time(run_dir)) == 4
        recorded_q = _recorded(run_dir, 1, "generalised_forces")
        output = extract_prescriptions(run_dir, 1, body_parameters(body))
        HDF5.h5open(output, "r") do file
            for j in 1:phase_dof_count(body)
                @test read(file["dof_$(j)"]["axes"]["1"]) ≈ [0, 0.002, 0.004]
                @test isapprox(
                    read(file["dof_$(j)"]["values"]), recorded_q[j, 1:3]; atol = T(1e-13),
                )
            end
        end
    end

    @testset "extract_prescriptions reproduces recorded generalised_forces" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_one")
        run_dir = joinpath(base_directory, run_name)
        params = body_parameters(body)

        extract_prescriptions(run_dir, 1, params)

        default_output = joinpath(
            base_directory, run_name, "prescriptions_measured", "body_1.h5",
        )
        @test isfile(default_output)

        loaded = load_prescriptions(default_output, params)
        @test length(loaded) == phase_dof_count(body)
        for entry in loaded
            @test entry isa PrescribedGeneralisedForce
            @test entry.source isa TabulatedSource{1, Tuple{TimeAxis}}
        end

        # The recorded Q rows are written verbatim.
        recorded_times = _recorded_time(run_dir)
        recorded_q = _recorded(run_dir, 1, "generalised_forces")
        recorded_range = range(
            T(first(recorded_times)), T(last(recorded_times));
            length = length(recorded_times),
        )
        HDF5.h5open(default_output, "r") do file
            for j in 1:phase_dof_count(body)
                stored_values = read(file["dof_$(j)"]["values"])
                stored_axis = read(file["dof_$(j)"]["axes"]["1"])
                @test stored_values == recorded_q[j, :]
                @test stored_axis ≈ collect(recorded_range)
            end
        end
    end

    @testset "extract_prescriptions slices the second body's rows" begin
        T = Float64
        base_directory = mktempdir()
        num_blobs = 12
        sphere_radius = T(0.6) * sqrt(T(num_blobs))
        zero_source = ConstantSource(zero(T))
        # Body 1: prescribed velocity on DOF 1; rest force-free at zero.
        b1_prescriptions = (
            PrescribedPhaseVelocity(ConstantSource(T(0.3))),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        # Body 2: prescribed velocity on DOF 2 (different DOF) at different
        # magnitude — gives a Q signature distinguishable from body 1.
        b2_prescriptions = (
            PrescribedGeneralisedForce(zero_source),
            PrescribedPhaseVelocity(ConstantSource(T(-0.7))),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
            PrescribedGeneralisedForce(zero_source),
        )
        body1 = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(-3, 0, 0), Orientation{T}(),
            b1_prescriptions,
        )
        body2 = RigidSphere(
            num_blobs, sphere_radius,
            SVector{3,T}(3, 0, 0), Orientation{T}(),
            b2_prescriptions,
        )
        physics = PhysicsConfig(
            bodies = (body1, body2), domain = FreeSpace(),
        )
        solver = SolverConfig{T}(relative_tolerance = T(1e-8), max_iterations = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig("extract_two"; output_directory = base_directory)
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(0.003); show_progress = false)

        run_dir = joinpath(base_directory, "extract_two")
        extract_prescriptions(run_dir, 2, body_parameters(body2))

        default_output = joinpath(
            base_directory, "extract_two",
            "prescriptions_measured", "body_2.h5",
        )
        @test isfile(default_output)

        # The output file's stored values must match body 2's rows, not body 1's.
        body2_rows = _recorded(run_dir, 2, "generalised_forces")
        body1_rows = _recorded(run_dir, 1, "generalised_forces")
        HDF5.h5open(default_output, "r") do file
            for j in 1:6
                stored_values = read(file["dof_$(j)"]["values"])
                @test isapprox(stored_values, body2_rows[j, :]; atol = T(1e-13))
            end
            # Cross-body sanity: body 1's prescribed DOF (1) carries a large
            # reaction-force signal; body 2's DOF 1 is force-free at zero. If
            # the helper had read from offset 0 instead of offset 6, the
            # stored values for DOF 1 would match body 1's row, not body 2's.
            stored_dof1 = read(file["dof_1"]["values"])
            @test !isapprox(stored_dof1, body1_rows[1, :]; atol = T(1e-6))
        end
    end

    @testset "A measured table keeps where it came from through a later run" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_flag")
        run_dir = joinpath(base_directory, run_name)
        params = body_parameters(body)
        measured = extract_prescriptions(run_dir, 1, params)

        source_run = h5open(_run_file(run_dir)) do file
            run_attributes = HDF5.attributes(file["run"])
            [read(run_attributes[key]) for key in ("name", "run_id", "created")]
        end
        loaded = load_prescriptions(measured, params)
        for (j, prescription) in enumerate(loaded)
            @test prescription isa PrescribedGeneralisedForce
            @test prescription.source.origin == "measured"
            description = prescription.source.description
            @test all(value -> occursin(value, description), source_run)
            @test occursin("body 1", description)
            @test occursin("DOF $j", description)
            @test occursin("time", description)
        end

        # A later run records the reused table as measured, with its values.
        reused = RigidSphere(
            params["num_blobs"], params["radius"],
            SVector{3,T}(0, 0, 0), Orientation{T}(), loaded,
        )
        sim = Simulation(
            PhysicsConfig(bodies = (reused,), domain = FreeSpace()),
            SolverConfig{T}(relative_tolerance = T(1e-8), max_iterations = 200),
            TimeConfig(ExplicitEulerIntegrator(), T(0.001)),
            IOConfig("reuse"; output_directory = base_directory),
        )
        run!(sim, T(0.005); show_progress = false)
        start_record = joinpath(base_directory, "reuse", "prescriptions", "body_1.h5")
        h5open(measured) do extracted
            h5open(start_record) do recorded
                for j in 1:phase_dof_count(body), key in ("origin", "description")
                    @test read(HDF5.attributes(recorded["dof_$(j)"])[key]) ==
                        read(HDF5.attributes(extracted["dof_$(j)"])[key])
                end
                for j in 1:phase_dof_count(body)
                    @test read(recorded["dof_$(j)/values"]) ==
                        read(extracted["dof_$(j)/values"])
                end
            end
        end
    end

    @testset "extract_prescriptions honours output_path override" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_path")
        run_dir = joinpath(base_directory, run_name)

        custom_dir = mktempdir()
        custom_output = joinpath(custom_dir, "custom_name.h5")
        extract_prescriptions(
            run_dir, 1, body_parameters(body);
            output_path = custom_output,
        )
        @test isfile(custom_output)
        @test !isfile(joinpath(
            base_directory, run_name,
            "prescriptions_measured", "body_1.h5",
        ))
        # File at the custom path is still load-roundtripable.
        loaded = load_prescriptions(custom_output, body_parameters(body))
        @test length(loaded) == phase_dof_count(body)
    end

    @testset "extract_prescriptions rejects n_samples above recorded count" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_up")
        run_dir = joinpath(base_directory, run_name)

        recorded_count = length(_recorded_time(run_dir))
        try
            extract_prescriptions(
                run_dir, 1, body_parameters(body);
                n_samples = recorded_count + 1,
            )
            @test false  # unreachable
        catch err
            @test err isa ArgumentError
            @test occursin("upsampling", err.msg)
        end
    end

    @testset "extract_prescriptions downsamples to a coarser grid" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_down")
        run_dir = joinpath(base_directory, run_name)

        recorded_times = _recorded_time(run_dir)
        recorded_q = _recorded(run_dir, 1, "generalised_forces")
        n_recorded = length(recorded_times)
        target = max(2, n_recorded ÷ 2)
        custom_output = joinpath(mktempdir(), "down.h5")
        extract_prescriptions(
            run_dir, 1, body_parameters(body);
            output_path = custom_output, n_samples = target,
        )

        recorded_range = range(
            T(first(recorded_times)), T(last(recorded_times)); length = n_recorded,
        )
        output_range = range(
            T(first(recorded_times)), T(last(recorded_times)); length = target,
        )
        empty_axes = SVector{0,T}()
        HDF5.h5open(custom_output, "r") do file
            for j in 1:phase_dof_count(body)
                stored_axis = read(file["dof_$(j)"]["axes"]["1"])
                stored_values = read(file["dof_$(j)"]["values"])
                @test length(stored_axis) == target
                @test length(stored_values) == target
                @test stored_axis ≈ collect(output_range)
                # Per the implementation: the resampled values are the
                # cubic spline through the recorded points evaluated at
                # the output grid. Reproduce the same spline locally and
                # compare. This pins the resampling arithmetic, not
                # spline accuracy.
                recorded_source = TabulatedSource(
                    recorded_q[j, :], recorded_range,
                )
                expected = [
                    evaluate(recorded_source, empty_axes, t) for t in output_range
                ]
                @test isapprox(stored_values, expected; atol = T(1e-13))
            end
        end
    end

    @testset "PhaseStateAxis TabulatedSource evaluates and wraps periodically" begin
        T = Float64
        # Periodic source over [0, 2π]; queries key off axis_state[1], ignore time.
        grid = range(zero(T), T(2π); length = 65)
        values = [cos(g) for g in grid]
        source = TabulatedSource(values, grid, PhaseStateAxis{1}())
        @test source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}

        # Reconstructs at the knots and, on a fine grid, matches cos.
        for ψ in (T(0), T(0.137), T(1.9), T(π), T(5.6))
            @test isapprox(
                evaluate(source, SVector{1,T}(ψ), zero(T)), cos(ψ); atol = T(1e-4),
            )
        end

        # Periodic: a query wrapped by ±2π returns the same value; time is ignored.
        for ψ in (T(0.4), T(2.3), T(5.1))
            base = evaluate(source, SVector{1,T}(ψ), zero(T))
            @test evaluate(source, SVector{1,T}(ψ + 2π), T(99)) ≈ base atol = 1e-10
            @test evaluate(source, SVector{1,T}(ψ - 2π), -T(3)) ≈ base atol = 1e-10
        end
    end

    @testset "save/load round-trips a periodic PhaseStateAxis source" begin
        T = Float64
        beat = fulford_blake_beat(T)
        grid = range(zero(T), T(2π); length = 49)
        values = [sin(2g) + T(0.3) for g in grid]
        phase_source = TabulatedSource(values, grid, PhaseStateAxis{1}())
        body = Cilium(
            beat, T(10), SVector{3,T}(0, 0, 0), SVector{3,T}(0, 0, 1),
            SVector{3,T}(1, 0, 0), 6;
            prescriptions = (PrescribedGeneralisedForce(phase_source),),
        )
        # time_axis is ignored for a phase-axis tabulated source.
        time_axis = range(zero(T), T(1); step = T(0.1))
        path = joinpath(mktempdir(), "phase.h5")
        save_prescriptions(path, body, time_axis)

        HDF5.h5open(path, "r") do file
            @test read(HDF5.attributes(file["body"])["prescription_axis_count"]) == 1
            @test read(HDF5.attributes(file["body"])["phase_state_count"]) == 1
            @test read(HDF5.attributes(file["dof_1"])["source_type"]) == "tabulated"
            @test read(HDF5.attributes(file["dof_1"])["live_axes"]) == ["phase"]
        end

        loaded = load_prescriptions(path, body_parameters(body))
        @test loaded isa NTuple{1, PrescribedGeneralisedForce}
        @test loaded[1].source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}
        @test loaded[1].source.values == values
        for ψ in (T(0.2), T(1.7), T(3.9), T(5.5))
            @test isapprox(
                evaluate(loaded[1].source, SVector{1,T}(ψ), zero(T)),
                evaluate(phase_source, SVector{1,T}(ψ), zero(T));
                atol = T(1e-12),
            )
        end
    end

    @testset "extract_prescriptions over the phase axis builds Q(ψ)" begin
        T = Float64
        # A single cilium driven at a constant phase rate over exactly one
        # period: ψ sweeps [0, 2π], so the recorded Q(t) is recovered as a
        # periodic Q(ψ) keyed on the phase state — theory/cilia/
        # fourier_beat_cilium.md §6, specs/bodies/fourier_cilium.md
        # §Phase-Axis Calibration Support.
        base_directory = mktempdir()
        beat = fulford_blake_beat(T)
        ω = T(1)
        num_steps = 24
        dt = T(2π) / num_steps
        body = Cilium(
            beat, T(15), SVector{3,T}(0, 0, 0), SVector{3,T}(0, 0, 1),
            SVector{3,T}(1, 0, 0), 6;
            reference_phase = zero(T), initial_phase = zero(T),
            prescriptions = (PrescribedPhaseVelocity(ConstantSource(ω)),),
        )
        physics = PhysicsConfig(bodies = (body,), domain = FreeSpace())
        solver = SolverConfig{T}(relative_tolerance = T(1e-10), max_iterations = 300)
        time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
        io_config = IOConfig("cilium_calibration"; output_directory = base_directory)
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(2π); show_progress = false)
        run_dir = joinpath(base_directory, "cilium_calibration")

        params = body_parameters(body)
        extract_prescriptions(run_dir, 1, params; axes = (PhaseStateAxis{1}(),))
        measured = joinpath(
            base_directory, "cilium_calibration",
            "prescriptions_measured", "body_1.h5",
        )
        @test isfile(measured)

        loaded = load_prescriptions(measured, params)
        @test loaded isa NTuple{1, PrescribedGeneralisedForce}
        @test loaded[1].source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}
        @test loaded[1].source.origin == "measured"
        @test occursin("phase", loaded[1].source.description)

        # The reconstructed Q(ψ) matches the recorded Q at the recorded phases.
        recorded_phase = _recorded(run_dir, 1, "phase_state")
        recorded_q = _recorded(run_dir, 1, "generalised_forces")
        for k in 1:size(recorded_q, 2)
            ψ = recorded_phase[1, k]
            @test isapprox(
                evaluate(loaded[1].source, SVector{1,T}(mod2pi(ψ)), zero(T)),
                recorded_q[1, k];
                atol = T(1e-8),
            )
        end
    end
end
