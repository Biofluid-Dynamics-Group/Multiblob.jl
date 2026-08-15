using HDF5
using StaticArrays
using Test
using TOML

using Multiblob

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

    @testset "extract_prescriptions rejects unsupported axis sets" begin
        T = Float64
        sim_h5 = joinpath(mktempdir(), "simulation.h5")
        # File need not exist: the axes guard runs before any I/O. TimeAxis and
        # PhaseStateAxis{1} are supported; a mixed/multi-axis set is not.
        params = Dict{String, Any}("kind" => "RigidSphere")
        @test_throws ArgumentError extract_prescriptions(
            sim_h5, 1, params; axes = (TimeAxis(), PhaseStateAxis{1}()),
        )
    end

    @testset "extract_prescriptions raises on body_parameters mismatch" begin
        T = Float64
        run_dir = mktempdir()
        mkpath(joinpath(run_dir, "prescriptions"))
        zero_source = ConstantSource(zero(T))
        body = RigidSphere(
            8, T(2),
            SVector{3,T}(0, 0, 0), Orientation{T}(),
            ntuple(_ -> PrescribedGeneralisedForce(zero_source), Val(6)),
        )
        time_axis = range(zero(T), T(1); step = T(0.1))
        save_prescriptions(
            joinpath(run_dir, "prescriptions", "body_1.h5"), body, time_axis,
        )

        corrupted = copy(body_parameters(body))
        corrupted["radius"] = T(7)
        @test_throws ArgumentError extract_prescriptions(
            joinpath(run_dir, "simulation.h5"), 1, corrupted,
        )
    end

    # Shared helper for the extraction round-trip tests: configures a one-body
    # simulation that records :generalised_forces, runs to t_end, and returns
    # both the run directory and the body so individual tests can replay the
    # extraction step.
    function _extract_run_one_body(T::Type, run_name::AbstractString)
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
        solver = SolverConfig{T}(gmres_reltol = T(1e-8), gmres_maxiter = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig(
            run_name;
            output_directory = base_directory,
            stride = 1,
            fields = (:generalised_forces,),
        )
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(0.005); show_progress = false)
        return base_directory, run_name, body
    end

    @testset "extract_prescriptions reproduces recorded generalised_forces" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_one")
        sim_h5 = joinpath(base_directory, run_name, "simulation.h5")
        params = body_parameters(body)

        extract_prescriptions(sim_h5, 1, params)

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

        # Bit-for-bit round-trip is on the stored `values` dataset, not on
        # spline evaluations at knots: cubic-spline coefficient assembly
        # gives ~1 ULP slack at the knots themselves, even though the
        # spline definition is interpolating in exact arithmetic. The
        # contract `extract_prescriptions` promises is that the recorded
        # Q rows are written verbatim into the output file.
        recorded_times, recorded_q = HDF5.h5open(sim_h5, "r") do file
            (read(file["time"]), read(file["generalised_forces"]))
        end
        recorded_range = range(
            T(first(recorded_times)), T(last(recorded_times));
            length = length(recorded_times),
        )
        HDF5.h5open(default_output, "r") do file
            for j in 1:phase_dof_count(body)
                stored_values = read(file["dof_$(j)"]["values"])
                stored_axis = read(file["dof_$(j)"]["axes"]["1"])
                # `atol = 1e-13` rather than the 1e-14 noise floor: the
                # writer reconstructs `values` by evaluating the spline at
                # its own knots (`_write_source!` on `TabulatedSource`),
                # which adds ~1 ULP of slack per knot on top of the recorded
                # data — TabulatedSource does not retain the original samples.
                @test isapprox(stored_values, recorded_q[j, :]; atol = T(1e-13))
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
        solver = SolverConfig{T}(gmres_reltol = T(1e-8), gmres_maxiter = 200)
        time_config = TimeConfig(ExplicitEulerIntegrator(), T(0.001))
        io_config = IOConfig(
            "extract_two";
            output_directory = base_directory,
            stride = 1,
            fields = (:generalised_forces,),
        )
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(0.003); show_progress = false)

        sim_h5 = joinpath(base_directory, "extract_two", "simulation.h5")
        extract_prescriptions(sim_h5, 2, body_parameters(body2))

        default_output = joinpath(
            base_directory, "extract_two",
            "prescriptions_measured", "body_2.h5",
        )
        @test isfile(default_output)

        # The second body's rows live in indices 7:12 of the global Q vector
        # (body1 has phase_dof_count = 6). The output file's stored values
        # must match THAT slice, not the body 1 slice.
        recorded_q = HDF5.h5open(sim_h5, "r") do file
            read(file["generalised_forces"])
        end
        body2_rows = recorded_q[7:12, :]
        body1_rows = recorded_q[1:6, :]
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

    @testset "extract_prescriptions writes original = \"measured\"" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_flag")
        sim_h5 = joinpath(base_directory, run_name, "simulation.h5")
        params = body_parameters(body)

        extract_prescriptions(sim_h5, 1, params)
        default_output = joinpath(
            base_directory, run_name, "prescriptions_measured", "body_1.h5",
        )

        HDF5.h5open(default_output, "r") do file
            for j in 1:phase_dof_count(body)
                @test read(HDF5.attributes(file["dof_$(j)"])["original"]) ==
                    "measured"
                @test read(HDF5.attributes(file["dof_$(j)"])["kind"]) ==
                    "generalised_force"
            end
        end
    end

    @testset "extract_prescriptions honours output_path override" begin
        T = Float64
        base_directory, run_name, body = _extract_run_one_body(T, "extract_path")
        sim_h5 = joinpath(base_directory, run_name, "simulation.h5")

        custom_dir = mktempdir()
        custom_output = joinpath(custom_dir, "custom_name.h5")
        extract_prescriptions(
            sim_h5, 1, body_parameters(body);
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
        sim_h5 = joinpath(base_directory, run_name, "simulation.h5")

        recorded_count = HDF5.h5open(sim_h5, "r") do file
            length(read(file["time"]))
        end
        try
            extract_prescriptions(
                sim_h5, 1, body_parameters(body);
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
        sim_h5 = joinpath(base_directory, run_name, "simulation.h5")

        recorded_times, recorded_q = HDF5.h5open(sim_h5, "r") do file
            (read(file["time"]), read(file["generalised_forces"]))
        end
        n_recorded = length(recorded_times)
        target = max(2, n_recorded ÷ 2)
        custom_output = joinpath(mktempdir(), "down.h5")
        extract_prescriptions(
            sim_h5, 1, body_parameters(body);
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
        solver = SolverConfig{T}(gmres_reltol = T(1e-10), gmres_maxiter = 300)
        time_config = TimeConfig(ExplicitEulerIntegrator(), dt)
        io_config = IOConfig(
            "cilium_calibration";
            output_directory = base_directory, stride = 1,
            fields = (:phase_state, :generalised_forces),
        )
        sim = Simulation(physics, solver, time_config, io_config)
        run!(sim, T(2π); show_progress = false)
        sim_h5 = joinpath(base_directory, "cilium_calibration", "simulation.h5")

        params = body_parameters(body)
        extract_prescriptions(sim_h5, 1, params; axes = (PhaseStateAxis{1}(),))
        measured = joinpath(
            base_directory, "cilium_calibration",
            "prescriptions_measured", "body_1.h5",
        )
        @test isfile(measured)

        loaded = load_prescriptions(measured, params)
        @test loaded isa NTuple{1, PrescribedGeneralisedForce}
        @test loaded[1].source isa TabulatedSource{1, Tuple{PhaseStateAxis{1}}}

        # The reconstructed Q(ψ) matches the recorded Q at the recorded phases.
        recorded_phase, recorded_q = HDF5.h5open(sim_h5, "r") do file
            (read(file["phase_state"]), read(file["generalised_forces"]))
        end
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
