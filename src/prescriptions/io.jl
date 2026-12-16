"""
    save_prescriptions(path::AbstractString, body, time_axis::AbstractRange) -> Nothing
    save_prescriptions(
        path, body_parameters_dict, prescriptions_tuple, time_axis;
        body_type, prescription_axis_count, original,
    ) -> Nothing

Serialise a per-DOF prescription tuple to `path` as a single HDF5 file per the
layout in specs/data-handling/prescriptions.md §Storage Format.

The body-form is the user-facing call: it pulls `body_parameters`,
`prescriptions`, and `prescription_axis_state_vector` off the body and
forwards to the raw form. The raw form is the lower-level interface used by
`extract_prescriptions` (where no body object is available), and accepts
the raw inputs directly. Both share one writer underneath.

The `time_axis` argument is consumed only when an `AnalyticSource` declares
`TimeAxis` in its `LiveAxes`: the analytic callable is sampled onto
`time_axis` and the resulting tabulated record is written. `ConstantSource`
and `TabulatedSource` ignore `time_axis`. Phase-state axes for live-axis
sampling are out of scope this pass (rigid bodies expose zero phase-state
axes); analytic sources whose `LiveAxes` include `PhaseStateAxis` throw a
clear `ArgumentError`.

`original` controls the `original` attribute on tabulated records:
`"user_tabulated"` for user-supplied data, `"analytic"` for analytic
sources sampled onto the time grid, `"measured"` for reaction forces
recovered by `extract_prescriptions`. `ConstantSource` records always
ignore `original` (their value carries no provenance ambiguity).
`AnalyticSource` records always write `"analytic"` (intrinsic origin).
The kwarg controls only `TabulatedSource` records.
"""
function save_prescriptions(
    path::AbstractString, body, time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    return save_prescriptions(
        path,
        body_parameters(body),
        prescriptions(body),
        time_axis;
        body_type = string(nameof(typeof(body))),
        prescription_axis_count = length(prescription_axis_state_vector(body)),
        phase_state_count = phase_state_count(body),
        original = original,
    )
end

function save_prescriptions(
    path::AbstractString,
    body_parameters_dict::AbstractDict,
    prescriptions_tuple::Tuple,
    time_axis::AbstractRange;
    body_type::AbstractString = "unknown",
    prescription_axis_count::Int = 0,
    phase_state_count::Int = 0,
    original::AbstractString = "user_tabulated",
)
    HDF5.h5open(path, "w") do file
        body_group = HDF5.create_group(file, "body")
        HDF5.attributes(body_group)["type"] = body_type
        HDF5.attributes(body_group)["parameters"] =
            _toml_encode(body_parameters_dict)
        HDF5.attributes(body_group)["phase_dof_count"] =
            length(prescriptions_tuple)
        HDF5.attributes(body_group)["prescription_axis_count"] =
            prescription_axis_count
        HDF5.attributes(body_group)["phase_state_count"] = phase_state_count

        for j in eachindex(prescriptions_tuple)
            group = HDF5.create_group(file, "dof_$(j)")
            _write_prescription!(
                group, prescriptions_tuple[j], time_axis; original = original,
            )
        end
    end
    return nothing
end

function _toml_encode(parameters::AbstractDict)
    io = IOBuffer()
    TOML.print(io, parameters)
    return String(take!(io))
end

function _write_prescription!(
    group::HDF5.Group,
    prescription::PrescribedPhaseVelocity,
    time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    HDF5.attributes(group)["kind"] = "phase_velocity"
    _write_source!(group, prescription.source, time_axis; original = original)
    return nothing
end

function _write_prescription!(
    group::HDF5.Group,
    prescription::PrescribedGeneralisedForce,
    time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    HDF5.attributes(group)["kind"] = "generalised_force"
    _write_source!(group, prescription.source, time_axis; original = original)
    return nothing
end

# `original` is meaningful only for TabulatedSource records. ConstantSource has
# no provenance ambiguity (the value is the data); AnalyticSource records its
# intrinsic origin. Both accept and ignore the kwarg so the top-level call
# signature stays uniform.
function _write_source!(
    group::HDF5.Group, source::ConstantSource, _time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    HDF5.attributes(group)["source_type"] = "constant"
    HDF5.attributes(group)["original"] = original
    HDF5.attributes(group)["value"] = source.value
    return nothing
end

function _write_source!(
    group::HDF5.Group,
    source::TabulatedSource{1, Tuple{TimeAxis}},
    _time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    HDF5.attributes(group)["source_type"] = "tabulated"
    HDF5.attributes(group)["original"] = original
    HDF5.attributes(group)["live_axes"] = ["time"]
    knots, values = _table(source)
    axes_group = HDF5.create_group(group, "axes")
    axes_group["1"] = knots
    group["values"] = values
    return nothing
end

function _write_source!(
    group::HDF5.Group,
    source::TabulatedSource{1, Tuple{PhaseStateAxis{j}}},
    _time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
) where {j}
    HDF5.attributes(group)["source_type"] = "tabulated"
    HDF5.attributes(group)["original"] = original
    HDF5.attributes(group)["live_axes"] = ["phase"]
    knots, values = _table(source)
    axes_group = HDF5.create_group(group, "axes")
    axes_group["1"] = knots
    group["values"] = values
    return nothing
end

"The knots of a tabulated source and its values there, as its record holds them."
function _table(source::TabulatedSource{1, Tuple{TimeAxis}})
    knots = collect(Interpolations.knots(source.interpolator))
    return knots, [source.interpolator(t) for t in knots]
end

# Periodic phase-axis table. `Periodic()` extrapolation makes
# `knots(interpolator)` infinite, so recover the finite one-period grid from the
# wrapped scaled interpolation (`parent`) and re-evaluate the values there —
# specs/bodies/fourier_cilium.md §Phase-Axis Calibration Support.
function _table(source::TabulatedSource{1, Tuple{PhaseStateAxis{j}}}) where {j}
    knots = collect(Interpolations.knots(parent(source.interpolator)))
    return knots, [source.interpolator(k) for k in knots]
end

function _write_source!(
    group::HDF5.Group,
    source::AnalyticSource{Callable, Tuple{TimeAxis}},
    time_axis::AbstractRange;
    original::AbstractString = "user_tabulated",
) where {Callable}
    # AnalyticSource always records "analytic" regardless of the caller's
    # `original` — the origin is intrinsic (the callable defined the data),
    # so the kwarg is accepted for signature uniformity but ignored here.
    HDF5.attributes(group)["source_type"] = "analytic_sampled"
    HDF5.attributes(group)["original"] = "analytic"
    HDF5.attributes(group)["live_axes"] = ["time"]
    T = eltype(time_axis)
    axis_state = SVector{0,T}()
    samples = [evaluate(source, axis_state, T(t)) for t in time_axis]
    axes_group = HDF5.create_group(group, "axes")
    axes_group["1"] = collect(time_axis)
    group["values"] = samples
    return nothing
end

function _write_source!(
    ::HDF5.Group, source::AbstractPrescriptionSource, ::AbstractRange;
    original::AbstractString = "user_tabulated",
)
    throw(ArgumentError(
        "save_prescriptions: source kind $(typeof(source)) is not supported " *
        "in Pass 2. Only ConstantSource, TabulatedSource{1, Tuple{TimeAxis}}, " *
        "and AnalyticSource{_, Tuple{TimeAxis}} are serialisable."
    ))
end

"""
    _check_prescriptions(path, body, context) -> Nothing

Throw `ArgumentError` unless `body`'s prescriptions are those `save_prescriptions`
recorded in `path`: per DOF the same kind and source — the same constant, the
same table, or for an analytic source the same values at the recorded times.
Resume uses it — specs/data-handling/io.md §Resume.
"""
function _check_prescriptions(path::AbstractString, body, context::AbstractString)
    HDF5.h5open(path) do file
        for (j, prescription) in enumerate(prescriptions(body))
            _same_prescription(file["dof_$(j)"], prescription) || throw(ArgumentError(
                "$context: the prescription of DOF $j differs from the one recorded " *
                "in prescriptions/$(basename(path)).",
            ))
        end
    end
    return nothing
end

_recorded(group::HDF5.Group, name::AbstractString) = read(HDF5.attributes(group)[name])

_same_prescription(group::HDF5.Group, prescription::PrescribedPhaseVelocity) =
    _recorded(group, "kind") == "phase_velocity" &&
    _same_source(group, prescription.source)

_same_prescription(group::HDF5.Group, prescription::PrescribedGeneralisedForce) =
    _recorded(group, "kind") == "generalised_force" &&
    _same_source(group, prescription.source)

_same_source(group::HDF5.Group, source::ConstantSource) =
    _recorded(group, "source_type") == "constant" &&
    isequal(_recorded(group, "value"), source.value)

_same_source(group::HDF5.Group, source::TabulatedSource{1, Tuple{TimeAxis}}) =
    _same_table(group, source, "time")

_same_source(
    group::HDF5.Group, source::TabulatedSource{1, Tuple{PhaseStateAxis{j}}},
) where {j} = _same_table(group, source, "phase")

function _same_table(group::HDF5.Group, source::TabulatedSource, live_axis::String)
    _recorded(group, "source_type") == "tabulated" || return false
    _recorded(group, "live_axes") == [live_axis] || return false
    knots, values = _table(source)
    return isequal(read(group["axes/1"]), knots) && isequal(read(group["values"]), values)
end

function _same_source(
    group::HDF5.Group, source::AnalyticSource{Callable, Tuple{TimeAxis}},
) where {Callable}
    _recorded(group, "source_type") == "analytic_sampled" || return false
    times = read(group["axes/1"])
    axis_state = SVector{0,eltype(times)}()
    return isequal(read(group["values"]), [evaluate(source, axis_state, t) for t in times])
end

_same_source(::HDF5.Group, ::AbstractPrescriptionSource) = false

"""
    load_prescriptions(path, body_parameters_dict) -> Tuple

Reconstruct a body's per-DOF prescription tuple from the HDF5 file written
by `save_prescriptions`, after validating the recorded `body_parameters`
against `body_parameters_dict`. Mirrors the layout in
specs/data-handling/prescriptions.md §Storage Format.

Throws `ArgumentError` if the recorded and supplied parameter dictionaries
differ (key-level diff in the message), or if a DOF record uses a
non-`["time"]` live-axes set (1D-in-time only this pass —
specs/data-handling/prescriptions.md §Out of Scope).

Records flagged `source_type = "analytic_sampled"` reload as
`TabulatedSource`: the analytic callable is gone by design.
"""
function load_prescriptions(
    path::AbstractString, body_parameters_dict::AbstractDict,
)
    HDF5.h5open(path, "r") do file
        body_group = file["body"]
        stored_parameters = TOML.parse(
            read(HDF5.attributes(body_group)["parameters"]),
        )
        _verify_body_parameters(
            stored_parameters, body_parameters_dict, "load_prescriptions",
        )
        phase_dof_count = read(HDF5.attributes(body_group)["phase_dof_count"])
        return tuple(
            (_read_prescription(file["dof_$(j)"]) for j in 1:phase_dof_count)...,
        )
    end
end

"""
    _verify_body_parameters(stored, supplied, context) -> Nothing

Throw `ArgumentError`, prefixed by `context`, unless the recorded and supplied
body parameters are equal; the message lists the keys that differ.
"""
function _verify_body_parameters(
    stored::AbstractDict, supplied::AbstractDict, context::AbstractString,
)
    stored == supplied && return nothing
    missing_in_supplied = setdiff(keys(stored), keys(supplied))
    extra_in_supplied = setdiff(keys(supplied), keys(stored))
    differing = [
        key for key in intersect(keys(stored), keys(supplied))
        if stored[key] != supplied[key]
    ]
    sections = String[]
    if !isempty(missing_in_supplied)
        push!(sections,
            "missing in supplied: " *
            join(sort!(collect(missing_in_supplied)), ", "),
        )
    end
    if !isempty(extra_in_supplied)
        push!(sections,
            "extra in supplied: " *
            join(sort!(collect(extra_in_supplied)), ", "),
        )
    end
    if !isempty(differing)
        diff_lines = [
            "$(key): stored=$(repr(stored[key])) supplied=$(repr(supplied[key]))"
            for key in sort!(differing)
        ]
        push!(sections, "differing: " * join(diff_lines, "; "))
    end
    throw(ArgumentError(
        "$context: body parameters differ from the recorded ones — " *
        join(sections, " | "),
    ))
end

function _read_prescription(group::HDF5.Group)
    kind = read(HDF5.attributes(group)["kind"])
    source = _read_source(group)
    if kind == "phase_velocity"
        return PrescribedPhaseVelocity(source)
    elseif kind == "generalised_force"
        return PrescribedGeneralisedForce(source)
    else
        throw(ArgumentError(
            "load_prescriptions: unknown DOF kind $(repr(kind)); expected " *
            "\"phase_velocity\" or \"generalised_force\".",
        ))
    end
end

"""
    extract_prescriptions(
        run_directory, body_index, body_parameters_dict;
        axes = (TimeAxis(),),
        output_path = nothing,
        n_samples = nothing,
    ) -> String

Read body `body_index`'s recorded generalised forces from the run file in
`run_directory` and write a fresh prescriptions file populated with
`PrescribedGeneralisedForce(TabulatedSource(...))` entries flagged
`original = "measured"`; return its path — specs/data-handling/prescriptions.md
§Reaction-Force Recovery. Only frames on the run's stride are used.

Every DOF is emitted as `PrescribedGeneralisedForce`, regardless of how
it was partitioned during the calibration run: k-type rows carry the
recovered Q_k = K_k^T Λ, u-type rows carry the originally prescribed Q_u
cached during RHS assembly. The helper does not preserve the k/u
tagging — the choice of which DOFs to prescribe in a downstream run is
a use-site concern.

The output tuple composes naturally with hand-written prescriptions for
partial-emergent scenarios. After `load_prescriptions(path, params) ->
NTuple{d, PrescribedGeneralisedForce}`, the caller substitutes
`PrescribedPhaseVelocity` entries for any DOFs they wish to drive
explicitly:

    loaded = load_prescriptions(measured_path, params)
    mixed = (
        PrescribedPhaseVelocity(ConstantSource(zero(T))),  # clamp DOF 1
        loaded[2], loaded[3], loaded[4], loaded[5], loaded[6],
    )
    body = RigidSphere(num_blobs, radius, centre, orientation, mixed)

Axes: `(TimeAxis(),)` (the default) recovers `Q(t)`; `(PhaseStateAxis{1}(),)`
recovers a **periodic** `Q(ψ)` keyed on the body's recorded phase state — the
intrinsic law that `M` cilia read at distinct emergent phases (theory/cilia/
fourier_beat_cilium.md §6). The phase-axis form requires the calibration run to
have recorded `:phase_state` and to sweep exactly one period. Other axis sets
throw.
"""
function extract_prescriptions(
    run_directory::AbstractString,
    body_index::Int,
    body_parameters_dict::AbstractDict;
    axes = (TimeAxis(),),
    output_path::Union{Nothing, AbstractString} = nothing,
    n_samples::Union{Nothing, Int} = nothing,
)
    if axes == (TimeAxis(),)
        return _extract_prescriptions_time(
            run_directory, body_index, body_parameters_dict,
            output_path, n_samples,
        )
    elseif axes == (PhaseStateAxis{1}(),)
        return _extract_prescriptions_phase(
            run_directory, body_index, body_parameters_dict,
            output_path, n_samples,
        )
    else
        throw(ArgumentError(
            "extract_prescriptions: only axes = (TimeAxis(),) or " *
            "(PhaseStateAxis{1}(),) are supported; got $(axes).",
        ))
    end
end

function _extract_prescriptions_time(
    run_directory::AbstractString,
    body_index::Int,
    body_parameters_dict::AbstractDict,
    output_path::Union{Nothing, AbstractString},
    n_samples::Union{Nothing, Int},
)
    recorded = _recorded_body(run_directory, body_index, body_parameters_dict)
    body_type = recorded.body_type
    recorded_times = recorded.time
    body_rows = recorded.generalised_forces
    phase_dof_count_i = size(body_rows, 1)

    n_recorded = length(recorded_times)
    output_count = n_samples === nothing ? n_recorded : n_samples
    output_count <= n_recorded || throw(ArgumentError(
        "extract_prescriptions: n_samples = $output_count exceeds recorded " *
        "$n_recorded; upsampling would fabricate data between recorded knots.",
    ))

    T = eltype(recorded_times)
    recorded_range = range(
        T(first(recorded_times)), T(last(recorded_times)); length = n_recorded,
    )
    output_range = output_count == n_recorded ? recorded_range : range(
        T(first(recorded_times)), T(last(recorded_times)); length = output_count,
    )

    # When no resampling is requested, build the output spline directly on
    # the recorded grid: skipping the evaluate-then-rebuild round shaves a
    # ULP of floating-point slack at each knot. When resampling, the
    # recorded spline is evaluated at the coarser output grid and a fresh
    # spline is built through those values.
    prescriptions_tuple = if output_count == n_recorded
        ntuple(phase_dof_count_i) do j
            PrescribedGeneralisedForce(
                TabulatedSource(body_rows[j, :], recorded_range),
            )
        end
    else
        empty_axes = SVector{0, T}()
        ntuple(phase_dof_count_i) do j
            recorded_source = TabulatedSource(body_rows[j, :], recorded_range)
            resampled = [evaluate(recorded_source, empty_axes, t) for t in output_range]
            return PrescribedGeneralisedForce(
                TabulatedSource(resampled, output_range),
            )
        end
    end

    final_output = output_path === nothing ?
        joinpath(run_directory, "prescriptions_measured", "body_$(body_index).h5") :
        String(output_path)
    mkpath(dirname(final_output))

    save_prescriptions(
        final_output,
        body_parameters_dict,
        prescriptions_tuple,
        output_range;
        body_type = body_type,
        prescription_axis_count = 0,
        original = "measured",
    )
    return final_output
end

# Phase-axis recovery: build a periodic Q(ψ) from the recorded phase state
# instead of Q(t). Reads `/phase_state` for the body's phase sweep and
# `/generalised_forces` for its Q rows; the sweep must cover one period so the
# periodic spline's domain matches the [0, 2π) wrapped phase queried at run time
# — specs/bodies/fourier_cilium.md §Phase-Axis Calibration Support.
function _extract_prescriptions_phase(
    run_directory::AbstractString,
    body_index::Int,
    body_parameters_dict::AbstractDict,
    output_path::Union{Nothing, AbstractString},
    n_samples::Union{Nothing, Int},
)
    n_samples === nothing || throw(ArgumentError(
        "extract_prescriptions: n_samples resampling is not supported over the " *
        "phase axis; got n_samples = $n_samples.",
    ))

    recorded = _recorded_body(run_directory, body_index, body_parameters_dict)
    body_type = recorded.body_type
    body_rows = recorded.generalised_forces
    phase_dof_count_i = size(body_rows, 1)
    phase_state_count_i = size(recorded.phase_state, 1)
    # The single-phase body exposes the first row of its phase state as its
    # 2π-periodic phase axis.
    recorded_phase = recorded.phase_state[1, :]

    issorted(recorded_phase) || throw(ArgumentError(
        "extract_prescriptions: recorded phase is not monotonic; the phase-axis " *
        "extraction assumes a single forward sweep over one period.",
    ))

    # run.jl truncates the final integrator step to land exactly on t_end, which
    # can append a near-duplicate frame a tiny phase increment past the last full
    # step. Drop it so the retained phases stay uniformly spaced and the periodic
    # grid aligns with them knot-for-knot — otherwise a uniform `range` over all
    # frames misplaces every interior knot.
    n = length(recorded_phase)
    kept = n
    if n >= 3 && (recorded_phase[n] - recorded_phase[n - 1]) <
            (recorded_phase[n - 1] - recorded_phase[n - 2]) / 2
        kept = n - 1
    end

    T = eltype(recorded_phase)
    phase_range = range(
        T(recorded_phase[1]), T(recorded_phase[kept]); length = kept,
    )
    prescriptions_tuple = ntuple(phase_dof_count_i) do j
        PrescribedGeneralisedForce(
            TabulatedSource(body_rows[j, 1:kept], phase_range, PhaseStateAxis{1}()),
        )
    end

    final_output = output_path === nothing ?
        joinpath(run_directory, "prescriptions_measured", "body_$(body_index).h5") :
        String(output_path)
    mkpath(dirname(final_output))

    save_prescriptions(
        final_output,
        body_parameters_dict,
        prescriptions_tuple,
        phase_range;
        body_type = body_type,
        prescription_axis_count = 1,
        phase_state_count = phase_state_count_i,
        original = "measured",
    )
    return final_output
end

"""
    _recorded_body(run_directory, body_index, body_parameters_dict) -> NamedTuple

Read what extraction needs of body `body_index` from the run file: its type, and
the `time`, `phase_state` and `generalised_forces` of the frames on the stride.
The body's group and member come from `/bodies/body_group` and
`/bodies/body_member`. Its recorded parameters must equal
`body_parameters_dict`, so a recovered `Q` is never attached to a body it was not
measured on. Frames off the stride — the final frame `run!` writes at `t_end` —
are dropped, so the samples stay uniform —
specs/data-handling/prescriptions.md §Reaction-Force Recovery.
"""
function _recorded_body(
    run_directory::AbstractString, body_index::Int, body_parameters_dict::AbstractDict,
)
    run_file = joinpath(run_directory, "simulation.vtkhdf")
    isfile(run_file) || throw(ArgumentError(
        "extract_prescriptions: no run file in $(run_directory).",
    ))
    return HDF5.h5open(run_file, "r") do file
        bodies = file["bodies"]
        group_names = read(bodies["body_group"])
        checkbounds(Bool, group_names, body_index) || throw(ArgumentError(
            "extract_prescriptions: run has $(length(group_names)) bodies; " *
            "asked for body $(body_index).",
        ))
        group = bodies[group_names[body_index]]
        member = read(bodies["body_member"])[body_index]
        _verify_body_parameters(
            _member_parameters(group["parameters"], member), body_parameters_dict,
            "extract_prescriptions",
        )
        haskey(group, "generalised_forces") || throw(ArgumentError(
            "extract_prescriptions: the run left out its generalised forces " *
            "(IOConfig exclude); there is nothing to extract.",
        ))
        # Datasets can hold a batch more than `time` after a kill; `time` says
        # how many frames there are — specs/data-handling/io.md §Frames and time.
        n_frames = length(file["time"])
        stride = read(HDF5.attributes(file["output"])["stride"])
        kept = findall(step -> step % stride == 0, file["step"][1:n_frames])
        member_rows(name) = group[name][:, member, 1:n_frames][:, kept]
        (
            body_type = read(HDF5.attributes(group)["body_type"]),
            time = file["time"][1:n_frames][kept],
            phase_state = member_rows("phase_state"),
            generalised_forces = member_rows("generalised_forces"),
        )
    end
end

function _read_source(group::HDF5.Group)
    source_type = read(HDF5.attributes(group)["source_type"])
    if source_type == "constant"
        return ConstantSource(read(HDF5.attributes(group)["value"]))
    elseif source_type == "tabulated" || source_type == "analytic_sampled"
        live_axes = read(HDF5.attributes(group)["live_axes"])
        grid = read(group["axes"]["1"])
        values = read(group["values"])
        axis = range(first(grid), last(grid); length = length(grid))
        if live_axes == ["time"]
            return TabulatedSource(values, axis)
        elseif live_axes == ["phase"]
            return TabulatedSource(values, axis, PhaseStateAxis{1}())
        else
            throw(ArgumentError(
                "load_prescriptions: unsupported live_axes $(live_axes); only " *
                "[\"time\"] and [\"phase\"] are supported " *
                "(specs/data-handling/prescriptions.md).",
            ))
        end
    else
        throw(ArgumentError(
            "load_prescriptions: unknown source_type $(repr(source_type)); " *
            "expected \"constant\", \"tabulated\", or \"analytic_sampled\".",
        ))
    end
end
