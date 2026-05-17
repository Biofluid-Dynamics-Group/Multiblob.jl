"""
    save_prescriptions(path::AbstractString, body, time_axis::AbstractRange) -> Nothing

Serialise a body's per-DOF prescription tuple to `path` as a single HDF5 file
per the layout in specs/data-handling/prescriptions.md §Storage Format.

The `time_axis` argument is consumed only when an `AnalyticSource` declares
`TimeAxis` in its `LiveAxes`: the analytic callable is sampled onto
`time_axis` and the resulting tabulated record is written with
`original = "analytic"`. `ConstantSource` and `TabulatedSource` ignore
`time_axis`. Phase-state axes for live-axis sampling are out of scope this
pass (rigid bodies expose zero phase-state axes); analytic sources whose
`LiveAxes` include `PhaseStateAxis` throw a clear `ArgumentError`.
"""
function save_prescriptions(
    path::AbstractString, body, time_axis::AbstractRange
)
    HDF5.h5open(path, "w") do file
        body_group = HDF5.create_group(file, "body")
        HDF5.attributes(body_group)["type"] =
            string(nameof(typeof(body)))
        HDF5.attributes(body_group)["parameters"] =
            _toml_encode(body_parameters(body))
        HDF5.attributes(body_group)["phase_dof_count"] =
            phase_dof_count(body)
        HDF5.attributes(body_group)["prescription_axis_count"] =
            length(prescription_axis_state_vector(body))

        prescriptions_tuple = prescriptions(body)
        for j in 1:phase_dof_count(body)
            group = HDF5.create_group(file, "dof_$(j)")
            _write_prescription!(group, prescriptions_tuple[j], time_axis)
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
    time_axis::AbstractRange
)
    HDF5.attributes(group)["kind"] = "phase_velocity"
    _write_source!(group, prescription.source, time_axis)
    return nothing
end

function _write_prescription!(
    group::HDF5.Group,
    prescription::PrescribedGeneralisedForce,
    time_axis::AbstractRange
)
    HDF5.attributes(group)["kind"] = "generalised_force"
    _write_source!(group, prescription.source, time_axis)
    return nothing
end

function _write_source!(
    group::HDF5.Group, source::ConstantSource, _time_axis::AbstractRange
)
    HDF5.attributes(group)["source_type"] = "constant"
    HDF5.attributes(group)["original"] = "user_tabulated"
    HDF5.attributes(group)["value"] = source.value
    return nothing
end

function _write_source!(
    group::HDF5.Group,
    source::TabulatedSource{1, Tuple{TimeAxis}},
    _time_axis::AbstractRange
)
    HDF5.attributes(group)["source_type"] = "tabulated"
    HDF5.attributes(group)["original"] = "user_tabulated"
    HDF5.attributes(group)["live_axes"] = ["time"]
    knots = collect(Interpolations.knots(source.interpolator))
    values = [source.interpolator(t) for t in knots]
    axes_group = HDF5.create_group(group, "axes")
    axes_group["1"] = knots
    group["values"] = values
    return nothing
end

function _write_source!(
    group::HDF5.Group,
    source::AnalyticSource{Callable, Tuple{TimeAxis}},
    time_axis::AbstractRange
) where {Callable}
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
    ::HDF5.Group, source::AbstractPrescriptionSource, ::AbstractRange
)
    throw(ArgumentError(
        "save_prescriptions: source kind $(typeof(source)) is not supported " *
        "in Pass 2. Only ConstantSource, TabulatedSource{1, Tuple{TimeAxis}}, " *
        "and AnalyticSource{_, Tuple{TimeAxis}} are serialisable."
    ))
end
