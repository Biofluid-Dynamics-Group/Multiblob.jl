"""
    AbstractPrescriptionSource

Abstract supertype for prescription value sources — specs/data-handling/prescriptions.md
§Value Sources.

Every concrete leaf implements a single hot-path method:

    evaluate(source, phase_state_axis_values::SVector{T}, simulation_time::T) -> T

where `phase_state_axis_values` is the body's currently-exposed
prescription-axis state (returned by `prescription_axis_state_vector(body)`;
length is body-defined and may be zero).
"""
abstract type AbstractPrescriptionSource end

"""
    TimeAxis
    PhaseStateAxis{j}

Compile-time axis-tag singletons carried in the `LiveAxes` type parameter of
`AnalyticSource` and `TabulatedSource`. The declaration tells the storage layer
(Pass 2) which axes to sample on when serialising an analytic source —
specs/data-handling/prescriptions.md §Argument Model.
"""
struct TimeAxis end
struct PhaseStateAxis{j} end

"""
    ConstantSource{T<:Real} <: AbstractPrescriptionSource

Wraps a scalar that is constant over the entire phase-state x time domain —
specs/data-handling/prescriptions.md §ConstantSource.
"""
struct ConstantSource{T<:Real} <: AbstractPrescriptionSource
    value::T
end

"""
    AnalyticSource{Callable, LiveAxes} <: AbstractPrescriptionSource

Wraps a user callable `f(phase_state_axis_values, simulation_time) -> Real`.

`Callable` is a type parameter so dispatch through the source is fully
specialised — the zero-allocation pattern documented on `RigidBody`.
`LiveAxes` is a compile-time `Tuple` of axis-tag singletons (default
`Tuple{TimeAxis}`) — specs/data-handling/prescriptions.md §AnalyticSource.
"""
struct AnalyticSource{Callable, LiveAxes} <: AbstractPrescriptionSource
    callable::Callable
end

AnalyticSource(callable) = AnalyticSource{typeof(callable), Tuple{TimeAxis}}(callable)

function AnalyticSource{LiveAxes}(callable) where {LiveAxes}
    return AnalyticSource{typeof(callable), LiveAxes}(callable)
end

"""
    TabulatedSource{N, LiveAxes, Interpolator, Grid, Values} <: AbstractPrescriptionSource

Wraps an `N`-dimensional cubic-spline interpolator from `Interpolations.jl`.
Hot-path queries are allocation-free; out-of-grid queries throw. It also keeps
the samples the spline was built on, `grid` and `values`, and where they came
from: `origin` (`"user_tabulated"`, `"analytic"` or `"measured"`) and a free-text
`description`. Saving the source writes these unchanged —
specs/data-handling/prescriptions.md §TabulatedSource.
"""
struct TabulatedSource{N, LiveAxes, Interpolator, Grid, Values} <:
    AbstractPrescriptionSource
    interpolator::Interpolator
    grid::Grid
    values::Values
    origin::String
    description::String
end

"""
    TabulatedSource(
        values::AbstractVector, time_axis::AbstractRange;
        origin = "user_tabulated", description = "",
    ) -> TabulatedSource

1D-in-time convenience constructor. Builds a cubic-spline interpolator over
`values` sampled on `time_axis`, with `Throw()` extrapolation —
specs/data-handling/prescriptions.md §TabulatedSource.
"""
function TabulatedSource(
    values::AbstractVector, time_axis::AbstractRange;
    origin::AbstractString = "user_tabulated", description::AbstractString = "",
)
    samples = collect(values)  # a copy: the caller may reuse its vector
    raw = interpolate(samples, BSpline(Cubic(Line(OnGrid()))))
    bounded = extrapolate(Interpolations.scale(raw, time_axis), Throw())
    return _tabulated_source(
        Tuple{TimeAxis}, bounded, time_axis, samples, origin, description,
    )
end

"""
    TabulatedSource(
        values, phase_axis::AbstractRange, ::PhaseStateAxis{j};
        origin = "user_tabulated", description = "",
    ) -> TabulatedSource

Periodic 1D-in-phase constructor. Builds a periodic cubic-spline interpolator
(`Cubic(Periodic(OnGrid()))`) over `values` sampled on `phase_axis`, with
`Periodic()` extrapolation so a phase query anywhere on the real line wraps into
the grid — specs/data-handling/prescriptions.md §TabulatedSource,
specs/bodies/fourier_cilium.md §Phase-Axis Calibration Support. `phase_axis`
spans one full period (e.g. `range(0, 2π; length = n)`) and the endpoint values
should coincide (the periodic boundary identifies them).
"""
function TabulatedSource(
    values::AbstractVector, phase_axis::AbstractRange, ::PhaseStateAxis{j};
    origin::AbstractString = "user_tabulated", description::AbstractString = "",
) where {j}
    samples = collect(values)  # a copy: the caller may reuse its vector
    raw = interpolate(samples, BSpline(Cubic(Periodic(OnGrid()))))
    bounded = extrapolate(Interpolations.scale(raw, phase_axis), Periodic())
    return _tabulated_source(
        Tuple{PhaseStateAxis{j}}, bounded, phase_axis, samples, origin, description,
    )
end

function _tabulated_source(
    ::Type{LiveAxes}, interpolator, grid, values, origin, description,
) where {LiveAxes}
    return TabulatedSource{
        1, LiveAxes, typeof(interpolator), typeof(grid), typeof(values),
    }(interpolator, grid, values, String(origin), String(description))
end

"""
    evaluate(source::AbstractPrescriptionSource, axis_state, simulation_time) -> Real

Hot-path query. Returns the scalar prescription value at the supplied phase-state
axis values and simulation time. Type-stable, allocation-free —
specs/data-handling/prescriptions.md §Uniform Hot-Path Interface.
"""
@inline evaluate(source::ConstantSource, _, _) = source.value

@inline function evaluate(source::AnalyticSource, axis_state, simulation_time)
    return source.callable(axis_state, simulation_time)
end

@inline function evaluate(
    source::TabulatedSource{1, Tuple{TimeAxis}}, _, simulation_time
)
    return source.interpolator(simulation_time)
end

@inline function evaluate(
    source::TabulatedSource{1, Tuple{PhaseStateAxis{j}}}, axis_state, _,
) where {j}
    return source.interpolator(axis_state[1])
end

"""
    AbstractPrescription

Abstract supertype for per-DOF prescription tags —
specs/data-handling/prescriptions.md §Core Idea.
"""
abstract type AbstractPrescription end

"""
    PrescribedPhaseVelocity{S<:AbstractPrescriptionSource} <: AbstractPrescription

k-type DOF tag: phase velocity prescribed, generalised force solved.
"""
struct PrescribedPhaseVelocity{S<:AbstractPrescriptionSource} <: AbstractPrescription
    source::S
end

"""
    PrescribedGeneralisedForce{S<:AbstractPrescriptionSource} <: AbstractPrescription

u-type DOF tag: generalised force prescribed, phase velocity solved.
"""
struct PrescribedGeneralisedForce{S<:AbstractPrescriptionSource} <: AbstractPrescription
    source::S
end

"""
    default_prescriptions(body; phase_velocity = ...) -> NTuple{d, AbstractPrescription}
    default_prescriptions(body; generalised_force = ...) -> NTuple{d, AbstractPrescription}

Build a length-`d` tuple of `ConstantSource`-backed prescriptions, all of the
same tag type — specs/data-handling/prescriptions.md §User-Facing Construction
Surface. Calibration-run default for the velocity form; force-free default for
the generalised-force form. Exactly one of the two keyword arguments must be
provided; supplying both or neither throws `ArgumentError`. The helper is a
setup-time convenience and is not on any hot path.
"""
function default_prescriptions(
    body::AbstractBody;
    phase_velocity = nothing,
    generalised_force = nothing
)
    if phase_velocity !== nothing && generalised_force === nothing
        return _default_prescriptions_phase_velocity(body, phase_velocity)
    elseif generalised_force !== nothing && phase_velocity === nothing
        return _default_prescriptions_generalised_force(body, generalised_force)
    else
        throw(ArgumentError(
            "default_prescriptions requires exactly one of " *
            "`phase_velocity` or `generalised_force`"
        ))
    end
end

function _default_prescriptions_phase_velocity(
    body::AbstractBody, phase_velocity::SVector{D,T}
) where {D,T}
    @assert D == phase_dof_count(body) "
        phase_velocity length must match phase_dof_count(body)
    "
    return ntuple(
        j -> PrescribedPhaseVelocity(ConstantSource(phase_velocity[j])), Val(D)
    )
end

function _default_prescriptions_generalised_force(
    body::AbstractBody, generalised_force::SVector{D,T}
) where {D,T}
    @assert D == phase_dof_count(body) "
        generalised_force length must match phase_dof_count(body)
    "
    return ntuple(
        j -> PrescribedGeneralisedForce(ConstantSource(generalised_force[j])), Val(D)
    )
end
