"""
    AbstractPhaseSpace

The space a phase variable lives in — specs/bodies/phase_variables.md. A space
answers the geometric questions about the variables that live in it, by
dispatch: `component_labels`, `dof_labels` and `component_periods`. Bodies
never answer these questions themselves; a new kind of phase variable is a new
subtype with those three methods.
"""
abstract type AbstractPhaseSpace end

"""
    EuclideanSpace(labels::String...)
    EuclideanSpace()

Euclidean space ℝⁿ, one stored component and one DOF per label —
specs/bodies/phase_variables.md §Spaces. `EuclideanSpace()` is a scalar: one
component with an empty label, so its row is named by the variable alone.
"""
struct EuclideanSpace{N} <: AbstractPhaseSpace
    labels::NTuple{N,String}
end

EuclideanSpace(label::String, labels::String...) = EuclideanSpace((label, labels...))
EuclideanSpace() = EuclideanSpace(("",))

"""
    Circle(period)

The circle of the given period: an angle, stored unwrapped, with one component
and one DOF — specs/bodies/phase_variables.md §Spaces. Its point on the circle
is the stored value modulo `period`. Throws `ArgumentError` unless `period > 0`,
since every wrapped value would otherwise be meaningless.
"""
struct Circle{T<:AbstractFloat} <: AbstractPhaseSpace
    period::T

    function Circle(period::T) where {T<:AbstractFloat}
        period > zero(T) ||
            throw(ArgumentError("A circle's period must be positive; got $period."))
        return new{T}(period)
    end
end

Circle(period::Real) = Circle(float(period))

"""
    RotationGroup()

The rotation group SO(3), the space of orientations — specs/bodies/phase_variables.md
§Spaces. A variable in it is stored as an `Orientation`, a unit quaternion of
four numbers (scalar part first), and has three DOFs: the spatial angular
velocity, whose generalised forces are torques about the spatial axes.
"""
struct RotationGroup <: AbstractPhaseSpace end

"""
    component_labels(space) -> NTuple{n,String}

One label per number the space stores; an empty label names the row by the
variable alone — specs/bodies/phase_variables.md §What a Space Answers.
"""
component_labels(space::EuclideanSpace) = space.labels
component_labels(::Circle) = ("",)
component_labels(::RotationGroup) = ("q0", "q1", "q2", "q3")

"""
    dof_labels(space) -> NTuple{d,String}

One label per degree of freedom of the space — the rows of phase velocities
and generalised forces — specs/bodies/phase_variables.md §What a Space Answers.
"""
dof_labels(space::EuclideanSpace) = space.labels
dof_labels(::Circle) = ("",)
dof_labels(::RotationGroup) = ("x", "y", "z")

"""
    component_periods(space) -> NTuple{n,Float64}

The period of each stored number, `NaN` where the number does not wrap —
specs/bodies/phase_variables.md §What a Space Answers.
"""
component_periods(::EuclideanSpace{N}) where {N} = ntuple(_ -> NaN, Val(N))
component_periods(space::Circle) = (Float64(space.period),)
component_periods(::RotationGroup) = (NaN, NaN, NaN, NaN)

"""
    PhaseVariable(name::String, space::AbstractPhaseSpace)

One named part of a body's phase state and the space it lives in —
specs/bodies/phase_variables.md §Declaration. It describes the state; the body
keeps the state itself in its own fields.
"""
struct PhaseVariable{S<:AbstractPhaseSpace}
    name::String
    space::S
end

"""
    _check_phase_variable_names(body_type, variables) -> Nothing

Throw `ArgumentError` unless every name is non-empty ASCII without `/` and no
two are equal — specs/bodies/phase_variables.md §Declaration. The run file uses
the names as HDF5 group names, so the writer checks them when it is built.
"""
function _check_phase_variable_names(body_type::AbstractString, variables::Tuple)
    names = String[variable.name for variable in variables]
    for name in names
        if isempty(name) || !isascii(name) || occursin('/', name)
            throw(ArgumentError(
                "$body_type declares a phase variable named $(repr(name)); a name " *
                "must be non-empty ASCII without '/'.",
            ))
        end
    end
    allunique(names) || throw(ArgumentError(
        "$body_type declares two phase variables with the same name: $(names).",
    ))
    return nothing
end

_component_count(variable::PhaseVariable) = length(component_labels(variable.space))
_dof_count(variable::PhaseVariable) = length(dof_labels(variable.space))

# Derived views — specs/bodies/phase_variables.md §Derived Views. The counts sit
# on the solver's per-step path; the declarations they read are built from
# literals, so they fold to constants (test/test_phase_variables.jl pins zero
# allocation and inference). The names and periods are read at setup only.

"""
    phase_state_count(body::AbstractBody) -> Int

Number of scalars that `pack_phase_state!` writes: the sum of the stored
components of the body's phase variables — specs/bodies/body.md §Phase State
Packing. Distinct from `phase_dof_count` whenever a variable stores more numbers
than it has DOFs (an orientation stores 4 for 3).
"""
phase_state_count(body::AbstractBody) =
    sum(_component_count, phase_variables(body); init = 0)

"""
    phase_dof_count(body::AbstractBody) -> Int

Number of phase degrees of freedom: the sum of the DOFs of the body's phase
variables — specs/bodies/phase_variables.md §Derived Views.
"""
phase_dof_count(body::AbstractBody) = sum(_dof_count, phase_variables(body); init = 0)

_row_name(variable_name, label) =
    isempty(label) ? variable_name : string(variable_name, "_", label)

"""
    phase_state_names(body::AbstractBody) -> Vector{String}

One name per state row, in packing order: the variable's name, followed by
`_<label>` when the label is not empty — specs/bodies/phase_variables.md
§Derived Views.
"""
phase_state_names(body::AbstractBody) = [
    _row_name(variable.name, label)
    for variable in phase_variables(body) for label in component_labels(variable.space)
]

"""
    phase_dof_names(body::AbstractBody) -> Vector{String}

One name per DOF row (the rows of phase velocities and generalised forces), in
DOF order — specs/bodies/phase_variables.md §Derived Views.
"""
phase_dof_names(body::AbstractBody) = [
    _row_name(variable.name, label)
    for variable in phase_variables(body) for label in dof_labels(variable.space)
]

"""
    phase_state_periods(body::AbstractBody) -> Vector{Float64}

The period of each state row, `NaN` where the row does not wrap —
specs/bodies/phase_variables.md §Derived Views.
"""
phase_state_periods(body::AbstractBody) = Float64[
    period
    for variable in phase_variables(body) for period in component_periods(variable.space)
]
