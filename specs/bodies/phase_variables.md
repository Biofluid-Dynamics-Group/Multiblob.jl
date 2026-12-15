# Phase Variables

This specification defines how a body declares its phase state as named
variables, each living in a known space. Module: `src/bodies/phase_variables.jl`.

## Purpose

A body's phase state $\boldsymbol{\psi}$ is a point of its configuration space. The space a variable lives in decides how it is stored, how many
degrees of freedom it has, whether it wraps, and — eventually — how a geometric
integrator advances it. Declaring the spaces once, on the body, lets the rest of
the code derive these facts instead of hard-coding them per body.

## Spaces (up until now)

| space | Julia type | stored components | DOFs |
|---|---|---|---|
| Euclidean space $\mathbb{R}^n$ | `EuclideanSpace("x", "y", "z")`; `EuclideanSpace()` for a scalar | one per label | one per label |
| circle, period $P$ | `Circle(P)` | 1, unwrapped | 1 |
| rotation group $SO(3)$ | `RotationGroup()` | 4: `q0, q1, q2, q3`, the `Orientation` unit quaternion (scalar part first) | 3: `x, y, z` |

- A **circle** variable is an angle stored unwrapped: it keeps counting past $P$,
  so differences and rates stay smooth, and its point on the circle is the value
  modulo $P$.
- A **rotation group** variable is an orientation, stored as the project's
  `Orientation` value, a unit quaternion. Its three DOFs are the spatial angular
  velocity $\boldsymbol{\omega}$ (rotation about the spatial $x$, $y$, $z$ axes),
  and its generalised forces are the torques about the same axes
  ([theory/quaternions/quaternions.md](../../theory/quaternions/quaternions.md)).

## What a Space Answers

Each space answers the geometric questions about the variables that live in it,
by dispatch on its type:

```julia
component_labels(space)  -> NTuple{n, String}    # one per stored number
dof_labels(space)        -> NTuple{d, String}    # one per DOF
component_periods(space) -> NTuple{n, Float64}   # the period of each stored number, NaN where none
```

| space | `component_labels` | `dof_labels` | `component_periods` |
|---|---|---|---|
| `EuclideanSpace(labels...)` | the labels | the labels | all `NaN` |
| `Circle(P)` | `("",)` | `("",)` | `(P,)` |
| `RotationGroup()` | `("q0", "q1", "q2", "q3")` | `("x", "y", "z")` | all `NaN` |

An empty label names the row by the variable alone. Bodies never answer these
questions; a new kind of phase variable is one new space type with these three
methods, and no body or consumer changes.

## Declaration

```julia
phase_variables(body) -> Tuple{Vararg{PhaseVariable}}
PhaseVariable(name::String, space)
```

The order of the tuple is the packing order: the variables' stored components,
concatenated in order, are what `pack_phase_state!` writes and
`unpack_phase_state!` reads ([body.md](body.md) §Phase State Packing); their
DOFs, concatenated in order, are the body's DOF order for phase velocities and
generalised forces.

```julia
phase_variables(::RigidBody) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
)
phase_variables(::BeadSpringDumbbell) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
    PhaseVariable("length", EuclideanSpace()),
)
phase_variables(::Cilium{T}) where {T} = (PhaseVariable("phase", Circle(T(2π))),)
```

The declaration describes the state; it does not hold it. A body keeps its state
in its own fields (a cilium's `phase` is a number), as before.

Rules:

- Names are non-empty ASCII, unique within a body, and contain no `/`: the run
  file uses them as HDF5 group names, and its writer checks them when it is
  built.
- A circle's period is positive.
- The declaration is fixed for a body's lifetime and costs nothing to build
  (string literals, immutable values), so derived views fold to constants.

## Derived Views

Defaults on `AbstractBody`; a body implements none of them:

- `phase_state_count(body)` and `phase_dof_count(body)` — the sums of the
  variables' stored components and DOFs.
- `phase_state_names(body)` and `phase_dof_names(body)` — one name per row: the
  variable's name, followed by `_<label>` when the label is not empty. A rigid
  body's state rows are `position_x, position_y, position_z, orientation_q0,
  orientation_q1, orientation_q2, orientation_q3`; its DOF rows are
  `position_x, position_y, position_z, orientation_x, orientation_y,
  orientation_z`.
- `phase_state_periods(body)` — the period of each state row, `NaN` where the
  row does not wrap.

Consumers:

- the run file, which records each variable's space, periods, rows and names,
  and draws a colouring array from every state row with a period
  ([io.md](../data-handling/io.md) §Bodies and groups, §Colouring);
- `load_frame!` and resume, which check that the bodies of a script match those
  of a run file.

## Not Yet Specified

- **Typed phase values.** The spaces describe the state; the state itself stays
  in each body's fields. The next step gives the values geometric types that
  integrators dispatch on to choose their update — a Lie-group step on the
  rotation group, plain addition on a Euclidean space — so the space dictates
  the method.
- **Prescription axes from circle variables.** A body exposes its prescription
  axes through `prescription_axis_state_vector`, written by hand per body (the
  cilium wraps its phase itself). Deriving the axes, their wrapping and their
  period from declared circle variables is a prescriptions change
  ([prescriptions.md](../data-handling/prescriptions.md)).

## References

- [body.md](body.md)
- [io.md](../data-handling/io.md)
- [rigid_body.md](rigid_body.md), [bead_spring_dumbbell.md](bead_spring_dumbbell.md),
  [fourier_cilium.md](fourier_cilium.md)
- [theory/quaternions/quaternions.md](../../theory/quaternions/quaternions.md)
