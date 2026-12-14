# Phase Variables

This specification defines how a body declares its phase state as named
variables, each living in a known space. Module: `src/bodies/phase_variables.jl`.

## Purpose

A body's phase state $\boldsymbol{\psi}$ is a point of its configuration space. The space a variable lives in decides how it is stored, how many
degrees of freedom it has, whether it wraps, and — eventually — how a geometric
integrator advances it. Declaring the spaces once, on the body, lets the rest of
the code derive these facts instead of hard-coding them per body.

## Spaces (up until nows)

| space | Julia type | stored components | DOFs |
|---|---|---|---|
| Euclidean $\mathbb{R}^n$ | `Euclidean("x", "y", "z")`; `Euclidean()` for a scalar | one per label | one per label |
| circle, period $P$ | `Circle(P)` | 1, unwrapped | 1 |
| unit quaternion | `UnitQuaternion()` | 4: `q0, q1, q2, q3` (scalar part first) | 3: `x, y, z` |

- A **circle** variable is an angle stored unwrapped: it keeps counting past $P$,
  so differences and rates stay smooth, and its point on the circle is the value
  modulo $P$.
- A **unit quaternion** variable is an orientation. Its three DOFs are the
  spatial angular velocity $\boldsymbol{\omega}$ (rotation about the spatial
  $x$, $y$, $z$ axes), and its generalised forces are the torques about the same
  axes ([theory/quaternions/quaternions.md](../../theory/quaternions/quaternions.md)).

## Declaration

```julia
phase_variables(body) -> Tuple{Vararg{PhaseVariable}}
PhaseVariable(name::String, space)
```

The order of the tuple is the packing order: the variables' stored components,
concatenated in order, are what `pack_phase_state!` writes; their DOFs,
concatenated in order, are the body's DOF order for phase velocities and
generalised forces.

```julia
phase_variables(::RigidBody) = (
    PhaseVariable("position", Euclidean("x", "y", "z")),
    PhaseVariable("orientation", UnitQuaternion()),
)
phase_variables(::BeadSpringDumbbell) = (
    PhaseVariable("position", Euclidean("x", "y", "z")),
    PhaseVariable("orientation", UnitQuaternion()),
    PhaseVariable("length", Euclidean()),
)
phase_variables(::Cilium{T}) where {T} = (PhaseVariable("phase", Circle(T(2π))),)
```

Rules:

- Names are ASCII, unique within a body, and contain no `/`.
- A circle's period is positive.
- The declaration is fixed for a body's lifetime and costs nothing to build
  (string literals, immutable values), so derived views fold to constants.

## Derived Views

Defaults on `AbstractBody`; a body implements none of them:

- `phase_state_count(body)` and `phase_dof_count(body)` — the sums of the
  variables' stored components and DOFs.
- `phase_state_names(body)` and `phase_dof_names(body)` — one name per row: the
  variable's name, followed by `_<label>` when its space has more than one
  component. A rigid body's state rows are `position_x, position_y, position_z,
  orientation_q0, orientation_q1, orientation_q2, orientation_q3`; its DOF rows
  are `position_x, position_y, position_z, orientation_x, orientation_y,
  orientation_z`.

Consumers:

- the run file, which records each variable's space, period, rows and names, and
  draws a colouring array from every circle variable
  ([io.md](../data-handling/io.md) §Bodies and groups, §Colouring);
- `load_frame!` and resume, which check that the bodies of a script match those
  of a run file.

## Not Yet Specified

- **A strongly typed phase state.** A product-space type that integrators
  dispatch on to choose their update — a Lie-group step for an orientation,
  plain addition for a Euclidean part — so the space dictates the method. The
  space types above are its seed (PLAN.md).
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
