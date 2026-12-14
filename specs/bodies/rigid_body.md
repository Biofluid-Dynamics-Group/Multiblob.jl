# Rigid Body

This specification defines a rigid body: a body whose reference geometry is fixed and whose motion is described by a rigid translation and rotation.

## Purpose

A rigid body provides a concrete atomic body model with:

- fixed material geometry,
- a 6-dimensional phase space,
- a local kinematic map from rigid motion to blob velocities,
- a local adjoint map from blob forces to net force and torque.

## Core Idea

A rigid body owns a set of reference blobs in its material configuration. Its current spatial configuration is obtained by rigidly translating and rotating those reference blobs.

Its phase velocity consists of:

- translational velocity,
- angular velocity.

Its generalised force consists of:

- net force,
- net torque.

## Material and Spatial Description

The rigid body stores its reference blob positions in the body frame. These are material data.

At any timestep, the current spatial blob positions are obtained by applying the current body state:

$$
    \boldsymbol{x}^\alpha = \boldsymbol{x}_0 + \boldsymbol{R}(\boldsymbol{q}) \boldsymbol{X}^\alpha,
$$

where:

- $\boldsymbol{X}^\alpha$ is the material reference position of blob $\alpha$,
- $\boldsymbol{x}_0$ is the current body position,
- $\boldsymbol{q}$ is the current orientation,
- $\boldsymbol{R}(\boldsymbol{q})$ is the rotation induced by that orientation.

The rigid body writes these spatial positions into its assigned range of the global spatial position array.

## Phase Variables

A rigid body has 6 phase DOFs.

The local phase ordering must be fixed and consistent. The recommended order is:

$$
(v_{0x}, v_{0y}, v_{0z}, \omega_x, \omega_y, \omega_z).
$$

Here:
- $\boldsymbol{v}_0$ is the spatial translational velocity of the reference point $\boldsymbol{x}_0$,
- $\boldsymbol{\omega}$ is the angular velocity in the spatial frame.

The generalised-force ordering follows the same split:

$$
(F_x, F_y, F_z, T_x, T_y, T_z).
$$

## Kinematic Map

The rigid-body kinematic map sends local phase velocity to local blob velocities:

$$
\boldsymbol{v}^\alpha = \boldsymbol{v}_0 + \boldsymbol{\omega} \times (\boldsymbol{x}^\alpha - \boldsymbol{x}_0).
$$

This action is local to the rigid body, but it contributes to the body’s assigned blob range in the global spatial velocity array.

## Adjoint Map

The adjoint kinematic map sends local blob forces to the rigid-body generalised force:

$$
\boldsymbol{F} = \sum_\alpha \boldsymbol{\lambda}^\alpha,
$$

$$
\boldsymbol{T} = \sum_\alpha (\boldsymbol{x}^\alpha - \boldsymbol{x}_0) \times \boldsymbol{\lambda}^\alpha.
$$

The torque is taken about the body position $\boldsymbol{x}_0$.

## Prescribed Data

A rigid body holds a length-6 prescription tuple:

```
prescriptions(body::RigidBody) -> NTuple{6, AbstractPrescription}
```

Each tuple element is either `PrescribedPhaseVelocity(source)` or `PrescribedGeneralisedForce(source)`, tagging the corresponding DOF as k-type or u-type respectively. The full prescription contract — value-source kinds (`ConstantSource`, `AnalyticSource`, `TabulatedSource`), hot-path evaluation, on-disk persistence, and load-time validation — is defined in [prescriptions.md](../data-handling/prescriptions.md).

A rigid body exposes no nontrivial phase-state axes:

```
prescription_axis_state_vector(body::RigidBody) -> SVector{0, T}()
prescription_axis_bounds(body::RigidBody)       -> ()
```

Rigid-body prescriptions in current usage are functions of time alone (or constants). Spatial coordinates and quaternion components are not natural prescription axes: their physical meaning is location and orientation, not a parameter on which a force law is naturally tabulated. Bodies with intrinsic phase coordinates (e.g. a future oscillator with internal phase and elastic-deviation scalars) override these methods.

### Initial phase state versus prescribed phase velocities

For a rigid body, the persistent phase state is captured by `centre_position` and `orientation`, both initialised at construction. The prescription data is the *velocity* (k-type) or *generalised force* (u-type) over time, supplied through the per-DOF tuple. Position-type initial conditions for prescribed DOFs are not stored separately — they are simply the constructor arguments for `centre_position` and `orientation`. This split (initial state at construction; prescription-as-source during the simulation) generalises directly to bodies with internal shape DOFs, where additional initial-state fields join `centre_position` and `orientation`.

### Type stability of the prescription tuple

The tuple is stored as a struct field whose concrete `NTuple` type appears in the body's type parameters. Each tuple slot's source carries its own concrete type parameter as well (matching the existing pattern for prescribed-callable fields). This yields full specialisation through the call chain: evaluating any prescription source from a typed `RigidBody` is allocation-free and statically resolved, with no runtime dispatch on either the tag (k vs u) or the source kind (constant / analytic / tabulated).

## Phase State Packing

A rigid body declares two phase variables ([phase_variables.md](phase_variables.md)):

```julia
phase_variables(::RigidBody) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
)
```

Their DOFs, in order, are the six of §Phase Variables. `pack_phase_state!` writes
7 scalars: the 3 components of `centre_position`, then `orientation.q0` (the
quaternion's scalar part), then the 3 components of `orientation.qv`. The 7 ≠ 6
DOFs because the orientation is stored as a unit quaternion (4 numbers) rather
than as a 3-vector. The derived row names are `position_x` … `orientation_q3`
for the state and `position_x` … `orientation_z` for the DOFs: a DOF row named
`orientation_x` holds the angular velocity about the spatial $x$ axis in
`phase_velocities` and the torque about it in `generalised_forces`.

`unpack_phase_state!` reads the same 7 scalars back: `centre_position` from the
first three, and `orientation` rebuilt with
`orientation_from_unit_quaternion(q0, qv)`, which takes the four numbers as they
are. `Orientation(q0, qv)` would renormalise them and change the last digits of
a restored run.

## State Update

A rigid body owns its persistent state, including:

- current position,
- current orientation.

This state is updated after the solve using the recovered local phase velocities. The body itself should be treated as mutable simulation state, while its small vector-valued fields may still be immutable value objects.

## Performance Notes

Rigid bodies have small fixed local dimension, and future CPU implementations should take advantage of that in local algebra and local prescribed-data handling. The body must not own separate mutable runtime arrays for current blob forces or current blob velocities. Those belong to the global spatial solve state.

## References

- `body.md`
- `orientation.md`
- `explicit_euler.md`
- `array_layout.md`
- [`prescriptions.md`](../data-handling/prescriptions.md)