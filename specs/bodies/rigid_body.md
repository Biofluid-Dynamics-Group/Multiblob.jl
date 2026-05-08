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
- $\boldsymbol{v}_0$ is translational velocity,
- $\mathbf{\omega}$ is angular velocity.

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

A rigid body must expose, for its 6 local DOFs:

- which phase velocities are unknown,
- which phase velocities are prescribed,
- the prescribed phase-velocity values,
- the prescribed generalised-force values.

This is local body data and belongs to the material/constraint description of the body, not to the global solver workspace.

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