# Explicit Euler Time Integration

This specification defines the baseline first-order time integrator used to update body-owned persistent state after each constrained solve.

## Purpose

At the end of each timestep solve, the simulation has access to the instantaneous phase velocities required to advance the bodies. The role of the time integrator is to update the material state of each body using those local phase velocities. This update must be consistent with the project's custom quaternion implementation of orientations.

## Core Idea

The constrained solve determines instantaneous motion, not the next state directly.

The time integrator takes the recovered local phase velocity and advances the body state by one timestep $\Delta t$. The baseline method is explicit Euler. For orientation, the update must use the quaternion Lie algebra structure rather than naive componentwise Euler stepping on quaternion entries.

## Non-orientational Update

If the phase variable $\mathbf{\psi}_i$ does not represent an orientation, then

$$
\mathbf{\psi}_i^{n+1}
=
\mathbf{\psi}_i^n + \Delta t\, \dot{\mathbf{\psi}}_i^n.
$$

In implementation, this means computing a new small fixed-size vector and assigning it back to the body state.

## Rotational Update

The rotational part is updated using the quaternion Lie algebra. First define the timestep rotation increment:

$$
\mathbf{u}^n = \Delta t\, \boldsymbol{\omega}^n.
$$

This is a Lie algebra element in $\mathbb{R}^3 \cong \mathfrak{so}(3)$.

The corresponding incremental rotation is:

$$
\Delta \mathbf{q} = \exp(\mathbf{u}^n),
$$

where `exp` is the quaternion exponential map defined in `orientation.md`. The new orientation is then obtained by quaternion composition:

$$
\mathbf{q}^{n+1} = \Delta \mathbf{q} \bullet \mathbf{q}^n.
$$

This multiplication order must remain consistent with the orientation convention adopted in `orientation.md` and `rigid_body.md`.

## Small-Angle Behavior

The `exp` implementation must use the stable small-angle expansion defined in `orientation.md`. As a result, the time integrator should call that operation directly rather than reimplementing the trigonometric formulas independently. This avoids duplicated logic and ensures consistency across the codebase.

## Interface Role

The time integrator operates on body-owned persistent state.

It does not update:
- global blob arrays,
- blob forces,
- packed solve vectors,
- RHS arrays.

Its input is local phase velocity. Its output is updated body state.

Explicit Euler keeps no history (`keeps_history` is `false`, the default for
every integrator), so a run file written under it has no
`previous_step_phase_velocities` and resume restores nothing into it
([io.md](../data-handling/io.md) §Resume). It reports
`component_parameters(integrator)` as `"method" => "explicit Euler"`.

This separation from the matrix-free solve is part of the overall architecture.

## Performance Notes

The timestep update for a rigid body is a local operation on small fixed-size objects and must be allocation-free in CPU implementations.

In particular:

- translational updates should use small fixed-size vectors,
- rotational updates should use the custom `Orientation` type,
- quaternion products and `exp` must remain allocation-free,
- no large temporary arrays should be created during stepping.

## Extensibility

This specification defines the baseline first-order method only.

Future integrators may replace it with higher-order or structure-preserving schemes, provided they remain consistent with:

- the local phase-velocity convention,
- the custom quaternion orientation type,
- the separation between solve-time arrays and body-owned state.

## References

- `orientation.md`
- `rigid_body.md`
- `simulation_loop.md`