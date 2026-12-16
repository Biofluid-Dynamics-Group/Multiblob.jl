# Adams-Bashforth 2 Time Integration

This specification defines the second-order explicit Adams-Bashforth (AB2)
time integrator used to update body-owned persistent state after each
constrained solve. It is the structure-preserving multistep counterpart of
the baseline explicit-Euler integrator
([explicit_euler.md](explicit_euler.md)).

## Purpose

At the end of each timestep solve, the simulation has access to the
instantaneous phase velocities required to advance the bodies. AB2 advances
each body's material state by one timestep $\Delta t$ using a linear
combination of the current and previous phase velocities, achieving second
order in $\Delta t$ for both translational and rotational degrees of
freedom.

AB2 retains one level of phase-velocity history per body. The integrator
owns this history: the simulation workspace and the saddle-point operator
remain integrator-agnostic.

## Core Idea

The continuous orientation ODE is reformulated on the Lie algebra
$\mathfrak{so}(3) \cong \mathbb{R}^3$ to obtain norm-preserving quaternion
updates ([theory/quaternions/quaternion_time_integration.md](../../theory/quaternions/quaternion_time_integration.md)).
With the re-centring procedure of §2.2 applied at every step, the AB2
formula reduces to a particularly clean form: a linear blend of stored
angular velocities, followed by a single quaternion exponential.
Translational AB2 is the standard multistep formula. Both reduce to
"explicit Euler with the blended phase velocity" (see Re-centring
Derivation below), so the implementation reuses `update_state!` unchanged.

## Non-orientational Update

For a non-orientational phase variable $\boldsymbol{\psi}_i$, AB2 takes the
standard explicit form

$$
\boldsymbol{\psi}_i^{n+1}
=
\boldsymbol{\psi}_i^n
+
\Delta t\,
\left(
  \tfrac{3}{2}\,\dot{\boldsymbol{\psi}}_i^{n}
  -
  \tfrac{1}{2}\,\dot{\boldsymbol{\psi}}_i^{n-1}
\right).
$$

For rigid bodies, the translational components $\boldsymbol{v}^n$ of the
phase velocity follow this rule directly.

## Rotational Update

The rotational part advances the orientation quaternion using the same
Lie-algebra exponential as explicit Euler, but with a blended angular
velocity:

$$
\tilde{\boldsymbol{\Omega}}^{n}
\equiv
\tfrac{3}{2}\,\boldsymbol{\Omega}^{n}
-
\tfrac{1}{2}\,\boldsymbol{\Omega}^{n-1},
$$

$$
\boldsymbol{u}^{n+1}
=
\Delta t\,\tilde{\boldsymbol{\Omega}}^{n},
$$

$$
\boldsymbol{q}^{n+1}
=
\exp(\boldsymbol{u}^{n+1}) \bullet \boldsymbol{q}^{n}.
$$

The exponential map is the same `orientation_exp` used by explicit Euler;
no separate small-angle handling is required at the integrator level.

## Re-centring Derivation

The implementation does **not** evaluate the dexpinv matrix
$\boldsymbol{D}_{\boldsymbol{u}}^{-1}$ from
[theory/quaternions/quaternion_time_integration.md §3](../../theory/quaternions/quaternion_time_integration.md).
The following derivation justifies this:

1. *General multistep formula.* From
   [theory/quaternions/quaternion_time_integration.md §5.1](../../theory/quaternions/quaternion_time_integration.md):
   $$
   \boldsymbol{u}^{n+1}
   =
   \Delta t \left(
     \tfrac{3}{2}\,\boldsymbol{f}^{n}
     -
     \tfrac{1}{2}\,\boldsymbol{f}^{n-1}
   \right),
   $$
   where $\boldsymbol{f}^{j} \equiv \boldsymbol{D}_{\boldsymbol{u}^{j}}^{-1}\,\boldsymbol{\Omega}^{j}$.

2. *Re-centring.* From
   [theory/quaternions/quaternion_time_integration.md §2.2](../../theory/quaternions/quaternion_time_integration.md):
   after each step, $\boldsymbol{u}$ is reset to $\boldsymbol{0}$ and the
   reference quaternion is shifted to $\boldsymbol{q}^{n}$.

3. *Dexpinv collapse.* Substitute $\boldsymbol{u} = \boldsymbol{0}$ into
   the dexpinv definition:
   $\boldsymbol{D}_{\boldsymbol{0}}^{-1} = \boldsymbol{I}$, hence
   $\boldsymbol{f}^{n} = \boldsymbol{\Omega}^{n}$ at every step.

4. *Stored quantity.* Therefore
   $$
   \boldsymbol{u}^{n+1}
   =
   \Delta t \left(
     \tfrac{3}{2}\,\boldsymbol{\Omega}^{n}
     -
     \tfrac{1}{2}\,\boldsymbol{\Omega}^{n-1}
   \right),
   $$
   so the per-body history is just $\boldsymbol{\Omega}^{n-1}$ — no
   matrix-vector products on history, no dexpinv code path.

5. *Effective angular velocity.* Define
   $\tilde{\boldsymbol{\Omega}}^{n} \equiv \tfrac{3}{2}\,\boldsymbol{\Omega}^{n} - \tfrac{1}{2}\,\boldsymbol{\Omega}^{n-1}$.
   Then
   $\boldsymbol{u}^{n+1} = \Delta t\,\tilde{\boldsymbol{\Omega}}^{n}$ and
   $\boldsymbol{q}^{n+1} = \exp(\Delta t\,\tilde{\boldsymbol{\Omega}}^{n}) \bullet \boldsymbol{q}^{n}$
   is *bit-identical* to the explicit-Euler rotational update
   ([explicit_euler.md §Rotational Update](explicit_euler.md))
   with $\boldsymbol{\Omega}^{n}$ replaced by $\tilde{\boldsymbol{\Omega}}^{n}$.

6. *Translational.*
   $\boldsymbol{x}^{n+1} = \boldsymbol{x}^{n} + \Delta t\,\tilde{\boldsymbol{v}}^{n}$
   with $\tilde{\boldsymbol{v}}^{n} = \tfrac{3}{2}\,\boldsymbol{v}^{n} - \tfrac{1}{2}\,\boldsymbol{v}^{n-1}$
   is the standard translational AB2.

7. *Conclusion.* AB2 reduces to "explicit Euler with the blended phase
   velocity"
   $\tilde{\boldsymbol{\psi}}^{n} \equiv \tfrac{3}{2}\,\dot{\boldsymbol{\psi}}^{n} - \tfrac{1}{2}\,\dot{\boldsymbol{\psi}}^{n-1}$.
   The implementation forms $\tilde{\boldsymbol{\psi}}^{n}$ in a
   preallocated buffer and calls `update_state!(body, ψ̃, dt)`.

## Startup

AB2 requires two solution values. The bootstrap step
$n = 0 \to 1$ uses explicit Euler:
$\boldsymbol{u}^{1} = \Delta t\,\boldsymbol{\Omega}^{0}$,
$\boldsymbol{x}^{1} = \boldsymbol{x}^{0} + \Delta t\,\boldsymbol{v}^{0}$,
i.e. `update_state!(body, phase_velocity, dt)` is called directly. The
current-step phase velocity is then copied into the integrator's history
buffer so that the next call has access to $\boldsymbol{\Omega}^{0}$ /
$\boldsymbol{v}^{0}$ as $\dot{\boldsymbol{\psi}}^{n-1}$.

The bootstrap is tracked **per body**. One integrator advances every body of
a simulation, with one `step!` call per body per timestep, so each body
bootstraps on its own first call.

## Variable Step Size

The blending coefficients $(3/2, -1/2)$ assume a constant timestep. Under
variable $\Delta t$ the AB2 history is stale and the order drops. The
integrator therefore exposes a `restart_history!` operation that the
top-level driver calls when $\Delta t$ changes: before and after the final
shortened step in `run!`. Each body's next call then bootstraps as Euler
again. `AbstractTimeIntegrator` gives `restart_history!` a no-op default, so the
driver calls it whatever the integrator.

## History at Resume

A resumed run ([io.md](../data-handling/io.md) §Resume) gives the integrator its
history back where the run file holds it. AB2's next step needs the phase
velocity of the step before the last frame. When the frame before the last is
exactly one full step earlier, that frame's recorded phase velocities are this
history, and resume passes them on:

```julia
restore_history!(integrator, body_index, previous_phase_velocity)
```

which copies the values, one per phase DOF of the body, into the body's history
slot and marks the body as having history; any other number of values is a
`DimensionMismatch`. When the file does not hold it — a stride above 1, or a last
step shortened to land on `t_end` — nothing is restored and the body bootstraps
with Euler, as after `restart_history!`. `restore_history!` is a no-op for
integrators without history.

The integrator reports `parameters(integrator)` as
`"method" => "Adams-Bashforth 2"`.

## Interface Role

The integrator operates on body-owned persistent state. It does not
update:

- global blob arrays,
- blob forces,
- packed solve vectors,
- RHS arrays.

Its inputs are the local phase velocity for the current step and the
body index that selects the per-body history slot. Its output is updated
body state.

This separation from the matrix-free solve is part of the overall
architecture (see [simulation_loop.md](../solver/simulation_loop.md)).

## Performance Notes

The integrator owns two preallocated `Vector{T}` buffers per body:

- `previous_phase_velocity[i]` — the stored $\dot{\boldsymbol{\psi}}^{n-1}$
  for body `i`, sized to `phase_dof_count(body)`,
- `effective_phase_velocity[i]` — the scratch buffer used to assemble
  $\tilde{\boldsymbol{\psi}}^{n}$, sized identically.

Both are sized at construction. `step!` only writes into existing memory:
no allocations per step. The blend is written with `@views` and `@.`
fused broadcasting to avoid temporaries.

## Extensibility

The integrator introduces the per-body indexing convention used by all
multistep schemes:

```
step!(integrator, body, body_index, phase_velocity, dt)
```

Single-step schemes (`ExplicitEulerIntegrator`) define the same method
but ignore `body_index`. Higher-order multistep methods (e.g. BDF2 of
[theory/quaternions/quaternion_time_integration.md §6](../../theory/quaternions/quaternion_time_integration.md))
follow the same pattern.

## References

- [theory/quaternions/quaternion_time_integration.md](../../theory/quaternions/quaternion_time_integration.md)
  — derivation of AB2 with re-centring.
- [explicit_euler.md](explicit_euler.md) — baseline first-order method
  reused on bootstrap and as the underlying state update.
- [orientation.md](../foundations/orientation.md) — quaternion exponential
  and norm preservation.
- [simulation_loop.md](../solver/simulation_loop.md) — how `step!` is
  invoked from the per-step path.
