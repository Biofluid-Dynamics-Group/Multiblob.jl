# Bead-Spring Dumbbell

This specification defines a bead-spring dumbbell: two single-blob beads joined by a massless linear spring. It is the first *dynamical* body — the first whose elastic energy generates part of its own generalised force. Theory: [theory/dynamical-bodies/bead_spring_dumbbell.md](../../theory/dynamical-bodies/bead_spring_dumbbell.md).

## Purpose

A bead-spring dumbbell provides a concrete atomic body model with:

- two blobs (one per bead),
- a 7-dimensional phase-velocity space,
- a local kinematic map from first-bead translation, axis rotation, and spring extension rate to blob velocities,
- a local adjoint map from blob forces to the conjugate generalised force,
- an elastic generalised force from the spring energy — the minimal exerciser of the
  [body.md](body.md) §Elastic generalised force interface and the saddle-point elastic
  RHS path ([simulation_loop.md](../solver/simulation_loop.md) §3, §6).

## Core Idea

The dumbbell owns the position of its first bead, the unit quaternion encoding the spring direction, the current spring length, and the spring parameters. The second bead's position is derived, never stored:

$$
    \boldsymbol{x}_2 = \boldsymbol{x}_1 + l \, \boldsymbol{e}(\boldsymbol{q}),
    \qquad
    \boldsymbol{e}(\boldsymbol{q}) = \boldsymbol{R}(\boldsymbol{q}) \hat{\boldsymbol{x}}.
$$

Its phase velocity consists of the first bead's translational velocity, the spring's angular velocity, and the spring length rate. Its generalised force consists of the net force, the torque about the first bead, and the axial force on the second bead — theory note §4.

## Concrete Type

```julia
mutable struct BeadSpringDumbbell{
    T<:AbstractFloat, Prescriptions<:NTuple{7,AbstractPrescription}
} <: AbstractBody
    first_bead_position::SVector{3,T}
    orientation::Orientation{T}
    spring_length::T
    spring_constant::T
    resting_length::T
    prescriptions::Prescriptions
    parameters::Dict{String,Any}
end
```

`spring_constant` and `resting_length` are construction-time physical parameters; they are fields for hot-path access but are never mutated. The prescription tuple's concrete `NTuple` type is a type parameter for the same reason as `RigidBody` ([rigid_body.md](rigid_body.md) §Type stability of the prescription tuple).

### Constructor

```julia
BeadSpringDumbbell(
    spring_constant, resting_length, first_bead_position, direction;
    initial_length = resting_length,
    prescriptions = <all-u-type zero>,
)
```

- `direction` is any nonzero vector pointing from bead 1 to bead 2; the initial `orientation` is the minimal rotation taking $\hat{\boldsymbol{x}}$ to `normalize(direction)` (the antiparallel case picks a fixed 180° rotation axis).
- The default prescription tuple is all u-type, `PrescribedGeneralisedForce(ConstantSource(0))` in every slot: a free dumbbell whose motion is driven entirely by its own elasticity.
- Validation (`ArgumentError`): `spring_constant > 0`, `resting_length > 0`, `initial_length > 0`, `norm(direction) > 0`. Bead overlap (`initial_length < 2a`) is *not* rejected here — the general overlap diagnostic is a separate backlog item (A6.8); the existing construction-time half-space guard ($z \geq a$) applies to the dumbbell's blobs unchanged.
- `parameters` records `kind`, `spring_constant`, `resting_length`, `initial_length`, and the normalised initial direction — physical, constructive inputs per [prescriptions.md](../data-handling/prescriptions.md) §Body Parameters and Validation.

## Topology

- `blob_count = 2`; local blob order is (bead 1, bead 2).
- `phase_dof_count = 7`; local phase-velocity DOF order is

$$
(v_{1x}, v_{1y}, v_{1z}, \omega_x, \omega_y, \omega_z, \dot{l}).
$$

The generalised-force ordering follows the same split: net force (1:3), torque about bead 1 (4:6), axial force (7).

## Kinematic Map

Theory note §3. With $\boldsymbol{e} = \boldsymbol{R}(\boldsymbol{q})\hat{\boldsymbol{x}}$:

$$
\boldsymbol{v}^1 = \boldsymbol{v}_1,
\qquad
\boldsymbol{v}^2 = \boldsymbol{v}_1 + l \,(\boldsymbol{\omega} \times \boldsymbol{e}) + \dot{l}\, \boldsymbol{e}.
$$

The action accumulates (`+=`) into the body's assigned blob range of the global blob-velocity array, as required by [body.md](body.md) §Kinematics.

## Adjoint Map

Theory note §4:

$$
\boldsymbol{Q}_{1:3} = \boldsymbol{\lambda}^1 + \boldsymbol{\lambda}^2,
\qquad
\boldsymbol{Q}_{4:6} = l\, \boldsymbol{e} \times \boldsymbol{\lambda}^2,
\qquad
Q_7 = \boldsymbol{e} \cdot \boldsymbol{\lambda}^2.
$$

The action is selective per [body.md](body.md) §Adjoint kinematics: the implementation skips the force block when no selected DOF lies in 1:3, the torque block when none lies in 4:6, and the axial entry when 7 is unselected. Blob 1 contributes only to the force block, so when only DOFs 4:7 are selected the implementation may read blob 2's force alone.

## Elastic Generalised Force

The spring energy $W = \frac{1}{2} k (l - l_0)^2$ yields (theory note §5):

```julia
add_elastic_generalised_force!(generalised_force, body)  # generalised_force[7] += -k * (l - l₀)
```

Entries 1:6 are untouched (their elastic contribution is identically zero). This is the entire body-side cost of being a dynamical body; the solver-side handling is specified in [simulation_loop.md](../solver/simulation_loop.md) §3 and §6.

## Prescribed Data

A dumbbell holds a length-7 prescription tuple:

```julia
prescriptions(body::BeadSpringDumbbell) -> NTuple{7, AbstractPrescription}
```

Each element is `PrescribedPhaseVelocity(source)` (k-type) or `PrescribedGeneralisedForce(source)` (u-type), as in [rigid_body.md](rigid_body.md) §Prescribed Data. Prescribed values are *active* forcing on top of the intrinsic elastic term: the calibration → emergent loop records and replays active forces only ([simulation_loop.md](../solver/simulation_loop.md) §6).

**The dumbbell is passive in practice.** Its intended use is free relaxation:
the all-u-type zero default, with motion driven entirely by the spring. Active
(nonzero prescribed) forcing and the k-type calibration → emergent path on the
$\dot{l}$ DOF are supported by the generic mechanism
([simulation_loop.md](../solver/simulation_loop.md) §6 — stored $\mathbf{Q}$
is active-only, so the round-trip would not double-count the elastic term) but
are **unvalidated for this body**: no test exercises an active dumbbell, and a
passive dumbbell never enters the k-row elastic subtraction (decision recorded
2026-07-07). A user wanting an active dumbbell should first add that
calibration → emergent round-trip regression on the $\dot{l}$ DOF.

The dumbbell exposes no prescription axes in this pass:

```julia
prescription_axis_state_vector(body::BeadSpringDumbbell) -> SVector{0, T}()
prescription_axis_bounds(body::BeadSpringDumbbell)       -> ()
```

Its prescriptions are functions of time alone. Exposing the spring length $l$ as a phase-state axis (so forces can be tabulated over extension) is the designated landing site for the deferred `PhaseStateAxis{j}()` support in `extract_prescriptions` / `load_prescriptions`; it is out of scope here.

### Solvability requirement on prescribed torque

The dumbbell's kinematic matrix has a structural null direction — spin about $\boldsymbol{e}$ (theory note §6). The saddle-point system stays consistent iff any u-type prescribed active torque satisfies $\boldsymbol{e} \cdot \boldsymbol{\tau}_{\text{active}} = 0$. The zero default always satisfies it. A nonzero prescribed torque along the axis is a user modelling error (the discretisation cannot transmit it); no runtime guard is installed in this pass.

## Phase State Packing

A dumbbell declares three phase variables ([phase_variables.md](phase_variables.md)):

```julia
phase_variables(::BeadSpringDumbbell) = (
    PhaseVariable("position", EuclideanSpace("x", "y", "z")),
    PhaseVariable("orientation", RotationGroup()),
    PhaseVariable("length", EuclideanSpace()),
)
```

`pack_phase_state!` writes 8 scalars: the 3 components of `first_bead_position`, then `orientation.q0`, the 3 components of `orientation.qv`, then `spring_length`. $8 \neq 7$ DOFs because the direction is stored as a unit quaternion, exactly as for the rigid body ([rigid_body.md](rigid_body.md) §Phase State Packing). `unpack_phase_state!` reads the same 8 back, rebuilding the orientation with `orientation_from_unit_quaternion` so the stored numbers are kept exactly.

## State Update

`update_state!(body, phase_velocity, dt)` performs:

- explicit Euler on `first_bead_position` from DOFs 1:3,
- the quaternion Lie-algebra exponential-map update on `orientation` from DOFs 4:6, identical to the rigid body (theory/quaternions/quaternion_time_integration.md §4.2),
- explicit Euler on `spring_length` from DOF 7.

**No spin-gauge projection is applied to $\boldsymbol{\omega}$.** The spin component is unobservable and the discrete solve keeps it at round-off plus an $O(\Delta t^2)$-per-step geometric residue — theory note §6 gives the argument. The stored quaternion trajectory is defined up to that gauge.

## Performance Notes

All local dimensions are compile-time constants (2 blobs, 7 DOFs, 8 state scalars); local algebra uses `SVector{3}` blocks as in `RigidBody`. All interface actions used inside the solve and the per-step assembly (`apply_kinematics!`, `apply_adjoint_kinematics!`, `add_elastic_generalised_force!`, `write_blob_positions!`) must be allocation-free and type-stable. The body owns no runtime copies of global arrays ([body.md](body.md) §Ownership Model).

Mixed populations (rigid bodies + dumbbells in one simulation) put a heterogeneous tuple in the workspace. Inside the saddle-point operator the per-body block actions must walk that tuple with compile-time indices (the `Val`-recursive idiom already used by the prescription walkers): a runtime `bodies[i]` load from a heterogeneous tuple is union-typed and boxes per iteration — measured at ~64 bytes per body per operator application — which violates the allocation-free hot-path requirement inside the iterative solve. Union splitting does resolve the *dispatch* on the small number of concrete body types, so the once-per-step assembly and recovery loops outside the operator may keep plain indexed loops. A mixed-population type-stability and allocation regression accompanies the implementation.

## Implementation Notes

- No element-type registration is needed: `PhysicsConfig` resolves `T` through the `eltype(body)` interface default ([body.md](body.md) §Element type), which the dumbbell satisfies via its `prescription_axis_state_vector` method.
- The integrators require no changes: Euler and AB2 size their buffers from `phase_dof_count(body)`.

## References

- [theory/dynamical-bodies/bead_spring_dumbbell.md](../../theory/dynamical-bodies/bead_spring_dumbbell.md)
- `body.md`
- `rigid_body.md`
- `orientation.md`
- [`simulation_loop.md`](../solver/simulation_loop.md)
- [`prescriptions.md`](../data-handling/prescriptions.md)
