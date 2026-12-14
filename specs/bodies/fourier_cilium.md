# Fourier-Type Beat Cilium

This specification defines a prescribed-shape cilium whose shape
is a truncated Fourier series in a single scalar phase, together with the
`FourierTypeBeat` value that supplies that shape. It is the body used for the
Fulford & Blake beat and the first body parametrised by an intrinsic scalar
phase. Theory:
[theory/cilia/fourier_beat_cilium.md](../../theory/cilia/fourier_beat_cilium.md).

Notation follows the theory note and
[theory/constrained_multiblob_method.md](../../theory/constrained_multiblob_method.md)
§1: $\boldsymbol{\psi}$ is the phase (here the scalar $\psi$), $\tilde{s}$ the
(non-arclength) material filament coordinate, $\boldsymbol{x}_0$ the spatial
base point, $\boldsymbol{R}$ the fixed attachment rotation, $L$ the filament
length.

## Purpose

The cilium provides an atomic body model with:

- $N-1$ blobs on the filament (the base node is skipped — §Topology),
- a **one-dimensional** phase-velocity space (the beat phase rate $\dot{\psi}$),
- a local kinematic map from $\dot{\psi}$ to blob velocities through the beat
  shape and the fixed attachment,
- a local adjoint map from blob forces to the conjugate scalar generalised
  force $Q$,
- an intrinsic phase-state axis (the phase $\psi$) over which the driving force
  $Q(\psi)$ is calibrated and replayed — the emergent-cilia workflow.

## Module Split: Beat versus Body

Two modules divide the work:

- **`FourierTypeBeat`** owns the *shape*: the dimensionless body-frame beat
  $\hat{\boldsymbol{\xi}}(\tilde{s}, \psi)$ and its derivatives, defined by the
  coefficient tables and truncation orders. It knows nothing about attachment,
  discretisation, or the solver.
- **`Cilium`** owns the *body*: the attachment ($\boldsymbol{x}_0$,
  $\boldsymbol{R}$, $L$), the fixed discretisation nodes $\tilde{s}_n$, the
  phase state $\psi$, the prescription tuple, and the full `AbstractBody`
  interface. It delegates only shape evaluation to the beat.

`Cilium` is parametrised on the concrete beat type (`Cilium{T, Beat, ...}`), so
the beat field carries no abstraction cost. An `AbstractBeat` supertype is
introduced when a second beat family (e.g. a tangent-angle beat) lands
(§Design Tensions).

## `FourierTypeBeat`

### Concrete type

```julia
struct FourierTypeBeat{M0, N1, T<:AbstractFloat, L}
    A¹::SMatrix{M0, N1, T, L}   # A^{(1)}_{mn}, columns n = 0..N0
    B¹::SMatrix{M0, N1, T, L}   # B^{(1)}_{mn}
    A²::SMatrix{M0, N1, T, L}   # A^{(2)}_{mn}
    B²::SMatrix{M0, N1, T, L}   # B^{(2)}_{mn}
end
```

The four coefficient tables are stored as static matrices (rows $m = 1..M_0$,
columns $n = 0..N_0$) so evaluation unrolls and allocates nothing. The number
of Fourier orders `N1 = N0 + 1` (indices $n = 0..N_0$) and the highest
polynomial order $M_0$ are type parameters — `N1` rather than `N0` because a
static-matrix dimension must be the literal column count. `L = M0 * N1` is the
StaticArrays length parameter; it is carried explicitly (not left free) so the
field type is fully concrete, and is derived automatically by the constructor —
callers never write it. Method signatures dispatch on `FourierTypeBeat{M0, N1,
T}` and leave `L` unbound. Coefficients and
truncation are the flexibility knob: a *different beat* is a different
`FourierTypeBeat` value, and the Fulford & Blake beat is one instance.

### Shape evaluation

```julia
beat_reference_position(beat, s̃, ψ)  -> SVector{3, T}   # ξ̂(s̃, ψ)
beat_phase_gradient(beat, s̃, ψ)      -> SVector{3, T}   # ∂ξ̂/∂ψ
beat_arclength_gradient(beat, s̃, ψ)  -> SVector{3, T}   # ∂ξ̂/∂s̃
```

All three return dimensionless body-frame quantities (theory note §1); the
length scale $L$ is applied by the `Cilium`, not the beat. Each is a
double sum over $(m, n)$ that unrolls over the static coefficient tables and is
allocation-free. The third component is always zero (the beat lies in the
body-frame $\boldsymbol{X}_1$–$\boldsymbol{X}_2$ plane).

Derivatives are analytic (differentiate the series term by term), not finite
differences:

$$
\frac{\partial \hat{\xi}_i}{\partial \psi}
= \sum_{m,n} \tilde{s}^{\,m}\, n \left( -A^{(i)}_{mn} \sin(n\psi) + B^{(i)}_{mn} \cos(n\psi) \right),
\qquad
\frac{\partial \hat{\xi}_i}{\partial \tilde{s}}
= \sum_{m,n} m\, \tilde{s}^{\,m-1} \left( A^{(i)}_{mn} \cos(n\psi) + B^{(i)}_{mn} \sin(n\psi) \right).
$$

### Fulford & Blake constructor

```julia
fulford_blake_beat(::Type{T} = Float64) -> FourierTypeBeat{3, 4, T}
```

Returns the $M_0 = N_0 = 3$ beat (`N1 = 4`) with the coefficient tables of the
theory note §The Fulford & Blake beat. The tables are module-scope constants,
not inlined literals, so the transcription lives in one place.

### Arclength nodes

```julia
equal_arclength_nodes(beat, reference_phase, num_blobs) -> Vector{T}
```

Solve the equal-arclength condition (theory note §4) once at
`reference_phase` and return the fixed material coordinates $\tilde{s}_k =
\tilde{s}_{f_k}(\psi_{\text{ref}})$ for the length fractions $f_k = k /
\text{num\_blobs}$, $k = 1..\text{num\_blobs}$. The base fraction $f = 0$ is
skipped (§Topology), so the returned vector has length `num_blobs`, is strictly
increasing, and ends at $\tilde{s} = 1$ (the tip, $f = 1$).

This is a **shape-only, beat-layer** concern: it depends only on
`beat_arclength_gradient` (the length scale $L$ cancels — theory note §4), never
on the attachment, discretisation count semantics, or the solver. It lives with
the beat, not the body, because every Fourier-type beat needs it (a Fourier
series in $\tilde{s}$ is not arclength-parametrised) while other beat families
(e.g. a tangent-angle beat, arclength-parametrised by construction) do not. The
`Cilium` constructor merely calls it, so the body stays beat-agnostic and future
beat families reuse the body unchanged.

The cumulative arclength integral $\int_0^{\tilde{s}} \|\partial
\hat{\boldsymbol{\xi}} / \partial \tilde{s}\|\,\mathrm{d}\tilde{s}$ is evaluated
with adaptive Gauss–Kronrod quadrature (`QuadGK.jl`), and each fraction is
inverted by Newton iteration (the integrand $\|\partial \hat{\boldsymbol{\xi}} /
\partial \tilde{s}\| > 0$ is the exact derivative) guarded by bisection on
$[0, 1]$. This runs once at construction (not on any hot path).

### Beat parameters

```julia
beat_parameters(beat) -> Dict{String, Any}
```

Return the beat's TOML-compatible descriptor for `body_parameters` (§Body
Parameters): the beat kind (`"fourier_type"`), the truncation orders $M_0,
N_0$, and the four coefficient tables (flattened to `Vector{T}`). Recording the
tables — not just a canonical name — is the safe default: it gates prescription
reuse correctly for *any* Fourier beat, since two beats with the same
truncation but different coefficients are a different beat.

## `Cilium`

### Concrete type

```julia
mutable struct Cilium{
    T<:AbstractFloat, Beat, Prescriptions<:NTuple{1, AbstractPrescription}
} <: AbstractBody
    base_position::SVector{3, T}     # x₀ (fixed)
    orientation::Orientation{T}       # R = R(q₀) (fixed)
    filament_length::T               # L  (fixed)
    phase::T                         # ψ  (evolving state, stored unwrapped)
    beat::Beat
    node_coordinates::Vector{T}      # fixed material s̃ₙ, base skipped
    prescriptions::Prescriptions
    parameters::Dict{String, Any}
end
```

`base_position`, `orientation`, `filament_length`, `beat`, and
`node_coordinates` are fixed after construction; only `phase` mutates.
`node_coordinates` is a `Vector{T}` (not a static vector) because the blob
count is a run-time discretisation choice, mirroring `RigidBody.reference_blobs`
([rigid_body.md](rigid_body.md)); it is iterated in a loop exactly as the rigid
body iterates its reference blobs. The `Prescriptions` type parameter carries
the concrete single-element `NTuple` type for hot-path specialisation.

### Constructor

```julia
Cilium(
    beat, filament_length, base_position, surface_normal, stroke_direction,
    num_blobs;
    reference_phase = zero(T),
    initial_phase   = zero(T),
    prescriptions   = (PrescribedGeneralisedForce(ConstantSource(zero(T))),),
)
```

- `num_blobs` is the number of blobs placed *on the filament* (the retained
  count $P = N-1$). Nodes are the fixed material coordinates
  $\tilde{s}_k = \tilde{s}_{f_k}(\text{reference\_phase})$ solving the
  equal-arclength condition (theory note §4) at length fractions
  $f_k = k / P$, $k = 1..P$. Fraction $f = 0$ (the base) is skipped — the base
  is never discretised.
- `surface_normal` and `stroke_direction` build the fixed attachment rotation
  $\boldsymbol{R}$ (the $\boldsymbol{R}(\boldsymbol{q}_0)$ of theory note §2):
  the beat's normal axis $\boldsymbol{X}_2$ maps to the normalised
  `surface_normal` $\hat{\boldsymbol{n}}$, and its stroke axis
  $\boldsymbol{X}_1$ maps to the component of `stroke_direction` orthogonal to
  $\hat{\boldsymbol{n}}$ (normalised) $\hat{\boldsymbol{t}}$; the third axis is
  $\hat{\boldsymbol{t}} \times \hat{\boldsymbol{n}}$. This realises the free
  attachment orientation (any surface normal, any azimuth about it — e.g. cilia
  on a sphere). Building an `Orientation` from this frame uses a
  rotation-matrix → unit-quaternion conversion, added as `orientation_from_frame`
  in `orientation.jl` (C2 dependency — [orientation.md](../foundations/orientation.md)).
- `reference_phase` is $\psi_{\text{ref}}$, the phase at which the nodes are
  frozen (theory note §4). `initial_phase` seeds the evolving state $\psi$.
- The default prescription is the single u-type zero (a passive, undriven
  cilium). Calibration overrides it with a k-type
  `PrescribedPhaseVelocity(ConstantSource(ω))`; the emergent run overrides it
  with a u-type `PrescribedGeneralisedForce(TabulatedSource(...))` over the
  phase axis (§Prescribed Data).
- Validation (`ArgumentError`): `filament_length > 0`, `num_blobs ≥ 1`,
  `norm(surface_normal) > 0`, `stroke_direction` not parallel to
  `surface_normal`. Wall clearance is enforced by the half-space guard
  (§Wall Clearance).
- `parameters` records the physical, constructive inputs (§Body Parameters).

### Topology

- `blob_count(cilium) = length(node_coordinates) = P` — the base node is
  skipped (theory note §5). Local blob order is $\tilde{s}_1 < \dots <
  \tilde{s}_P$ (base-to-tip, tip at $\tilde{s}_P$ where $f = 1$).
- `phase_dof_count(cilium) = 1` — the single beat-phase rate $\dot{\psi}$.

### Geometry

`write_blob_positions!` writes each node's spatial position into the body's
assigned blob range (theory note §2):

$$
\boldsymbol{x}^{\,n} = \tilde{\boldsymbol{\varphi}}(\tilde{s}_n, \psi)
= \boldsymbol{x}_0 + L\,\boldsymbol{R}\,\hat{\boldsymbol{\xi}}(\tilde{s}_n, \psi),
\qquad n = 1..P,
$$

looping over `node_coordinates`, evaluating `beat_reference_position`, scaling
by $L$, rotating by the attachment, and translating by $\boldsymbol{x}_0$. It
**overwrites** (`.=`) its own range, as for the other bodies
([body.md](body.md) §Geometry).

### Kinematic Map

Theory note §3. With $\boldsymbol{K}(\tilde{s}, \psi) = L\,\boldsymbol{R}\,
\partial \hat{\boldsymbol{\xi}} / \partial \psi(\tilde{s}, \psi)$, each blob
receives

$$
\boldsymbol{v}^{\,n} = \boldsymbol{K}(\tilde{s}_n, \psi)\, \dot{\psi}
= L\,\boldsymbol{R}\, \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \psi}(\tilde{s}_n, \psi)\, \dot{\psi}.
$$

`apply_kinematics!` loops over the nodes, evaluates `beat_phase_gradient`,
rotates by the attachment and scales by $L$, multiplies by
`phase_velocity[1]`, and **accumulates** (`+=`) into the body's assigned blob
range ([body.md](body.md) §Kinematics).

### Adjoint Map

The generalised force is the adjoint of the §Kinematic Map, $Q = \mathbf{K}^\top
\boldsymbol{\Lambda}$
([theory/constrained_multiblob_method.md](../../theory/constrained_multiblob_method.md)
§1.3):

$$
Q = \sum_{n} \boldsymbol{K}(\tilde{s}_n, \psi) \cdot \boldsymbol{\lambda}^{\,n}
  = \sum_{n} \left( L\,\boldsymbol{R}\, \frac{\partial \hat{\boldsymbol{\xi}}}{\partial \psi}(\tilde{s}_n, \psi) \right) \cdot \boldsymbol{\lambda}^{\,n}.
$$

`apply_adjoint_kinematics!` is selective per [body.md](body.md) §Adjoint
kinematics: the only local DOF is 1, so the action returns early when
`selected_local_dofs` is empty and otherwise accumulates the single scalar
$Q$ into `generalised_force[1]`.

### Elastic Generalised Force

The Fourier cilium has no elastic energy, so it relies on the `AbstractBody`
no-op default for `add_elastic_generalised_force!` ([body.md](body.md) §Elastic
generalised force): the recovered active generalised force is the full $Q$. The
planned generalised elastic cilium coordinate (§Design Tensions) is what
introduces a nonzero $Q_{\text{elastic}}$.

### Prescribed Data

A cilium holds a length-1 prescription tuple:

```julia
prescriptions(cilium) -> NTuple{1, AbstractPrescription}
```

The single element is `PrescribedPhaseVelocity(source)` (k-type; calibration:
$\dot{\psi} = \omega$) or `PrescribedGeneralisedForce(source)` (u-type;
emergent: $Q(\psi)$). Unlike the existing bodies, the cilium exposes its phase
as a **prescription axis**:

```julia
prescription_axis_state_vector(cilium) -> SVector{1, T}   # (mod2pi(ψ),)
prescription_axis_bounds(cilium)       -> ((zero(T), T(2π)),)
```

`prescription_axis_state_vector` returns the phase **wrapped** into $[0,
2\pi)$ via `mod2pi`, so a `TabulatedSource` over the phase axis stays in-grid
even though the stored `phase` grows unbounded. This is the hot-path query fed
to `evaluate(source, axis_state, simulation_time)`
([prescriptions.md](../data-handling/prescriptions.md) §Body-Side Axis
Declarations); the analytic and tabulated sources read `axis_state[1]` as the
current phase. `prescription_axis_bounds` gives the physical range used when
sampling an analytic source onto a default grid at run start. The axis carries
index $j = 1$; sources over it are declared with
`LiveAxes = Tuple{PhaseStateAxis{1}}` (§Phase-Axis Calibration Support).

### Element Type

`eltype(cilium)` resolves through the `AbstractBody` default —
`eltype(prescription_axis_state_vector(cilium))`, an `SVector{1, T}`
([body.md](body.md) §Element type). The cilium implements nothing; no per-body
registration is needed.

### Phase State Packing

A cilium declares one phase variable, an angle of period $2\pi$
([phase_variables.md](phase_variables.md)):

```julia
phase_variables(::Cilium{T}) where {T} = (PhaseVariable("phase", Circle(T(2π))),)
```

`pack_phase_state!` writes one scalar, the phase $\psi$, stored **unwrapped**:
the running phase is the informative quantity for metachronal and kymograph
analysis, and wrapping happens only where a periodic quantity is evaluated (the
prescription axis, the run file's colouring array). `unpack_phase_state!` sets
`phase` from that scalar. One state scalar, one DOF: the beat direction is a
fixed construction parameter (the attachment $\boldsymbol{R}$), not evolving
state, so no quaternion is stored.

### State Update

`update_state!(cilium, phase_velocity, dt)` advances the scalar phase on its
(flat) manifold:

$$
\psi \leftarrow \psi + \Delta t\, \dot{\psi},
$$

with $\dot{\psi}$ = the integrator-supplied velocity `phase_velocity[1]`. This
is the **manifold step only** — the Euler-vs-AB2 choice lives in the
integrator's `step!` ([explicit_euler.md](../time/explicit_euler.md),
[adams_bashforth_2.md](../time/adams_bashforth_2.md)): explicit Euler passes
the current $\dot{\psi}$; AB2 passes the blended
$\tfrac{3}{2}\dot{\psi}^{n} - \tfrac{1}{2}\dot{\psi}^{n-1}$ it forms and stores
itself. Both call `update_state!` with the effective velocity, so both schemes
work with the cilium unchanged — identical to how the rigid body's quaternion
step composes with AB2. The phase is left unwrapped; wrapping to $[0, 2\pi)$ is
applied only by `prescription_axis_state_vector`.

### Wall Clearance

Skipping the base blob (theory note §5) puts the burden on the first retained
node $\tilde{s}_1$ (fraction $f = 1/P$): it must satisfy $z \geq a$ for all
phases — a joint constraint on `num_blobs`, `filament_length`, and the beat
shape near the base. Wall clearance is enforced by the existing `RPBMobility`
construction-time guard ([half_space_rpb.md](../mobility/half_space_rpb.md)
§Validation), which rejects any initial configuration with a blob at $z < a$
and names it. Guidance: with blob radius $a = 1$ (nondimensional), aim for node
spacing $\approx 2a$, i.e. `num_blobs` $\approx \overline{\mathcal{L}} / 2
\approx 0.9747\,L / 2$.

### Body Parameters

```julia
body_parameters(cilium) -> Dict{String, Any}
```

Records the physical, constructive inputs used to gate prescription reuse and
stored in the run file ([prescriptions.md](../data-handling/prescriptions.md)
§Body Parameters and Validation, [io.md](../data-handling/io.md)): `kind = "Cilium"`, a beat descriptor (the
beat's own name/kind and truncation orders $M_0, N_0$, and — for a
non-canonical beat — its coefficient tables), `filament_length`, `num_blobs`,
`reference_phase`, `base_position`, `surface_normal`, `stroke_direction`. The
beat contributes its descriptor; the cilium merges it. Floating-point node
realisations are excluded (they are derived from the parameters, per the
prescriptions spec).

## Phase-Axis Calibration Support (C3)

The phase $\psi$ is exposed as `PhaseStateAxis{1}` so the driving force is
tabulated as $Q(\psi)$ — the intrinsic law that $M$ cilia read at distinct
emergent phases (theory note §6). $Q(\psi)$ is a **periodic** tabulated source
(period $2\pi$), so a phase query anywhere on the real line maps into the grid.
Realising this completes the deferred `PhaseStateAxis{j}()` path in the
prescription system: a phase-axis `evaluate`, a periodic `TabulatedSource`
built on the interpolation library's periodic boundary condition (Interpolations.jl
`Cubic(Periodic(OnGrid()))`), and `save` / `load` / `extract_prescriptions`
over the phase axis — the last reading the recorded phase state to encode
$Q(\psi)$ rather than $Q(t)$. That plumbing is specified in
[prescriptions.md](../data-handling/prescriptions.md) and lands with the cilium
(C3).

## Design Tensions

Recorded for the future maintainer (the `Cilium{Beat}` choice of §Module Split):

1. **Body–beat phase coupling.** The phase-DOF count and phase-state layout
   depend on the beat family (Fourier: 1 DOF $\psi$; a tangent-angle beat: 2
   DOFs). The body stays deep — it owns attachment, node solve, the
   prescription/axis machinery, state update, and the planned shared elastic
   coordinate — while the beat owns only shape. The `AbstractBeat` interface,
   when introduced, must therefore expose the phase-DOF count and phase-state
   semantics, not just the shape function.
2. **Why `Cilium{Beat}` and not a standalone `FourierCilium`.** The planned
   generalised elastic cilium coordinate — a body-owned coordinate carrying a
   restoring energy $W$, shared across beat families (the tangent-angle beat's
   base-twist is its first instance) — lives on the *body*. Keeping the body
   and beat as separate modules, with the body as owner, lets every beat family
   inherit that coordinate instead of re-implementing it.

## Performance Notes

All hot-path actions (`apply_kinematics!`, `apply_adjoint_kinematics!`,
`write_blob_positions!`, `prescription_axis_state_vector`) must be
allocation-free and type-stable: beat evaluation unrolls over the static
coefficient tables and returns `SVector{3}` blocks; the node loop mirrors the
rigid body's reference-blob loop. In mixed populations the saddle-point
operator walks the heterogeneous body tuple with the `Val`-recursive idiom
already used for the other bodies ([bead_spring_dumbbell.md](bead_spring_dumbbell.md)
§Performance Notes) — a run-time `bodies[i]` load from a heterogeneous tuple
boxes and is disallowed inside the operator. A type-stability and
allocation regression accompanies the C2 implementation.

## References

- [theory/cilia/fourier_beat_cilium.md](../../theory/cilia/fourier_beat_cilium.md)
- `body.md`
- `rigid_body.md`
- `bead_spring_dumbbell.md`
- [`orientation.md`](../foundations/orientation.md)
- [`prescriptions.md`](../data-handling/prescriptions.md)
- [`simulation_loop.md`](../solver/simulation_loop.md)
- [`half_space_rpb.md`](../mobility/half_space_rpb.md)
