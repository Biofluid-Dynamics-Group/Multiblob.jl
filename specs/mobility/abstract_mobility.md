# Abstract Mobility Interface

This specification defines the mobility operator $\mathbf{M}$, which maps blob forces to blob velocities.

## Purpose

The mobility operator is the hydrodynamic part of the matrix-free solve. Its job is to act on the current global blob data without assembling a dense matrix. The body descriptions remain local and material in nature. The mobility operator acts only on the current spatial blob configuration.

## Core Idea

At a fixed timestep, the current blob positions are known in the global spatial array $\mathbf{x}$. Given blob forces $\mathbf{\Lambda}$, the mobility action computes blob velocities $\mathbf{v}$:

$$
\mathbf{v} = \mathbf{M}(\mathbf{x}) \mathbf{\Lambda}.
$$

This action is global, matrix-free, and defined entirely in terms of the current spatial configuration. The mobility operator does not own body state, body hierarchy, or phase variables. It only acts on spatial blob data.

## Interface

Every concrete mobility type must provide a matrix-free action of the form

$$
\mathbf{v} \leftarrow \mathbf{M}(\mathbf{x}) \mathbf{\Lambda}.
$$

The interface must support:

- a global spatial position vector,
- a global blob-force vector,
- a global blob-velocity output vector.

The exact concrete array types are not fixed by this specification, but future implementations must preserve the following contract:

- the action overwrites the output vector,
- the action does not assemble a dense mobility matrix,
- the action does not mutate the spatial configuration,
- the action is compatible with the global contiguous array model defined in `specs/array-layout/`.

A mobility whose action runs on a GPU says so:

```julia
runs_on_gpu(mobility) -> Bool
```

The default is `false`. With `true`, the solver does its own part of each product on
the CPU while the mobility is computed
([saddle_point_operator.md](../solver/saddle_point_operator.md) §Order of the work).
The action must return only when its output is written.

A mobility also reports, for the run file, what it computes:

```julia
parameters(mobility) -> Dict{String, Any}
```

a `"method"` entry and every setting that changes the result — the blob radius,
or the grid and tolerance of a fast method. The run file stores it under
`numerics/mobility/` ([io.md](../data-handling/io.md) §Settings). A mobility that
does not implement it is recorded by its type name.

## Data and Ownership

The mobility operator acts on simulation-owned spatial arrays.

It does not own:
- material/body data,
- phase variables,
- global solver policy.

It may own physical parameters associated with the hydrodynamic model, such as domain or boundary information. The current spatial configuration $\mathbf{x}$ is passed in or bound externally at solve time.

## Execution Model

This specification separates two concerns:

### Physical mobility model
A concrete mobility encodes both the kinetic approximation *and* the Green's function for the chosen hydrodynamic domain. Each `AbstractDomain` selected via `PhysicsConfig.domain` (see [simulation_builder.md](../interface/simulation_builder.md) §PhysicsConfig) maps to exactly one concrete mobility:

- free-space RPY for `FreeSpace()` — [free_space_rpy.md](free_space_rpy.md),
- Rotne-Prager-Blake for `HalfSpace()` — [half_space_rpb.md](half_space_rpb.md),
- (future) periodic boundary conditions with FCM for a periodic-box domain.

### Execution backend
This defines how the action is computed, such as:
- CPU serial,
- CPU threaded,
- GPU.

The architectural contract is defined at the level of the mobility action itself. Different execution backends may satisfy the same contract with different internal implementations.

## Performance Notes

The mobility action is part of the hot linear-operator path and must be allocation-free.

Future implementations should assume:
- large global blob arrays,
- contiguous spatial storage,
- deterministic ordering when deterministic execution is requested.

This specification intentionally does not require one exact low-level storage trick. What matters is that the mobility action integrates cleanly with the global spatial arrays and matrix-free solver.

## References

- `indexing_and_state.md`
- `array_layout.md`
- `saddle_point_operator.md`
- `free_space_rpy.md`
- `half_space_rpb.md`
- [simulation_builder.md](../interface/simulation_builder.md) — `domain` keyword and `_mobility_for` dispatch table.