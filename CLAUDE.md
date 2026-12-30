# CLAUDE.md

Guidance for AI coding agents (Claude Code and others) working in this repository.

## Project

Multiblob.jl implements a method for simulation of fluid–structure interaction with constrained solids in Stokes flow.

Entry points for orientation:

- [README.md](README.md) — package overview.
- [theory/constrained_multiblob_method.md](theory/constrained_multiblob_method.md) — core mathematical language.
- [src/Multiblob.jl](src/Multiblob.jl) — public API surface.

## Development commands

- Start REPL: `julia --project`
- Run all tests: `julia --project -e 'using Pkg; Pkg.test()'`
- Run a single test file in the REPL: `include("test/test_orientation.jl")` (each file activates its own test set; `runtests.jl` is just an aggregator).
- Run an example: `julia --project=examples/<name> -e 'using Pkg; Pkg.instantiate()'`, then `julia --project=examples/<name> examples/<name>/<name>.jl`. `test/Project.toml` and every example environment find the package in this checkout through `[sources]`, which needs Julia ≥ 1.11.

## Documentation as source of truth

This repository is *spec-driven*. Three documentation tiers exist and they are not redundant:

- [theory/](theory/) — raw mathematical formulations (PDEs, quaternion calculus, saddle-point system, time integration). Cited by equation number.
- [specs/](specs/) — implementation-grade computational specifications. Each module under `src/` has a corresponding spec under `specs/` (e.g. [src/utils/orientation.jl](src/utils/orientation.jl) ↔ [specs/foundations/orientation.md](specs/foundations/orientation.md), [src/bodies/body.jl](src/bodies/body.jl) ↔ [specs/bodies/body.md](specs/bodies/body.md)).
- [src/](src/) — code. Implementations must reference a `specs/` document; inline comments should cite specific equation numbers from `theory/` or sections from `specs/`.

Do not implement an algorithm without locating its spec first. If a spec does not exist for what you are about to write, that is the gap to address before coding.

Recommended reading order before touching unfamiliar code:
`specs/array-layout/indexing_and_state.md` → `specs/array-layout/array_layout.md` → `specs/solver/simulation_loop.md` → `specs/solver/saddle_point_operator.md` → `specs/bodies/body.md` → `specs/mobility/abstract_mobility.md` → concrete body/mobility specs.

## Architecture

The central architectural rule is the **separation of physical meaning from runtime storage**:

- **Bodies** (subtypes of `AbstractBody`) own *material* configuration: reference geometry, local kinematic structure, prescribed data, per-body state. They expose a fixed interface — see [specs/bodies/body.md](specs/bodies/body.md) and [src/bodies/body.jl](src/bodies/body.jl) for the full set of required methods.
- **The simulation** owns the large contiguous global arrays consumed by the solver (*spatial* configuration). Each body or atomic component operates on a fixed contiguous range inside those global arrays — indexing is deterministic, not negotiated at runtime.
- **Mobility operators** (`AbstractMobility`, e.g. `RPYMobility`) act matrix-free on blob force vectors.
- **The grand kinematic matrix** (`GrandKinematicMatrix`) stores, once per step, how the unknown phase velocities move the blobs: one dense block per body.
- **The saddle-point system** (`saddle_point_system`, `SystemWorkspace`) couples that matrix with the mobility into a single matrix-free operator solved iteratively.
- **Time integration** (`AbstractTimeIntegrator`, e.g. `ExplicitEulerIntegrator`) advances body state via `step!` using the phase velocity solution.

## Style

- Use [Blue style](https://github.com/JuliaDiff/BlueStyle): 92-character line
  limit, 4-space indent, trailing commas on multi-line collections and calls.
- When a function call or signature would exceed 92 characters, wrap it using
  the **first** of these stages that fits. Do not skip stages.

  **Stage 0** — fits under 92 characters; do not wrap:
```julia
  func(arg1, arg2; kw1 = 1, kw2 = 2)
```

  **Stage 1** — all arguments on one wrapped line:
```julia
  func(
      arg1, arg2; kw1 = 1, kw2 = 2,
  )
```

  **Stage 2** — positional and keyword arguments on separate lines:
```julia
  func(
      arg1, arg2;
      kw1 = 1, kw2 = 2,
  )
```

  **Stage 3** — one argument per line:
```julia
  func(
      arg1,
      arg2;
      kw1 = 1,
      kw2 = 2,
  )
```

  The opening parenthesis stays on the original line. The closing parenthesis
  sits on its own line at the call's indent. The same staging applies to
  function definitions.

## Conventions

Project-specific conventions not obvious from the code alone:

- **Type stability is strict**: no abstract types in struct fields; no global variables.
- **Allocation tests measure inside a function**, e.g. `count_bytes() = @allocated f(x)`, never with `@allocated` directly at `@testset` scope. Julia 1.11 (the CI floor) charges the boxing of a returned value there.
- **No-allocation linear algebra**: matrix multiplications and linear transformations should be written as the action on a vector (in-place into a preallocated output) where useful.
- **Notation in docs/specs**: `$\boldsymbol{v}$` for mathematical vectors/tensors; `$\mathbf{v}$` for computational vector arrays/matrices. Maintain this distinction in spec writing.
- **Quaternion construction**: `Orientation(q0, qv)` normalizes; `orientation_from_unit_quaternion(q0, qv)` does not. Prefer the latter inside hot paths (exp map, quaternion products) where unit norm is already guaranteed — see [src/utils/orientation.jl](src/utils/orientation.jl).

## Implementation workflow

- Keep changes incremental. Scaffold a minimal module + tests before fleshing out a large feature.
- After writing, double-check that the implementation is consistent with its spec and theory references.
- If aiding in the development of this repository, disclose it in the README by adding the name of your model to the LLM disclosure section.