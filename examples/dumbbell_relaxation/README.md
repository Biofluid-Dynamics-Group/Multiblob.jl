# Tutorial: Dumbbell Relaxation

Two bead-spring dumbbells — one stretched, one compressed — relax in their
self-generated Stokes flow. The tutorial builds a fully passive multi-body
simulation (motion driven entirely by each body's elastic energy), reads the
spring-length time series back from `simulation.vtkhdf`, and validates it against
the closed-form isolated-dumbbell relaxation ODE; the residual deviation is
the hydrodynamic interaction between the two bodies.

## Prerequisites

The tutorial assumes familiarity with the constrained multiblob method.
Recommended reading:

- [`theory/dynamical-bodies/bead_spring_dumbbell.md`](../../theory/dynamical-bodies/bead_spring_dumbbell.md)
  — phase variables, elastic force, and the §7 relaxation ODE.
- [`specs/bodies/bead_spring_dumbbell.md`](../../specs/bodies/bead_spring_dumbbell.md)
  — the body contract.
- [`specs/interface/simulation_builder.md`](../../specs/interface/simulation_builder.md)
  — the grouped-builder API.

## Running

```bash
julia --project=examples/dumbbell_relaxation -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/dumbbell_relaxation examples/dumbbell_relaxation/dumbbell_relaxation.jl
```

The script writes every artefact under
[`data/examples/dumbbell_relaxation/`](../../data/examples/dumbbell_relaxation/).

## Specification

The full spec — physical setup, section outline, expected output artefacts,
and acceptance criteria — is in
[`specs/examples/dumbbell_relaxation.md`](../../specs/examples/dumbbell_relaxation.md).
