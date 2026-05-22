# Tutorial: Model Tuning

This tutorial shows how one might tune a model. That is, set a reference simulation with
prescribed dynamics (phase velocities), extract the generalised forces that would drive
those dynamics, and then use those forces as the data for an emergent simulation.

It shows the workflow, plus some validation that the simulations actually match if you
use the same initial conditions on both.

## Prerequisites

The tutorial assumes familiarity with the constrained multiblob method.
Recommended reading:

- [`theory/`](../../theory/) — mathematical formulation.
- [`specs/data-handling/prescriptions.md`](../../specs/data-handling/prescriptions.md)
  §Reaction-Force Recovery — the round-trip primitive.
- [`specs/interface/simulation_builder.md`](../../specs/interface/simulation_builder.md)
  — the grouped-builder API.

## Running

```bash
julia --project=examples/tuning -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/tuning examples/tuning/tuning.jl
```

The script writes every artefact under
[`data/examples/tuning/`](../../data/examples/tuning/).

## Specification

The full spec — physical setup, section outline, required API surface,
expected output artefacts, acceptance criteria, and sub-pass slicing —
is in [`specs/examples/tuning.md`](../../specs/examples/tuning.md).
