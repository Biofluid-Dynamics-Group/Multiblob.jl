# Tutorial: Model Tuning

Calibration → emergent round-trip for a single `RigidSphere`. A
calibration run prescribes phase velocities and records the generalised
forces $\mathbf{Q}(t)$ the constraint solver needs to realise them. An
emergent run then prescribes those recorded forces and reproduces the
same trajectory. The recorded forces are the "tuned" forcing function
for the body.

## Status

Scaffold only. The literate script, output data, and figures land in
sub-passes B–D against [`specs/examples/tuning.md`](../../specs/examples/tuning.md)
§Sub-Passes.

## Prerequisites

The tutorial assumes familiarity with the constrained-multiblob method.
Recommended reading:

- [`theory/`](../../theory/) — mathematical formulation.
- [`specs/data-handling/prescriptions.md`](../../specs/data-handling/prescriptions.md)
  §Reaction-Force Recovery — the round-trip primitive.
- [`specs/interface/simulation_builder.md`](../../specs/interface/simulation_builder.md)
  — the grouped-builder API.

## Running

Once sub-passes B–D have shipped:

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
