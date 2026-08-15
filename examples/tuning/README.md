# Tutorial: Tuning the Fulford & Blake beat

This tutorial tunes a **cilium** — a prescribed-shape filament attached to a
wall, whose body-frame shape is the Fulford & Blake beat. A first (*calibration*)
simulation drives the beat at a constant phase rate and records the generalised
force `Q(ψ)` that sustains it; a second (*emergent*) simulation prescribes
`Q(ψ)` and recovers the same beat. The recovered `Q(ψ)` is the intrinsic driving
law of the cilium — the law a whole carpet of cilia would each read at its own
phase.

It shows the workflow, plots the driving force over the phase, visualises the
beating cilium, and validates that the calibration and emergent runs match.

## Prerequisites

The tutorial assumes familiarity with the constrained multiblob method and the
Fourier-beat cilium. Recommended reading:

- [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
  — the beat, attachment, kinematics, and tuning.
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
[`data/examples/tuning/`](../../data/examples/tuning/): the `calibration/` and
`emergent/` run directories and three figures (`driving_force.png`,
`beating_cilium.png`, `equivalence.png`).

## Specification

The full spec — physical setup, section outline, required API surface, expected
output artefacts, and acceptance criteria — is in
[`specs/examples/tuning.md`](../../specs/examples/tuning.md).
