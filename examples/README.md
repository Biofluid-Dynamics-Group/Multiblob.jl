# Examples

Worked examples for `Multiblob.jl`. Each example is a
self-contained Literate.jl tutorial in its own subdirectory, with its own
`Project.toml`, demonstrating one user-facing workflow built on the
public API.

The taxonomy, build process, and acceptance criteria for tutorials are
specified in [`specs/examples/README.md`](../specs/examples/README.md).
Tutorials presuppose familiarity with the constrained-multiblob method —
see [`theory/`](../theory/) for the mathematical background.

## Index

| Tutorial | Status | Topic | Spec |
|---|---|---|---|
| [`tuning/`](tuning/) | scaffold only | calibration → emergent round-trip for a `RigidSphere`; "tune" a body by recording the generalised forces a chosen kinematic trajectory requires, then replay them | [`specs/examples/tuning.md`](../specs/examples/tuning.md) |
| [`dumbbell_relaxation/`](dumbbell_relaxation/) | complete | two passive `BeadSpringDumbbell`s relaxing in their self-generated Stokes flow; spring lengths validated against the closed-form isolated-dumbbell ODE, with the residual read as hydrodynamic interaction | [`specs/examples/dumbbell_relaxation.md`](../specs/examples/dumbbell_relaxation.md) |

More tutorials (Stokes-drag convergence, cilia tuning, half-space) will
land as separate design passes and slot into this table.

## Running a Tutorial

Each tutorial activates its own environment:

```bash
julia --project=examples/<name> -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/<name> examples/<name>/<name>.jl
```

The script produces its output artefacts under
[`data/examples/<name>/`](../data/) (committed) and can be re-rendered to
Markdown via the build helper (see `specs/examples/README.md`
§Performance Notes).

## Adding a New Tutorial

1. Write `specs/examples/<name>.md` first. The spec fixes the section
   outline, expected output, and acceptance criteria.
2. Add the row above and create `examples/<name>/` with its
   `README.md`, `Project.toml`, and `<name>.jl`.
3. Follow the conventions in
   [`specs/examples/README.md`](../specs/examples/README.md).
