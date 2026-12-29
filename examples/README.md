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
| [`tuning/`](tuning/) | complete | calibration → emergent round-trip for a Fulford & Blake `Cilium` on a wall; "tune" the beat by recording the generalised force `Q(ψ)` a prescribed phase rate requires, then prescribe `Q(ψ)` and recover the same beat | [`specs/examples/tuning.md`](../specs/examples/tuning.md) |
| [`multi_cilium_io/`](multi_cilium_io/) | complete | getting data out of a many-body run: a row of four driven cilia, read back per body and by name from the run file (also from Python and MATLAB), replayed with `load_frame!`, and rendered in ParaView with each cilium selectable and coloured by its phase | [`specs/examples/multi_cilium_io.md`](../specs/examples/multi_cilium_io.md) |
| [`dumbbell_relaxation/`](dumbbell_relaxation/) | complete | two passive `BeadSpringDumbbell`s relaxing in their self-generated Stokes flow; spring lengths validated against the closed-form isolated-dumbbell ODE, with the residual read as hydrodynamic interaction | [`specs/examples/dumbbell_relaxation.md`](../specs/examples/dumbbell_relaxation.md) |
| [`emergent_cilia/`](emergent_cilia/) | complete | three cilia on a wall, out of phase, each driven by the *same* `Q(ψ)` tuned from one isolated cilium; the phases coordinate into a metachronal wave through hydrodynamics alone, reaching the same state from two different starts | [`specs/examples/emergent_cilia.md`](../specs/examples/emergent_cilia.md) |

More tutorials (Stokes-drag convergence) will land as separate design passes
and slot into this table.

## Running a Tutorial

Each tutorial activates its own environment:

```bash
julia --project=examples/<name> -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/<name> examples/<name>/<name>.jl
```

The script produces its output artefacts under
[`data/examples/<name>/`](../data/). Simulation output is **not** committed —
running the tutorial is what produces it — and the script can be re-rendered
to Markdown via the build helper (see `specs/examples/README.md`
§Performance Notes).

## Adding a New Tutorial

1. Write `specs/examples/<name>.md` first. The spec fixes the section
   outline, expected output, and acceptance criteria.
2. Add the row above and create `examples/<name>/` with its
   `README.md`, `Project.toml`, and `<name>.jl`.
3. Follow the conventions in
   [`specs/examples/README.md`](../specs/examples/README.md).
