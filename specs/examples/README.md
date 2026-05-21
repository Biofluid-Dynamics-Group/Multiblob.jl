# Examples

This directory specifies the worked-example collection that ships with
the repository. Each example is a Literate.jl tutorial under
[`examples/<name>/`](../../examples/) plus its produced output artefacts
under [`data/examples/<name>/`](../../data/). The collection grows by
adding one tutorial at a time; new tutorials slot into the taxonomy this
file fixes.

## Purpose

The test suite covers correctness; the spec tree covers contracts. Neither
shows a user how to drive the package end-to-end. The example collection
fills that gap: each tutorial is a self-contained, executable, prose-led
walkthrough that demonstrates one workflow built on the public API in
[`src/ConstrainedMultiblob.jl`](../../src/ConstrainedMultiblob.jl).

The collection takes its organisational cue from the FEniCSx tutorial: a
small set of progressively richer worked problems, each its own
directory, each focused on a single workflow story.

## Core Idea

A tutorial is a triple:

1. A Literate.jl source `examples/<name>/<name>.jl` — plain Julia plus
   `#`-prefixed prose, Blue-style 92-col, runs to completion at a
   committed-data-friendly problem size.
2. A tutorial-local `examples/<name>/Project.toml` pinning
   [`ConstrainedMultiblob`](../../Project.toml) via `dev` plus the
   tutorial's own dependencies (Literate.jl, plotting backends, etc.).
   Heavy tutorial-only deps stay out of the top-level `Project.toml`'s
   `[extras]` / `[targets.test]`.
3. A produced-data tree `data/examples/<name>/<simulation>/...` holding
   every artefact the tutorial generates: HDF5, XDMF, `metadata.toml`,
   `summary.toml`, prescription records, and figures.

Source lives under `examples/`; produced data lives under `data/`. The
split mirrors the project-wide separation of *physical meaning* from
*runtime storage* — see [`specs/README.md`](../README.md) §Core Design.

## Data and Ownership

### Source tree

```
examples/
├── README.md                  # FEniCSx-style index table
└── <name>/
    ├── README.md              # one-paragraph overview, prerequisites,
    │                          #   pointer to specs/examples/<name>.md
    ├── Project.toml           # tutorial-local env (dev ConstrainedMultiblob)
    └── <name>.jl              # Literate.jl source
```

### Output tree

```
data/
├── README.md                  # naming + sidecar conventions
└── examples/
    └── <name>/
        ├── <simulation_1>/    # one directory per simulation in the tutorial
        │   ├── simulation.h5
        │   ├── simulation.xmf
        │   ├── metadata.toml
        │   └── summary.toml
        ├── <simulation_2>/
        │   └── ...
        ├── prescriptions_measured/   # if extract_prescriptions is used
        │   └── body_<i>.h5
        └── figures/
            ├── <figure>.png
            └── paraview/             # ParaView screenshots, if any
```

The per-simulation `simulation.h5` / `simulation.xmf` / `metadata.toml` /
`summary.toml` layout is the standard output of `run!` — see
[`data-handling/io.md`](../data-handling/io.md) §Output Configuration and
[`interface/simulation_builder.md`](../interface/simulation_builder.md)
§Output Directory Layout. The tutorial does not invent a new sidecar
format; it adopts the existing one.

### Commit policy

Every artefact in `data/examples/<name>/` is committed to the repository,
including HDF5 binaries. This makes the rendered tutorial immediately
useful (a fresh clone can open the figures and the `.xmf` in ParaView
without running anything) and lets diffs catch unintended output drift.

The cost of this policy is repo size. Every tutorial **must** therefore
run at a small problem size: target each `simulation.h5` ≪ 1 MB, with the
combined `data/examples/` tree ≪ 10 MB. Tutorials whose physics demands
a larger problem belong in a separate repository — they are not part of
this collection.

## Required Conventions

A new tutorial is accepted into the collection only if it satisfies:

1. **Spec first.** A `specs/examples/<name>.md` exists, written before
   any code under `examples/<name>/`. It states the physical setup, the
   section outline of the literate script, the expected output
   artefacts, and the acceptance criteria.
2. **Single workflow story.** A tutorial covers one user-facing
   workflow. Branching narratives (e.g. "calibration *or* a passive
   sweep") split into separate tutorials.
3. **Self-contained env.** The tutorial's `Project.toml` lists every
   dep it needs. Running the tutorial requires only
   `julia --project=examples/<name>`. The repo-root `Project.toml` is
   not touched by a tutorial.
4. **Presupposes method knowledge.** Tutorials are not primers; they
   point at [`theory/`](../../theory/) and the relevant `specs/` for
   background and stay focused on the workflow.
5. **Plot-led demonstration.** Where a tutorial shows physical
   equivalence or convergence, the demonstration is a committed figure,
   not a `@test`. Test-suite regressions live in `test/`.
6. **Smoke-tested.** Each tutorial is exercised by the test suite for
   non-throwing completion at its documented problem size. Physics
   assertions stay in dedicated `test/test_<topic>.jl` files.
7. **Output budget respected.** Each `simulation.h5` ≪ 1 MB; the full
   `data/examples/<name>/` tree well under the per-collection budget
   above.

## Performance Notes

The build helper invoked by the developer is one Julia process per
tutorial: it activates `examples/<name>/Project.toml`, runs the literate
source to completion (this also produces the committed output artefacts),
then runs `Literate.markdown(...)` to emit the rendered tutorial into a
gitignored `build/examples/<name>/`. Documenter.jl consumption is
deferred (see the design pass that fixed this taxonomy); the same emitted
Markdown will plug into a Documenter build when one lands.

Headless-friendly plotting backends (e.g. `CairoMakie` rather than
`GLMakie`) are preferred so the same tutorial runs identically in CI and
on a developer's machine.

## References

- [`specs/README.md`](../README.md) — spec-tree conventions and the
  *physical vs runtime* design rule the source/output split reflects.
- [`data-handling/io.md`](../data-handling/io.md) — the HDF5 + XDMF +
  `metadata.toml` + `summary.toml` output contract tutorials consume.
- [`data-handling/prescriptions.md`](../data-handling/prescriptions.md)
  §Storage Format, §Reaction-Force Recovery — prescription file layout
  and the `extract_prescriptions` workflow the `tuning/` tutorial
  exercises.
- [`interface/simulation_builder.md`](../interface/simulation_builder.md)
  — grouped-builder API tutorials walk through.
- [`tuning.md`](tuning.md) — the first tutorial spec; canonical template
  for new tutorials.
