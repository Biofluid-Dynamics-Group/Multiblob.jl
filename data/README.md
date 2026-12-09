# Data

Produced data from tutorials and (later) other authored runs.

**Simulation output here is not committed; figures are.** Output is regenerated
by running the tutorial that produces it — see [Regeneration policy](#regeneration-policy).

## Layout

```
data/
└── examples/
    └── <tutorial>/
        ├── <simulation>/
        │   ├── simulation.vtkhdf  # canonical store; open this in ParaView
        │   ├── metadata.toml      # run start, host, parameters, integrator, mobility
        │   ├── summary.toml       # totals/averages, written at the end of run!
        │   └── prescriptions/     # per-body prescription record, one file per body
        ├── prescriptions_measured/
        │   └── body_<i>.h5        # if the tutorial calls extract_prescriptions
        └── figures/
            ├── <figure>.png       # tutorial-produced plots (Makie.jl)
            └── paraview/          # ParaView screenshots, if any
```

Each simulation lives in its own directory. The per-simulation file set
(`simulation.vtkhdf`, `metadata.toml`, `summary.toml`, `prescriptions/`) is
the standard output of `run!` — see
[`specs/interface/simulation_builder.md`](../specs/interface/simulation_builder.md)
§Output Directory Layout and
[`specs/data-handling/io.md`](../specs/data-handling/io.md) §Output
Configuration. Tutorials do not invent a new sidecar format; they adopt
the existing one.

## Regeneration Policy

Simulation output under `data/examples/` is **not** committed: `.gitignore`
excludes `*.vtkhdf`, `*.h5`, and the retired `*.vtp` / `*.xmf` / `*.pvd`
formats. A fresh clone therefore arrives without run data, and a tutorial's
artefacts appear once you run it:

```bash
julia --project=examples/<name> examples/<name>/<name>.jl
```

Tutorials must stay small enough that regenerating them is quick — seconds to
a minute, not hours — since that is now the only way to obtain their output.

Figures (`.png`) are not excluded and may be committed, so the rendered
tutorial still reads correctly without a local run.

Each `simulation.vtkhdf` should stay ≪ 1 MB. The full `data/examples/` tree
should stay well under 10 MB. Tutorials whose physics demands more do
not belong in this collection — they go in a separate repository. The
constraint is fixed in
[`specs/examples/README.md`](../specs/examples/README.md) §Commit Policy.

## Authoring a Tutorial

The taxonomy, the source/output split, the per-tutorial environment, and
the acceptance criteria for adding a new tutorial are specified in
[`specs/examples/README.md`](../specs/examples/README.md). Source goes
under [`examples/<name>/`](../examples/); produced output lands here
under `data/examples/<name>/`.

## Out of Scope for This Folder

`data/` is for produced artefacts of authored examples only. It is not a
dumping ground for ad-hoc experiment output, scratch HDF5 files, or
externally sourced datasets. The `output_directory` argument of
[`IOConfig`](../specs/data-handling/io.md) takes an absolute path; user
experiments should write outside the repository.
