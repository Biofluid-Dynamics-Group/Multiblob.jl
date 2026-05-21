# Data

Produced data from tutorials and (later) other authored runs. All
contents are committed to the repository so that a fresh clone can open
the figures and the XDMF files in ParaView without first re-running any
simulation.

## Layout

```
data/
└── examples/
    └── <tutorial>/
        ├── <simulation>/
        │   ├── simulation.h5      # HDF5 — blob positions, generalised forces, ...
        │   ├── simulation.xmf     # XDMF descriptor; open in ParaView
        │   ├── metadata.toml      # run start, host, parameters, integrator, mobility
        │   └── summary.toml       # totals/averages, written on writer close
        ├── prescriptions_measured/
        │   └── body_<i>.h5        # if the tutorial calls extract_prescriptions
        └── figures/
            ├── <figure>.png       # tutorial-produced plots (Makie.jl)
            └── paraview/          # ParaView screenshots, if any
```

Each simulation lives in its own directory. The per-simulation file set
(`simulation.h5`, `simulation.xmf`, `metadata.toml`, `summary.toml`) is
the standard output of `run!` — see
[`specs/interface/simulation_builder.md`](../specs/interface/simulation_builder.md)
§Output Directory Layout and
[`specs/data-handling/io.md`](../specs/data-handling/io.md) §Output
Configuration. Tutorials do not invent a new sidecar format; they adopt
the existing one.

## Commit Policy

Every artefact under `data/examples/` is committed, including HDF5
binaries. This is a deliberate trade-off:

- **Pro:** the rendered tutorial is immediately useful on a fresh clone
  (figures and ParaView visualisations are right there), and diffs catch
  unintended output drift.
- **Con:** repo size grows with the collection. Tutorials must run at a
  small problem size to keep this bounded.

Each `simulation.h5` should stay ≪ 1 MB. The full `data/examples/` tree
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
