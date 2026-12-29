# Tutorial: Multi-cilium I/O and visualisation

This tutorial is about **getting data out** of a simulation with many bodies.
It runs a row of four cilia on a wall, each started a quarter-cycle behind its
neighbour so the row sweeps as a travelling wave, then shows what the run file
holds and how to read it: per body and by name, by replaying saved states, from
other languages, and in ParaView with each cilium selectable and coloured by
its phase.

The cilia are *driven*, not emergent — every phase advances at a prescribed
rate, so the initial offsets are simply carried along. That is deliberate: the
subject is the I/O layer, and a prescribed beat gives a closed-form answer to
check the readers against. Emergent metachronal coordination is the subject of
[`emergent_cilia/`](../emergent_cilia/).

## Prerequisites

- [`specs/data-handling/io.md`](../../specs/data-handling/io.md) — the run
  file, its Julia layer (`blob_series`, `load_frame!`), and the ParaView
  workflow.
- [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
  — the beat and its attachment.
- [`specs/interface/simulation_builder.md`](../../specs/interface/simulation_builder.md)
  — the grouped-builder API.

## Running

```bash
julia --project=examples/multi_cilium_io -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/multi_cilium_io examples/multi_cilium_io/multi_cilium_io.jl
```

Runs in well under a minute. Output lands in
`data/examples/multi_cilium_io/`, which is not committed — running the
tutorial is what produces it.

## What it produces

| Artefact | What it is |
|---|---|
| `row/simulation.vtkhdf` | the run file: 32 blobs; a frame per step, a blob frame every fifth step and at the end |
| `figures/travelling_wave.png` | per-cilium phase and replayed tip height against time |
| `figures/row_snapshot.png` | the four filaments in the beat plane at one blob frame |
| `figures/read_and_plot_python.png` | each cilium's phase and stored tip height, read by `read_and_plot.py` |
| `figures/read_and_plot_matlab.png` | the same, read by `read_and_plot.m` |

The tutorial asserts that each phase series matches `ψᵢ(t) = ψᵢ(0) + ω t` to
`1e-8`, and that the tips recomputed by replaying each frame's state equal the
stored blob positions exactly at every blob frame, so a broken read path fails
the run rather than producing a plausible-looking plot.

## From Python and MATLAB

`read_and_plot.py` and `read_and_plot.m` read the run file without Julia. Each
prints what every body is, checks that the cilia stay a quarter-cycle apart,
and plots each cilium's phase and tip height. Run the tutorial first, then, from
the repository root:

```bash
python -m pip install h5py numpy matplotlib
python examples/multi_cilium_io/read_and_plot.py
```

```matlab
run('examples/multi_cilium_io/read_and_plot.m')
```

## In ParaView

Open `row/simulation.vtkhdf`. The whole time series is in that one file — no
descriptor, no per-frame files.

- **Mask by cilium.** `Threshold` on `body_index`, lower and upper both set to
  the cilium you want (`1`–`4`, in the order the bodies were passed to
  `PhysicsConfig`).
- **Blobs at their true size.** Representation `Point Gaussian`,
  `Gaussian Radius = 1`, `Shader Preset = Sphere`.
- **Colour by phase.** `phase` is each blob's cilium phase, wrapped to
  `[0, 2π)`; use a cyclic colour map.
- **Colour by the flow.** `velocities` and `forces` are point vectors.

ParaView on Windows cannot open an HDF5 file on a WSL path; it fails with a
`REQUEST_DATA_OBJECT` error that looks like a malformed file. Copy the run
directory to a Windows disk first.

## Specification

[`specs/examples/multi_cilium_io.md`](../../specs/examples/multi_cilium_io.md).
