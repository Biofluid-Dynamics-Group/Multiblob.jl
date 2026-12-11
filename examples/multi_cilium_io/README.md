# Tutorial: Multi-cilium I/O and visualisation

This tutorial is about **getting data out** of a simulation with many bodies.
It runs a row of four cilia on a wall, each started a quarter-cycle behind its
neighbour so the row sweeps as a travelling wave, then shows the two things you
do with the result: read it back per body for analysis, and open it in ParaView
with each cilium individually selectable.

The cilia are *driven*, not emergent — every phase advances at a prescribed
rate, so the initial offsets are simply carried along. That is deliberate: the
subject is the I/O layer, and a prescribed beat gives a closed-form answer to
check the readers against. Emergent metachronal coordination is the subject of
[`emergent_cilia/`](../emergent_cilia/).

## Prerequisites

- [`specs/data-handling/io.md`](../../specs/data-handling/io.md) — the store,
  the per-body index map, the reader API, and the ParaView workflow.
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
| `row/simulation.vtkhdf` | the canonical store: 32 blobs × 62 frames, every field but `blob_phase` |
| `row/simulation.h5` | the `export_hdf5` plain-array copy, `(3, 32, 62)` per blob field |
| `figures/travelling_wave.png` | per-cilium phase and tip height against time |
| `figures/row_snapshot.png` | the four filaments in the beat plane at one instant |

The tutorial asserts that each recovered phase series matches
`ψᵢ(t) = ψᵢ(0) + ω t` to `1e-8`, so a broken read path fails the run rather
than producing a plausible-looking plot.

## In ParaView

Open `row/simulation.vtkhdf`. The whole time series is in that one file — no
descriptor, no per-frame files.

- **Mask by cilium.** `Threshold` on `body_id`, lower and upper both set to the
  cilium you want (`1`–`4`, in the order the bodies were passed to
  `PhysicsConfig`).
- **Blobs at their true size.** `Glyph` with `Glyph Type = Sphere`,
  `Radius = 1`, `Scale Array = No scale array`, `Scale Factor = 1`. All four
  are non-default and all four matter — ParaView's sphere source defaults to
  radius `0.5` and picks a Scale Factor from the data bounds.
- **Colour by the flow.** `blob_velocities` and `blob_forces` are point
  vectors.

If ParaView fails to open the file with a `REQUEST_DATA_OBJECT` error, the run
is on a network or WSL path: copy it to a local disk. That error is HDF5 file
locking, not a malformed file.

## Specification

[`specs/examples/multi_cilium_io.md`](../../specs/examples/multi_cilium_io.md).
