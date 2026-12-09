# Tutorial: Emergent coordination of three cilia on a plane

Three cilia stand side by side on a no-slip wall, half a filament length apart.
They start out of phase. Each is driven by the **same** scalar law `Q(ψ)`,
tuned once from a single isolated cilium, and each reads that law at its own
phase — so the only thing connecting them is the fluid.

That is enough. The phases evolve, and the row settles into a metachronal wave
with a neighbour lag of about `0.23` of a cycle. It settles into the *same*
wave from two different starting configurations, approached from opposite
sides, so the coordinated state is selected by the dynamics rather than imposed.

The contrast is [`multi_cilium_io/`](../multi_cilium_io/), where four cilia also
sweep as a travelling wave — but there every phase rate is prescribed, so the
offsets are simply carried along. Here they are solved for.

## Prerequisites

- [`theory/cilia/fourier_beat_cilium.md`](../../theory/cilia/fourier_beat_cilium.md)
  §6 — the driving law `Q(ψ)` and the shared-law assumption for `M` cilia.
- [`tuning/`](../tuning/) — the single-cilium calibration → emergent loop this
  builds on.
- [`specs/data-handling/io.md`](../../specs/data-handling/io.md) §Colouring —
  the `blob_phase` point array.

## Running

```bash
julia --project=examples/emergent_cilia -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/emergent_cilia examples/emergent_cilia/emergent_cilia.jl
```

About ten seconds of solve — one calibration period plus two 60-period runs —
and well under a minute in total. Output lands in
`data/examples/emergent_cilia/`, which is not committed; running the tutorial
is what produces it.

## What it produces

| Artefact | What it is |
|---|---|
| `calibration/` | one cilium at prescribed `ψ̇ = ω`, and the measured `Q(ψ)` under `prescriptions_measured/` |
| `emergent_splay/simulation.vtkhdf` | three cilia from `(0, 2π/3, 4π/3)`, 24 blobs × 901 frames — the ParaView subject |
| `emergent_offset/simulation.vtkhdf` | the same row from `(0, 0.9, 1.6)` |
| `figures/phase_differences.png` | both runs' phase differences against time, with the settled band shaded |
| `figures/phase_plane.png` | both trajectories spiralling onto the same region of the phase-difference plane |
| `figures/coordination_snapshots.png` | the row in the beat plane, first frame and last |

Measured outcome: the splay run starts at `(Δψ₂₁, Δψ₃₁)/2π = (0.333, 0.667)`
and the offset run at `(0.143, 0.255)`; both settle at `(0.227, 0.396)`,
agreeing to about `0.001` of a cycle. Once coordinated, the row also runs about
`0.7%` slow against an isolated cilium (`0.993 ω`) — the extra viscous load of
the neighbours, which survives time-step refinement.

## In ParaView

Open `emergent_splay/simulation.vtkhdf`. The whole time series is in that one
file.

- **Blobs at their true size.** `Glyph` with `Glyph Type = Sphere`,
  `Radius = 1`, `Scale Array = No scale array`, `Scale Factor = 1`. All four
  are non-default and all four matter — ParaView's sphere source defaults to
  radius `0.5` and picks a Scale Factor from the data bounds.
- **Colour by phase.** Colour by `blob_phase`, rescaled to `[0, 2π]`, with a
  **cyclic** colourmap (ParaView ships `hsv`; for publication import Crameri's
  `vikO`). A sequential map puts a false discontinuity at the wrap. This is
  what turns the movie into the result: three colours drifting apart and
  together early on, then holding a fixed stagger.
- **Mask by cilium.** `Threshold` on `body_id`, lower and upper both set to the
  cilium you want (`1`–`3`, in the order they were passed to `PhysicsConfig`).

The wall has **no geometry in the store**: `HalfSpace()` is a domain selector,
and the no-slip plane enters through the RPB image system without ever being
discretised. Add it by hand as `Sources → Plane`, Surface representation, grey,
opacity around `0.4`. The tutorial prints extents sized to the run; from the
reference run they are

| property | value |
|---|---|
| Origin | `(-15.6, -5.0, 0.0)` |
| Point1 | `(18.9, -5.0, 0.0)` |
| Point2 | `(-15.6, 25.0, 0.0)` |

If ParaView fails to open the file with a `REQUEST_DATA_OBJECT` error, the run
is on a network or WSL path: copy it to a local disk first. That error is HDF5
file locking, not a malformed file.

## Specification

[`specs/examples/emergent_cilia.md`](../../specs/examples/emergent_cilia.md).
The physics regression is
[`test/test_emergent_cilia_coupling.jl`](../../test/test_emergent_cilia_coupling.jl).
