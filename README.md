# Multiblob.jl

Fluid–structure interaction of constrained solids in Stokes flow with a general
multiblob method.

Each body is described by a finite amount of generalised coordinates (its *phase*)
and a motion function, and is discretised with spherical blobs of hydrodynamic
radius $a$. At every time step, the blob forces and the phase velocities are computed from a saddle-point system that couples the bodies' kinematics and hydrodynamic interactions. Each degree of freedom is driven either by a
prescribed phase velocity or by a prescribed generalised force.

**Status:** early development (v0.x).

## Future usage
1. Select the domain (free space, half-space or periodic boundary conditions)
2. Choose the size of the domain
3. Decide the number and type of solids
4. Select initial conditions
5. Select the type of simulation
6. Select the number of blobs per solid
7. Select the mobility solver
8. Select the type of preconditioner for the saddle-point system iterative solver
9. Select the time integration scheme
10. Set time-step size, data output stride and data output fields
11. Run

## What works

- **Bodies:** rigid bodies (including Fibonacci-discretised spheres), bead-spring
  dumbbells with an elastic spring, and cilia with a prescribed Fourier beat
  (Fulford & Blake).
- **Domains:** free space (Rotne–Prager–Yamakawa mobility) and the half-space
  above a no-slip wall (Rotne–Prager–Blake mobility).
- **Prescriptions per degree of freedom:** constant, analytic, or tabulated in
  time or in the body's own phase. The generalised force measured in one run can
  be extracted and replayed in another.
- **Time integration:** explicit Euler and second-order Adams–Bashforth, with
  exponential-map updates of orientations.
- **Output:** one HDF5 run file per run, `simulation.vtkhdf`. ParaView opens it
  directly. Julia, Python and MATLAB read each body's time series by name with
  any HDF5 library, because names, roles, settings and parameters are stored as
  plain values.

## Planned

Composite bodies (a rigid body carrying cilia), a preconditioned Krylov solver,
further cilium beats, periodic domains with the force-coupling method, and GPU
support.

## Installation

Requires Julia 1.11 or later. The package is not registered yet:

```julia
using Pkg
Pkg.add(url = "https://github.com/pzuritas/Multiblob.jl")
```

## Examples

Each directory under [`examples/`](examples/) is a self-contained tutorial with
its own environment:

| Example | What it shows |
|---|---|
| [`dumbbell_relaxation`](examples/dumbbell_relaxation/) | two bead-spring dumbbells relaxing in their own flow, checked against the closed-form relaxation law |
| [`tuning`](examples/tuning/) | measuring the force law that sustains a cilium's beat on a wall, then driving the beat with it |
| [`multi_cilium_io`](examples/multi_cilium_io/) | reading a run with several bodies from Julia, Python and MATLAB, replaying saved states, and viewing it in ParaView |
| [`emergent_cilia`](examples/emergent_cilia/) | three cilia on a wall coordinating into a metachronal wave through the fluid alone |

Run one with

```bash
julia --project=examples/emergent_cilia -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/emergent_cilia examples/emergent_cilia/emergent_cilia.jl
```

## Documentation

The repository is specification-driven:

- [`theory/`](theory/): the mathematical formulation, starting from
  [`theory/constrained_multiblob_method.md`](theory/constrained_multiblob_method.md).
- [`specs/`](specs/): implementation specifications, one per module in
  [`src/`](src/).

## License

MIT; see [LICENSE](LICENSE).

## LLM assistance

This repository was written with assistance of `claude-5-fable`, `claude-5.5-opus`, `claude-4.8-opus`, `claude-4.7-opus`, `claude-5-sonnet` and `claude-4.6-sonnet` in code generation, test generation, design and documentation.
