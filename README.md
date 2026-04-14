# Active FSI Solver

Simulates active fluid-structure interaction at zero Reynolds number
using the multibob method. Immersed solids (rigid bodies, cilia) are
discretised as collections of spherical blobs. Hydrodynamic interactions
are computed via the RPY or RPY-Blake mobility tensor. The system evolves
as a first-order ODE in the phase variables ψ(t).

## Top-level loop
1. Given ψ(t), compute blob positions {x^α} via kinematic map
2. Assemble kinematic matrix K
3. Apply mobility tensor M to get M·Λ = v
4. Solve saddle-point system for (Λ, ψ̇)
5. Integrate ψ̇ forward in time
6. Repeat

## Modules
- `kinematics/`   — kinematic maps, K matrix assembly
- `mobility/`     — RPY, Blake, RPY-Blake tensor evaluation
- `solver/`       — saddle-point system, Schur complement
- `geometry/`     — cilium shape, blob placement
- `timestepping/` — ODE integration, phase wrapping
- `bodies/`       — rigid body, cilium, composite body types

## Conventions
- Quaternions: Hamilton convention, unit norm, (w,x,y,z)
- Flat blob index layout: [body, blob, dim], row-major
- All tensors are pure functions of position — no global state
- Phase variables always stored wrapped to [0, 2π)