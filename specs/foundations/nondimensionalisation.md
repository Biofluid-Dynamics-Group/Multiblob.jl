# Nondimensionalisation

This specification defines the nondimensional variables used throughout the codebase.

## Purpose

The solver and validation layers should work with a single consistent nondimensional system. This keeps the implementation simpler, reduces ambiguity in tests, and makes physical scaling explicit at the boundaries of the code.

## Core Idea

All internal equations and solver-facing quantities are written in nondimensional form. Dimensional quantities may appear at user-facing boundaries, but once data enter the computational core they are converted to the fixed nondimensional system defined here.

After this conversion, the hats are dropped in implementation-facing specifications.

## Chosen Scales

The nondimensionalization is fixed by the following scales:

- length scale: blob hydrodynamic radius $a$,
- dynamic viscosity scale: $\mu$,
- time scale: user-chosen timescale $T$.

From these, the derived scales are:

- velocity scale:

$$
U_0 = \frac{a}{T},
$$

- force scale:

$$
F_0 = \frac{\mu a^2}{T},
$$

- torque scale:

$$
\tau_0 = \frac{\mu a^3}{T},
$$

- pressure scale:

$$
p_0 = \frac{\mu}{T}.
$$

These scale choices are part of the project design and must remain consistent across implementation and validation.

## Nondimensional Variables

For spatial position $\boldsymbol{x}$, time $t$, velocity $\boldsymbol{u}$, and blob force $\boldsymbol{\lambda}$, the nondimensional variables are:

$$
\hat{\boldsymbol{x}} = \frac{\boldsymbol{x}}{a},
\qquad
\hat{t} = \frac{t}{T},
\qquad
\hat{\boldsymbol{u}} = \frac{\boldsymbol{u}}{U_0},
\qquad
\hat{\boldsymbol{\lambda}} = \frac{\boldsymbol{\lambda}}{F_0}.
$$

All implementation-level equations are expressed in these nondimensional variables.

## Boundary Rule

The boundary between dimensional and nondimensional data must be explicit.

### Inside the computational core
All quantities are nondimensional.

This includes:
- body state used by the solver,
- blob geometry used by the mobility action,
- generalised forces,
- phase velocities,
- timestep size used in integration.

### At external boundaries
Dimensional quantities may be accepted or produced, but conversion must happen explicitly at the boundary layer.

This includes:
- user input adapters,
- dimensional output/export adapters,
- dimensional post-processing scripts.

## Validation Rule

Validation tests should compare nondimensional quantities unless the purpose of the test is explicitly dimensional post-processing. This keeps validation tied directly to the equations actually solved by the code.

## Performance Notes

Nondimensionalisation is a conceptual and correctness layer, not a runtime bottleneck. The main performance requirement is simply to avoid repeated unnecessary dimensional-to-nondimensional conversion inside hot loops. Conversion should happen once at setup or at well-defined I/O boundaries.

## References

- `free_space_rpy.md`
- `simulation_loop.md`
- `stokes_drag_benchmarks.md`