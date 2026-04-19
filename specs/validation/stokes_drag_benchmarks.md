# Quantitative Validation: Stokes Drag and Rigid Motion

## Priority

Physical fidelity is the primary acceptance criterion for v0.

## Benchmark A: Translating Sphere Equivalent

Construct a rigid multiblob body approximating a sphere-like object and apply a
generalized force corresponding to pure translation.

Compare predicted translational speed against Stokes drag relation in nondimensional
form.

## Benchmark B: Rotational Drag

Apply pure generalized torque and compare predicted angular velocity against rotational
drag scaling for a sphere-equivalent body.

## Error Metrics

- Relative error in translational mobility coefficient.
- Relative error in rotational mobility coefficient.
- Convergence trend versus blob count refinement.
- Constrained-system residual at each time step.

## Acceptance Gates

- Quantitative error thresholds are required for merge acceptance.
- Runtime optimization work cannot relax fidelity thresholds.

## Deterministic Reproducibility

Benchmark runs must be reproducible under fixed solver and timestep settings, subject to
documented floating-point tolerances.
