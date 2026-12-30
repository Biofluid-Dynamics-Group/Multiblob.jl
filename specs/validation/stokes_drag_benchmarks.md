# Quantitative Validation: Stokes Drag and Rigid Motion

This specification defines the baseline quantitative validation tests for rigid-body motion in the constrained multiblob solver.

## Purpose

The goal of these benchmarks is to verify that the code reproduces known rigid-body mobility behavior in simple settings before more complicated models are added. These tests act as correctness gates for future implementation changes.

## Core Idea

A rigid multiblob body approximating a sphere is placed in a simple free-space setting. The solver is then asked to recover motion under prescribed generalised force or prescribed generalised torque. The measured response is compared against the expected Stokes-law scaling for translation and rotation. The purpose is not exact geometric perfection, but consistent convergence and physically correct behavior.

## Benchmark A: Translational Drag

Construct a rigid multiblob approximation of a sphere-equivalent body and prescribe pure translational generalised force. The solver should recover a translational velocity consistent with the expected free-space drag scaling. The main quantity of interest is the translational mobility coefficient.

### Measured quantity

The phase of a rigid body, like this rigid sphere, has a translational velocity $\boldsymbol{v}$. This, the one associated with the body, should match the expected theoretical Stokes drag velocity with an equivalent force. The validation should ignore blob data.

### Acceptance criteria

The benchmark must report:

- relative error in translational mobility,
- solver residual at convergence,
- convergence trend with blob refinement.

## Benchmark B: Rotational Drag

Construct the same rigid multiblob sphere-equivalent body and prescribe pure generalised torque. The solver should recover an angular velocity consistent with the expected free-space rotational drag scaling. The main quantity of interest is the rotational mobility coefficient.

### Measured quantity

The phase of a rigid body, like this rigid sphere, has an angular velocity $\boldsymbol{\omega}$. This, the one associated with the body, should match the expected theoretical Stokes drag angular with an equivalent torque. The validation should ignore blob data.

### Acceptance criteria

The benchmark must report:

- relative error in rotational mobility,
- solver residual at convergence,
- convergence trend with blob refinement.

## Reproducibility

Benchmark runs must be reproducible under fixed:

- geometry,
- timestep settings if time stepping is involved,
- solver tolerance,
- initial guess policy,
- deterministic execution settings.

Floating-point tolerances should be documented as part of the benchmark configuration.

## Merge-Gate Role

These benchmarks are part of quantitative validation.

Changes to:
- solver implementation,
- mobility action,
- indexing,
- body kinematics,
- time integration,

must not degrade the agreed validation thresholds without explicit justification. Performance optimization does not relax correctness requirements.

## Performance Notes

Validation runs are not the main hot path, but they should still reuse the normal solver pipeline and data structures rather than using a separate special-case implementation. This keeps the benchmarks representative of actual code behavior.

## References

- `rigid_body.md`
- `rigid_sphere.md`
- `free_space_rpy.md`
- `saddle_point_solver.md`