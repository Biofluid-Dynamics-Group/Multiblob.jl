# GMRES Policy for Matrix-Free Solve

## Solver Choice

Use a matrix-free Krylov method for the constrained block system. GMRES is the baseline.

## Package

Use `IterativeSolvers.jl`, which accepts function-based linear operators.

## Determinism Requirements

- Fixed restart size and iteration cap per run configuration.
- Fixed initial guess policy.
- No random perturbations in solver path.

## Preconditioning

Preconditioner is optional and must be represented as an interchangeable action
operator. Any added preconditioner must preserve baseline quantitative validation. Change this is the package admits preconditioning in a better interface.
