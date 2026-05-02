# GMRES Policy for Matrix-Free Solve

## 1. Solver Choice

Use a matrix-free Krylov method for the constrained block system. GMRES is the baseline.

## 2. Package

Use `IterativeSolvers.jl`, which accepts function-based linear operators.

## 3. Determinism Requirements

- Fixed restart size and iteration cap per run configuration.
- Fixed initial guess policy.
- No random perturbations in solver path.

## 4. Preconditioning

Preconditioner is optional and must be represented as an interchangeable action
operator. Any added preconditioner must preserve baseline quantitative validation. Change this is the package admits preconditioning in a better interface.

## Performance

## References

### Specifications

### Theory
