# GMRES Policy for Matrix-Free Solve

## Solver Choice

Use a matrix-free Krylov method for the constrained block system. GMRES is the baseline
solver for v0.

## Package Direction

Use a Julia iterative-solver package that accepts function-based linear operators and
custom vector storage. Final package choice is implementation detail as long as API
supports deterministic matrix-free actions.

## Residual Definition

For current iterate $\mathbf{z}_k = (\mathbf{\Lambda}_k,\dot{\boldsymbol{\psi}}_k)$ and
right-hand side $\mathbf{b}$:

$$
\mathbf{r}_k = \mathbf{b} - \mathcal{A}\mathbf{z}_k,
\quad
\rho_k = \frac{\|\mathbf{r}_k\|_2}{\|\mathbf{b}\|_2}.
$$

Stop when $\rho_k \le \varepsilon_{\text{rel}}$ or $\|\mathbf{r}_k\|_2 \le
\varepsilon_{\text{abs}}$.

## Determinism Requirements

- Fixed restart size and iteration cap per run configuration.
- Fixed initial guess policy.
- No random perturbations in solver path.

## Preconditioning

Preconditioner is optional in v0 and must be represented as an interchangeable action
operator. Any added preconditioner must preserve baseline quantitative validation.
