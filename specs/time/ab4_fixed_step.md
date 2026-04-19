# Fixed-Step Adams-Bashforth 4 Contract

## Scope

Time advancement is explicit, fixed-step, and multi-step with Adams-Bashforth 4 (AB4).

## Update Rule

For phase state $\boldsymbol{\psi}$ and phase-rate function
$\mathbf{f}(t_n,\boldsymbol{\psi}_n)=\dot{\boldsymbol{\psi}}_n$ obtained from the
constrained solve:

$$
\boldsymbol{\psi}_{n+1} = \boldsymbol{\psi}_n + \frac{\Delta t}{24}
\left(55\mathbf{f}_n - 59\mathbf{f}_{n-1} + 37\mathbf{f}_{n-2} - 9\mathbf{f}_{n-3}\right).
$$

## Startup Policy

AB4 requires three startup steps. Startup integrator must be explicitly documented and
deterministic.

Chosen startup method for v0: classical RK4 for the first three steps, then switch to
AB4.

Justification:

- Physical fidelity is the top priority and RK4 startup preserves fourth-order accuracy
  quality of the trajectory history used by AB4.
- RK4 startup has predictable deterministic behavior and no extra model assumptions.
- Startup overhead is bounded to three steps and is acceptable relative to long-run
  simulation horizons.

## Quaternion Handling

Quaternion update details depend on `theory/quaternions/` convention.
After each accepted step, quaternion normalization is mandatory.

## Fidelity Monitoring

- Track quantitative drift in rigid-body orientation against reference solutions.
- Track sensitivity to step size through controlled refinement studies.
