# Saddle-Point Solver

This specification defines how the saddle-point system is solved once per
timestep: the method, when it stops, what it starts from, and what happens when
it fails.

## The System

$$
\mathbf{A}\mathbf{x} = \mathbf{b},
\qquad
\mathbf{A} = \begin{pmatrix} \mathbf{M} & -\mathbf{K}_u \\ -\mathbf{K}_u^\top & \mathbf{0} \end{pmatrix},
\quad
\mathbf{x} = \begin{pmatrix} \mathbf{\Lambda} \\ \dot{\boldsymbol{\psi}}_u \end{pmatrix},
\quad
\mathbf{b} = \begin{pmatrix} \mathbf{K}_k \dot{\boldsymbol{\psi}}_k \\ -\mathbf{Q}_u \end{pmatrix}
$$

(theory/saddle-point/resistance_mobility.md §3). The solver sees $\mathbf{A}$
only through its product with a vector
([saddle_point_operator.md](saddle_point_operator.md)), its size and its element
type.

## Method

The system is solved with an iterative method from
[Krylov.jl](https://github.com/JuliaSmoothOptimizers/Krylov.jl). The project does
not write its own Krylov methods.

`SaddlePointSolver` (`src/solver/saddle_point_solver.jl`) holds the settings and
Krylov.jl's storage, built once per simulation. Nothing else in the package calls
Krylov.jl, and no other specification or code depends on which method is used.

The method is at present GMRES with restarts, without a preconditioner.

## Settings

They are the fields of `SolverConfig`
([simulation_builder.md](../interface/simulation_builder.md) §SolverConfig), and
there is no other place to give them: `advance_timestep!` and `run!` accept no
solver keywords, so a script and its run file cannot disagree.

| Setting | Meaning |
|---|---|
| `relative_tolerance` | $\varepsilon_r$ in §Stopping Rule |
| `absolute_tolerance` | $\varepsilon_a$ in §Stopping Rule |
| `max_iterations` | iterations per solve, over all restarts |
| `restart` | for methods that store their past vectors, such as GMRES: how many they store, and the iterations after which they start again |

## Stopping Rule

With $\mathbf{x}_0$ the starting guess, a solve has converged when

$$
\|\mathbf{b} - \mathbf{A}\mathbf{x}\|_2
\le \varepsilon_a + \varepsilon_r \|\mathbf{b} - \mathbf{A}\mathbf{x}_0\|_2.
$$

This is Krylov.jl's own rule; the two settings are its `atol` and `rtol`.

- **The relative tolerance** says how far a solve must bring its residual down
  from where it started. A better guess gives a more accurate solution, not fewer
  iterations.
- **The absolute tolerance** is a residual that is small enough in itself. A guess
  that already meets it costs no iterations.

The relative tolerance alone can ask for a residual below round-off. The solve
then reports a failure although its solution is accurate. An absolute tolerance
prevents this. It happens in two cases:

- *Nothing changes from one step to the next.* The previous solution leaves a
  small residual, and every step has to reduce it further. *Measured:* two spheres
  of 42 blobs, nearly touching and not moving, missed $\varepsilon_r = 10^{-10}$ in
  14 of 16 solves, with residuals below $10^{-10} \|\mathbf{b}\|$ throughout.
- *The relative tolerance is itself close to round-off.* *Measured:* a relaxing
  dumbbell with $\varepsilon_r = 10^{-12}$ missed it in 43 of 452 solves, with
  residuals below $10^{-14}$.

The residual norm is the one the method updates as it iterates. For GMRES it
equals the norm of $\mathbf{b} - \mathbf{A}\mathbf{x}$ up to round-off and is
computed afresh at every restart.

The residual mixes blob velocities (upper rows) with generalised forces (lower
rows), so the blob velocities can be less accurate than the tolerance. *Measured:*
first solves with $\varepsilon_r = 10^{-6}$ were off by up to $5 \times 10^{-5}$,
relatively (cilia, close spheres and dumbbells).

## Starting Guess

The solution of the previous solve, which `solve_vector` still holds. The first
solve starts from zero.

## Failure

A solve that ends without meeting the stopping rule — the iteration limit, a
breakdown, or a residual that is not a number — is reported and the run
continues with the $\mathbf{x}$ it reached:

- a warning at every such solve, with the simulation time, the residual reached,
  its ratio to the starting residual, the tolerances and the number of iterations;
- `solver_converged = false` in the step's record, and the count
  `unconverged_steps` in the run summary ([logging.md](logging.md));
- the count per frame in `diagnostics/unconverged_steps` of the run file
  ([io.md](../data-handling/io.md) §Diagnostics).

The priming solve of `run!` belongs to no step, so it warns but is not counted.

## Performance Notes

- One GMRES solve costs one product with $\mathbf{A}$ per iteration, one for the
  starting residual and one per restart. The mobility dominates each product.
- GMRES stores `restart` vectors of length $3N + d_u$ and combines them all at
  every iteration.
- A solve allocates nothing: the storage is reused, and the history of residuals
  grows only until it has held the longest solve.

## References

- [saddle_point_operator.md](saddle_point_operator.md)
- [simulation_loop.md](simulation_loop.md) §4
- [logging.md](logging.md)
