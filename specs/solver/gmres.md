# GMRES Policy

This specification defines the solver policy for the matrix-free constrained system.

## Purpose

The constrained multiblob problem is solved by repeated application of a matrix-free saddle-point operator. This specification defines how the project uses a Krylov subspace solver to solve that system without assembling a dense matrix.

The goal is to reuse an established solver implementation rather than implement a custom GMRES algorithm inside the project.

## Core Idea

The baseline solver is GMRES applied to the packed saddle-point system.

The unknown vector is

$$
\begin{pmatrix}
\mathbf{\Lambda} \\
\dot{\mathbf{\psi}}_u
\end{pmatrix},
$$

where:

- $\mathbf{\Lambda}$ is the global blob-force vector,
- $\dot{\mathbf{\psi}}_u$ is the packed vector of unknown phase velocities.

The operator is matrix-free, so the solver interacts with it only through linear-operator actions.

## Solver Backend

The reference implementation uses `IterativeSolvers.jl`. This is an explicit project choice. `IterativeSolvers.jl` already provides Krylov subspace solvers with a standard linear-operator interface.

## Required Operator Interface

To work with `IterativeSolvers.jl`, the saddle-point operator must support the standard linear-operator behavior expected by the package.

In particular, the operator must provide:

- its size,
- its element type,
- a matrix-free multiplication action.

Conceptually, this means the solver can call the operator as though it were a matrix, even though no dense matrix is assembled.

## Inputs and Outputs

The GMRES call takes:

- the matrix-free saddle-point operator,
- the packed right-hand side,
- an initial guess,
- solver policy parameters such as tolerance and iteration limits.

It returns:

- the packed solution vector,
- convergence information exposed through the solver interface.

The packed solution contains:

- the global blob-force block,
- the packed unknown phase-velocity block.

## Initial Guess Policy

The initial guess policy must be explicit.

A valid implementation may use:

- a zero initial guess,
- a warm start from the previous timestep,
- another deterministic policy.

The chosen policy must be documented and used consistently.

Warm starts are encouraged when they improve convergence and remain easy to reason about.

## Convergence Policy

The solve must use explicit and deterministic stopping criteria.

At minimum, the implementation must define:

- the residual norm used by the solver policy,
- the tolerance,
- the maximum iteration count,
- the restart length if restarted GMRES is used.

These settings are part of simulation policy and must not be hidden.

## Preconditioning

Preconditioning is optional.

If used, it should integrate through the interfaces supported by `IterativeSolvers.jl` and remain compatible with the packed saddle-point solve layout.

This specification does not commit the project to one preconditioner design, but it reserves that extension point.

## Determinism

When deterministic execution is requested, the GMRES solve must be reproducible under fixed:

- operator implementation,
- right-hand side,
- initial guess policy,
- tolerance,
- restart policy,
- iteration limits.

Since GMRES is delegated to `IterativeSolvers.jl`, deterministic behavior also depends on the determinism of the operator application and any optional preconditioner.

## Performance Notes

The expensive work in the solve is the repeated matrix-free operator application, not the GMRES algorithm itself.

The project should therefore focus its performance effort on:

- allocation-free operator application,
- allocation-free mobility action,
- reuse of packed global solve vectors,
- reuse of solver workspace where possible.

## References

- `saddle_point_operator.md`
- `simulation_loop.md`
- `stokes_drag_benchmarks.md`