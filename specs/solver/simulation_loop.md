# Simulation Loop and System Orchestration

This document defines the top-level simulation loop. It orchestrates the mixed saddle-point problem by assembling the right-hand side, invoking the iterative solver, recovering reaction forces, and integrating the system forward in time.

## 1. The Objective

At each time step $t$, the system resolves the hydrodynamic coupling between all bodies to compute:
1. **Unknown Phase Velocities ($\dot{\mathbf{\psi}}_u$)**: For degrees of freedom (DOFs) with prescribed applied forces (set $u$).
2. **Unknown Generalised Forces ($\mathbf{Q}_k$)**: Reaction forces required to sustain the motion for DOFs with prescribed kinematics (set $k$).
3. **Blob Forces ($\mathbf{\Lambda}$)**: The local hydrodynamic forces on every discretisation point.

## 2. Timestep Pipeline

The main simulation step executes in three consecutive phases.

### Phase 1: The Implicit Solve (Finding $\dot{\mathbf{\psi}}_u$ and $\mathbf{\Lambda}$)

The system solves the mixed saddle-point formulation using `IterativeSolvers.jl` (GMRES) acting on the `SaddlePointOperator`.

1. **Assemble Right-Hand Side (RHS):**
   Construct the known RHS vector $b = \begin{pmatrix} \mathbf{K}_k \dot{\mathbf{\psi}}_k \\ -\mathbf{Q}_u \end{pmatrix}$.
   - Iterate through all bodies.
   - Extract known prescribed velocities $\dot{\mathbf{\psi}}_k$ and apply the kinematic action $\mathbf{K}_k \dot{\mathbf{\psi}}_k$ to find the prescribed spatial blob velocities.
   - Extract known prescribed generalised forces $\mathbf{Q}_u$ and stack them negatively.
2. **Solve:**
   Execute `gmres!(x, A, b)` where $A$ is the `SaddlePointOperator` and $x = [\mathbf{\Lambda}, \dot{\mathbf{\psi}}_u]$.
   - This iterative process calculates the unknown phase velocities and individual blob forces simultaneously via the matrix-free mobility map.

### Phase 2: Adjoint Recovery (Finding $\mathbf{Q}_k$)

With the converged blob forces $\mathbf{\Lambda}(t)$ extracted from $x$, determine the reaction generalized forces for the constrained DOFs.
- For each body, evaluate the full adjoint kinematic action via `adjoint_kinematic_action!`: $\mathbf{Q} = \mathbf{K}^T \mathbf{\Lambda}(t)$.
- Extract and output the entries corresponding to the known velocity components (set $k$) to yield $\mathbf{Q}_k(t)$. This represents the force/torque acting against the prescribed kinematics.

### Phase 3: Time Integration (Advancing to $t + \Delta t$)

Update the solid body geometries based on the resolved kinematics.
- Reconstruct the complete phase velocity vector $\dot{\mathbf{\psi}}(t)$ by combining the newly solved $\dot{\mathbf{\psi}}_u(t)$ with the fixed $\dot{\mathbf{\psi}}_k(t)$.
- Pass $\dot{\mathbf{\psi}}(t)$ to the configured time stepper (e.g., Explicit Euler) to update positions and orientations:
  $\mathbf{\psi}(t + \Delta t) \leftarrow \text{Step}(\mathbf{\psi}(t), \dot{\mathbf{\psi}}(t))$.
- Update the global spatial blob positions $\mathbf{X}(t + \Delta t)$ by triggering `communicate_blob_positions!` on all bodies.
- Rebuild/Update the `SaddlePointOperator` with the new instantaneous geometry $\mathbf{x}(t + \Delta t)$ for the subsequent iteration.

## Performance


## References

### Specifications

### Theory
