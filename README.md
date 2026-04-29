# Fluid-structure interaction of constrained solids in Stokes flow

This repository hosts code that uses the multiblob method to discretise objects submerged in a Stokesian fluid. For details of the method, see the `theory/constrained_multiblob_method.md` file.

## Setup
1. Select the domain (free space, half-space or periodic boundary conditions)
2. Choose the size of the domain
3. Decide the number and type of solids
4. Select initial conditions
5. Select the type of simulation
6. Select the number of blobs per solid
7. Select the mobility solver
8. Select the time integration scheme

## Main solver
In the prescribed forces case, at each time-step, the simulation reduces to a linear system of the form
$$
  \begin{pmatrix}
    \mathbf{M}(\mathbf{\psi}) & -\mathbf{K}(\mathbf{\psi}) \\
    -\mathbf{K}^T(\mathbf{\psi}) & \mathbf{0}
  \end{pmatrix} \begin{pmatrix}
    \mathbf{\Lambda} \\
    \dot{\mathbf{\psi}}
  \end{pmatrix} =
  \begin{pmatrix}
    \mathbf{0} \\
    -\mathbf{Q}(\mathbf{\psi})
  \end{pmatrix}
$$
where $\mathbf{M}$ is the mobility matrix of the collection of blobs, $\mathbf{K}$ is the system's kinematic matrix, $\mathbf{\Lambda}$ is the collection of forces on the blobs, $\mathbf{\psi}$ is the collection of the system's phase and $\mathbf{Q}$ is the collection of generalised forces on the constrained solids.

The linear system to find the forces and phase velocities $(\mathbf{\Lambda}, \dot{\mathbf{\psi}})$ is solved using GMRES, where the action of the mobility matrix is computed according to the chosen mobility solver, and the action of the kinematic matrix is computed explicity. The system is then marched forward in time using a multi-step explicit method to infer the values of the phase variables $\mathbf{\psi}$ in the next timestep.
