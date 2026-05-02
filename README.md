# Fluid-structure interaction of constrained solids in Stokes flow

This repository hosts code that uses the multiblob method to discretise objects submerged in a Stokesian fluid. For details of the method, see the `theory/constrained_multiblob_method.md` file.

## Usage
1. Select the domain (free space, half-space or periodic boundary conditions)
2. Choose the size of the domain
3. Decide the number and type of solids
4. Select initial conditions
5. Select the type of simulation
6. Select the number of blobs per solid
7. Select the mobility solver
8. Select the time integration scheme

## Repository structure

This repository follows specifications that are documented in Markdown because of the complexity of the method. This allows for performance checks, LLM-assisted refactoring and debugging and direct reference to mathematical theory.

- `theory/`: Mathematical theory behind the concepts introduced and used in the code.
- `specs/`: Computational specifications for the code.
- `src/`: Source code
- `test/`: Tests

## Conventions

Throughout documentation, $\boldsymbol{}$ is used for vector and tensors in the mathematical sense. $\mathbf{}$ is used for vector arrays and matrices (in general, computational implementations).