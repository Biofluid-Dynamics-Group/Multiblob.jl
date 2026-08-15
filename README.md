# Fluid-structure interaction of constrained solids in Stokes flow

This repository hosts code that uses the multiblob method to discretise objects submerged in a Stokesian fluid. For details of the method, see the `theory/constrained_multiblob_method.md` file.

## Future usage
1. Select the domain (free space, half-space or periodic boundary conditions)
2. Choose the size of the domain
3. Decide the number and type of solids
4. Select initial conditions
5. Select the type of simulation
6. Select the number of blobs per solid
7. Select the mobility solver
8. Select the type of preconditioner for the saddle-point system iterative solver
9. Select the time integration scheme
10. Set time-step size, data output stride and data output fields
11. Run

## Repository structure

This repository follows specifications that are documented in Markdown because of the complexity of the method. This allows for performance checks, LLM-assisted refactoring and debugging and direct reference to mathematical theory.

- `theory/`: Mathematical theory behind the concepts introduced and used in the code.
- `specs/`: Computational specifications for the code.
- `src/`: Source code
- `test/`: Tests

## LLM assistance

This repository was written with assistance of `claude-5-fable`, `claude-4.8-opus`, `claude-4.7-opus`, `claude-5-sonnet` and `claude-4.6-sonnet` in code generation, test generation, design and documentation.