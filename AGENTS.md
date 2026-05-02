# ConstrainedMultiBlob.jl Agent Instructions

## Architecture & Layout
- **Entrypoint**: `README.md` provides overview. `theory/constrained_multiblob_method.md` provides key mathematical language.
- **Documentation Split**: `theory/` contains raw mathematical formulations. `specs/` contains implementation-grade computational specifications.
- **Mathematical Fidelity**: Never implement algorithms without a clear reference to a `specs/` document. Leave inline comments referencing specific equation numbers or sections from these documents. Throughout documentation, $\boldsymbol{v}$ is used for vector and tensors in the mathematical sense. $\mathbf{v}$ is used for vector arrays and matrices (in general, computational implementations).

## Code & Performance Conventions
- **Data Structures**: Always use `StructArrays.jl` for collections of physical entities. This ensures OOP readability while achieving Struct-of-Arrays (SoA) memory performance.
- **Performance**: Ensure strict type stability. Do not use abstract types in struct fields, avoid global variables, and preallocate arrays for matrix operations. Matrix multiplication and linear transformations should be defined as the action on a vector where possible.
- **Style**: Follow the Julia Blue style guide.

## Development Commands
- **Environment**: Always run from the local project environment.
- **Start Julia in the environment**: `julia --project`
- **Test**: `using Pkg; Pkg.test()` (If no tests exist, create `test/runtests.jl` first).

## Agent Behavior
- **Chat**: Use `caveman` skill in "lite" mode for chat responses. Use normal, professional English for code, comments, and documentation.
- **Skills**: Actively use `software-design-philosophy` when discussing any spec or code decision. Use `julia` and `julia-numerical-computing` and `test-driven-development` when writing any code.
- **Workflow**: Keep changes incremental. Scaffold minimal modules and tests before implementing large features. Double-check consistency after writing.