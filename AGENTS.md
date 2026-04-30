# ConstrainedMultiBlob.jl Agent Instructions

## Architecture & Layout
- **Entrypoint**: `src/ConstrainedMultiBlob.jl` (`module ConstrainedMultiBlob`). Note: `src/` and `test/` are currently empty and require scaffolding.
- **Documentation Split**: `theory/` contains raw mathematical formulations. `specs/` contains implementation-grade computational specifications.
- **Mathematical Fidelity**: Never implement algorithms without a clear reference to a `specs/` document. Leave inline comments referencing specific equation numbers or sections from these documents.

## Code & Performance Conventions
- **Data Structures**: Always use `StructArrays.jl` for collections of physical entities. This ensures OOP readability while achieving Struct-of-Arrays (SoA) memory performance.
- **Performance**: Ensure strict type stability. Do not use abstract types in struct fields, avoid global variables, and preallocate arrays for matrix operations.
- **Style**: Follow the Julia Blue style guide.

## Development Commands
- **Environment**: Always run from the local project environment.
- **Instantiate**: `julia --project -e 'using Pkg; Pkg.instantiate()'`
- **Test**: `julia --project -e 'using Pkg; Pkg.test()'` (If no tests exist, create `test/runtests.jl` first).

## Agent Behavior
- **Skills**: Actively use `julia`, `julia-numerical-computing`, `software-design-philosophy`, and `test-driven-development` skills.
- **Chat**: Use `caveman` skill in "lite" mode for chat responses. Use normal, professional English for code, comments, and documentation.
- **Workflow**: Keep changes incremental. Scaffold minimal modules and tests before implementing large features.