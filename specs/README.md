# Constrained Multiblob Specifications

This directory contains implementation-grade specifications derived from theory notes.
Theory files state mathematics. Specs files translate them into computation.

## Folder Map

- `foundations/`: units, indexing, state layout.
- `bodies/`: body-specific kinematics and generalized force maps.
- `data-handling/`: specs for I/O
- `mobility/`: free-space mobility kernels and action rules.
- `solver/`: constrained block operator and iterative-solver.
- `time/`: time integration.
- `validation/`: quantitative verification and regression criteria.
- `extensibility/`: interfaces for adding new body and mobility models.
