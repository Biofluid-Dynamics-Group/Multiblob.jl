# Constrained Multiblob Specifications

This directory contains implementation-grade specifications derived from theory notes.
Theory files state mathematics. Specs files translate them into computation.

## Folder Map

- `foundations/`: system handling, units
- `array-layout/`: indexing, state layout.
- `bodies/`: body-specific kinematics and generalized force maps.
- `data-handling/`: specs for I/O
- `mobility/`: free-space mobility kernels and action rules.
- `solver/`: saddle-point block operator and iterative-solver.
- `time/`: time integration.
- `validation/`: quantitative verification and regression criteria.

## Specification structure

Every spec file should have the following structure.

```markdown
# Title

Brief explanation.

## 1. Most important section
## 2. Second-most important section...
...
## N. Final section 

## Performance
Specific decisions made for performant code.

## References
Mentions to other specifications and theory notes.
```
