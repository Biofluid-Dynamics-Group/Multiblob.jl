# Constrained MultiBlob Specifications

This directory contains implementation-grade specifications derived from theory notes.
Theory files state mathematical models. Specs files translate them into computational
contracts, dimensions, invariants, and acceptance criteria.

## Scope of v0

- Domain: free-space only.
- Mobility: Rotne-Prager-Yamakawa (RPY), matrix-free action.
- Bodies: rigid body with prescribed generalized force in material coordinates.
- Body hierarchy: atomic and composite bodies are both first-class.
- Time stepping: fixed-step Adams-Bashforth 4.
- Data layout: kernel-first SoA field arrays with StructArrays adapter at interfaces.
- Priority order: physical fidelity, runtime, extensibility.

## Folder Map

- `foundations/`: units, indexing, state layout.
- `bodies/`: body-specific kinematics and generalized force maps.
- `mobility/`: free-space mobility kernels and action rules.
- `solver/`: constrained block operator and iterative-solver contracts.
- `time/`: time integration contracts.
- `validation/`: quantitative verification and regression criteria.
- `extensibility/`: interfaces for adding new body and mobility models.

## Theory Inputs Expected

The following theory tracks are expected to provide canonical equations and conventions:

- `theory/constrained_multiblob_method.md`
- `theory/mobility/` (RPY and free-space assumptions)
- `theory/quaternions/` (material/spatial convention and update map)
- `theory/time-integration/` (AB4 rationale and stability region assumptions)

## Milestone Timeline (Specs -> Code)

1. Freeze foundation specs and notation contracts.
2. Freeze rigid-body material/spatial kinematics spec.
3. Freeze free-space RPY action and block-operator spec.
4. Freeze GMRES and AB4 policy specs.
5. Freeze validation spec against Stokes drag law.
6. Implement from specs with tests-first workflow.
