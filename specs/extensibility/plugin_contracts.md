# Extensibility Contracts

## Design Goal

The architecture must allow new body models and new mobility models without changing the
constrained-solver core.

## Body Model Contract

Any body type must provide:

- State representation in material and spatial coordinates.
- Composite decomposition metadata (atomic body is a one-component composite).
- Component-level phase dimensions and blob ranges.
- Kinematic action $\mathbf{K}\dot{\boldsymbol{\psi}}$.
- Adjoint action $\mathbf{K}^T\mathbf{\Lambda}$.
- Material-to-spatial generalized-force mapping where needed.
- Geometry update map from phase state to blob positions.

## Mobility Model Contract

Any mobility type must provide:

- Action $\mathbf{v}=\mathbf{M}\mathbf{\Lambda}$ on global blob force vectors.
- Symmetry and positive-definiteness assumptions for validation.
- Deterministic accumulation policy.

## Solver Core Contract

The constrained operator and iterative solve pipeline can only depend on abstract action
interfaces, not concrete body or mobility implementations.

The solver core consumes only global vectors plus immutable indexing metadata and never
branches on specific body classes.

## Backward-Compatibility Rule

Adding a new body or mobility implementation must not require edits to existing model
implementations. Changes should be additive through interface conformance.

## Test Obligation for New Plugins

Each new plugin must include:

- Contract conformance tests.
- Adjoint consistency tests where applicable.
- One quantitative physics benchmark tied to theory documentation.
