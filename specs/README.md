# Constrained Multiblob Specifications

This directory contains implementation-oriented specifications for the constrained multiblob solver. The theory notes define the mathematics. These specifications define the computational structure used to implement that mathematics clearly, correctly, and efficiently.

## Purpose

The repository solves hydrodynamic interaction problems in which bodies are represented by blobs and coupled through a saddle-point system. The implementation must support:

- efficient global iterative solves,
- body-centered physical modeling,
- deterministic indexing,
- future extension to additional body types and mobility backends.

The specifications are written for both human readers and code-generation tools. Their goal is to make future implementations easy to understand, easy to extend, and hard to misinterpret.

## Core Design

The architecture separates **physical meaning** from **runtime storage**.

- Bodies own physical state, reference geometry, and local kinematic structure. In mathematical terms, they own the material configuration variables.
- The simulation owns the large contiguous arrays used by the solver. Its owns the spatial configuration variables.
- Each body or atomic component operates on a fixed contiguous range inside those global arrays.

## Folder Map

- `foundations/`: units, conventions, and shared architectural rules.
- `array-layout/`: global ordering, indexing, and runtime array layout.
- `bodies/`: body interfaces and concrete body models.
- `mobility/`: mobility interfaces and kernel specifications.
- `solver/`: matrix-free saddle-point operator and iterative-solver policy.
- `time/`: time integration.
- `data-handling/`: I/O and exported data layout.
- `validation/`: verification and regression criteria.

## How to Read These Specifications

The recommended reading order is:

1. indexing and state layout,
2. array layout,
3. body interface,
4. mobility interface,
5. saddle-point operator,
6. simulation loop,
7. concrete body and mobility models.

The early files define the shared vocabulary and the ownership model used everywhere else.

## Specification Style

Each specification should read in a similar flow:

1. **Purpose** — what the module is for.
2. **Core idea** — the main abstraction or rule.
3. **Data and ownership** — what is stored, and where.
4. **Required interface or invariants** — what future implementations must preserve.
5. **Performance notes** — what matters for efficient code.
6. **References** — links to related specs and theory notes.

Specifications should be precise about interfaces and invariants, but should avoid unnecessary commitment to one incidental implementation detail unless it is required for correctness or performance.