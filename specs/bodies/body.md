# Abstract Body Interface

The simulation consists of a collection of interacting bodies. This document defines the `AbstractBody` interface that all concrete body types must implement.

## 1. Type Hierarchy

All bodies must subtype `AbstractBody`:

```julia
abstract type AbstractBody end
```

## 2. Core Responsibilities

A body encapsulates:
- Its internal state (e.g., position, orientation, or internal degrees of freedom).
- A collection of "blobs" (discretisation points) that interact hydrodynamically with the fluid.
- The kinematic map $\mathbf{K}$ relating the body's phase velocities $\dot{\boldsymbol{\psi}}$ to the blob velocities $\mathbf{v}$.
- The adjoint map $\mathbf{K}^T$ relating the blob forces $\mathbf{\Lambda}$ to the body's generalized forces $\mathbf{Q}$.

## 3. Required Methods

To integrate seamlessly with the matrix-free solver and the global state arrays, every concrete type `T <: AbstractBody` must implement the following API:

- `num_blobs(body::T)::Int`: Returns the number of discretisation blobs $N_b$ belonging to the body.
- `num_dofs(body::T)::Int`: Returns the dimension $d_\psi$ of the phase space for the body (e.g., 6 for a rigid body in 3D).
- `communicate_blob_positions!(X, body::T, blob_indices)`: Given the current state of the body, populate the spatial positions of its blobs into the global array `X` at the specified `blob_indices`.
- `kinematic_action!(v, body::T, blob_indices, ψ_dot, dof_indices)`: Computes the contribution to the blob velocities $\mathbf{v}$ from the body's phase velocities $\dot{\boldsymbol{\psi}}$, i.e., applies the block of $\mathbf{K}$.
- `adjoint_kinematic_action!(Q, body::T, dof_indices, Λ, blob_indices)`: Computes the contribution to the generalized forces $\mathbf{Q}$ from the blob forces $\mathbf{\Lambda}$, i.e., applies the block of $\mathbf{K}^T$.

## 4. State Management

The internal state $\boldsymbol{\psi}$ of a body is not modified during the linear solve. It is updated only during the time integration step.
