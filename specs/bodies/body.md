# Core Body Abstractions

To ensure extensibility across different types of bodies while adhering to high-performance layouts like those required by `StructArrays.jl`, we define a core abstract type hierarchy. These abstract types act as the foundation for dynamics.

## Abstract Type Hierarchy

```julia
# Base abstract type for all bodies
abstract type AbstractBody end

# Phase Variables (State)
abstract type AbstractBodyPhase end

# Kinematics
abstract type AbstractBodyPhaseVelocity end

# Dynamics (Forces and Torques)
abstract type AbstractBodyGeneralisedForce end
```
