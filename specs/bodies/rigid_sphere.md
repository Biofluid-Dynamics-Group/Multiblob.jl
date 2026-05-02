# Discretised Sphere Specification

A specific implementation of `RigidBody` representing a sphere. This document details how a sphere of radius $a$ is represented as a collection of $N$ material points.

## 1. Discretisation Method

To approximate the uniform surface density of a sphere, we will use a **Fibonacci lattice**. This provides an approximately uniform distribution of $N$ points on the sphere surface.

The algorithm to generate $N$ points $(x_i, y_i, z_i)$ for $i=0,\dots,N-1$:
1. $z_i = 1 - \frac{2i}{N - 1}$
2. $r_i = \sqrt{1 - z_i^2}$
3. $\theta_i = 2\pi \cdot i \cdot \Phi^{-1}$, where $\Phi = \frac{1+\sqrt{5}}{2}$ is the golden ratio.
4. $x_i = r_i \cos(\theta_i)$
5. $y_i = r_i \sin(\theta_i)$

These coordinates are then scaled by the sphere radius $a$.

## 2. API Function

Provide a helper function `discretise_sphere_fibonacci` to easily instantiate a `RigidBody` representing a sphere.

```julia
"""
    discretise_sphere_fibonacci(radius::T, n_blobs::Int) -> RigidBody{T}

Generate a `RigidBody` representing a sphere of given `radius` with `n_blobs` evenly spaced on its surface using a Fibonacci lattice.
Initialised at the origin with an identity quaternion.
"""
function discretise_sphere_fibonnaci(radius::T, n_blobs::Int)::RigidBody{T} where {T <: AbstractFloat}
    # Implementation using Fibonacci lattice formula ...
end
```
