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

Provide a helper function `discretise_sphere` to easily instantiate a `RigidBody` representing a sphere.

```julia
"""
    discretise_sphere(radius::Float64, n_blobs::Int) -> RigidBody

Generate a `RigidBody` representing a sphere of given `radius` with `n_blobs` evenly spaced on its surface using a Fibonacci lattice.
Initialised at the origin with an identity quaternion.
"""
function discretise_sphere(radius::Float64, n_blobs::Int)::RigidBody
    # Implementation using Fibonacci lattice formula ...
end
```

## 3. Physical Parameters

In this simulation, the `RigidBody` represents a macro-particle. The individual discretisation points ("blobs") also have a hydrodynamic radius $a_{blob}$ associated with them for the RPY interaction. This parameter is typically handled at the Mobility level, but it is standard practice to choose an effective blob radius such that the total surface area of the blobs roughly matches the true surface area of the sphere, or to match the translational Stokes drag coefficient empirically.
