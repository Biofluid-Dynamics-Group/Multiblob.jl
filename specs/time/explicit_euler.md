# Explicit Euler Time Integration

This document defines the Explicit Euler method for integrating the kinematics of a rigid body, specifically translating the body's spatial position and rotating its quaternion orientation.

## 1. Kinematic ODEs

The state $\boldsymbol{\psi}$ of a rigid body comprises its spatial position $\boldsymbol{x}_0 \in \mathbb{R}^3$ and its orientation quaternion $\boldsymbol{q} \in \mathbb{H}_1$.

The phase velocity $\dot{\boldsymbol{\psi}}$ comprises the translational velocity $\boldsymbol{v}_0$ and the spatial angular velocity $\boldsymbol{\omega}$.

The governing ODEs are:
1. $\frac{d\boldsymbol{x}_0}{dt} = \boldsymbol{v}_0$
2. $\frac{d\boldsymbol{q}}{dt} = \frac{1}{2} \boldsymbol{\omega} \otimes \boldsymbol{q}$

## 2. Explicit Euler Update Scheme

Given a timestep $\Delta t$, the state is updated from time $t_j$ to $t_{j+1} = t_j + \Delta t$:

### 2.1 Translational Position

The update for the position is straightforward Euler integration:
$$ \boldsymbol{x}_0^{j+1} = \boldsymbol{x}_0^j + \Delta t \boldsymbol{v}_0^j $$

### 2.2 Quaternion Orientation

To preserve the unit norm constraint ($\|\boldsymbol{q}\| = 1$), the quaternion is integrated using the Lie-group exponential map.

1. Compute the angular increment vector (Lie algebra element):
   $$ \boldsymbol{u}^j = \Delta t \boldsymbol{\omega}^j $$

2. Compute the exponential map of the increment vector:
   $$ \Delta \boldsymbol{q} = \text{exp}(\boldsymbol{u}^j) $$
   where $\text{exp}(\boldsymbol{u}) = \left(\cos\frac{\|\boldsymbol{u}\|}{2}, \sin\frac{\|\boldsymbol{u}\|}{2} \frac{\boldsymbol{u}}{\|\boldsymbol{u}\|}\right)$.
   *Note: For small $\|\boldsymbol{u}\|$, Taylor expansion should be used to avoid division by zero.*

3. Update the quaternion via right multiplication (active rotation):
   $$ \boldsymbol{q}^{j+1} = \Delta \boldsymbol{q} \bullet \boldsymbol{q}^j $$

## 3. Implementation Details

A function `step!(body::AbstractBody, ψ_dot, dt::Float64)` must implement these updates.

```julia
function step!(body::RigidBody, v0::SVector{3}, ω::SVector{3}, dt::Float64)
    # 1. Translation
    body.position += v0 * dt
    
    # 2. Rotation
    u = ω * dt
    norm_u = norm(u)
    
    if norm_u < 1e-12
        Δq = Quaternion(1.0, 0.0, 0.0, 0.0) # Identity
    else
        half_norm = norm_u / 2
        s, c = sincos(half_norm)
        axis = u / norm_u
        v = s * axis
        Δq = Quaternion(c, v[1], v[2], v[3])
    end
    
    body.orientation = Δq * body.orientation
    
    # Optional: Re-normalize q to prevent precision drift over many steps
    body.orientation = normalize(body.orientation)
end
```

## 4. Re-centring

As discussed in `theory/quaternions/quaternion_time_integration.md`, this single-step Explicit Euler method intrinsically performs re-centring by computing $\boldsymbol{u}$ from scratch at each step. No history of $\boldsymbol{u}$ is retained, keeping $\|\boldsymbol{u}\|$ proportional to $\Delta t$ and well-behaved.
