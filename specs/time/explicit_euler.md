# Explicit Euler Time Integration

This document defines the Explicit Euler method for integrating the kinematics of any body in the simulation. Due to the potentially non-Euclidean nature of a body's state space (e.g., unit quaternions for rigid body orientation), the update scheme may deviate from simple vector addition.

## 1. Kinematic ODEs

The state $\boldsymbol{\psi}$ of a body evolves according to its phase velocity $\dot{\boldsymbol{\psi}}$.

For a simple Euclidean degree of freedom $x$, this is simply $\frac{\mathrm{d}x}{\mathrm{d}t} = v$.

**Example: Rigid Body**
The state comprises spatial position $\boldsymbol{x}_0 \in \mathbb{R}^3$ and orientation quaternion $\boldsymbol{q} \in \mathbb{H}_1$.
The phase velocity comprises translational velocity $\boldsymbol{v}_0$ and spatial angular velocity $\boldsymbol{\Omega}$.
The governing ODEs are:
1. $\frac{\mathrm{d}\boldsymbol{x}_0}{\mathrm{d}t} = \boldsymbol{v}_0$
2. $\frac{\mathrm{d}\boldsymbol{q}}{\mathrm{d}t} = \boldsymbol{\Psi}\,\boldsymbol{\Omega}$

## 2. Explicit Euler Update Scheme

Given a timestep $\Delta t$, the state is updated from time $t_j$ to $t_{j+1} = t_j + \Delta t$.

For Euclidean degrees of freedom (like translation), this is straightforward Euler integration:
$$ \boldsymbol{\psi}^{j+1} = \boldsymbol{\psi}^j + \Delta t \dot{\boldsymbol{\psi}}^j $$

### 2.1 Example: Rigid Body Quaternion Orientation

To preserve the unit norm constraint ($\|\boldsymbol{q}\| = 1$), the quaternion is integrated using the Lie-group exponential map.

1. Compute the angular increment vector (Lie algebra element):
   $$ \boldsymbol{u}^j = \Delta t\,\boldsymbol{\Omega}^j $$

2. Compute the exponential map of the increment vector:
   $$ \Delta \boldsymbol{q} = \mathrm{exp}(\boldsymbol{u}^j) $$
   where $\mathrm{exp}(\boldsymbol{u}) = \left(\cos\frac{|\boldsymbol{u}|}{2}, \sin\frac{|\boldsymbol{u}|}{2} \frac{\boldsymbol{u}}{|\boldsymbol{u}|}\right)$.
   *Note: For $|\boldsymbol{u}| \to 0$, the Taylor expansion $\frac{\sin(|\boldsymbol{u}|/2)}{|\boldsymbol{u}|} \approx \frac{1}{2} - \frac{|\boldsymbol{u}|^2}{48}$ should be used to avoid division by zero.*

3. Update the quaternion via right multiplication (active rotation):
   $$ \boldsymbol{q}^{j+1} = \Delta \boldsymbol{q} \bullet \boldsymbol{q}^j $$

## 3. Implementation Details

A mutating function `step!(body::AbstractBody, ψ_dot::AbstractVector, dt::Float64)` must be implemented by each concrete body type to advance its internal state by `dt` given its phase velocities `ψ_dot`. This allows arbitrary kinematic updates, including constraints (like unit quaternions).

### Example: Rigid Body Implementation

```julia
function step!(body::RigidBody, ψ_dot::AbstractVector, dt::Float64)
    # Extract phase velocities correctly according to DOF structure
    v0 = SVector{3, Float64}(ψ_dot[1], ψ_dot[2], ψ_dot[3])
    Ω  = SVector{3, Float64}(ψ_dot[4], ψ_dot[5], ψ_dot[6])

    # 1. Translation
    body.position += v0 * dt
    
    # 2. Rotation
    u = Ω * dt
    norm_u_sq = sum(abs2, u)
    
    if norm_u_sq < 1e-16
        # Taylor expansion limit to avoid division by zero
        c = 1.0 - norm_u_sq / 8.0
        s_over_u = 0.5 - norm_u_sq / 48.0
        v = s_over_u * u
        Δq = Orientation(c, v[1], v[2], v[3])
    else
        norm_u = sqrt(norm_u_sq)
        half_norm = norm_u / 2.0
        s, c = sincos(half_norm)
        v = (s / norm_u) * u
        Δq = Orientation(c, v[1], v[2], v[3])
    end
    
    new_orientation = Δq * body.orientation
    
    # Optional: Re-normalize q to prevent precision drift over many steps
    body.orientation = normalize(new_orientation)
    
    return nothing
end
```

## 4. Re-centring

As discussed in `theory/quaternions/quaternion_time_integration.md`, this single-step Explicit Euler method intrinsically performs re-centring by computing $\boldsymbol{u}$ from scratch at each step. No history of $\boldsymbol{u}$ is retained, keeping $\|\boldsymbol{u}\|$ proportional to $\Delta t$ and well-behaved.

## Performance


## References

### Specifications

### Theory
