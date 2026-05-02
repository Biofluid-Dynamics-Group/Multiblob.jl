# Nondimensionalisation

## 1. Chosen Scales

The nondimensionalization is fixed by:

- Length scale: blob hydrodynamic radius $a$.
- Dynamic viscosity scale: $\mu$.
- Time scale: chosen user timescale $T$.

Derived scales used in code and tests:

- Velocity scale: $U_0 = a / T$.
- Force scale: $F_0 = \mu a^2 / T$.
- Torque scale: $\tau_0 = \mu a^3 / T$.
- Pressure scale: $p_0 = \mu / T$.

## 2. Nondimensional Variables

For spatial position $\boldsymbol{x}$, velocity $\boldsymbol{u}$, force
$\boldsymbol{\lambda}$, and time $t$:

$$
\hat{\boldsymbol{x}} = \frac{\boldsymbol{x}}{a},
\quad
\hat{t} = \frac{t}{T},
\quad
\hat{\boldsymbol{u}} = \frac{\boldsymbol{u}}{U_0},
\quad
\hat{\boldsymbol{\lambda}} = \frac{\boldsymbol{\lambda}}{F_0}.
$$

All implementation-level equations are written in hatted form and hats are dropped in
code documentation after this conversion.

## 3. Conventions

- Inputs and outputs of solver APIs are nondimensional.
- Any dimensional I/O adapters must perform explicit conversion at boundaries only and document this.
- Tests compare nondimensional quantities unless explicitly marked as dimensional
  post-processing tests.

## 4. Open Theory Dependency

If theory introduces additional constitutive forces, their nondimensional groups must be specified in `theory/` before implementation.

## Performance

## References

### Specifications

### Theory
