# Quaternion Time Integration

This note describes the time integration of the orientation quaternion
$\boldsymbol{q}(t)$ for a rigid body rotating with angular velocity
$\boldsymbol{\Omega}(t)$. We build directly on the definitions and conventions
established in `quaternions.md` and _Westwood_ (2020). The kinematic ODE to be integrated is

$$
\frac{\mathrm{d}\boldsymbol{q}}{\mathrm{d}t} = \boldsymbol{\Psi}\,\boldsymbol{\Omega},
$$

and the Lie algebra reformulation that enables norm-preserving integration is

$$
\frac{\mathrm{d}\boldsymbol{u}}{\mathrm{d}t} = \boldsymbol{D}_{\boldsymbol{u}}^{-1}\,\boldsymbol{\Omega},
\qquad \boldsymbol{u}(0) = \boldsymbol{0},
$$

where the dexpinv matrix is

$$
\boldsymbol{D}_{\boldsymbol{u}}^{-1} = \boldsymbol{I}
  - \frac{1}{2}[\boldsymbol{u}\times]
  - \frac{1}{2|\boldsymbol{u}|^2}
    \left(|\boldsymbol{u}|\cot\frac{|\boldsymbol{u}|}{2} - 2\right)
    [\boldsymbol{u}\times]^2.
$$

---

## 1. The Exponential Map

The exponential map converts a Lie algebra element
$\boldsymbol{u} \in \mathfrak{so}(3) \cong \mathbb{R}^3$ to a unit quaternion increment:

$$
\mathrm{exp}(\boldsymbol{u}) =
\left(
  \cos\frac{|\boldsymbol{u}|}{2},\;
  \sin\frac{|\boldsymbol{u}|}{2}\;\frac{\boldsymbol{u}}{|\boldsymbol{u}|}
\right).
$$

For $|\boldsymbol{u}| \to 0$, the Taylor expansion

$$
\frac{\sin(|\boldsymbol{u}|/2)}{|\boldsymbol{u}|} \approx \frac{1}{2} - \frac{|\boldsymbol{u}|^2}{48} + \cdots
$$

should be used to avoid division by zero. The orientation is recovered
multiplicatively as

$$
\boldsymbol{q}^{j+1} = \mathrm{exp}(\boldsymbol{u}^{j+1}) \bullet \boldsymbol{q}^{j},
$$

which guarantees $\lVert\boldsymbol{q}^{j+1}\rVert = 1$ up to machine precision at every step.

## 2. Re-centring

### 2.1 Why Re-centring Is Needed

In the continuous formulation, $\boldsymbol{u}(t)$ is defined relative to a fixed
reference quaternion $\boldsymbol{q}_0$, with $\boldsymbol{u}(0) = \boldsymbol{0}$.
For any scheme that retains a **history of $\boldsymbol{u}$** across steps,
$|\boldsymbol{u}^j|$ grows without bound as the body rotates. Since the Lie algebra representation is local, the coordinate system must be continually re-centred at the current quaternion. Without this, the algebra variable can grow large and the local representation becomes unsuitable.
### 2.2 The Re-centring Procedure

Re-centring resolves this by **resetting $\boldsymbol{u} = \boldsymbol{0}$ after every
step**, shifting the reference quaternion from $\boldsymbol{q}_0$ to the current
$\boldsymbol{q}^j$ at each time level. The effect on the discrete scheme is that the
history coefficients multiplying past values of $\boldsymbol{u}$ are modified to
account for the change of reference.

### 2.3 When Re-centring Is Required

| History levels retained | Re-centring required? |
|---|---|
| 0 (single-step methods) | No — structural by design |
| 1 or more (multistep methods) | Yes |

For single-step methods, $\boldsymbol{u}$ is recomputed from scratch at every step
with $\boldsymbol{u}(0) = \boldsymbol{0}$, so $|\boldsymbol{u}|$ is always of order
$\Delta t\,|\boldsymbol{\Omega}|$ and remains small automatically.

## 3. Notation

We write the right-hand side of the $\boldsymbol{u}$ equation evaluated at step $j$
as

$$
\boldsymbol{f}^j \equiv \boldsymbol{D}_{\boldsymbol{u}^j}^{-1}\,\boldsymbol{\Omega}^j.
$$

After re-centring, $\boldsymbol{u} = \boldsymbol{0}$ at the start of every step, so
$\boldsymbol{D}_{\boldsymbol{0}}^{-1} = \boldsymbol{I}$ and

$$
\boldsymbol{f}^j\big|_{\boldsymbol{u}=\boldsymbol{0}} = \boldsymbol{\Omega}^j.
$$

## 4. Explicit Euler (First Order)

### 4.1 Scheme

No history is retained. Since $\boldsymbol{u} = \boldsymbol{0}$ at the start of every
step, $\boldsymbol{D}_{\boldsymbol{0}}^{-1} = \boldsymbol{I}$ and the increment is

$$
\boldsymbol{u}^{j+1} = \Delta t\,\boldsymbol{\Omega}^{j}.
$$

### 4.2 Orientation Update

$$
\boldsymbol{q}^{j+1} = \mathrm{exp}\!\left(\Delta t\,\boldsymbol{\Omega}^{j}\right)
\bullet\,\boldsymbol{q}^{j}.
$$

### 4.3 Re-centring

Not required. $\boldsymbol{u}$ is recomputed from scratch at every step and
$|\boldsymbol{u}^{j+1}| = \Delta t\,|\boldsymbol{\Omega}^j|$ remains small for
reasonable $\Delta t$.

### 4.4 Algorithm

```
at each step j:
    u      = dt * Omega[j]
    q[j+1] = exp(u) * q[j]
```

## 5. Adams-Bashforth 2 (AB2, Second Order)

### 5.1 Scheme

AB2 retains **one level** of right-hand side history. Following the re-centring
procedure, the modified scheme is

$$
\boldsymbol{u}^{j+1} = \Delta t \left(
  \frac{3}{2}\,\boldsymbol{\Omega}^{j} - \frac{1}{2}\,\boldsymbol{\Omega}^{j-1}
\right),
$$

where both right-hand sides are evaluated with $\boldsymbol{D}_{\boldsymbol{0}}^{-1} =
\boldsymbol{I}$ due to re-centring at each step.

### 5.2 Orientation Update

$$
\boldsymbol{q}^{j+1} = \mathrm{exp}(\boldsymbol{u}^{j+1}) \bullet \boldsymbol{q}^{j}.
$$

### 5.3 Startup

AB2 requires two solution values. Use **explicit Euler** (§4) for the first step
$j = 0 \to 1$.

### 5.4 Algorithm

```
# Startup: j = 0
u        = dt * Omega[0]
q[1]     = exp(u) * q[0]

# Multistep: j >= 1
at each step j:
    u      = dt * (1.5 * Omega[j] - 0.5 * Omega[j-1])
    q[j+1] = exp(u) * q[j]
```

## 6. BDF2 (Second Order, Implicit)

### 6.1 Scheme

BDF2 is implicit in $\boldsymbol{\Omega}^{j+1}$ and retains **one level** of
$\boldsymbol{u}$ history. Following the re-centring procedure of §2.2, the modified scheme solves

$$
\boldsymbol{0} = \boldsymbol{u}^{j+1}
  - \frac{1}{3}\,\boldsymbol{u}^{j}
  - \frac{2}{3}\,\Delta t\,\boldsymbol{D}_{\boldsymbol{u}^{j+1}}^{-1}\boldsymbol{\Omega}^{j+1}
$$

for $\boldsymbol{u}^{j+1}$. Note that unlike the Adams-Bashforth schemes, the
dexpinv matrix $\boldsymbol{D}_{\boldsymbol{u}^{j+1}}^{-1}$ is **not** evaluated at
$\boldsymbol{u} = \boldsymbol{0}$ here, since the unknown $\boldsymbol{u}^{j+1}$
appears inside it.

### 6.2 Nonlinear Solve

Because $\boldsymbol{D}_{\boldsymbol{u}^{j+1}}^{-1}$ depends on the unknown
$\boldsymbol{u}^{j+1}$, the BDF2 equation is **nonlinear** and must be solved
iteratively (e.g. via Newton's method or fixed-point iteration). A natural initial
guess is the explicit Euler value $\boldsymbol{u}^{j+1}_0 = \Delta
t\,\boldsymbol{\Omega}^{j+1}$.

### 6.3 Orientation Update

$$
\boldsymbol{q}^{j+1} = \mathrm{exp}(\boldsymbol{u}^{j+1}) \bullet \boldsymbol{q}^{j}.
$$

### 6.4 Startup

BDF2 requires two solution values. Use **explicit Euler** (§4) for $j = 0 \to 1$,
setting $\boldsymbol{u}^1 = \Delta t\,\boldsymbol{\Omega}^0$ as the initial history
value.

### 6.5 Algorithm

```
# Startup: j = 0
u_prev = dt * Omega[0]
q[1]   = exp(u_prev) * q[0]

# Multistep: j >= 1
at each step j:
    # solve nonlinearly for u_new:
    #   0 = u_new - (1/3)*u_prev - (2/3)*dt*D_inv(u_new)*Omega[j+1]
    u_new  = solve_bdf2(u_prev, Omega[j+1], dt)
    q[j+1] = exp(u_new) * q[j]
    u_prev = u_new
```

## 7. Comparison Summary

| Scheme | Order | Implicit | History levels | Re-centring | Startup steps |
|---|---|---|---|---|---|
| Explicit Euler | 1 | No | 0 | Not required | 0 |
| AB2 | 2 | No | 1 | Required | 1 (Euler) |
| BDF2 | 2 | Yes | 1 ($\boldsymbol{u}$) | Required | 1 (Euler) |