# Saddle-Point Operator

This specification defines the matrix $\mathbf{A}$ of the saddle-point system: how
its product with a vector is computed, and how the grand kinematic matrix it needs
is stored.

## Definition

For $N$ blobs and $d_u$ unknown phase velocities,

$$
\mathbf{A}
\begin{pmatrix} \mathbf{\Lambda} \\ \dot{\boldsymbol{\psi}}_u \end{pmatrix}
=
\begin{pmatrix}
\mathbf{M}\mathbf{\Lambda} - \mathbf{K}_u \dot{\boldsymbol{\psi}}_u \\
-\mathbf{K}_u^T \mathbf{\Lambda}
\end{pmatrix}
$$

(theory/saddle-point/resistance_mobility.md §3), where

- $\mathbf{\Lambda}$ holds the $3N$ blob forces,
- $\dot{\boldsymbol{\psi}}_u$ holds the $d_u$ unknown phase velocities,
- $\mathbf{M}$ is the mobility at the present blob positions, known only through
  its action ([abstract_mobility.md](../mobility/abstract_mobility.md)),
- $\mathbf{K}_u$ holds the columns of the grand kinematic matrix $\mathbf{K}$ that
  belong to the unknown phase velocities ($3N \times d_u$).

$\mathbf{A}$ is symmetric. It is never assembled.

## Grand Kinematic Matrix

The *grand* kinematic matrix $\mathbf{K}$ is that of the whole system; its blocks
are the kinematic matrices $\mathbf{K}_i$ of the bodies
(theory/constrained_multiblob_method.md §2). `GrandKinematicMatrix`
(`src/solver/grand_kinematic_matrix.jl`) stores the columns of the unknown phase
velocities, $\mathbf{K}_u$. It is the workspace's `grand_kinematic_matrix`.

**Why it is stored.** $\mathbf{K}_u$ does not change during a solve. Applying the
bodies' kinematic maps instead would evaluate them again at every iteration, a
cilium's beat included.

**What it holds.** One dense block per body, and where each block goes:

| Field | Contents for body $i$ |
|---|---|
| `blocks` | $\mathbf{K}_i$, with only the columns of its unknown phase velocities, in local-DOF order |
| `blob_ranges` | the blobs whose velocities are the block's rows; blob $\alpha$ fills rows $3\alpha-2$ to $3\alpha$ |
| `first_columns` | the block's first column; its width gives the last one |

`blob_ranges` and `first_columns` are the workspace's own `body_blob_ranges` and
`body_unknown_packed_start`, not copies: the offsets of a body are computed once
and stored once.

Every column belongs to one block. Blocks may share rows, as they will for a body
that carries others and moves their blobs too. This is why the rows are looked up
and not counted from the sizes of the blocks before. A body with every velocity
prescribed has a block without columns.

The numbers of all blocks lie one after another in a single array, each block
column by column. Only the constructor knows this; everything else sees each block
as a matrix. They take 8 bytes per row of each column: about 30 MB for one free
body with 186,000 blobs that carries 9,300 cilia.

**Filling it.** Once per solve, `update_configuration!(workspace)` writes the
present blob positions and then each column, by calling the body's
`apply_kinematics!` ([body.md](../bodies/body.md) §Kinematics) with that phase
velocity set to one and the others to zero. No body implements anything for this.

**Products.** `mul!` computes $\mathbf{y} \leftarrow \alpha \mathbf{K}_u \mathbf{x} + \beta \mathbf{y}$, and the same with $\mathbf{K}_u^T$, block by block with
plain loops. They depend only on the stored numbers, not on the types of the
bodies. A tall block is handled 512 rows at a time, so that the same rows of all
its columns stay in the cache together.

*Measured* for one product with $\mathbf{K}_u$ and one with $\mathbf{K}_u^T$,
186,000 blobs, one thread, medians of runs taken in turn:

| Bodies | One array (used) | Separate matrices | Separate matrices, BLAS |
|---|---|---|---|
| 9,300 cilia | 2.1 ms | 2.4 ms | 3.1 ms |
| one free body carrying 9,300 cilia | 8.2 ms | 8.8 ms | 7.6 ms |
| 4,650 rigid spheres | 6.7 ms | 6.9 ms | 5.7 ms |
| 93,000 dumbbells | 12.1 ms | 13.4 ms | 17.7 ms |

BLAS is faster for blocks with many rows and several columns, and slower for the
small blocks of cilia and dumbbells, where the call itself costs too much. Loops are
used for all of them: the most they lose is 1 ms, and one kind of product is enough.

A general sparse matrix was about three times slower than blocks for the free
body, because it stores and reads a row index for every entry.

## The Operator

`saddle_point_system(workspace, mobility, mobility_wall_clock_ns)`
(`src/solver/saddle_point_system.jl`) returns $\mathbf{A}$ as a `LinearOperator` of
[LinearOperators.jl](https://github.com/JuliaSmoothOptimizers/LinearOperators.jl),
the operator type Krylov.jl is designed for. It is built once per simulation, as
`sim.system`, and reads the workspace's blob positions and grand kinematic matrix at
every product, so it always is the matrix of the present configuration.

### Order of the work

**The mobility runs on the CPU.** The mobility product comes first and is written
straight into the output; the products with $\mathbf{K}_u$ and $\mathbf{K}_u^T$
follow. Running both at the same time gains nothing here: the K work is a small part
of the product, and starting a task costs more than it saves. *Measured,* always
running them together: 3–8 % slower for 24 to 800 blobs, and 30 times slower for a
single dumbbell.

**The mobility runs on a GPU** (`runs_on_gpu(mobility)`,
[abstract_mobility.md](../mobility/abstract_mobility.md) §Interface). The CPU would
otherwise wait, so it computes the products with $\mathbf{K}_u$ and
$\mathbf{K}_u^T$ in a separate task meanwhile, and adds the two parts at the end:

1. start a task that computes $-\mathbf{K}_u \dot{\boldsymbol{\psi}}_u$ into a buffer
   and $-\mathbf{K}_u^T \mathbf{\Lambda}$ into the output;
2. compute $\mathbf{M}\mathbf{\Lambda}$ into the output;
3. wait for the task and add the buffer.

The mobility stays in the calling task, so a GPU library sees one task throughout.
The result is the same sum in both orders, up to round-off. With a single thread
the two parts run one after the other.

### Timing

The time spent in the mobility is added to `mobility_wall_clock_ns` at every
product ([logging.md](logging.md) §Mobility Instrumentation).

## Performance Notes

- A product allocates nothing when the mobility runs on the CPU. On a GPU it
  allocates the task, under 1 kB.
- The products with $\mathbf{K}_u$ and $\mathbf{K}_u^T$ use one thread.

## References

- [indexing_and_state.md](../array-layout/indexing_and_state.md)
- [array_layout.md](../array-layout/array_layout.md)
- [body.md](../bodies/body.md)
- [abstract_mobility.md](../mobility/abstract_mobility.md)
- [saddle_point_solver.md](saddle_point_solver.md)
- [simulation_loop.md](simulation_loop.md)
