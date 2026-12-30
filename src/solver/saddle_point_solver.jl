"""
    SaddlePointSolver{T, Workspace}
    SaddlePointSolver(settings::SolverConfig, system_size)

Solves the saddle-point system once per timestep with an iterative method from
Krylov.jl: its settings, and Krylov.jl's storage for a system of `system_size`
unknowns, reused by every solve — specs/solver/saddle_point_solver.md.
"""
struct SaddlePointSolver{T<:AbstractFloat, Workspace<:Krylov.KrylovWorkspace{T}}
    settings::SolverConfig{T}
    krylov_workspace::Workspace
end

function SaddlePointSolver(
    settings::SolverConfig{T}, system_size::Int,
) where {T<:AbstractFloat}
    krylov_workspace = Krylov.krylov_workspace(
        Val(:gmres), system_size, system_size, Vector{T}; memory = settings.restart,
    )
    return SaddlePointSolver(settings, krylov_workspace)
end

"""
    solve!(solution, solver, system, rhs) ->
        (; iterations, starting_residual, residual, converged)

Solve `system * solution = rhs`, starting from the values `solution` holds.
`starting_residual` and `residual` are the norms of `rhs - system * solution`
before and after, and `converged` says whether the last one met the tolerance. A
solve that did not converge leaves the `solution` it reached —
specs/solver/saddle_point_solver.md §Stopping Rule, §Failure.
"""
function solve!(
    solution::Vector{T}, solver::SaddlePointSolver{T}, system, rhs::Vector{T},
) where {T<:AbstractFloat}
    (; settings, krylov_workspace) = solver
    Krylov.krylov_solve!(
        krylov_workspace, system, rhs, solution;
        atol = settings.absolute_tolerance, rtol = settings.relative_tolerance,
        itmax = settings.max_iterations, restart = true, history = true,
    )
    copyto!(solution, Krylov.solution(krylov_workspace))
    residuals = Krylov.statistics(krylov_workspace).residuals
    return (;
        iterations = Krylov.iteration_count(krylov_workspace),
        starting_residual = first(residuals),
        residual = last(residuals),
        converged = Krylov.issolved(krylov_workspace),
    )
end
