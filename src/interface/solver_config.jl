"""
    SolverConfig{T}(;
        relative_tolerance = T(1e-6),
        absolute_tolerance = zero(T),
        max_iterations = 200,
        restart = 50,
    )

Settings of the saddle-point solver — specs/solver/saddle_point_solver.md.

A solve stops when its residual, the norm of `b - A x`, falls below
`absolute_tolerance` plus `relative_tolerance` times the residual it started from.
One that has not done so after `max_iterations` iterations warns, and the run
continues. `restart` is for methods that store their past vectors, such as GMRES:
they start again after that many iterations.
"""
struct SolverConfig{T<:AbstractFloat}
    relative_tolerance::T
    absolute_tolerance::T
    max_iterations::Int
    restart::Int
end

function SolverConfig{T}(;
    relative_tolerance::T = T(1e-6),
    absolute_tolerance::T = zero(T),
    max_iterations::Integer = 200,
    restart::Integer = 50,
) where {T<:AbstractFloat}
    return SolverConfig{T}(
        relative_tolerance, absolute_tolerance, Int(max_iterations), Int(restart),
    )
end

"""
    parameters(solver::SolverConfig) -> Dict{String, Any}

The saddle-point solver for the run file: its method and its settings —
specs/interface/simulation_builder.md §SolverConfig.
"""
function parameters(solver::SolverConfig)
    return Dict{String,Any}(
        "method" => "GMRES",
        "preconditioner" => "none",
        "relative_tolerance" => solver.relative_tolerance,
        "absolute_tolerance" => solver.absolute_tolerance,
        "max_iterations" => solver.max_iterations,
        "restart" => solver.restart,
    )
end
