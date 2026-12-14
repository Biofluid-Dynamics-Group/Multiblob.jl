"""
    SolverConfig{T}

Plain-data solver configuration — GMRES tolerances and limits.

Maps the README "Future usage" step 8 (preconditioner) and 11 (run-time
options). The preconditioner field is omitted until the saddle-point
operator has a concrete need.
"""
struct SolverConfig{T<:AbstractFloat}
    gmres_reltol::T
    gmres_abstol::T
    gmres_maxiter::Int
    gmres_restart::Int
end

"""
    SolverConfig{T}(;
        gmres_reltol = T(1e-6),
        gmres_abstol = zero(T),
        gmres_maxiter = 200,
        gmres_restart = 50
    ) -> SolverConfig{T}

Keyword-style constructor with defaults matching `advance_timestep!`'s.
"""
function SolverConfig{T}(;
    gmres_reltol::T = T(1e-6),
    gmres_abstol::T = zero(T),
    gmres_maxiter::Integer = 200,
    gmres_restart::Integer = 50
) where {T<:AbstractFloat}
    return SolverConfig{T}(
        gmres_reltol, gmres_abstol, Int(gmres_maxiter), Int(gmres_restart)
    )
end

"""
    parameters(solver::SolverConfig) -> Dict{String, Any}

The saddle-point solver for the run file: GMRES without a preconditioner, and its
four settings under plain names — specs/interface/simulation_builder.md
§SolverConfig.
"""
function parameters(solver::SolverConfig)
    return Dict{String,Any}(
        "method" => "GMRES",
        "preconditioner" => "none",
        "relative_tolerance" => solver.gmres_reltol,
        "absolute_tolerance" => solver.gmres_abstol,
        "max_iterations" => solver.gmres_maxiter,
        "restart" => solver.gmres_restart,
    )
end
