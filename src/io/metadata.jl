"""
    write_metadata!(writer::HDFXDMFWriter, sim, dt, t_end, gmres_kwargs)
        -> Nothing

Write `metadata.toml` into the run directory at the start of `run!`. Captures
date/time, host info, body summary, mobility/integrator types, and timestep
parameters so the dataset is self-describing — specs/data-handling/io.md
§Output Configuration.
"""
function write_metadata!(
    writer::HDFXDMFWriter,
    sim,
    dt::Real,
    t_end::Real,
    gmres_kwargs::NamedTuple
)
    bodies_summary = [
        Dict(
            "type" => string(typeof(body).name.name),
            "blob_count" => blob_count(body),
            "phase_dof_count" => phase_dof_count(body)
        )
        for body in sim.workspace.bodies
    ]
    metadata = Dict(
        "run" => Dict(
            "simulation_name" => writer.config.simulation_name,
            "started_at" => string(Dates.now()),
            "hostname" => gethostname(),
            "julia_version" => string(VERSION)
        ),
        "physics" => Dict(
            "mobility" => string(typeof(sim.mobility).name.name),
            "n_bodies" => length(sim.workspace.bodies),
            "n_blobs" => sim.workspace.n_blobs,
            "bodies" => bodies_summary
        ),
        "time" => Dict(
            "integrator" => string(typeof(sim.integrator).name.name),
            "dt" => Float64(dt),
            "t_end" => Float64(t_end),
            "initial_time" => Float64(sim.time[])
        ),
        "io" => Dict(
            "stride" => writer.config.stride,
            "fields" => collect(string.(writer.config.fields))
        ),
        "solver" => Dict(
            "gmres_reltol" => Float64(get(gmres_kwargs, :reltol, NaN)),
            "gmres_abstol" => Float64(get(gmres_kwargs, :abstol, NaN)),
            "gmres_maxiter" => Int(get(gmres_kwargs, :maxiter, -1)),
            "gmres_restart" => Int(get(gmres_kwargs, :restart, -1))
        )
    )
    open(joinpath(writer.run_directory, "metadata.toml"), "w") do io
        TOML.print(io, metadata)
    end
    return nothing
end
