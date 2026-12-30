# The run's settings: what was simulated, and how — specs/data-handling/io.md
# §Settings. They are built once as a tree of dictionaries, then written both into
# the run file (a dictionary becomes a group, any other value an attribute) and,
# for reading by eye, into metadata.toml, so the two cannot disagree. The run
# summary is copied out of the run file into summary.toml the same way.

const _UNITS =
    "nondimensional: length scale a (the blob radius), viscosity scale mu, " *
    "time scale chosen by the user"

_utc_now() = Dates.format(Dates.now(Dates.UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sss") * "Z"

# The deprecated `mobility` keyword chooses a mobility without a domain.
_domain_parameters(domain::AbstractDomain) = parameters(domain)
_domain_parameters(::Nothing) = Dict{String,Any}("name" => "unspecified")

"""
    _run_settings(io_config, physics, solver, time_config, T) -> Dict{String, Any}

The settings tree: `run` (what identifies the run), `physics`, `numerics` and
`output`. The domain, mobility, solver configuration and integrator each report
their own settings through `parameters`, so a new component is recorded without
changing this function.
"""
function _run_settings(
    io_config::IOConfig, physics::PhysicsConfig, solver::SolverConfig,
    time_config::TimeConfig, ::Type{T},
) where {T<:AbstractFloat}
    time_integrator = merge(
        parameters(time_config.integrator),
        Dict{String,Any}(
            "dt" => Float64(time_config.dt),
            "initial_time" => Float64(time_config.initial_time),
        ),
    )
    return Dict{String,Any}(
        "run" => Dict{String,Any}(
            "name" => io_config.simulation_name,
            "run_id" => string(UUIDs.uuid4()),
            "created" => _utc_now(),
            # The file name only: a directory would say where the run was made.
            "script" => basename(PROGRAM_FILE),
        ),
        "physics" => Dict{String,Any}(
            "viscosity" => 1.0,
            "units" => _UNITS,
            "domain" => _domain_parameters(physics.domain),
        ),
        "numerics" => Dict{String,Any}(
            "float_type" => string(T),
            "mobility" => parameters(physics.mobility),
            "saddle_point_solver" => parameters(solver),
            "time_integrator" => time_integrator,
        ),
        "output" => Dict{String,Any}(
            "stride" => io_config.stride,
            "blob_stride" => io_config.blob_stride,
            "excluded" => String[string(part) for part in io_config.exclude],
        ),
    )
end

"Write a settings tree under `parent`: a dictionary becomes a group, a value an attribute."
function _write_settings!(parent, settings::AbstractDict)
    for (key, value) in settings
        if value isa AbstractDict
            _write_settings!(HDF5.create_group(parent, key), value)
        else
            HDF5.attributes(parent)[key] = value
        end
    end
    return nothing
end

"Set an attribute, replacing any earlier value."
function _set_attribute!(parent, name::AbstractString, value)
    haskey(HDF5.attributes(parent), name) && HDF5.delete_attribute(parent, name)
    HDF5.attributes(parent)[name] = value
    return nothing
end

"""
    _write_metadata_toml(run_directory, settings, bodies) -> Nothing

Write `metadata.toml`: the settings tree, plus each body's group, type and
parameters, for reading by eye. Nothing reads it back; the run file is the
record.
"""
function _write_metadata_toml(run_directory::AbstractString, settings::AbstractDict, bodies)
    open(joinpath(run_directory, "metadata.toml"), "w") do io
        println(io, "# A copy of the run file's settings, for reading by eye.")
        println(io, "# Nothing reads this file back: simulation.vtkhdf is the record.")
        println(io)
        TOML.print(io, merge(settings, Dict{String,Any}("bodies" => bodies)); sorted = true)
    end
    return nothing
end

"""
    _write_summary_toml(run_directory, file) -> Nothing

Write `summary.toml`, the run summary read back from the run file `file`: status,
launches and frames and, once there is a frame, the last frame's step and time and
the diagnostics over all frames — specs/data-handling/io.md §Run Directory.
Nothing reads it back.
"""
function _write_summary_toml(run_directory::AbstractString, file::HDF5.File)
    n_frames = length(file["time"])
    summary = Dict{String,Any}(
        "status" => read(HDF5.attributes(file["run"])["status"]),
        "launches" => length(file["run/launches/status"]),
        "frames" => n_frames,
    )
    if n_frames > 0
        summary["steps"] = file["step"][n_frames]
        summary["final_time"] = file["time"][n_frames]
        diagnostics = file["diagnostics"]
        sums = (
            "solver_iterations", "unconverged_steps", "mobility_seconds", "step_seconds",
            "write_seconds",
        )
        for name in sums
            summary[name] = sum(diagnostics[name][1:n_frames])
        end
        summary["solver_residual_max"] =
            maximum(diagnostics["solver_residual_max"][1:n_frames])
    end
    open(joinpath(run_directory, "summary.toml"), "w") do io
        println(io, "# A copy of the run summary in the run file, for reading by eye.")
        println(io, "# Nothing reads this file back: simulation.vtkhdf is the record.")
        println(io)
        TOML.print(io, summary; sorted = true)
    end
    return nothing
end
