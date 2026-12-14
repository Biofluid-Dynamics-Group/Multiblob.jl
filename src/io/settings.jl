"""
    parameters(component) -> Dict{String, Any}

Report the settings of one component of a simulation — its domain, mobility,
saddle-point solver configuration or time integrator — for the run file, the way
`body_parameters` reports a body — specs/data-handling/io.md §Settings.

A domain is physics, not a method: it reports its `"name"` and where its walls
are. The other components report their `"method"` and every setting that changes
the result. Values must be strings, numbers or vectors of numbers, so that every
reader of the run file parses them natively.

The writer stores whatever a component reports, so a new component is recorded
by defining this one method. A component that does not define it is recorded by
its type name; each family (`AbstractDomain`, `AbstractMobility`,
`AbstractTimeIntegrator`) defines that default next to its abstract type.
"""
function parameters end
