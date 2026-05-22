#!/usr/bin/env julia
# Build a tutorial in the example collection. Activates the tutorial's
# own environment (`examples/<name>/Project.toml`), runs its literate
# source to completion (this produces the committed output artefacts
# under `data/examples/<name>/`), then emits a rendered Markdown copy
# into the gitignored `build/examples/<name>/` directory.
#
# Spec: specs/examples/README.md §Performance Notes.
#
# Usage:
#     julia scripts/build_examples.jl <tutorial-name>
#
# Example:
#     julia scripts/build_examples.jl tuning

length(ARGS) == 1 || error(
    "usage: julia scripts/build_examples.jl <tutorial-name>",
)
tutorial_name = ARGS[1]

const repo_root = normpath(joinpath(@__DIR__, ".."))
const tutorial_root = joinpath(repo_root, "examples", tutorial_name)
const literate_source = joinpath(tutorial_root, "$(tutorial_name).jl")
const build_directory = joinpath(repo_root, "build", "examples", tutorial_name)

isdir(tutorial_root) || error(
    "tutorial directory not found: $tutorial_root",
)
isfile(literate_source) || error(
    "literate source not found: $literate_source",
)

using Pkg
Pkg.activate(tutorial_root)
Pkg.instantiate()

include(literate_source)

using Literate
mkpath(build_directory)
Literate.markdown(
    literate_source, build_directory;
    documenter = false, execute = false,
)
