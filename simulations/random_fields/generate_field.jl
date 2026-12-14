#!/usr/bin/env julia
# ==============================================================================
# Field-generation driver: smoothed-noise field for one ensemble run
#
# Usage: julia generate_field.jl <domain> <rho> <fourier_interval> <seed> <group_name> <run_name>
# Calls generate_potential_2 (random_potential_methods.jl): uniform white noise convolved with
# a Gaussian, seeded, redrawn until non-negative. Writes random_potential.jld2 and
# potential_args.json to data/data_files/<group_name>/<run_name>/, the two inputs read by
# simulations/random_field_ensembles/random_field_simulation.jl. The run folder must exist.
# Limitation: this is the smoothed-noise field, not the spike (shot-noise) field of the thesis
# (generate_potential_3). The driver that produced the thesis spike fields is not available.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

# Run this file to create the correlated random potential fields

include("random_potential_methods.jl")
include("../common/save_data.jl")

const domain = tryparse(Float64,ARGS[1])
const rho = tryparse(Float64,ARGS[2])
const fourier_interval = tryparse(Int64,ARGS[3])
const seed = tryparse(Int64,ARGS[4])
const group_name = ARGS[5]
const run_name_1 = ARGS[6]

data_directory = "./data"
group_directory = joinpath(data_directory, "data_files", group_name)
run_name_1_directory = joinpath(group_directory, run_name_1)

potential_arr = generate_potential_2()
save_data_to_jld2(potential_arr, joinpath(run_name_1_directory, "random_potential.jld2"))
# rm(joinpath(run_name_1_directory, "random_potential.txt"))
save_args()