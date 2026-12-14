#!/usr/bin/env julia
# ==============================================================================
# Pure-diffusion test of the stochastic solver (thesis Appendix C)
#
# simulate_1d (the active entry point): dx = sqrt(2D) dW on [0, L], integrated with
# DifferentialEquations.jl (package-default SDE algorithm), saved every dt. A DiscreteCallback
# terminates a path once x < 0 or x > L (absorbing walls). All saved positions are binned into
# a 1-D occupancy histogram over [0, L] and summed over `chunks` batches of n paths.
# Arguments: L T dt freq_plot_intervals D n chunks sim_loop.
# Output: data/data_files/density_simulation/1d_simulate_D=<D>_<sim_loop>.jld2 (histogram under
# "data", path lengths under "full_time_steps").
# simulate_2d (unused): x advances with cos(theta) while theta diffuses; the wall test checks x only.
# Correction: the callback is now passed as `callback=cb`; the earlier `cb=cb` is not a
# recognised keyword, so the walls were not applied. The corrected script has not been rerun.
# Limitations: paths start at x = 0, on the absorbing wall; positions outside [0, L] are
# counted in the first or last bin.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using DifferentialEquations
include("../../simulations/common/save_data.jl")

function deterministic_1d(du, u, p, t)
    du[1] = 0
end

function stochastic_1d(du, u, p, t)
    du[1] = (2p)^(0.5)
end

function deterministic_2d(du, u, p, t)
    du[1] = cos(u[2])
    du[2] = 0
end

function stochastic_2d(du, u, p, t)
    du[1] = 0
    du[2] = (2p)^(0.5)
end

function condition(u, t, integrator, L=L)
    u[1] < 0 || u[1] > L
end

affect!(integrator) = terminate!(integrator)
cb = DiscreteCallback(condition,affect!)

function solve_1d(D=D,T=T,dt=dt,n=n)
    tspan = (0,T)
    m = trunc(Int64,ceil(T/dt*1.1)+1)
    ant_coor_x = zeros(n,m)
    time_steps = [0 for i in 1:n]
    for i in 1:n
        println("$(i)")
        u0 = [0.0]
        prob_sde = SDEProblem(deterministic_1d, stochastic_1d, u0, tspan, D, callback=cb)
        sol = solve(prob_sde,saveat=dt)
        for (bin, time) in enumerate(sol.t)
            ant_coor_x[i, bin] = sol.u[bin][1]
        end
        time_steps[i] = length(sol.t)
    end
    return time_steps, ant_coor_x
end

function solve_2d(D=D,T=T,dt=dt,n=n)
    tspan = (0,T)
    m = trunc(Int64,ceil(T/dt*1.1)+1)
    ant_coor_x = zeros(n,m)
    time_steps = [0 for i in 1:n]
    for i in 1:n
        println("$(i)")
        u0 = [0.0, 0.0]
        prob_sde = SDEProblem(deterministic_2d, stochastic_2d, u0, tspan, D, callback=cb)
        sol = solve(prob_sde,saveat=dt)
        for (bin, time) in enumerate(sol.t)
            ant_coor_x[i, bin] = sol.u[bin][1]
        end
        time_steps[i] = length(sol.t)
    end
    return time_steps, ant_coor_x
end

function simulate_1d(chunks=chunks)
    hist = zeros(freq_plot_intervals)
    full_time_steps = zeros(0)
    for i in 1:chunks
        println("chunk $(i)")
        time_steps, ant_coor_x = solve_1d()
        delta_hist = get_freq_array(time_steps, ant_coor_x)
        full_time_steps = vcat(full_time_steps, time_steps)
        hist = hist + delta_hist
        delta_hist = nothing
        time_steps = nothing
        ant_coor_x = nothing
    end
    data_dict = Dict("data"=>hist, "full_time_steps"=>full_time_steps, "ARGS"=>ARGS, "ARGS_label"=>["L","T","dt","freq_plot_intervals","D","n","chunks","sim_loop"])
    return data_dict
end

function simulate_2d(chunks=chunks)
    hist = zeros(freq_plot_intervals)
    full_time_steps = zeros(0)
    for i in 1:chunks
        println("chunk $(i)")
        time_steps, ant_coor_x = solve_2d()
        delta_hist = get_freq_array(time_steps, ant_coor_x)
        full_time_steps = vcat(full_time_steps, time_steps)
        hist = hist + delta_hist
        delta_hist = nothing
        time_steps = nothing
        ant_coor_x = nothing
    end
    data_dict = Dict("data"=>hist, "full_time_steps"=>full_time_steps, "ARGS"=>ARGS, "ARGS_label"=>["L","T","dt","freq_plot_intervals","D","n","chunks","sim_loop"])
    return data_dict
end

function get_freq_array(time_steps, ant_coor_x, freq_plot_intervals=freq_plot_intervals)
    hist = zeros(freq_plot_intervals)
    function coor_to_histpos(x_coor)
        unit_length = L/freq_plot_intervals
        histpos = trunc(Int, x_coor/unit_length+1)
        if histpos > freq_plot_intervals
            histpos = freq_plot_intervals
        end
        if histpos <= 0
            histpos = 1
        end
        return histpos
    end

    for (i, time_step) in enumerate(time_steps)
        coor_x_arr = ant_coor_x[i, 1:time_step]
        for coor_x in coor_x_arr
            histpos = coor_to_histpos(coor_x)
            hist[histpos] = hist[histpos] + 1
        end
    end
    return hist
end

L = tryparse(Float64,ARGS[1])
T = tryparse(Float64,ARGS[2])
dt = tryparse(Float64,ARGS[3])
freq_plot_intervals = tryparse(Int64,ARGS[4])
D = tryparse(Float64,ARGS[5])
n = tryparse(Int64,ARGS[6])
chunks = tryparse(Int64,ARGS[7])
sim_loop = ARGS[8]

save_dir = "data/data_files/density_simulation"
mkpath(save_dir)
data_dict = simulate_1d()
save_dict_to_jld2(data_dict, joinpath(save_dir, "1d_simulate_D=$(D)_$(sim_loop).jld2"))
