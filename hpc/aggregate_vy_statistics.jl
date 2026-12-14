#!/usr/bin/env julia
# ==============================================================================
# Aggregate <v_y^2>(t) over field seeds and repeats
#
# Divides the per-job sums by the number of walkers and averages over field seeds and
# repeats. Output: one array with dimensions (l_c, m, A, T0, t), written to
# mean_sq_vy_cluster.jld2. Run from the repository root.
# Limitation: stops with an error if any expected job file is missing (the file-existence
# check is commented out).
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

include("../simulations/common/save_data.jl")
using Statistics

N = 100000
time_pts = 6001
lc_list = [0.005,0.010,0.015,0.020]
m_list = [0.5,1.0,5.0,10.0]
A_list = [0.001,0.002,0.004,0.008,0.016,0.032,0.064]
T0_list = [0.0,1.0,10.0]

lc_len, m_len, A_len, T0_len = size(lc_list)[1], size(m_list)[1], size(A_list)[1], size(T0_list)[1]

data_dir = "./data/data_files"
sq_avg_mat = zeros(lc_len,m_len,A_len,T0_len,time_pts)

for (ilc,lc) in enumerate(lc_list), (im,m) in enumerate(m_list), (iA,A) in enumerate(A_list), (iT0,T0) in enumerate(T0_list)
    group_name = "lc=$(lc)_m=$(m)_w=1.0"
    #jld2_files = []
    #for seed in 0:9
    #    file = joinpath(data_dir, group_name, "seed=$(seed)", "D=0.0_A=$(A)_T0=$(T0)_simvaryT_vy.jld2")
    #    if isfile(file)
    #        push!(jld2_files, file)
    #    end
    # end
    jld2_files = [joinpath(data_dir, group_name, "seed=$(seed)", "D=0.0_A=$(A)_T0=$(T0)_simvaryT$(run_idx)_vy.jld2") for seed in 0:9 for run_idx in 1:5]
    sq_avg_list = []
    for jld2_file in jld2_files
        sq_avg = sum(read_data_from_jld2(jld2_file, key="vy_sqsum"), dims=1)[1,:]./N
        push!(sq_avg_list, sq_avg)
    end
    if size(sq_avg_list)[1] != 0
        println("lc=$(lc), m=$(m), A=$(A), T0=$(T0)")
        total_sq_avg = mean(sq_avg_list)
        sq_avg_mat[ilc,im,iA,iT0,:] = total_sq_avg
    else
        println("lc=$(lc), m=$(m), A=$(A), T0=$(T0): not found")
    end
end

data_dict = Dict("data"=>sq_avg_mat, "lc"=>lc_list, "m"=>m_list, "A"=>A_list,"T0"=>T0_list, "dims"=>"lc,m,A,T0,sq_avg","t_arr"=>0:0.1:240)
save_dict_to_jld2(data_dict, "mean_sq_vy_cluster.jld2")