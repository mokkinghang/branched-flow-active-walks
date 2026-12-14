# ==============================================================================
# Find missing job outputs and print the commands to rerun them
#
# Compares the expected output files of the sweep with those on disk and prints the
# qsub command for each missing job. The submission line itself is commented out.
# QUEUE_NAME in the QSUB string is a placeholder for a queue of your scheduler.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

import os

# Check missing files

init_mode = "parallel"
diff_mode = "forward"
sim_loop = "sim1"

n = 200
domain = 100
time_max = 500
time_interval = 0.1
freq_plot_intervals = 1000
chunks = 500

# D2_list = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1]
# D2_list = [0.04, 0.06, 0.08, 0.12, 0.14, 0.16, 0.18, 0.25, 0.3, 0.4]
# m_list = [0.5, 1, 5, 10]
# w_list = [1,2]
# rho_list = [2,4]
# A_list = [0.1,0.3,0.5]
# T0_list = [0,1,10]

D2_list = [0.0]
m_list = [0.5, 1.0, 5.0, 10.0]
w_list = [1.0]
rho_list = [1.0,2.0,3.0,4.0]
A_list = [0.001,0.002,0.004,0.008,0.016,0.032,0.064]
T0_list = [0.0,1.0,10.0]
seed_numbers = 10
sim_loop_list = ["simvaryT{}".format(i) for i in range(1,6)]

main_path = "./data/data_files"
QSUB="qsub -b y -cwd -e jobs -o jobs -q QUEUE_NAME"
command1 = " ".join(["time julia simulations/random_field_ensembles/random_field_simulation.jl"])

jld2_file_list = []
# The list of files
for D2 in D2_list:
    for A in A_list:
        for T0 in T0_list:
            for sim_loop in sim_loop_list:
                jld2_file_list.append("D={}_A={}_T0={}_{}_vy.jld2".format(D2,A,T0,sim_loop))
count = 0
for w in w_list:
    for m in m_list:
        for rho in rho_list:
            lc = rho/(2*domain)
            group_name = "lc={}_m={}_w={}".format(round(lc,5),round(m,5),w)
            # print(group_name)
            for seed in range(seed_numbers):
                seed_folder = "seed={}".format(seed)
                path = os.path.join(main_path, group_name, seed_folder)
                jld2_files_in_path = [file for file in os.listdir(path) if file.endswith('jld2') and file != "random_potential.jld2"]
                missing_files = list(set(jld2_file_list) - set(jld2_files_in_path))
                # print(jld2_files_in_path)
                # print(jld2_file_list)
                for file in missing_files:
                    # print(len(missing_files))
                    # print(os.path.join(path, file))
                    run_name_1 = "seed={}".format(seed)
                    run_name_2 = '.'.join(file.split('.jld2')[:-1])
                    # print(file)
                    split_filename = run_name_2.split("_")
                    D = split_filename[0].split("=")[1]
                    A = split_filename[1].split("=")[1]
                    T0 = split_filename[2].split("=")[1]
                    # print("D={},A={},T0={}".format(D,A,T0))

                    whole_command = " ".join([QSUB, command1, str(n), str(time_max), str(time_interval), str(A), str(D2), str(T0), 
                    str(freq_plot_intervals), group_name, run_name_1, run_name_2, init_mode, diff_mode, str(chunks)])                  
                    print(whole_command)
                    count += 1

                    # os.system(whole_command)     

print(count)