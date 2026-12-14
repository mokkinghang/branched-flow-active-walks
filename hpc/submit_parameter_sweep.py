# ==============================================================================
# Parameter sweep: one batch job per (field seed, repeat, m, l_c, A, T0)
#
# Builds Sun Grid Engine `qsub` command lines for
# simulations/random_field_ensembles/random_field_simulation.jl and submits them.
# Run from the repository root. QUEUE_NAME in the QSUB string is a placeholder for a
# queue of your scheduler. Part of the A list is commented out in the loop definition.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

import os
from math import ceil

init_mode = "parallel"
diff_mode = "forward"
sim_loops = ["simvaryT1","simvaryT2","simvaryT3","simvaryT4","simvaryT5"]

n = 200
domain = 100
time_max = 500
time_interval = 0.1
freq_plot_intervals = 1000
chunks = 500

m_list = [0.5,1.0,5.0,10.0]
# A_list = [0.001,0.002,0.004,0.008]
A_list = [0.016,0.032,0.064]
T0_list = [0.0,1.0,10.0]
D2_list = [0.0]
w_list = [1.0]
rho_list = [1.0,2.0,3.0,4.0]

seed_numbers = 10

commands_list = []

for sim_loop in sim_loops:
    for m in m_list:
        for w in w_list:
            for rho in rho_list:
                for D2 in D2_list:
                    for A in A_list:
                        for T0 in T0_list:
                            lc = rho/(2*domain)
                            group_name = "lc={}_m={}_w={}".format(round(lc,5),round(m,5),w)

                            run_number_per_seed = 1

                            seed_list = range(seed_numbers)
                            run_name_1_list = ["seed={}".format(seed) for seed in seed_list]
                            run_name_2_list = ["D={}_A={}_T0={}_{}".format(D2,A,T0,sim_loop) for i in range(run_number_per_seed)]

                            QSUB="qsub -b y -cwd -e jobs -o jobs -q QUEUE_NAME"

                            command1 = " ".join(["time julia simulations/random_field_ensembles/random_field_simulation.jl"])

                            for run_name_1 in run_name_1_list:
                                for run_name_2 in run_name_2_list:
                                    whole_command = " ".join([QSUB, command1, str(n), str(time_max), str(time_interval), str(A), str(D2), str(T0), 
                                    str(freq_plot_intervals), group_name, run_name_1, run_name_2, init_mode, diff_mode, str(chunks)])
                                    print(whole_command)
                                    commands_list.append(whole_command)
                                    os.system(whole_command)

print(len(commands_list))