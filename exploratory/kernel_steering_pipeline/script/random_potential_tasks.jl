# ==============================================================================
# Kernel-steering pipeline: cached tasks, subtasks and runs
#
# start_rp_task(domain, rho, fourier_interval): creates data/random_potential_simulation/<task>/
#   with simulation_data.jld2 holding the task parameters.
# start_rp_subtask(task, seed, dx, dy, dphi): generates the field for one seed
#   (src/generate_random_potential.py), stores it and the FFT sensing tables
#   (src/integrations_and_kernels.jl) in the same JLD2 file, so they are computed once.
# load_rp_subtask: reloads the cached field and tables and builds the interpolants
#   plus_func = R + L and minus_func = R - L.
# check_convoluted_field_accuracy: compares the cached FFT table with direct quadrature at one
#   random point and heading (recorded results: kernel_steering_main.ipynb, README.md).
#   The second @time measures the println only, not the table evaluation.
# run_rp_simulation: integrates n walkers (src/ODE_solver.jl) and stores each run under
#   seed/Run k in the JLD2 file.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using Dates, DelimitedFiles, Interpolations, Plots, FileIO, JLD2
gr()

include("../src/random_potential.jl")
include("../src/integrations_and_kernels.jl")
include("../src/ODE_solver.jl")
include("../src/custom_potential.jl")

global proj_dir = "./data/random_potential_simulation/"

function set_proj_dir(proj_name)
    global proj_dir = join(["./data/", proj_name, "/"])
end

function set_potential_parameters(domain_, rho_, fourier_interval_, task_name_)
    global domain = domain_
    global rho = rho_
    global fourier_interval = fourier_interval_
    global task_name = task_name_
end

function set_task_dir(task_name)
    global task_dir = join([proj_dir, task_name])
end

function set_subtask_dir(task_name, seed)
    set_task_dir(task_name)
    global subtask_dir = join([task_dir, "/seed ", string(seed)])
end

function set_seed(seed_)
    global seed = seed_
end

function set_simulation_parameters(n_, sim_, A_, speed_, threshold_, D2_, β_, α_max_, tspan_, time_interval_)
    global n, sim, A, speed, threshold, D2, β, α_max, tspan, time_interval = n_, sim_, A_, speed_, threshold_, D2_, β_, α_max_, tspan_, time_interval_
end

function set_potential(potential_)
    global potential = potential_
end

data_file = "simulation_data.jld2"

# Make project and task folders; specify task name, domain, rho, fourier_interval and save these infos to data file
function start_rp_task(domain, rho, fourier_interval ;task_name=Dates.format(Dates.now(), "yyyy-mm-dd HHhMM"))
    set_proj_dir("random_potential_simulation")
    set_potential_parameters(domain, rho, fourier_interval, task_name)
    task_info = (task_name, domain, rho, fourier_interval)
    if !isdir("./data")
        mkdir("./data")
    end
    if !isdir(proj_dir)
        mkdir(proj_dir)
    end
    
    set_task_dir(task_name)

    cd(proj_dir) do
        
        if isdir(task_name)
            println("The task already exists. Please perform load_rp_task instead.")
        else
            mkdir(task_name)
            cd(task_name)
            
            jldopen(data_file, "w") do file
                file["task_info"] = task_info
            end
        end        
    end
end

# Specify the random seed used to generate potential field, save potential field and generate the fft_convoluted_field and save it as array
# in the data file for future simulation (interpolate it when needed)
function start_rp_subtask(task_name, seed, dx, dy, dφ)
    set_proj_dir("random_potential_simulation")
    set_task_dir(task_name)
    set_subtask_dir(task_name, seed)
    set_seed(seed)
    if !isdir(task_dir)
        println("Perform start_rp_task to open a new task first.")
    else
        file = jldopen(join([task_dir, "/", data_file]), "a+")
        _, domain, rho, fourier_interval = file["task_info"]
        file[join([string(seed), "/conv/intervals"])] = (dx, dy, dφ)
        close(file)
        set_intervals_for_potential(domain, fourier_interval)
        set_potential_parameters(domain, rho, fourier_interval, task_name)
        
        potential_filename = "random_potential_temp.txt"
        println("Generating potential ...")
        generate_potential(task_name, seed)
        potential = load_potential(seed)
        println("Interpolating potential ...")
        v = interpolate_potential(potential)
        println("Convolution in progress ...")
        fft_convoluted_field(domain, v, r, seed, dx, dy, dφ)
    end
end
    
# Interpolate the fft_convoluted_field and save them to plus_func, minus_func to ready the simulation in the same session
function load_rp_subtask(task_name, seed; conv_field=true)
    set_proj_dir("random_potential_simulation")
    set_subtask_dir(task_name, seed)
    set_seed(seed)

    if !isdir(task_dir)
        println("Perform start_rp_task to open a new task first.")
        return 0
    else
        if !isdir(subtask_dir)
            println("Perform start_rp_subtask to open a new subtask first.")
            return 0
        end        
    end
    
    cd(task_dir) do
        file = jldopen(data_file, "r")
        task_name, domain, rho, fourier_interval = file["task_info"]
        set_potential_parameters(domain, rho, fourier_interval, task_name)
        set_potential(file[join([seed, "/potential"])])
        close(file)
        set_intervals_for_potential(domain, fourier_interval)
        if conv_field
            println("Interpolating the convoluted field ... ")
            global plus_func, minus_func = interpolate_fft_convoluted_field(domain, seed)
        end
       
    end
end

# Set the domain and intervals; input the potential and save it as array
# function start_cp_task(domain, fourier_interval, v;task_name=Dates.format(Dates.now(), "yyyy-mm-dd HHhMM"))
#     set_proj_dir("custom_potential_simulation")
#     set_potential_parameters(domain, nothing, fourier_interval, task_name)
#     task_info = (task_name, domain, nothing, fourier_interval)
#     if !isdir("./data")
#         mkdir("./data")
#     end
#     if !isdir(proj_dir)
#         mkdir(proj_dir)
#     end
    
#     set_task_dir(task_name)

#     cd(proj_dir) do
        
#         if isdir(task_name)
#             println("The task already exists. Please perform load_cp_task instead.")
#         else
#             mkdir(task_name)
#             cd(task_name)
            
#             jldopen(data_file, "w") do file
#                 file["task_info"] = task_info
#             end
#         end        
#     end
        
# end

# function load_cp_task(task_name, v; conv_field=true)
#     set_proj_dir("custom_potential_simulation")
#     println("Saving potential ... ")
#     load_cp_potential(v)
#     if conv_field
#         println("Convoluting field ... ")
        
#     end
# end



function check_convoluted_field_accuracy(task_name, seed)
    point = ((rand()-0.5)*domain*2, (rand()-0.5)*domain*2)
    angle = 2π*rand()
    println(join(["Point: ", point]))
    println(join(["Angle: ", rad2deg(angle), " degrees."]))
    data_dir = join([proj_dir, task_name, "/", data_file])
    group_dir = join([seed, "/potential"])
    file = jldopen(data_dir, "r")
    potential = file[group_dir]
    close(file)
    v = interpolate_potential(potential)
    @time plus_value, minus_value = integrate_with_kernel(v, point[1], point[2], r, angle)
    println(join(["By numerical integration, R+L = ", plus_value, ", R-L = ", minus_value, "."]))
    println(join(["(R-L)/(R+L) = ", minus_value/plus_value]))
    pl, mi = plus_func(point[1], point[2], angle), minus_func(point[1], point[2], angle)
    @time println(join(["By FFT, at point, R+L = ", pl, ", R-L = ", mi, "."]))
    println(join(["(R-L)/(R+L) = ", mi/pl]))
end



function run_rp_simulation(task_name_, seed_, n; sim="fixed_speed", A=1, speed=1, threshold=0, D2=0, β=1, α_max=-1., tspan=(0., 10.), time_interval=0.1, save_plot=true)
    
    if task_name_ != task_name
        println(join(["The current task_name is ", task_name, ", and you entered ", task_name_, ". Load the task first."]))
        return 0
    end
    if seed_ != seed
        println(join(["The current seed is ", seed, ", and you entered ", seed_, ". Load the subtask first."]))
        return 0
    end
    
    set_simulation_parameters(n, sim, A, speed, threshold, D2, β, α_max, tspan, time_interval)
    
    run_info = Dict("n" => n, "sim" => sim, "A" => A, "speed" => speed,
    "threshold" => threshold, "D2" => D2, "β" => β, "α_max" => α_max, "tspan"=>tspan,
    "time_interval"=>time_interval)
    
    
    
    cd(subtask_dir) do
        dirs = filter(x -> isdir(joinpath(pwd(), x)), readdir(pwd()))
        global num_of_run = 0
        for dir in dirs
            if startswith(dir, "Run")
                num_of_run = num_of_run + 1
            end
        end
    end
    run_dir = join(["Run ", string(num_of_run+1)])
    cd(subtask_dir) do
        mkdir(run_dir)
        writedlm(join([run_dir, "/run_info.txt"]), run_info, ": ")
        global save_group = join([seed, "/", run_dir])
        println(join(["seed = ", seed, ", ", run_dir]))
        file = jldopen("../simulation_data.jld2", "a+")
        file[join([save_group, "/run_info"])] = run_info
        close(file)
    end

    ode_solver(n, speed; save_group=save_group, random_direction=true, init_pos=(0,0), init_direction=nothing, sim="fixed_speed", save_plot=save_plot)
    
    
end