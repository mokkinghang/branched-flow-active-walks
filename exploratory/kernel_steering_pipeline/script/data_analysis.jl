# ==============================================================================
# Kernel-steering pipeline: densities and polar scintillation index
#
# get_density / plot_density: kernel density estimate (KernelDensity.jl) of the stored walker
# positions of one run. get_polar_scintillation_index and plot_average_polar_scintillation_index:
# S(r) about a chosen origin for one run or averaged over seeds and runs (src/scintillation_kde.jl).
# plot_along_r / plot_along_theta: profiles of the density.
# Limitation: the KDE bandwidth sets the small-scale fluctuations and therefore S(r).
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using Plots
gr()

include("random_potential_tasks.jl")
include("../src/scintillation_kde.jl")

function get_density(proj_name, task_name, seed, run_group; bandwidth=0.001, save_plot = true, clim=nothing)
    if proj_name == "random_potential_simulation"
        load_rp_subtask(task_name, seed, conv_field=false)
    end
    data_dir = join(["./data/", proj_name, "/", task_name, "/simulation_data.jld2"])
    group_dir = join([seed, "/", run_group, "/"])
    file = jldopen(data_dir, "r")
    n = file[join([group_dir, "run_info"])]["n"]
    
    # Get fourier_interval from task
    intervals = file["task_info"][4]
    ant_coor_x_flattened = reduce((x,y)->cat(x,y,dims=1),(file[join([group_dir, "ant_coor_x/ant_", i])] for i in 1:n))
    ant_coor_y_flattened = reduce((x,y)->cat(x,y,dims=1),(file[join([group_dir, "ant_coor_y/ant_", i])] for i in 1:n))
    close(file)
    
    density = get_density_from_coor(ant_coor_x_flattened, ant_coor_y_flattened, intervals; bandwidth=bandwidth)
    
    if save_plot
        plot_density(proj_name, task_name, seed, run_group, density; bandwidth=bandwidth, clim=clim)
    end

    return density
end

# To plot the density of ant tracks using kernel density approach, the proj_name is not necessarily random_potential_simulation (for it may apply to some self-made potential fields
function plot_density(proj_name, task_name, seed, run_group, density; bandwidth=0.001, clim=nothing)
    data_dir = join(["./data/", proj_name, "/", task_name, "/simulation_data.jld2"])
    run_dir = join(["./data/", proj_name, "/", task_name, "/seed ", seed, "/", run_group])
    file = jldopen(data_dir, "r")
    # Get fourier_interval from task
    intervals = file["task_info"][4]
    close(file)
    x_range, y_range = range(-domain, length=fourier_interval, domain), range(-domain, length=fourier_interval, domain)
    if clim == nothing
        density_plot = heatmap(x_range, y_range, density', dpi=300, title=join(["Density plot, bandwidth = ", bandwidth]))
    else
        density_plot = heatmap(x_range, y_range, density', dpi=300, title=join(["Density plot, bandwidth = ", bandwidth]), clim=clim)
    end
    savefig(density_plot, join([run_dir, "/density_plot_bandwidth_", bandwidth, ".png"]))
end

# Get the array of scintillation index with respect to change of position; one may choose coor_system as either "polar" or "cartesian"
function get_polar_scintillation_index(density; origin=(0,0), interval=0.01)
    r_range = 0:interval:domain*0.95
    return r_range, map(r->polar_scintillation_index(density, r; origin=origin), r_range)
end
    
function plot_polar_scintillation_index(proj_name, task_name, seed, run_name, density; origin=(0,0), interval=0.01)
    range, scin_array = get_polar_scintillation_index(density; origin=origin, interval=interval)
    save_dir = join(["./data/", proj_name, "/", task_name, "/seed ", string(seed), "/", run_name, "/scintillation_plot.png"])
    scin_plot=plot(range, scin_array, dpi=300, title="Scintillation index", xlabel="r", ylabel="scintillation index", legend=false)
    savefig(scin_plot, save_dir)
end    

######################################################
##### Carteisan #####
###...###
##### Cartesian #####
######################################################

# get the average scintillation index for different generated random fields from different subtasks (seeds) and runs
function plot_average_polar_scintillation_index(proj_name, task_name, seeds_array, runs_array, plot_name; origin=(0,0), interval=0.01, bandwidth=0.01, data_plots=true, plot_numbers=10)
    if length(seeds_array) != length(runs_array)
        println("The lengths of subtasks_array and runs_array should be the same.")
        return 0
    end
    save_dir = join(["./data/", proj_name, "/", task_name, "/Average_scintillation_index_", plot_name, ".png"])
    range = 0:interval:domain*0.95
    no_points = length(range)
    average_scin_array = zeros(no_points)
    for i in 1:length(seeds_array)
        density = get_density(proj_name, task_name, seeds_array[i], runs_array[i]; bandwidth=bandwidth, save_plot = false, clim=nothing)
        plot_density(proj_name, task_name, seeds_array[i], runs_array[i], density)
        average_scin_array = average_scin_array .+ get_polar_scintillation_index(density; origin=origin, interval=interval)[2]./length(seeds_array)
        if data_plots
            radius_plot_range = 0:domain*0.95/plot_numbers:domain*0.95
            theta_plot_range = -π:2π/plot_numbers:π
            for radius in radius_plot_range
                plot_along_theta(density, radius, proj_name, task_name, seeds_array[i], runs_array[i])
            end
            plot_along_r(density, proj_name, task_name, seeds_array[i], runs_array[i])
        end
        
    end
    scin_plot=plot(range, average_scin_array, dpi=300, title="Average scintillation index", xlabel="r", ylabel="scintillation index", legend=false)
    savefig(scin_plot, save_dir)
end
    
function plot_along_r(density, proj_name, task_name, seed, run_name; interval=0.01, origin=(0,0))
    r_range = 0:interval:domain*0.95
    save_dir = join(["./data/", proj_name, "/", task_name, "/seed ", string(seed), "/", run_name, "/plot_along_r.png"])
    theplot = plot(r_range, r->polar_density_mean(density, r;origin=origin), title="Plot along r", xlabel="r", ylabel="mean density", dpi=300, legend=false)
    savefig(theplot, save_dir)
end

function plot_along_theta(density, radius, proj_name, task_name, seed, run_name; interval=0.01, origin=(0,0))
    theta_range = -π:interval:π
    save_dir = join(["./data/", proj_name, "/", task_name, "/seed ", string(seed), "/", run_name, "/plot_along_angle_r=", radius, ".png"])
    theplot = plot(theta_range, angle->density(radius*cos(angle)-origin[1], radius*sin(angle)-origin[2]), title=join(["Plot along polar angle, r = ", radius]), xlabel="theta", ylabel="density", dpi=300, legend=false)
    savefig(theplot, save_dir)
end


    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    



