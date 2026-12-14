# ==============================================================================
# Kernel-steering pipeline: field generation call and interpolation
#
# generate_potential(task, seed) runs `python ./src/generate_random_potential.py task seed`
# (run from the pipeline folder); load_potential reads its text output; interpolate_potential
# builds a cubic B-spline. `inter` holds the Interpolations.jl B-spline types.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using DelimitedFiles, Interpolations, Plots, FileIO, JLD2, FileIO
gr()

# Set the variables such as x_min, x_max, x, y in relation to domain and fourier_interval
function set_intervals_for_potential(domain, fourier_interval)
    global x_min, x_max, y_min, y_max, interval_x, interval_y = -1*domain, domain, -1*domain, domain, fourier_interval, fourier_interval
    global x, y = range(-domain, length=fourier_interval, domain), range(-domain, length=fourier_interval, domain)
end

function generate_potential(task_name, seed)
    command = `python ./src/generate_random_potential.py $task_name $seed` 
    run(command)
end

function load_potential(seed)
    potential_filename = "random_potential_temp.txt"
    potential = readdlm(join([task_dir, "/random_potential_temp.txt"]), Float64)
    potential = potential .- minimum(potential)
    
    cd(task_dir) do
        mkdir(join(["seed ", string(seed)]))
        jldopen(data_file, "a+") do file
            file[join([string(seed), "/potential"])] = potential
        end
        rm(potential_filename)
        p_potential = contour(x, y, potential, fill=true, title="Pheromone field", dpi=300)
        savefig(p_potential, join(["./seed ", seed, "/Pheromone_field.png"]))
    end
    
    return potential
    
end

function interpolate_potential(potential)

    v_unscaled = interpolate(potential, inter["cubic"])
    v_scaled = Interpolations.scale(v_unscaled, x, y)
    v = extrapolate(v_scaled, Periodic())
    
    return v
end

inter = Dict("constant" => BSpline(Constant()), 
"linear" => BSpline(Linear()), 
"quadratic" => BSpline(Quadratic(Line(OnCell()))),
"cubic" => BSpline(Cubic(Line(OnCell())))
)
    
