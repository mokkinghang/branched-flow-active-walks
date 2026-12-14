# ==============================================================================
# Kernel-steering pipeline: simple test fields
#
# block (rectangular patch) and snd (Gaussian) test fields; load_cp_potential samples a
# field function on the grid. The matching task functions are commented out in
# script/random_potential_tasks.jl.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using DelimitedFiles, Interpolations, Plots, FileIO, JLD2
gr()

include("random_potential.jl")

function block(xmin, xmax, ymin, ymax, pher)
    if x>xmin && x<xmax && y>ymin && y<ymax
        return pher
    else
        return 0
    end
end

# Standard normal distribution
function snd(center, sd)
    return exp(-((x-center[1])^2/sd[1]^2+(y-center[2])^2/sd[2]^2))
end

function load_cp_potential(v)
    xrange, yrange = -domain:fourier_interval:domain, -domain:fourier_interval:domain
    potential = [v(i, j) for j in yrange, i in xrange]
    
    cd(task_dir) do
        jldopen(data_file, "a+") do file
            file["potential"] = potential
        end
        
        p_potential = contour(xrange, yrange, potential, fill=true, title="Pheromone field", dpi=300)
        savefig(p_potential, "Pheromone_field.png")
    end
end