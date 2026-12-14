# ==============================================================================
# Kernel-steering pipeline: polar scintillation index from a KDE density
#
# get_density_from_coor: kernel density estimate of walker positions (default bandwidth if 0).
# polar_scintillation_index(density, r; origin): <I^2>/<I>^2 - 1 over the circle of radius r.
# get_multiple_coors / get_mean_scintillation: repeated runs and their mean S(r); these call
# names (ode_solver keyword show_plot, get_density, scintillation_index) that this version
# does not define, so only the first three functions are usable. Left unfinished.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using KernelDensity, Distributions, QuadGK
include("ODE_solver.jl")


function get_density_from_coor(ant_coor_x_flattened, ant_coor_y_flattened, intervals; bandwidth=0)
    if bandwidth == 0
        ker = kde((ant_coor_x_flattened, ant_coor_y_flattened))
    else
        ker = kde((ant_coor_x_flattened, ant_coor_y_flattened), bandwidth=(bandwidth, bandwidth))
    end
    x = range(-domain, length=intervals, stop=domain)
    y = range(-domain, length=intervals, stop=domain)
    density_array = Distributions.pdf(ker, x, y)
    density_unscaled = interpolate(density_array, inter["linear"])
    density = Interpolations.scale(density_unscaled, x, y)
    return density
end

function polar_density_mean(density, r; origin=(0,0))
    orig_x, orig_y = origin
    integral, _ = quadgk(theta -> density(r*cos(theta)-orig_x, r*sin(theta)-orig_y), -π, π, rtol=1e-8)
    integral = integral/(2π)
    return integral
end

function polar_density_squared_mean(density, r; origin=(0,0))
    orig_x, orig_y = origin
    integral, _ = quadgk(theta -> density(r*cos(theta)-orig_x, r*sin(theta)-orig_y)^2, -π, π, rtol=1e-8)
    integral = integral/(2π)
    return integral
end

function polar_scintillation_index(density, r; origin=(0,0))
    return polar_density_squared_mean(density, r; origin=origin)/(polar_density_mean(density, r; origin=origin))^2-1
end

function get_multiple_coors(n, A, solve_times)
    ant_coor_x_array = []
    ant_coor_y_array = []
    for i in 1:solve_times
        ant_coor_x, ant_coor_y, _ = ode_solver(n, speed, random_direction=true, show_plot=false)
        push!(ant_coor_x_array, ant_coor_x)
        push!(ant_coor_y_array, ant_coor_y)
    end
    return ant_coor_x_array, ant_coor_y_array
end

function get_mean_scintillation(ant_coor_x_array, ant_coor_y_array, delta_radius; bandwidth=0)
    radius = 0:delta_radius:domain
    solve_times = length(ant_coor_x_array)
    sci_indices = []
    for i in 1:solve_times
        density = get_density(ant_coor_x_array[i], ant_coor_y_array[i], bandwidth=bandwidth)
        push!(sci_indices, [scintillation_index(density, r) for r in radius])
    end
    sci = sum(sci_indices)./solve_times
    return sci
end