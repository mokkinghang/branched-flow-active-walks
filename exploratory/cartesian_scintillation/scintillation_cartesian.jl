# ==============================================================================
# Cartesian scintillation index S(x) (early standalone function set)
#
# scintillation_index_cart(density, x) = <I^2>_y / <I>_y^2 - 1, averaging over y in
# [-domain, domain] at fixed x (QuadGK); the polar functions repeat scintillation_kde.jl.
# This is the only available code for the Cartesian index. It is NOT the pipeline that
# produced the thesis Chapter 6 results, which is not available.
# Unresolved dependencies: include("ODE_solver.jl") refers to a companion solver that is not
# included; the functions expect the globals domain, x_freq, y_freq and inter; get_multiple_coors
# and get_mean_scintillation call names that are not defined here.
# Known issue: density_mean_cart(density_array, x) integrates the global `density` rather than
# its argument.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using KernelDensity, Distributions, QuadGK
include("ODE_solver.jl")

function density_mean_polar(density, r)
    integral, _ = quadgk(theta -> density(r*cos(theta), r*sin(theta)), -π, π, rtol=1e-8)
    integral = integral/(2π)
    return integral
end

function density_squared_mean_polar(density, r)
    integral, _ = quadgk(theta -> density(r*cos(theta), r*sin(theta))^2, -π, π, rtol=1e-8)
    integral = integral/(2π)
    return integral
end

    
function scintillation_index_polar(density, r)
    return density_squared_mean_polar(density, r)/(density_mean_polar(density, r))^2-1
end










function get_density_cart(density_array, interval)
    density_unscaled = interpolate(density_array, inter["constant"])
    density = Interpolations.scale(density_unscaled, x_freq, y_freq)    
end

function density_mean_cart(density_array, x)
    integral, _ = quadgk(y -> density(x,y), -domain, domain, rtol=1e-8)
    integral = integral/(2*domain)
    return integral
end

function density_squared_mean_cart(density, x)
    integral, _ = quadgk(y -> density(x,y)^2, -domain, domain, rtol=1e-8)
    integral = integral/(2*domain)
    return integral
end

function scintillation_index_cart(density, x)
    return density_squared_mean_cart(density, x)/(density_mean_cart(density, x))^2-1
end
    
# function density_mean_cart2(density_array, x)
#     integral, _ = quadgk(y -> density(y,x), -domain, domain, rtol=1e-8)
#     integral = integral/(2*domain)
#     return integral
# end

# function density_squared_mean_cart2(density, x)
#     integral, _ = quadgk(y -> density(y,x)^2, -domain, domain, rtol=1e-8)
#     integral = integral/(2*domain)
#     return integral
# end

# function scintillation_index_cart2(density, x)
#     return density_squared_mean_cart2(density, x)/(density_mean_cart2(density, x))^2-1
# end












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