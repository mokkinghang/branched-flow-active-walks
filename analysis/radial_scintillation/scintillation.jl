#!/usr/bin/env julia
# ==============================================================================
# Radial scintillation index S(r) of an ensemble-averaged density
#
# hist_to_density: piecewise-constant interpolant of a 2-D histogram on [-domain, domain]^2.
# density_mean(density, r): average over the circle of radius r about the origin (QuadGK).
# scintillation_index(avg_density, avg_sq_density, r) =
#   circle mean of <I^2> / (circle mean of <I>)^2 - 1, with <.> the average over runs.
# domain = 40 and 500 histogram bins are fixed at the top of the file.
# Included by ensemble_average.jl.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using QuadGK, Interpolations
include("../../simulations/common/save_data.jl")

# Change whenever needed
domain = 40
freq_plot_intervals = 500

x_min, x_max = -domain, domain
y_min, y_max = -domain, domain
x = range(x_min, length=freq_plot_intervals, stop=x_max)
y = range(y_min, length=freq_plot_intervals, stop=y_max)

function hist_to_density(hist)
    density_unscaled = interpolate(hist, inter["constant"])
    density_scaled = Interpolations.scale(density_unscaled, x, y)

    return density_scaled
end

function density_mean(density, r)
    integral, _ = quadgk(theta -> density(r*cos(theta), r*sin(theta)), 0, 2*pi, rtol=1e-8)
    integral = integral/(2*pi)
    return integral
end

function scintillation_index(avg_density, avg_sq_density, r)
    return density_mean(avg_sq_density,r) * density_mean(avg_density,r)^(-2) - 1
end

inter = Dict("constant" => BSpline(Constant()), 
"linear" => BSpline(Linear()), 
"quadratic" => BSpline(Quadratic(Line(OnCell()))),
"cubic" => BSpline(Cubic(Line(OnCell())))
)