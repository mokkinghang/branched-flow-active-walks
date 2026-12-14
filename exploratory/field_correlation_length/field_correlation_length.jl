#!/usr/bin/env julia
# ==============================================================================
# Correlation length of the spike field itself as a function of the spike number N_p
#
# Usage: julia field_correlation_length.jl <l_c>
# For each N_p in 10^(0:0.01:8): generate `field_number` spike fields (w = 1, N = 1024 grid on
# the unit box), subtract the mean, normalise the FFT autocorrelation to C(0) = 1 and integrate
# it along `theta_no` random directions over [-0.5, 0.5]. Writes the curve and two plots to
# ./files/ (the folder must exist).
# Differs from analysis/correlation_radius/correlation_radius_vdot.jl, which uses the
# transverse force c_y/(c + T0) as in the thesis.
# Known issue: the per-N_p sum is divided by theta_no where field_number is meant; both are 10
# here, so the result is unaffected. Fields are not seeded. Very expensive for large N_p.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using FFTW, Interpolations, QuadGK
using Plots; pyplot()
using Statistics
using LaTeXStrings
using JLD2
include("../../simulations/common/save_data.jl")


inter = Dict("constant" => BSpline(Constant()), 
"linear" => BSpline(Linear()), 
"quadratic" => BSpline(Quadratic(Line(OnCell()))),
"cubic" => BSpline(Cubic(Line(OnCell())))
)

gauss(x,y,lc) = exp(-(x*x+y*y)/(lc^2))

function arr_to_func(arr,N)
    x, y = range(-0.5, length=N, 0.5), range(-0.5, length=N, 0.5)

    arr_unscaled = interpolate(arr, inter["linear"])
    arr_scaled = Interpolations.scale(arr_unscaled, x, y)

    return arr_scaled
end

function generate_field_fourier(N,Np,w,lc)
    x_range, y_range = range(-0.5, length=N, 0.5), range(-0.5, length=N, 0.5)
    fp = zeros(N,N)
    fc = [gauss(x,y,lc) for x in x_range, y in y_range]
    for i in 1:Np
        random_pos = rand(1:N,2)
        fp[random_pos...] += w
    end
    u = real.(ifft(fft(fc).*fft(fp)))
    return u
end

function get_correlation(u)
    # We can normalize the corr such that corr(0,0)=1
    corr_unnormalized = ifftshift(real.(ifft(abs.(fft(u)).^2)))
    corr_center = arr_to_func(corr_unnormalized,N)(0,0)
    corr = corr_unnormalized ./ corr_center
    return corr
end

function get_correlation_radius(u,N;theta_no=10,max_lim=0.5)
    corr = get_correlation(u)
    corr_func = arr_to_func(corr,N)
    theta_arr = rand(theta_no)*2pi
    radius = 0
    for theta in theta_arr
        radius += quadgk(r-> corr_func(r*cos(theta),r*sin(theta)), -max_lim, max_lim, rtol=1e-8)[1]
    end
    return radius/(2*theta_no)
end

w = 1
N = 1024

Np_range = [trunc(Int,x) for x in 10 .^ (0:0.01:8)]

field_number = 10
theta_no = 10
lc = parse(Float64,ARGS[1])

radii = []
for Np in Np_range
    println(Np)
    radius1 = 0
    for i in 1:field_number
        u = generate_field_fourier(N,Np,w,lc)
        u = u .- mean(u)
        radius1 += get_correlation_radius(u,N;theta_no=theta_no,max_lim=0.5)
        u = nothing
    end
    push!(radii, radius1/theta_no)
end
the_plot = plot(Np_range, radii, xlabel=L"N_p", ylabel="correlation radius", legends=false, title=L"l_c=%$(lc)", dpi=300)
savefig(the_plot, "./files/Np_plot_lc=$(lc).png")
the_log_plot = plot(Np_range, radii, xlabel=L"N_p", ylabel="correlation radius", legends=false, title=L"l_c=%$(lc)", dpi=300, xaxis=:log)
savefig(the_log_plot, "./files/Np_logplot_lc=$(lc).png")


save_data_to_jld2(radii,"./files/lc=$(lc).jld2")


