#!/usr/bin/env julia
# ==============================================================================
# Correlation radius of the transverse force f = c_y / (c + T0)
#
# generate_field_fourier: spike field with parameters (l, m, w) on the unit box.
# grad_fourier_arr: spectral derivative d/dy.
# get_correlation: FFT autocorrelation; vdot_radius averages it over `avg_over` fields.
# get_correlation_radius returns sqrt( 0.5 * integral of C_f(x, 0) over [-0.5, 0.5] ) in
# unit-box units. The thesis r_c (two-sided integral, physical units) is this value divided
# by sqrt(domain), i.e. by 10 for domain = 100. This conversion is derived in
# docs/numerical_methods.md from the definitions; the script has not been rerun to confirm it.
# The fields of this script are not seeded.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using FFTW, Interpolations, QuadGK
# using Plots; pyplot()
using Statistics
# using LaTeXStrings
using ForwardDiff

include("../../simulations/common/save_data.jl")

inter = Dict("constant" => BSpline(Constant()), 
"linear" => BSpline(Linear()), 
"quadratic" => BSpline(Quadratic(Line(OnCell()))),
"cubic" => BSpline(Cubic(Line(OnCell())))
)

gauss(x,y,l;epsilon=1) = epsilon*exp(-(x*x+y*y)/(l^2))

function arr_to_func(arr,N)
    x, y = range(-0.5, length=N, 0.5), range(-0.5, length=N, 0.5)

    arr_unscaled = interpolate(arr, inter["linear"])
    arr_scaled = Interpolations.scale(arr_unscaled, x, y)

    return arr_scaled
end

function generate_field_fourier(N,l,m,w;epsilon=1)
    Np = m*l^(-2)  # m is the number of spikes per correlation length squared
    x_range, y_range = range(-0.5, length=N, 0.5), range(-0.5, length=N, 0.5)
    fp = zeros(N,N)
    fc = [gauss(x,y,l,epsilon=epsilon) for x in x_range, y in y_range]
    for i in 1:trunc(Int,round(Np))
        random_pos = rand(1:N,2)
        fp[random_pos...] += w
    end
    u = real.(ifft(fft(fc).*fft(fp)))
    return u
end

function get_correlation(field,arr_dim)
    # We can normalize the corr such that corr(0,0)=1
    corr = ifftshift(real.(ifft(abs.(fft(field)).^2)))/N^2
    corr_center = arr_to_func(corr,arr_dim)(0,0)
    return corr, corr_center
end

function get_correlation_radius(mean_corr_arr;max_lim=0.5,epsilon=1)
    corr_func = arr_to_func(mean_corr_arr,N)
    radius = 0
    try
        radius = 0.5*quadgk(r->corr_func(r,0), -max_lim, max_lim, rtol=1e-8)[1]
    catch
        radius = NaN
    end
    return radius^0.5
end

function grad_fourier_arr(u,N)
    n = [N,N]
    L = [1,1]
    ky = [ ((j>n[2]÷2) ? float(j-n[2]) : float(j))*2*π/L[2] for i in range(0,length=n[1]), j in range(0,length=n[2])]
    uy = ifft(im*ky.*fft(u))
    return real.(uy)
end

function grad_fourier_func(u,N)
    uy_arr = grad_fourier_arr(u,N)
    uy_func = arr_to_func(uy_arr,N)
    return (x,y)->uy_func(x,y)
end

function vdot_radius(N,l,m,w,T0;N2=N2,avg_over=10)
    function vdot(c,cy,T0)
        return cy./(c.+T0)
    end

    mean_corr_arr = zeros(N2,N2)
    field_means = []
    field_vars = []
    vdot_vars_corr_center = []
    vdot_vars_direct = []

    for _ in 1:avg_over
        u = generate_field_fourier(N,l,m,w)
        u_mean, u_var = mean(u), var(u)
        push!(field_means, u_mean)
        push!(field_vars, u_var)
        cy = grad_fourier_arr(u,N)
        c = u
        vdot_arr = vdot(c,cy,T0)
        var_f = var(vdot_arr)   # variance of vdot field
        corr_arr, corr_center = get_correlation(vdot_arr,N2)
        mean_corr_arr = mean_corr_arr + corr_arr/avg_over
        push!(vdot_vars_corr_center, corr_center)
        push!(vdot_vars_direct, var_f)
    end

    vdot_radius = get_correlation_radius(mean_corr_arr)
    field_mean = mean(field_means)
    field_var = mean(field_vars)
    vdot_var_direct = mean(vdot_vars_direct)
    vdot_var_corr_center = mean(vdot_vars_corr_center)

    return vdot_radius, field_mean, field_var, vdot_var_corr_center, vdot_var_direct
end

function get_m_w_arrs(mode,param)
    m_arr, w_arr = [], []
    if mode == "w_const"
        m_arr = 10 .^ (-1:0.1:1)
        w_arr = [param for m in m_arr]
    elseif mode == "m_const"
        w_arr = 10 .^ (-1:0.1:1)
        m_arr = [param for w in w_arr]       
    elseif mode == "mean_const"
        m_arr = 10 .^ (-1:0.1:1)
        w_arr = m_arr .^ (-1) .* param
    elseif mode == "var_const"
        m_arr = 10 .^ (-1:0.1:1)
        w_arr = m_arr .^ (-0.5) .* param
    elseif mode == "custom1"
        m_arr = [round((i*0.5)^(-1),digits=5) for i in 15:-1:1]
        w_arr = m_arr .^ (-1) * param ^ 0.5
    elseif mode == "custom2"
        m_arr = [round(i,digits=5) for i in [3.,4.,5.,6.,7.,8.,9.,10.,15.,20.]]
        w_arr = m_arr .^ (-1) * param ^ 0.5
    end
    return m_arr, w_arr
end

mode = ARGS[1]
sim_name = ARGS[2]
param = tryparse(Float64, ARGS[3])
l = tryparse(Float64, ARGS[4])
N = tryparse(Int, ARGS[5])

println(ARGS)

m_arr, w_arr = get_m_w_arrs(mode,param)

N2 = N
T0_arr = [0,0.05,0.1,0.5,1,5,10]

m_arr_size = size(m_arr)[1]
T0_arr_size = size(T0_arr)[1]

vdot_radius_arr = zeros(m_arr_size, T0_arr_size)
field_means_arr = zeros(m_arr_size, T0_arr_size)
field_vars_arr = zeros(m_arr_size, T0_arr_size)
vdot_vars_arr_corr_center = zeros(m_arr_size, T0_arr_size)
vdot_vars_arr_direct = zeros(m_arr_size, T0_arr_size)

for (i,m) in enumerate(m_arr)
    for (j,T0) in enumerate(T0_arr)
        println("m=$(m), T0=$(T0)")
        w = w_arr[i]
        vdot_r, field_mean, field_var, vdot_var_corr_center, vdot_var_direct = vdot_radius(N,l,m,w,T0)
        vdot_radius_arr[i,j] = vdot_r
        field_means_arr[i,j] = field_mean
        field_vars_arr[i,j] = field_var
        vdot_vars_arr_corr_center[i,j] = vdot_var_corr_center
        vdot_vars_arr_direct[i,j] = vdot_var_direct
    end
end

data_dict = Dict()
data_dict["T0_arr"] = T0_arr
data_dict["m_arr"] = m_arr
data_dict["w_arr"] = w_arr
data_dict["vdot_radius_arr"] = vdot_radius_arr
data_dict["field_means_arr"] = field_means_arr
data_dict["field_vars_arr"] = field_vars_arr
data_dict["vdot_vars_arr_direct"] = vdot_vars_arr_direct
data_dict["vdot_vars_arr_corr_center"] = vdot_vars_arr_corr_center
data_dict["dim_tag"] = ["m","T0"]

save_dict_to_jld2(data_dict, "data/$(sim_name).jld2")