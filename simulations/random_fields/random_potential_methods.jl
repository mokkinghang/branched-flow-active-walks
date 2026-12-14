#!/usr/bin/env julia
# ==============================================================================
# Correlated random pheromone fields on a periodic grid
#
# generate_potential_2: uniform white noise convolved with a Gaussian (FFT).
# generate_potential_3: spike (shot-noise) field, randomly placed delta peaks convolved
#   with exp(-r^2/l_c^2) by FFT; this is the construction used in the thesis. Here
#   N_p = l_c^-2 and w = 1 are fixed; the thesis runs varied m and w (see
#   analysis/correlation_radius/correlation_radius_vdot.jl for the (l_c, m, w) form).
# generate_potential: wrapper around a random-phase field module (randpot.jl) by the
#   thesis supervisor. That module is not included, so this function cannot run here.
# interpolate_potential: cubic B-spline with periodic extrapolation.
# Field generation is seeded (Random.seed!).
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using DelimitedFiles, Interpolations, FileIO, FFTW, Random
include("../common/save_data.jl")
# include("randpot.jl")

# (cluster-specific interpreter path removed)

function generate_potential()
    Random.seed!(seed)
    lc = rho/(2*domain)
    ϵ=1.0
    Nx,Ny = fourier_interval, fourier_interval
    corr=GaussCorr(n=[Nx,Ny],s=ϵ,l=lc)
    pot=RandPot2D{GaussCorr}(corr)
    pot_arr = pot.u
    pot_arr = pot_arr .- minimum(pot_arr)
    return pot_arr
end

function generate_potential_2()
    # This function generates the random potential based on convolution between uniform white noise and Gaussian function
    Random.seed!(seed)
    N = fourier_interval
    gauss(x,y,lc) = exp(-(x*x+y*y)/(2*lc^2))
    non_negative = false
    u = zeros(N,N)
    lc = rho/(2*domain)
    x_range, y_range = range(-0.5, length=N, 0.5), range(-0.5, length=N, 0.5)
    while !non_negative
        f = [gauss(x,y,lc) for x in x_range, y in y_range]
        p = rand(N,N)
        u = real.(ifft(fft(f).*fft(p)))/N
        non_negative = (minimum(u) >= 0)
    end
    return u
end

function generate_potential_3()
    Random.seed!(seed)
    # This function generates the random potential based on convolution between uniformly distributed Dirac-delta functions and Gaussian function
    N = fourier_interval
    lc = rho/(2*domain)
    Np = lc^(-2)
    w = 1
    gauss(x,y,lc) = exp(-(x*x+y*y)/(lc^2))  # Note the different definition of gauss func from generate_potential_2()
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

# function load_potential()
    
#     potential_filename = joinpath(run_name_1_directory, "random_potential.txt")
    
#     potential = readdlm(potential_filename, Float64)
#     potential = potential .- minimum(potential)
    
#     return potential
    
# end

function interpolate_potential(potential)

    x = range(x_min, length=fourier_interval, stop=x_max)
    y = range(y_min, length=fourier_interval, stop=y_max)

    v_unscaled = interpolate(potential, inter["cubic"])
    v_scaled = Interpolations.scale(v_unscaled, x, y)
    v = extrapolate(v_scaled, Periodic())
    
    return v
end

function save_args()
    save_data_to_json(ARGS, joinpath(run_name_1_directory, "potential_args.json"))
end

inter = Dict("constant" => BSpline(Constant()), 
"linear" => BSpline(Linear()), 
"quadratic" => BSpline(Quadratic(Line(OnCell()))),
"cubic" => BSpline(Cubic(Line(OnCell())))
)

