# ==============================================================================
# Kernel-steering pipeline: sensing kernels and FFT tables (first version)
#
# Earlier version of simulations/finite_radius/integrations_and_kernels.jl with the same
# construction: smoothed quarter-disc kernels for R + L and R - L, convolved with the field by
# scipy.signal.fftconvolve for every heading on the grid; here the tables are stored in the
# task JLD2 file and reloaded by interpolate_fft_convoluted_field. a = 20 and r = 1 are fixed.
# integrated_pheromone / integrate_with_kernel: direct quadrature (HCubature) for comparison.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using HCubature, Plots, PyCall, Interpolations, ForwardDiff, JLD2, FileIO, ProgressMeter

ss = pyimport("scipy.signal")
const a, r = 20, 1

function integrated_pheromone(v, x0, y0, angle; rad)
    """
    The ant is located at coordinate (x0, y0). Carry out numerical integration to obtain the pheromone amount L and R.
    Write polar coordinates (r, θ) as r, where r[1] = r, r[2] = θ. The angle that the ant is facing (w.r.t. x-axis) is "angle".
    The numerical integral is too slow so this will not be called in each time step of ODE solver. 
    Instead, it is served to check the accuracy of the result derived from FFT convolution.
    
    Reference for syntax: 
    https://github.com/stevengj/HCubature.jl
    https://github.com/stevengj/HCubature.jl/issues/4

    """
    
    R = hcubature(r->r[1]*v(x0+r[1]*cos(r[2]), y0+r[1]*sin(r[2])), [0., angle-π/2], [rad, angle])[1]
    L = hcubature(r->r[1]*v(x0+r[1]*cos(r[2]), y0+r[1]*sin(r[2])), [0., angle], [rad, angle+π/2])[1]

    return L, R
    
end

# Kernel related functions

f(x,y,r) = exp(-(x^2+y^2)/r^2)

ddf_xy(x,y,r) = ForwardDiff.hessian(z -> f(z[1], z[2], r), [x, y])[1,2]

sigmoid(y,a) = 1.0/(1.0+exp(-y*a))

rotation_matrix(θ) = [[cos(θ) -sin(θ)]; [sin(θ) cos(θ)]]  # For rotating the kernel function if the ant changes the angle it faces

minus_zero(x,y,r) = -ddf_xy(x,y,r)*sigmoid(x,a)*π*r^2/4  # The term π/4 is for normalization 

function minus(x,y,φ,r)
    M = rotation_matrix(-φ) * [x; y]
    xprime, yprime = M[1], M[2]
    return minus_zero(xprime, yprime, r)
end

plus_zero(x,y,r) = -minus_zero(x,y,r)*tanh(a*y)

function plus(x,y,φ,r)
    M = rotation_matrix(-φ) * [x; y]
    xprime, yprime = M[1], M[2]
    return plus_zero(xprime, yprime, r)
end

function fft_convoluted_field(domain, v, r, seed, dx, dy, dφ)
    
    xr, yr, φr = -domain:dx:domain, -domain:dy:domain, 0:dφ:2π
    
#     global xr, yr, φr = -domain:dx:domain, -domain:dy:domain, 0:dφ:2π

    # Interpolate along various φ
    
    jldopen(join([task_dir, "/fft_convolution_temp.jld2"]), "w") do file
        @showprogress 1 for (i,angle) in enumerate(φr)
            φ = angle
            plus_array = [plus(-x,-y,φ,r) for x=xr, y=yr]
            minus_array = [minus(-x,-y,φ,r) for x=xr, y=yr]
            v_array = [v(x,y) for x=xr, y=yr]
            file[join(["R_plus_L/array", i])] = ss.fftconvolve(v_array,plus_array,mode="same") * dx*dy
            file[join(["R_minus_L/array", i])]  = ss.fftconvolve(v_array,minus_array,mode="same") * dx*dy
        end
    end
    
    jldopen(join([task_dir, "/", data_file]), "a+") do file
        jldopen(join([task_dir, "/fft_convolution_temp.jld2"]), "r") do file2
            file[join([string(seed), "/conv/plus_array"])] = reduce((x,y)->cat(x,y,dims=3),(file2[join(["R_plus_L/array", i])] for i in 1:size(φr)[1]))
            file[join([string(seed), "/conv/minus_array"])] = reduce((x,y)->cat(x,y,dims=3),(file2[join(["R_minus_L/array", i])] for i in 1:size(φr)[1]))
        end
    end
    
    rm(join([task_dir, "/fft_convolution_temp.jld2"]))

end

function interpolate_fft_convoluted_field(domain, seed)
        
    file = jldopen(data_file, "r")
    R_plus_L_unscaled_func = interpolate(file[join([string(seed), "/conv/plus_array"])], inter["cubic"])
    R_minus_L_unscaled_func = interpolate(file[join([string(seed), "/conv/minus_array"])], inter["cubic"])
    dx, dy, dφ = file[join([string(seed), "/conv/intervals"])]
    close(file)
    
    xr, yr, φr = -domain:dx:domain, -domain:dy:domain, 0:dφ:2π
    
    R_plus_L_func_int = Interpolations.scale(R_plus_L_unscaled_func, xr, yr, φr)
    R_plus_L_func = extrapolate(R_plus_L_func_int, Periodic())

    R_minus_L_func_int = Interpolations.scale(R_minus_L_unscaled_func, xr, yr, φr)
    R_minus_L_func = extrapolate(R_minus_L_func_int, Periodic())
    
    function get_periodic(φ)
        if φ%2π==0
            φ=0
        else
            if φ>=0
                φ=φ%2π
            else
                φ=φ%2π+2π
            end
        end
        return φ
    end
    
    plus_func(x,y,φ) = R_plus_L_func(x,y,get_periodic(φ))
    minus_func(x,y,φ) = R_minus_L_func(x,y,get_periodic(φ))
    
    return plus_func, minus_func
    
end

function integrate_with_kernel(v, x0, y0, r, φ)
    minus_value = hcubature(x->v(x[1],x[2])*minus(x[1]-x0,x[2]-y0, φ, r), [-domain, -domain], [domain, domain])[1]
    plus_value = hcubature(x->v(x[1],x[2])*plus(x[1]-x0,x[2]-y0, φ, r), [-domain, -domain], [domain, domain])[1]
    return plus_value, minus_value
end

function convolution(f, g)
    f_array = [f(x,y) for x in xr, y in yr]
    g_array = [g(x,y) for x in xr, y in yr]
    convoluted_array = ss.fftconvolve(f_array, g_array, mode="same")
    unscaled_convoluted_func = interpolate(convoluted_array, inter["cubic"])
    convoluted_func = Interpolations.scale(unscaled_convoluted_func, xr, yr)
    return convoluted_func
end