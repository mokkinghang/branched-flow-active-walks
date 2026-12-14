# ==============================================================================
# Finite-radius sensing: kernels, FFT convolution and interpolation (thesis Appendix A)
#
# Kernel: f = exp(-(x^2+y^2)/r^2) and K = d2f/dxdy = 4xy/r^4 f (ForwardDiff Hessian).
# minus_zero = -K * sigmoid(x, a) * pi r^2/4: smooth step for Theta(x); weights R - L.
# plus_zero = -minus_zero * tanh(a y): smooth |K|; weights R + L.
# pi r^2/4 is the area of a quarter disc of radius r, so for a uniform field L and R
# equal the pheromone mass in the left and right quarter discs.
# minus / plus: the kernel for heading phi, evaluated at R(-phi) (x, y).
# fft_convoluted_field(v, r): for every heading on the grid phi_r it samples the field and
# the reflected kernels on the (x_r, y_r) grid, convolves them with
# scipy.signal.fftconvolve (mode "same") times dx dy, and stacks the results into
# (x, y, phi) arrays. It returns these arrays and the cubic B-spline interpolants
# plus_func(x, y, phi) = R + L and minus_func(x, y, phi) = R - L (phi wrapped to [0, 2 pi)).
# integrated_pheromone / integrate_with_kernel: direct quadrature (HCubature) of the
# sector integrals and of the kernel integral at one point, to check the FFT result.
# convolution(f, g): FFT convolution of two functions on the grid (plotting aid).
# Globals expected from the driver (see conv.ipynb): a, dx, dy, xr, yr, the heading grid,
# ss = pyimport("scipy.signal"), `inter` from random_potential.jl, and `domain` for
# integrate_with_kernel. The field outside the grid is treated as zero by the
# convolution (no periodic wrap).
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using HCubature, Plots, PyCall, Interpolations, ForwardDiff, FileIO, ProgressMeter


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

function fft_convoluted_field(v, r)

    plus_array_3d = [0 for x=xr, y=yr, z=1:1]  # initialize 3D array
    minus_array_3d = [0 for x=xr, y=yr, z=1:1]

    # Interpolate along various φ

    @showprogress 1 for angle in φr
        φ = angle
        plus_array = [plus(-x,-y,φ,r) for x=xr, y=yr]
        minus_array = [minus(-x,-y,φ,r) for x=xr, y=yr]
        v_array = [v(x,y) for x=xr, y=yr]

        R_plus_L = ss.fftconvolve(v_array,plus_array,mode="same") * dx*dy  # 2D array
        plus_array_3d = cat(plus_array_3d, R_plus_L; dims=3)

        R_minus_L = ss.fftconvolve(v_array,minus_array,mode="same") * dx*dy  # 2D array
        minus_array_3d = cat(minus_array_3d, R_minus_L; dims=3)

    end

    plus_array_3d = plus_array_3d[:, :, 2:end]
    minus_array_3d = minus_array_3d[:, :, 2:end]

    R_plus_L_unscaled_func = interpolate(plus_array_3d, inter["cubic"]) 
    R_plus_L_func_int = Interpolations.scale(R_plus_L_unscaled_func, xr, yr, φr)
    R_plus_L_func = extrapolate(R_plus_L_func_int, Periodic())

    R_minus_L_unscaled_func = interpolate(minus_array_3d, inter["cubic"]) 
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
    
    return (plus_array_3d, minus_array_3d), (plus_func, minus_func)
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