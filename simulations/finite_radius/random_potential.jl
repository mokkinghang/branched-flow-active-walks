# ==============================================================================
# Interpolation settings and gridded-field helpers used by the finite-radius code
#
# `inter`: Interpolations.jl B-spline types; inter["cubic"] (cubic B-spline) is used by
# fft_convoluted_field and by interpolate_potential.
# interpolate_potential: cubic B-spline of a gridded field with periodic extrapolation.
# generate_potential / load_potential: run an external random-field generator script and
# read its text output from `directory`. That script is not in this folder; conv.ipynb
# uses an analytic field and does not call these two functions.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using DelimitedFiles, Interpolations, Plots, FileIO, JLD2, FileIO
gr()

function generate_potential()
    command = `python generate_random_potential.py $domain $rho $fourier_interval $seed $sim` 
    run(command)
end

function load_potential()
    
    potential_filename = join([directory, "random_potential.txt"])
    
    potential = readdlm(potential_filename, Float64)
    potential = potential .- minimum(potential)
    
    return potential
    
end

function interpolate_potential(potential)

    x = range(x_min, length=fourier_interval, stop=x_max)
    y = range(y_min, length=fourier_interval, stop=y_max)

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
    
