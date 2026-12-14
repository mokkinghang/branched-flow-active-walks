# ==============================================================================
# Kernel-steering pipeline: walker equations
#
# State u = (x, y, v_x, v_y, phi). Turning rate alpha = A (R - L) / (R + L)^beta if
# R + L > threshold, else 0, optionally capped at alpha_max (alpha_max < 0: no cap); the
# velocity rotates with dphi = -alpha. Walkers stop within r of the domain edge.
# Limitation: the noise acts separately on v_x, v_y and phi, so for D2 > 0 the speed is not
# conserved and phi drifts from the velocity direction. The Maxwell-speed option is not
# connected to the task script.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

## The Maxwell simulation part is not yet incooporated into the task script
## A new smooth function combined with threshold is yet to be used in this code

using DifferentialEquations, PyCall, DelimitedFiles, ProgressMeter

# If α_max < 0 then it is assumed that there is no maximum restricted angle
function α(u, plus_f::Function, minus_f::Function)
   
    summ, diff = plus_f(u[1], u[2], u[5]), minus_f(u[1], u[2], u[5])
    if summ > threshold
        if α_max < 0
            return A::Real*diff*summ^(-β::Real)
        else
            if diff>=0
                return min(A::Real*diff*summ^(-β::Real), α_max::Real)
            else
                return max(A::Real*diff*summ^(-β::Real), -α_max::Real)
            end
        end
    else
        return 0
    end
end


function deterministic(du, u, p, t)
    
    # p = initial speed of ant
    alpha = α(u, plus_func, minus_func)
    
    du[1] = u[3]
    du[2] = u[4]
    du[3] = p*alpha*sin(u[5])
    du[4] = -p*alpha*cos(u[5])
    du[5] = -alpha
    
end

function stochastic(du, u, p, t)
    
    du[1] = 0
    du[2] = 0
    du[3] = -p*D2::Real*sin(u[5])
    du[4] = p*D2::Real*cos(u[5])
    du[5] = D2

end

# Condition to terminate the ODE if either the ant or the pheromone detection is out of the defined domain to prevent error
function condition(u, t, integrator)
    abs(u[1]) >= domain::Real-r || abs(u[2]) >= domain::Real-r
end

affect!(integrator) = terminate!(integrator)

# Initialize the speed randomly (Maxwell-Boltzmann distribution)

function maxwell_speeds_initialize(mps)
    stats = pyimport("scipy.stats")
    maxwell = stats.maxwell
    velocity = maxwell.rvs(size=1000, scale=speed_max*2^(-0.5))
    histogram(velocity, leg=false)
end

"""
Ants start moving at the origin in the same direction but different initial speeds. 
Total number of ants = n
"""

# init_pos: Tuple - gives the same initial position for all ants; Arrays - [[x1,x2, ..., xn],[y1,y2,...,yn]]
# init_direction: nothing - if random: random; if not random: uniform; Arrays - [theta1, theta2, ..., thetan]; Real number - all same direction
# save_group: The group in which the data are saved in jld2

function ode_solver(n, speed; save_group="None", random_direction=true, init_pos=(0,0), init_direction=nothing, sim="fixed_speed", save_plot=true)
    
    # speed means speed of an ant in fixed_speed case and mps in Maxwell distribution case
    # direction takes in an angle, only applies for n=1
    
    cb = DiscreteCallback(condition,affect!)  # Terminate the ODE if the ant is out of domain

    # Simply define new ranges and cut out the boundary at which the ant will "detect" pheromone "out of defined domain"
    x_range = range(x_min::Real, length=fourier_interval::Int, stop=x_max::Real)
    y_range = range(y_min::Real, length=fourier_interval::Int, stop=y_max::Real)

    if isa(init_pos,Tuple{Real, Real})
        init_pos = [ones(n).*init_pos[1], ones(n).*init_pos[2]]
    end
    
    if init_direction==nothing
        if random_direction
            init_direction = rand(n).*2π
        else
            init_direction = collect(0:n-1).*2π/n
        end
    elseif isa(init_direction, Real)
        init_direction = ones(n).*init_direction
    end
        

   # Plot the contour plot of pheromone density field again, the ant trajectories will be plotted above the contour plot.


    if sim == "fixed_speed"
        v0 = speed
        p_ants = contour(x_range, y_range, potential, fill=true,
        title=join([n, " ants on pheromone field, A = ", A]), dpi=300)
    else
        mps = speed
        v0 = maxwell.rvs(size=n, scale=mps*2^(-0.5))
        p_ants = contour(x_range, y_range, potential, fill=true,
        title=join([n, " ants on pheromone field , mps = ", mps, ", D2 = ", D2]), dpi=300)

    end

    # Each theta is actually an ant, or may be considered as some dimensionless angle 
    println("Solving ODE...")
    @showprogress 1 for theta in 1:n::Int
        
        ant_coor_x::Vector{Float64} = []
        ant_coor_y::Vector{Float64} = []
        ant_direction::Vector{Float64} = []
        
        if sim=="fixed_speed"
            p = v0
        else
            p = v0[theta]
        end

        u0 = [init_pos[1][theta];init_pos[2][theta];p*cos(init_direction[theta]);p*sin(init_direction[theta]);init_direction[theta]]
        prob_sde = SDEProblem(deterministic,stochastic,u0,tspan,p,callback=cb)
        sol = solve(prob_sde, saveat=time_interval)


        """ 
        To save the coordinates of all time in saveat is a little bit tricky here. 
        Each time when a callback is called, the element in sol.t repeats itself so to make the visualization of time evolution right,
        the repeated time moments have to be gotten rid of. time_cache serves for this purpose. 
        """
        time_cache = -1

        for (bin, time) in pairs(sol.t)
            if time != time_cache
                push!(ant_coor_x, sol.u[bin][1])
                push!(ant_coor_y, sol.u[bin][2])
                push!(ant_direction, sol.u[bin][5])
            time_cache = time

            end
        end
        file = jldopen(join([task_dir, "/simulation_data.jld2"]), "a+")
        file[join([save_group, "/ant_coor_x/ant_", theta])] = ant_coor_x
        file[join([save_group, "/ant_coor_y/ant_", theta])] = ant_coor_y
        file[join([save_group, "/ant_direction/ant_", theta])]  = ant_direction
        close(file)
        if save_plot
            plot!(sol,vars=(1,2), legend=false, color=:white, linewidth = 1, linestyle = :dot, xlims=(-domain+r, domain-r), ylims=(-domain+r, domain-r))
        end

    end
    
    if save_plot
        println("Saving plot ... ")
        save_folder = split(save_group, "/")[2]

        if sim=="fixed_speed"
            savefig(p_ants, join([subtask_dir, "/", save_folder, "/Ants_plot_n=", n::Int, ".png"]))
        elseif sim=="maxwell"
            savefig(p_ants, join([subtask_dir,  "/", save_folder, "/ants_", n, "_", mps, "_", D2, ".png"]))
        end
    end
end


# To make animation, some tricks are used in the following. Not the main point here, I think.
function make_ants_gif(ant_coor_x, ant_coor_y, ant_direction;fps=10, bg=true, trail=true, arrows=true)
    anim = @animate for (bin, t) in pairs(time_min:time_interval:time_max)

        ant_x = [bin<length(ant_coor_x[theta]) ? ant_coor_x[theta][bin] : ant_coor_x[theta][end] for theta=1:n]  
        ant_y = [bin<length(ant_coor_y[theta]) ? ant_coor_y[theta][bin] : ant_coor_y[theta][end] for theta=1:n]
        ant_angle = [bin<length(ant_direction[theta]) ? ant_direction[theta][bin] : ant_direction[theta][end] for theta=1:n]
        
        if bg
            color=:white
            x_range, y_range = range(x_min, length=fourier_interval, stop=x_max), range(y_min, length=fourier_interval, stop=y_max)
            contour(x_range, y_range, v, fill=true, 
                title=join(["n = ", n, ", D2 = ", D2, ", Time = ", round((bin-1)*time_interval; digits=1)]),dpi=300)
            scatter!(ant_x, ant_y, lims=(-domain+r, domain-r), color=color, markersize=1, leg=false)
            if arrows
                quiver!(ant_x, ant_y, quiver=(cos.(ant_angle), sin.(ant_angle)), color=color)
            end
        else
            color=:black
            scatter(ant_x, ant_y, lims=(-domain+r, domain-r), color=color, markersize=1, leg=false,
            title=join(["n = ", n, ", D2 = ", D2, ", Time = ", round((bin-1)*time_interval; digits=1)]),dpi=300)
            if arrows
                quiver!(ant_x, ant_y, quiver=(cos.(ant_angle), sin.(ant_angle)), color=color)
            end
        end
        
        if trail
            for theta in 1:n
                if bin<length(ant_coor_x[theta]) && bin<length(ant_coor_y[theta])
                    plot!(ant_coor_x[theta][1:bin], ant_coor_y[theta][1:bin], color=color, linestyle=:dot, linewidth=0.5)
                else
                    plot!(ant_coor_x[theta][1:end], ant_coor_y[theta][1:end], color=color, linestyle=:dot, linewidth=0.5)
                end
            end
        end
    end
    if trail
        gif(anim, join([directory, "anim_", n, "_", D2, ".gif"]), fps = fps)
    else
        gif(anim, join([directory, "anim_", n, "_", D2, "_no_trails", ".gif"]), fps = fps)
    end
end

function screenshot(t_screenshot; bg=true, trail=true, arrows=true, show_plot=false)
    bin_screenshot = round(Int64, (t_screenshot - time_min)/time_interval + 1)

    ant_x = [bin_screenshot<length(ant_coor_x[theta]) ? ant_coor_x[theta][bin_screenshot] : ant_coor_x[theta][end] for theta=1:n]           
    ant_y = [bin_screenshot<length(ant_coor_y[theta]) ? ant_coor_y[theta][bin_screenshot] : ant_coor_y[theta][end] for theta=1:n] 
    ant_angle = [bin_screenshot<length(ant_direction[theta]) ? ant_direction[theta][bin_screenshot] : ant_direction[theta][end] for theta=1:n]
    
    if bg
        color=:white
        x_range, y_range = range(x_min, length=fourier_interval, stop=x_max), range(y_min, length=fourier_interval, stop=y_max)
        screenshot=contour(x_range, y_range, v, fill=true, 
            title=join(["n = ", n, ", D2 = ", D2, ", Time = ", round((bin_screenshot-1)*time_interval; digits=1)]), dpi=300)
        scatter!(ant_x, ant_y, lims=(-domain+r, domain-r), color=color, markersize=1, leg=false)
        if arrows
            quiver!(ant_x, ant_y, quiver=(cos.(ant_angle), sin.(ant_angle)), color=color)
        end
    else
        color=:black
        screenshot = scatter(ant_x, ant_y, lims=(-domain+r, domain-r), color=:black, markersize=1, leg=false,
            title=join(["n = ", n, ", D2 = ", D2, ", Time = ", round((bin_screenshot-1)*time_interval; digits=1)]), dpi=300) 
        if arrows
            quiver!(ant_x, ant_y, quiver=(cos.(ant_angle), sin.(ant_angle)), color=color)
        end
    end
    if trail
        for theta in 1:n
            if bin_screenshot<length(ant_coor_x[theta]) && bin_screenshot<length(ant_coor_y[theta])
                plot!(ant_coor_x[theta][1:bin_screenshot], ant_coor_y[theta][1:bin_screenshot], color=color, linestyle=:dot, linewidth=0.5)
            else
                plot!(ant_coor_x[theta][1:end], ant_coor_y[theta][1:end], color=color, linestyle=:dot, linewidth=0.5)
            end
        end
    end
    
    if show_plot
        display(screenshot)
    end
    savefig(screenshot, join([directory, "screenshot_", t_screenshot, "_", n, "_", D2, ".png"]))
end
