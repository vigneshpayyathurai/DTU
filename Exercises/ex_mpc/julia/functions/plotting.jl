# ---------------------------------------------------------------------
# Plotting the results of the MPC simulation
# ---------------------------------------------------------------------
#
# Julia counterpart of r/functions/plot_all.R and r/functions/plot_sliding.R.
#
# The R versions squeeze every signal into a single set of axes by rescaling
# them by hand.  Here we simply use one panel per signal, which is easier to
# read and needs no rescaling tricks.
#
# All functions take the named tuple returned by `run_mpc` in q5-9_mpc.jl,
# which has the fields
#
#   Ti, Tm        realised temperatures, one value per simulated step
#   Φ             realised heating, i.e. the first element of each plan
#   Ti_plan       n_steps × N, the predicted air temperature at each step
#   Tm_plan       n_steps × N, the predicted mass temperature at each step
#   Φ_plan        n_steps × N, the planned heating sequence at each step
#   price, Ta, Gv the price and weather over the simulated period
#   Tmin, Tmax    the comfort band
#   MaxHeat, N    heater limit and control horizon

using Plots
gr()


"""
    figure_path(filename)

Where the figures go: a `figures/` folder next to the scripts, created the
first time something is saved.
"""
function figure_path(filename)
    folder = joinpath(@__DIR__, "..", "figures")
    isdir(folder) || mkpath(folder)
    return joinpath(folder, filename)
end


"""
    plot_all(results; filename = nothing)

Everything that happened during the whole simulation, in one figure: the two
temperatures against the comfort band, the heating that was actually applied,
the price, and the weather that drove the building.

This is the plot to look at for Questions 5-9.  Note that it shows the
*realised* heating — one value per time step — and not the plans; for those,
see `plot_sliding`.
"""
function plot_all(results; filename = nothing)
    steps = 1:length(results.Ti)

    temperature = plot(steps, results.Ti,
        color = :black, lw = 2, label = "Indoor air Ti",
        ylabel = "Temperature [°C]", legend = :topright)
    plot!(temperature, steps, results.Tm,
        color = :blue, lw = 2, ls = :dash, label = "Thermal mass Tm")
    hline!(temperature, [results.Tmin],
        color = :gray, lw = 2, ls = :dot, label = "Comfort band")
    hline!(temperature, [results.Tmax],
        color = :gray, lw = 2, ls = :dot, label = "")

    heating = plot(steps, results.Φ,
        seriestype = :steppost, color = :red, lw = 2, label = "Heating Φ",
        ylabel = "Heating [kW]", legend = :topright)
    hline!(heating, [results.MaxHeat],
        color = :gray, lw = 2, ls = :dot, label = "Maximum")

    price = plot(steps, results.price,
        seriestype = :steppost, color = :green, lw = 2, label = "Price λ",
        ylabel = "Price [-]", legend = :topright)

    ambient = plot(steps, results.Ta,
        color = :blue, lw = 2, label = "Ambient Ta",
        ylabel = "Ta [°C]", legend = :topright)

    solar = plot(steps, results.Gv,
        color = :orange, lw = 2, label = "Solar Gv",
        ylabel = "Gv [kW/m²]", xlabel = "Time step", legend = :topright)

    figure = plot(temperature, heating, price, ambient, solar,
        layout = (5, 1), size = (1000, 1100), link = :x,
        left_margin = 12Plots.mm, bottom_margin = 4Plots.mm)

    if filename !== nothing
        path = isabspath(filename) ? filename : figure_path(filename)
        savefig(figure, path)
        println("Wrote ", path)
    end

    return figure
end


"""
    plot_plan(plan; Tmin, Tmax, MaxHeat)

What comes out of a single call to `control_building`: the heating sequence
the controller planned over the horizon, and the temperatures it expects to
get out of it.

This is the picture to look at once, before running anything in a loop.  Note
that only the very first value of the heating plan is ever applied — the rest
is thrown away and recomputed at the next time step.
"""
function plot_plan(plan; Tmin, Tmax, MaxHeat)
    N = length(plan.Φ)
    steps = 1:N

    temperature = plot(steps, plan.Ti,
        color = :darkturquoise, lw = 2, label = "Predicted Ti",
        ylabel = "Temperature [°C]", legend = :topright,
        title = "One MPC plan, $N steps ahead")
    plot!(temperature, steps, plan.Tm,
        color = :blue, lw = 2, ls = :dash, label = "Predicted Tm")
    hline!(temperature, [Tmin],
        color = :gray, lw = 2, ls = :dot, label = "Comfort band")
    hline!(temperature, [Tmax],
        color = :gray, lw = 2, ls = :dot, label = "")

    heating = plot(steps, plan.Φ,
        seriestype = :steppost, color = :red, lw = 2, ls = :dash,
        label = "Planned Φ", ylabel = "Heating [kW]",
        xlabel = "Steps ahead", legend = :topright,
        ylims = (-0.02, MaxHeat * 1.15))
    hline!(heating, [MaxHeat],
        color = :gray, lw = 2, ls = :dot, label = "Maximum")
    scatter!(heating, [1], [plan.Φ[1]],
        color = :red, markersize = 6, label = "Actually applied")

    return plot(temperature, heating,
        layout = (2, 1), size = (1000, 700), link = :x,
        left_margin = 12Plots.mm, bottom_margin = 4Plots.mm)
end


"""
    plot_sliding(results, i)

One frame of the receding-horizon picture: what the controller knew, planned
and had already realised at time step `i`.

The solid lines are the past — what actually happened up to now.  The dashed
lines to the right of the vertical line are the plan the controller just
computed for the next N steps.  Only the very first step of that plan is
ever applied; at the next time step the whole plan is thrown away and
recomputed.  Watching how the dashed heating plan changes from frame to frame
is the clearest way to see what "receding horizon" means.

The lower two panels show the price and the weather the controller was given
over that same horizon.  They explain *why* the plan looks the way it does:
the heating piles up where the price dips, and backs off where the sun is
about to come in.
"""
function plot_sliding(results, i::Integer)
    n_steps = length(results.Ti)
    horizon = i:(i + results.N - 1)
    xlimits = (1, n_steps + results.N)

    temperature = plot(1:i, results.Ti[1:i],
        color = :black, lw = 2, label = "Realised Ti",
        ylabel = "Temperature [°C]", legend = :topright,
        xlims = xlimits, ylims = (results.Tmin - 1.0, results.Tmax + 0.7),
        title = "Time step $i of $n_steps")
    plot!(temperature, horizon, results.Ti_plan[i, :],
        color = :darkturquoise, lw = 2, ls = :dash, label = "Predicted Ti")
    plot!(temperature, horizon, results.Tm_plan[i, :],
        color = :blue, lw = 2, ls = :dash, label = "Predicted Tm")
    hline!(temperature, [results.Tmin],
        color = :gray, lw = 2, ls = :dot, label = "Comfort band")
    hline!(temperature, [results.Tmax],
        color = :gray, lw = 2, ls = :dot, label = "")
    vline!(temperature, [i], color = :black, lw = 1, label = "Now")

    heating = plot(1:i, results.Φ[1:i],
        seriestype = :steppost, color = :red, lw = 2, label = "Realised Φ",
        ylabel = "Heating [kW]", legend = :topright,
        xlims = xlimits, ylims = (-0.02, results.MaxHeat * 1.1))
    plot!(heating, horizon, results.Φ_plan[i, :],
        seriestype = :steppost, color = :red, lw = 2, ls = :dash,
        label = "Planned Φ")
    vline!(heating, [i], color = :black, lw = 1, label = "")

    # The price and the weather the controller was given over the horizon.
    # Solid to the left of "now" is what has already been paid or endured,
    # dashed to the right is the forecast the plan above was built on.
    price = plot(1:i, results.price_full[1:i],
        seriestype = :steppost, color = :green, lw = 2, label = "Price λ",
        ylabel = "Price [-]", legend = :topright, xlims = xlimits)
    plot!(price, horizon, results.price_full[horizon],
        seriestype = :steppost, color = :green, lw = 2, ls = :dash,
        label = "Forecast")
    vline!(price, [i], color = :black, lw = 1, label = "")

    weather = plot(1:i, results.Ta_full[1:i],
        color = :blue, lw = 2, label = "Ambient Ta",
        ylabel = "Ta [°C]", xlabel = "Time step", legend = :topleft,
        xlims = xlimits)
    plot!(weather, horizon, results.Ta_full[horizon],
        color = :blue, lw = 2, ls = :dash, label = "Forecast Ta")

    # Solar radiation is on a completely different scale, so it gets its own
    # axis on the right rather than being squashed against Ta.
    solar_axis = twinx(weather)
    plot!(solar_axis, 1:i, results.Gv_full[1:i],
        color = :orange, lw = 2, label = "Solar Gv",
        ylabel = "Gv [kW/m²]", legend = :topright, xlims = xlimits)
    plot!(solar_axis, horizon, results.Gv_full[horizon],
        color = :orange, lw = 2, ls = :dash, label = "Forecast Gv")

    vline!(weather, [i], color = :black, lw = 1, label = "")

    return plot(temperature, heating, price, weather,
        layout = (4, 1), size = (1000, 1100), link = :x,
        left_margin = 12Plots.mm, right_margin = 12Plots.mm,
        bottom_margin = 4Plots.mm)
end


"""
    animate_sliding(results; stepsize = 5, filename = "mpc_sliding.gif", fps = 8)

Run `plot_sliding` over the whole simulation and save the frames as an
animated gif.  Use a larger `stepsize` for a shorter (and faster) animation.
"""
function animate_sliding(results; stepsize::Integer = 5,
                         filename::AbstractString = "mpc_sliding.gif",
                         fps::Integer = 8)
    n_steps = length(results.Ti)
    path = isabspath(filename) ? filename : figure_path(filename)

    animation = @animate for i in 2:stepsize:n_steps
        plot_sliding(results, i)
    end

    gif(animation, path, fps = fps)
    println("Wrote ", path)

    return nothing
end


"""
    step_sliding(results; stepsize = 5)

The same animation, but stepped through by hand as in the R script.  At the
prompt:

    Enter       jump `stepsize` steps forward
    a number    jump that many steps (negative to go back)
    s           stop

So typing `50` skips fifty steps ahead and `-20` goes back twenty, which is
much quicker than pressing Enter through a 450 step simulation.  Needs an
interactive Julia session.
"""
function step_sliding(results; stepsize::Integer = 5)
    n_steps = length(results.Ti)
    i = 2

    while 2 <= i <= n_steps
        display(plot_sliding(results, i))

        if eof(stdin)
            println("stdin is not interactive — stopping. ",
                    "Set make_animation = true to save a gif instead.")
            break
        end

        print("[$i/$n_steps]  Enter = +$stepsize, a number = jump, 's' = stop: ")
        answer = strip(readline())

        answer == "s" && break

        # Anything that is not a number falls back to the default jump.
        jump = isempty(answer) ? stepsize : something(tryparse(Int, answer), stepsize)
        i = clamp(i + jump, 2, n_steps)
    end

    return nothing
end
