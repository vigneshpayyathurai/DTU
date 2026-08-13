# =====================================================================
# The same MPC problem, written in the "condensed" form
# =====================================================================
#
# The controller that actually runs the simulation is the sparse one in
# setup_control_building.jl.  This file is the same problem written the way
# the R code writes it, and block 6 of q5-9_mpc.jl uses it to put the two
# side by side — the difference between them is worth understanding.
#
# In the sparse form the predicted states are decision variables and the
# model equation X[k] = Ad·X[k-1] + Bd·U[k] is handed to the solver as a set
# of rows it must satisfy.
#
# In the condensed form we get rid of the states before the solver ever sees
# the problem.  Because the model is linear and the current state X0 is
# known, we can simply unroll the recursion:
#
#   X[1] = Ad·X0     + Bd·U[1]
#   X[2] = Ad²·X0    + Ad·Bd·U[1] + Bd·U[2]
#   X[3] = Ad³·X0    + Ad²·Bd·U[1] + Ad·Bd·U[2] + Bd·U[3]
#   ...
#
# and stack the predicted outputs into one matrix equation
#
#   Y = Φx·X0 + Gu·Φ + Gd·d
#       \____/   \___/  \___/
#      free      effect  effect of the
#      response  of the  forecast weather
#                heating
#
# The dynamics have not disappeared — they are still enforced, but now they
# hold *identically*, by construction, for every possible heating plan Φ.
# There is nothing left for the solver to check, so they no longer appear as
# constraint rows.  What remains for the solver are only the things that
# actually restrict the choice of Φ: the comfort band and the heater limits.
#
# The trade-off: the condensed problem is smaller (N variables instead of
# 3N), but the matrices Φx, Gu, Gd are much harder to read than "X[k] equals
# Ad times X[k-1] plus ...".
# =====================================================================

using JuMP
using HiGHS
using LinearAlgebra


"""
    prediction_matrices(Ad, Bd_Φ, Bd_d, Cd, N)

Build the three matrices that express the predicted indoor air temperature
over the horizon as a function of the current state, the heating plan and the
forecast disturbances:

    Y = Φx·X0 + Gu·Φ + Gd·d

where `Y` is an `N`-vector of predicted temperatures, `Φ` is the `N`-vector
of heating decisions, and `d` is the disturbance matrix stacked column by
column into a `2N`-vector, i.e. `[Ta[1], Gv[1], Ta[2], Gv[2], ...]`.

Row `k` of each matrix comes straight from the unrolled recursion above:

    Y[k] = Cd·Ad^k·X0 + Σ_{m=1..k} Cd·Ad^(k-m)·Bd_Φ·Φ[m]
                      + Σ_{m=1..k} Cd·Ad^(k-m)·Bd_d·d[m]
"""
function prediction_matrices(Ad, Bd_Φ, Bd_d, Cd, N::Integer)
    Φx = zeros(N, 2)        # effect of the current state
    Gu = zeros(N, N)        # effect of the heating plan
    Gd = zeros(N, 2 * N)    # effect of the forecast disturbances

    for k in 1:N
        Φx[k, :] = Cd * Ad^k

        for m in 1:k
            # Heat put in at step m has had (k - m) steps to spread out
            # before it shows up in the temperature at step k.
            Ad_power = Ad^(k - m)

            Gu[k, m] = (Cd * Ad_power * Bd_Φ)[1]
            Gd[k, (2*m-1):(2*m)] = Cd * Ad_power * Bd_d
        end
    end

    return Φx, Gu, Gd
end


"""
    build_control_problem_condensed(; Φx, Gu, Gd, price, disturbance, state,
                                      Tmin, Tmax, MaxHeat, penalty, margin)

The same optimisation problem as `build_control_problem`, but with the states
eliminated, and returned unsolved so that you can print it and compare.

Takes the prediction matrices, which only have to be built once (they do not
depend on the state, the forecast or the price), so pass them in rather than
rebuilding them at every step.
"""
function build_control_problem_condensed(;
    Φx, Gu, Gd,
    price, disturbance, state,
    Tmin, Tmax, MaxHeat, penalty,
    margin = zeros(length(price)),
)
    N = length(price)

    model = Model(HiGHS.Optimizer)
    set_silent(model)

    @variable(model, 0 <= Φ[1:N] <= MaxHeat)
    @variable(model, slack[1:N] >= 0)

    # The predicted temperature is now just an expression in Φ — no state
    # variables and no model constraints.
    @expression(model, Y, Φx * state + Gu * Φ + Gd * vec(disturbance))

    @constraint(model, comfort_lower[k = 1:N], Y[k] >= Tmin + margin[k] - slack[k])
    @constraint(model, comfort_upper[k = 1:N], Y[k] <= Tmax - margin[k] + slack[k])

    @objective(model, Min,
        sum(price[k] * Φ[k] for k in 1:N) + penalty * sum(slack))

    return model
end


"""
    control_building_condensed(; Φx, Gu, Gd, price, disturbance, state,
                                 Tmin, Tmax, MaxHeat, penalty, margin)

Build the condensed problem, solve it, and read off the answer.
"""
function control_building_condensed(; kwargs...)
    model = build_control_problem_condensed(; kwargs...)

    optimize!(model)
    is_solved_and_feasible(model) ||
        error("The MPC problem was not solved: $(termination_status(model))")

    return (
        Φ     = value.(model[:Φ]),
        Ti    = value.(model[:Y]),
        slack = value.(model[:slack]),
        cost  = objective_value(model),
        model = model,
    )
end


"""
    compare_formulations(; Ad, Bd_Φ, Bd_d, Cd, price, disturbance, state,
                           Tmin, Tmax, MaxHeat, penalty, margin)

Solve one and the same MPC problem in both ways and report how much the two
answers differ.  They should agree to solver tolerance — the condensed form
is a rewriting of the sparse form, not a different problem.
"""
function compare_formulations(; Ad, Bd_Φ, Bd_d, Cd, price, disturbance, state,
                              Tmin, Tmax, MaxHeat, penalty,
                              margin = zeros(length(price)))
    N = length(price)
    Φx, Gu, Gd = prediction_matrices(Ad, Bd_Φ, Bd_d, Cd, N)

    sparse_solution = control_building(;
        Ad, Bd_Φ, Bd_d, Cd, price, disturbance, state,
        Tmin, Tmax, MaxHeat, penalty, margin)

    condensed_solution = control_building_condensed(;
        Φx, Gu, Gd, price, disturbance, state,
        Tmin, Tmax, MaxHeat, penalty, margin)

    println("SPARSE FORMULATION  (states as variables, dynamics as constraints)")
    summarise_problem(sparse_solution.model)

    println()
    println("CONDENSED FORMULATION  (states eliminated beforehand)")
    summarise_problem(condensed_solution.model)

    println()
    println("SAME ANSWER?")
    println("  largest difference in the heating plan : ",
            maximum(abs.(sparse_solution.Φ .- condensed_solution.Φ)))
    println("  largest difference in the temperatures : ",
            maximum(abs.(sparse_solution.Ti .- condensed_solution.Ti)))
    println("  difference in the objective value      : ",
            abs(sparse_solution.cost - condensed_solution.cost))

    return (sparse = sparse_solution, condensed = condensed_solution)
end
