# =====================================================================
# The MPC optimisation problem
# =====================================================================
#
# This is the Julia counterpart of r/setup_control_building.R.
#
# At every time step the controller solves the linear program of
# Question 4 / Question 8 of ex_mpc.pdf:
#
#   minimise    Σ_{k=1..N} λ[k]·Φ[k]                    (cost of the energy)
#   over        Φ[1], ..., Φ[N]                          (the heating plan)
#
#   subject to  X[k] = Ad·X[k-1] + Bd_Φ·Φ[k] + Bd_d·d[k]   (the model)
#               Tmin ≤ Cd·X[k] ≤ Tmax                      (comfort)
#               0 ≤ Φ[k] ≤ MaxHeat                         (the heater)
#
# The problem is split in two functions on purpose:
#
#   build_control_problem()  puts the problem together and hands it back
#                            UNSOLVED, so that you can print it and look at it
#   control_building()       builds it, solves it, and digs out the answer
#
# Two remarks about the formulation, because they are easy to get wrong:
#
#  1. The comfort band is a SOFT constraint.  If we made it hard, the problem
#     would simply be infeasible whenever the heater is too small to keep the
#     room warm, and the controller would crash instead of doing its best.
#     So we add a non-negative slack variable per step, allow the temperature
#     to leave the band by that amount, and charge a very large price for it
#     in the objective.  As long as staying inside the band is possible at
#     all, the slack stays at zero and the constraint behaves exactly like a
#     hard one.  The bounds on the heater, on the other hand, are genuinely
#     hard: the heater physically cannot deliver more than MaxHeat.
#
#  2. The model equation is a constraint like any other, and here it is
#     written out as such: the predicted states X[k] are decision variables,
#     and the dynamics are rows that the solver has to satisfy.  This is the
#     "sparse" formulation and it is the one that matches ex_mpc.pdf line for
#     line.  The R code instead eliminates the states beforehand by unrolling
#     the recursion into prediction matrices; that is the "condensed"
#     formulation, and it is in setup_control_building_condensed.jl if you
#     want to compare the two.
# =====================================================================

using JuMP
using HiGHS
using Distributions
using LinearAlgebra


# ---------------------------------------------------------------------
# Uncertainty of the predictions (Question 9)
# ---------------------------------------------------------------------

"""
    predicted_output_std(Ad, Cd, Σw, N)

Standard deviation of the predicted indoor air temperature, 1, 2, ..., N
steps ahead.

The system noise enters the state at every step, so the uncertainty of the
prediction grows the further ahead we look.  With `X[k] = Ad·X[k-1] + w`,
`w ~ N(0, Σw)`, the covariance of the state propagates as

    Σx[k] = Ad·Σx[k-1]·Ad' + Σw,     Σx[0] = 0

(the current state is assumed to be known), and the variance of the predicted
output is `Cd·Σx[k]·Cd'`.
"""
function predicted_output_std(Ad, Cd, Σw, N::Integer)
    σ = zeros(N)
    Σx = zeros(size(Ad))

    for k in 1:N
        Σx = Ad * Σx * Ad' + Σw
        σ[k] = sqrt((Cd * Σx * Cd')[1, 1])
    end

    return σ
end


"""
    comfort_margin(Ad, Cd, Σw, N, violation_fraction)

How much to shrink the comfort band at each step ahead, so that the
probability of leaving the band is at most `violation_fraction`
(Question 9).

If the predicted temperature is normally distributed with standard deviation
σ[k], then keeping the mean at least `z·σ[k]` away from the limit, with
`z` the (1 - p) quantile of the standard normal, gives

    P(temperature outside the band) ≤ p

So with `violation_fraction = 0.05` we get z ≈ 1.64 and the controller aims
1.64·σ[k] inside each limit.  The further ahead in the horizon, the larger
the margin — but only the first step is ever realised, so the effect on the
actual control action is modest.
"""
function comfort_margin(Ad, Cd, Σw, N::Integer, violation_fraction::Real)
    z = quantile(Normal(0, 1), 1 - violation_fraction)
    return z .* predicted_output_std(Ad, Cd, Σw, N)
end


# ---------------------------------------------------------------------
# Building the optimisation problem
# ---------------------------------------------------------------------

"""
    build_control_problem(; Ad, Bd_Φ, Bd_d, Cd, price, disturbance, state,
                            Tmin, Tmax, MaxHeat, penalty, margin)

Put the MPC problem together and return it **unsolved**, so that you can look
at it before handing it to the solver:

    model = build_control_problem(...)
    print(model)                # the whole linear program, written out
    summarise_problem(model)    # how many variables and constraints
    optimize!(model)            # now solve it
    value.(model[:Φ])           # the heating plan

Use a short horizon (say `N = 4`) when printing — the same problem with
`N = 90` has a few hundred rows and is no fun to read.

Arguments (all for a horizon of `N` steps):

  `Ad`, `Cd`     discrete-time state transition and observation matrices
  `Bd_Φ`         column of Bd belonging to the heating (the control variable)
  `Bd_d`         columns of Bd belonging to Ta and Gv (the disturbances)
  `price`        `N`-vector of prices λ[k]
  `disturbance`  `2 × N` matrix, column k is `[Ta, Gv]` during step k
  `state`        the current state `[Ti, Tm]`, i.e. where the building is now
  `Tmin`, `Tmax` comfort band [°C]
  `MaxHeat`      maximum heating power [kW]
  `penalty`      price charged per °C·step of comfort violation
  `margin`       `N`-vector, how far inside the band to aim at each step
                 (all zeros switches the stochastic part off)
"""
function build_control_problem(;
    Ad, Bd_Φ, Bd_d, Cd,
    price, disturbance, state,
    Tmin, Tmax, MaxHeat, penalty,
    margin = zeros(length(price)),
)
    N = length(price)

    model = Model(HiGHS.Optimizer)
    set_silent(model)

    # ---- decision variables ------------------------------------------
    # The heating plan.  These bounds are hard: the heater cannot deliver
    # negative heat, and it cannot deliver more than MaxHeat.
    @variable(model, 0 <= Φ[1:N] <= MaxHeat)

    # The predicted states.  X[:, k] is the state k steps ahead of now.
    @variable(model, X[1:2, 1:N])

    # The comfort violation allowed at each step (see remark 1 at the top).
    @variable(model, slack[1:N] >= 0)

    # ---- the model ---------------------------------------------------
    # The first step starts from the current state, which is data and not a
    # decision variable, so it enters on the right hand side.
    @constraint(model, first_step,
        X[:, 1] .== Ad * state + Bd_Φ * Φ[1] + Bd_d * disturbance[:, 1])

    @constraint(model, dynamics[k = 2:N],
        X[:, k] .== Ad * X[:, k-1] + Bd_Φ * Φ[k] + Bd_d * disturbance[:, k])

    # ---- comfort constraints -----------------------------------------
    # Cd * X[:, k] picks out the indoor air temperature k steps ahead.
    @constraint(model, comfort_lower[k = 1:N],
        (Cd * X[:, k])[1] >= Tmin + margin[k] - slack[k])

    @constraint(model, comfort_upper[k = 1:N],
        (Cd * X[:, k])[1] <= Tmax - margin[k] + slack[k])

    # ---- objective ---------------------------------------------------
    # Cost of the energy, plus a very large price on any comfort violation.
    @objective(model, Min,
        sum(price[k] * Φ[k] for k in 1:N) + penalty * sum(slack))

    return model
end


"""
    summarise_problem(model)

Print how big the optimisation problem is and what kinds of constraints it
has.  Useful for comparing the sparse and the condensed formulation of the
same problem — they have very different sizes but give the same answer.
"""
function summarise_problem(model)
    println("Objective : ", objective_sense(model),
            "  (", length(objective_function(model).terms), " terms)")

    println("Variables : ", num_variables(model))
    for (name, variables) in object_dictionary(model)
        if variables isa AbstractArray && eltype(variables) <: VariableRef
            println("    ", rpad(name, 14), length(variables))
        end
    end

    println("Constraints:")
    for (F, S) in list_of_constraint_types(model)
        println("    ", lpad(num_constraints(model, F, S), 6), "   ", F, " in ", S)
    end

    return nothing
end


# ---------------------------------------------------------------------
# Building it, solving it, and reading off the answer
# ---------------------------------------------------------------------

"""
    control_building(; Ad, Bd_Φ, Bd_d, Cd, price, disturbance, state,
                       Tmin, Tmax, MaxHeat, penalty, margin)

Solve one MPC problem and return the whole planned heating sequence together
with the predicted temperatures.  Only the first element of the plan is ever
applied to the building — the problem is solved again from scratch at the
next time step, with a fresh measurement of the state and a fresh forecast.
That re-planning is what makes it a *receding horizon* controller.

Takes the same arguments as `build_control_problem`.
"""
function control_building(; kwargs...)
    model = build_control_problem(; kwargs...)

    optimize!(model)
    is_solved_and_feasible(model) ||
        error("The MPC problem was not solved: $(termination_status(model))")

    X_plan = value.(model[:X])

    return (
        Φ     = value.(model[:Φ]),      # the planned heating sequence
        Ti    = X_plan[1, :],           # predicted indoor air temperature
        Tm    = X_plan[2, :],           # predicted thermal mass temperature
        slack = value.(model[:slack]),  # predicted comfort violation
        cost  = objective_value(model),
        model = model,                  # the solved problem, for inspection
    )
end
