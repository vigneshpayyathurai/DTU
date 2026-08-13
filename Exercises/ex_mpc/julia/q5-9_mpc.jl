# =====================================================================
# Questions 5 to 9: simulating the controlled building
# =====================================================================
#
# Julia counterpart of r/q5-9_mpc.R.
#
# HOW TO USE THIS SCRIPT
#
# It is meant to be run interactively, block by block: put the cursor in a
# block and press Shift+Enter (VS Code) or Alt+Enter, and watch what comes
# out.  The `# %%` lines mark the blocks.
#
# The order is:
#
#   1  settings              what you change from question to question
#   2  the model             the building we are going to control
#   3  the inputs            what we choose, and what we only forecast
#   4  price and noise       the two things Questions 8 and 9 play with
#   5  ONE MPC problem       built small, printed out, and solved by hand
#   6  the same, condensed   the formulation the R code uses
#   7  the full horizon      the problem the controller actually solves
#   8  the simulation        solve it again and again, receding horizon
#   9  results               numbers and plots
#
# Running the whole file at once (`julia --project=. q5-9_mpc.jl`) also
# works and does everything from top to bottom.
# =====================================================================

## 0. Packages, model, controller and helper functions
import Pkg; Pkg.activate(@__DIR__); 

using Random
using Printf

# include just runs the content of the jl file as it was raw lines of code
include(joinpath(@__DIR__, "q3_model_setup.jl"));
include(joinpath(@__DIR__, "functions", "setup_control_building.jl"));
include(joinpath(@__DIR__, "functions", "setup_control_building_condensed.jl"));

# Helper functions, kept out of the way in the functions/ folder
include(joinpath(@__DIR__, "functions", "prbs.jl"));
include(joinpath(@__DIR__, "functions", "print_model.jl"));
include(joinpath(@__DIR__, "functions", "run_mpc.jl"));
include(joinpath(@__DIR__, "functions", "plotting.jl"));


## 1. SETTINGS — this is what you change from question to question

# Question 5 -----------------------------------------------------------
MaxHeat = 0.5;           # maximum heating power [kW]
N       = 90;            # control horizon [steps]; 90 steps of 10 min = 15 hours
heating = :air;          # :air for a radiator, :floor for floor heating
Tmin    = 23.0;          # lower comfort limit [°C]
Tmax    = 25.0;          # upper comfort limit [°C]

# Questions 6 and 7 ----------------------------------------------------
# Unpredicted disturbances.  0 turns the noise off
noise_level = 0.0;
seed        = 133;       # change it to see other realisations of the noise

# Question 8 -----------------------------------------------------------
# :constant gives a flat price, so the controller minimises energy.
# :prbs gives a price that jumps between 1 and 2, so it minimises cost.
price_signal = :constant;

# Question 9 (optional) ------------------------------------------------
# With `stochastic = true` the controller keeps a safety margin to the
# comfort limits, sized so that at most `violation_fraction` of the
# predictions are expected to fall outside the band.  It only has an effect
# if there is noise, so set `noise_level` to 0.5 or 1 as well.
stochastic          = false;
violation_fraction  = 0.05;

# How expensive a comfort violation is, compared to the energy.  It has to be
# far larger than any realistic energy cost, so that the controller only ever
# violates comfort when it truly cannot avoid it (see the note in
# setup_control_building.jl).
violation_penalty = 1.0e5;

# Plotting -------------------------------------------------------------
# true  -> save the receding-horizon animation as a gif
# false -> step through it by hand in the terminal
make_animation = true;
animation_stepsize = 5;


## 2. THE MODEL we are going to control

# This is what came out of Question 3.  Have a look at it before controlling
# it: the discrete matrices are what the controller predicts with.

show_model_matrices();


## 3. THE INPUTS: what we choose, and what we can only forecast

# The input vector of the model is U = [Ta, Φ, Gv].  Only the heating Φ is a
# control variable; the ambient temperature and the solar radiation are
# disturbances that we can forecast but not choose.  So we split the input
# matrix Bd column by column — this split is the whole difference between a
# "control variable" and a "disturbance".

Bd = heating == :air ? Bd_air : Bd_floor;

Bd_Φ = Bd[:, 2];         # column of the heating      -> the control variable
Bd_d = Bd[:, [1, 3]];    # columns of Ta and Gv       -> the disturbances

# How many steps we can simulate: we need a forecast N steps beyond the last
# simulated step, and the data set is finite.
n_steps = nrow(data) - N

@printf("Heating type      : %s\n", heating)
@printf("Bd_Φ (heating)    : %s\n", Bd_Φ)
@printf("Bd_d (Ta and Gv)  : %s\n", Bd_d)
@printf("Steps to simulate : %d  (horizon %d, data %d)\n", n_steps, N, nrow(data))


## 4. THE PRICE (Question 8) AND THE NOISE (Questions 6, 7 and 9)

# The price signal ------------------------------------------------------
if price_signal == :constant
    price = ones(nrow(data))
elseif price_signal == :prbs
    # A pseudo-random binary sequence jumping between 1 and 2
    price = prbs(6; init_register = 322, λ = 10) .+ 1.0
    length(price) >= n_steps + N - 1 ||
        error("The price signal is too short for this horizon")
else
    error("price_signal must be :constant or :prbs, got $price_signal")
end

# In this exercise the controller is given the true future prices — we assume
# a perfect price forecast, just as we assume a perfect weather forecast.

# The unpredicted disturbances -----------------------------------------
# The grey-box model has a system noise term (Kalman filter process noise)
# on each state.  Here we draw one
# realisation of it and add it to the simulated building, while the
# controller keeps predicting with the noise-free model — exactly the
# situation a real controller is in.

Random.seed!(seed)

noise = zeros(2, n_steps);
for i in 2:n_steps
    noise[1, i] = noise_level * σi * sqrt(Δt) * randn();
    noise[2, i] = noise_level * σm * sqrt(Δt) * randn();
end

# The covariance of that noise per step, which is what the stochastic
# controller of Question 9 (Optional) needs to know.
Σw = noise_level^2 * Δt * [σi^2 0.0
                           0.0  σm^2]

# How far inside the comfort band the controller aims at each step ahead
if stochastic
    margin = comfort_margin(Ad, Cd, Σw, N, violation_fraction);
else
    margin = zeros(N);
end

@printf("Price signal   : %s  (between %.1f and %.1f)\n",
        price_signal, minimum(price), maximum(price))
@printf("Noise level    : %.2f\n", noise_level)
@printf("Comfort margin : from %.3f °C at step 1 to %.3f °C at step %d\n",
        margin[1], margin[end], N)


## 5. ONE MPC SMALL PROBLEM 
# This illustrate how to build an optimization problem 
# It is extremely similar to writting maths. 
#
# We build it with a horizon of 4 steps 
# just to show how a linear program looks like.
#
N_demo = 4        # 4 step simulation
start  = 2        # some time step to look at

# Extract the disturbances
demo_weather = zeros(2, N_demo)
demo_weather[1, :] = data.Ta[start:(start + N_demo - 1)] # Ambiant temperature
demo_weather[2, :] = data.Gv[start:(start + N_demo - 1)] # Sun  

# We start by defining an empty model of the optimization problem 
# The term model stands here for program or optimization (as in linear program / linear optimization) 
#
# HiGHS is a solver. A solver is a software (compiled in c/c++/Fortran, etc.) using specific and fast algorithms 
# to solve various type of optimization problems. 
#
# Julia's package HiGHS is an API to the HiGHS solver (developed @ the MIT).
# There are plenty of available free/paid solvers : 
# https://jump.dev/JuMP.jl/stable/installation/#Supported-solvers
#
model = JuMP.Model(HiGHS.Optimizer);

# We continue by adding variables and constraints to the model 
# We can define the variable and the constraint together
@variable(model, 0 <= Φ[1:N_demo] <= MaxHeat) 
# Or seperated
@variable(  model, slack[1:N_demo]     )
@constraint(model, slack[1:N_demo] >= 0)
# A slack variable is used (doesn't need to) to allow for breaking the confort
# The predicted states.  X[:, k] is the state k steps ahead of now.
#
# The state 
@variable(model, X[1:2, 1:N_demo])
# constraints in to avoid that the problem is unfeasible. This is a design choice.

# Our optimization problem is bound to satisfy the dynamics of the temperature 
# evolution of the indoor and floor. So the dynamics enters as a constraint. 
# This is the core of MPC and is worth thinking about it for some time. 
@constraint(model, initial_state, X[:, 1] .== [23.0, 23.0])
# initial_state is just the name we give to the constraint (optional)

@constraint(model, dynamics[k = 2:N_demo],
    X[:, k] .== Ad * X[:, k-1] + Bd_Φ * Φ[k] + Bd_d * demo_weather[:, k]);

# Confort constraints
@constraint(model, comfort_lower[k = 1:N_demo],
    (Cd * X[:, k])[1] >= Tmin - slack[k])
@constraint(model, comfort_upper[k = 1:N_demo],
    (Cd * X[:, k])[1] <= Tmax + slack[k])
# We could also write it as one double side constraint
# @constraint(model, confort[k = 1:N], Tmax + slack[k] >= (Cd * X[:, k])[1] >= Tmin - slack[k] )
#
# `slack` is a free variable (decision variable) the solver can play with to get to the lowest cost. 
# So the solver could move slack to change the confort boundaries
# To ensure the solver doesn't abuse of it we add a penalty cost to the slack variable in the objective function
penalty = 10.0;  
@objective(model, Min,
    sum(price[k] * Φ[k] for k in 1:N_demo) + penalty * sum(slack))
# `Min` tells us that we minimize the objectif. penalty is the price of the slack (defined at the start of the code)
# Voilà, that is all!

print("\033c") # clear the REPL
# print_model is print(model) with the coefficients rounded, so the problem
# is readable instead of a wall of 16-digit numbers.
print_model(model)
summarise_problem(model)

## Now solve 

optimize!(model) # This is where the black-box solver (HiGHS) is working

println(solution_summary(model))

println("Heating plan     Φ = ", round.(value.(model[:Φ])      ; digits = 4))
println("Predicted Ti       = ", round.(value.(model[:X])[1, :]; digits = 4))
println("Predicted Tm       = ", round.(value.(model[:X])[2, :]; digits = 4))
println("Comfort violation  = ", round.(value.(model[:slack])  ; digits = 4))

# Can you make a story about those results ? 
# Try to put the penality for the slack to 0 and see what happens. 

# For the future we wrap the definition of the optimization model in a function 
# There are two ways of doing this : 
# The way it is done above defining the constraint of a single step evolution x[k+1] ~ x[k]
# This is the so called sparse version of MPC and is defined in `setup_control_building.jl`
# Or unrolling the recursion so the states are eliminated beforehand and only
# the comfort limits are left as constraints.
# This is the so called condensed form and is defined in `setup_control_building_condensed.jl`
# You are welcome to look at the files 

## 6. We analyse the condensed version of the MPC problem here
#
# In the problem above the predicted states are decision variables and the
# dynamics are rows the solver has to satisfy.  The dynamics can also be
# removed beforehand, by unrolling the recursion into prediction matrices:
#
#     Y = Φx·X0 + Gu·Φ + Gd·d
#
# where Y = Cd ⋅ X (i.e. Ti)
#
# The idea is : because x[2] ~ x[1] and x[1] ~ x[0] then x[2] ~ x[0], etc. 
# So everything can be stacked and related to the initial state as a big matrix constraint 
#
# The dynamics have not disappeared, they now hold identically, for every
# possible heating plan, so there is nothing left for the solver to check and
# they no longer appear as rows.

Φx_demo, Gu_demo, Gd_demo = prediction_matrices(Ad, Bd_Φ, Bd_d, Cd, N_demo);
println("Φx = "); display(Φx_demo);
println("Gu = "); display(Gu_demo);
println("Gd = "); display(Gd_demo);
# Notice the lower triangularity form 

print_matrix("Φx  (effect of the current state)", Φx_demo;
    rows = ["Y[$k]" for k in 1:N_demo], cols = ["Ti", "Tm"])

print_matrix("Gu  (effect of the heating plan)", Gu_demo;
    rows = ["Y[$k]" for k in 1:N_demo], cols = ["Φ[$k]" for k in 1:N_demo])

# Notice that Gu is lower triangular: heat put in at step 3 cannot possibly
# change the temperature at step 2.

## The condensed problem, written out

demo_condensed = build_control_problem_condensed(
    Φx          = Φx_demo,
    Gu          = Gu_demo,
    Gd          = Gd_demo,
    price       = price[start:(start + N_demo - 1)],
    disturbance = demo_weather,
    state       = [23.0, 23.0],
    Tmin        = Tmin,
    Tmax        = Tmax,
    MaxHeat     = MaxHeat,
    penalty     = 10.0,
    margin      = zeros(N_demo),
)

print_model(demo_condensed)
# The states are gone, so only Φ and slack are left — and the coefficients
# on Φ are exactly the rows of Gu.
# Notice how the constraints for the dynamics were merged With
# the comfort constraints as one. For big problem this is powerful
# and solvers are efficient with sparse/lower triangular matrices. 

## Both formulations, side by side, at the real horizon N
#
# Different sizes, same answer.

demo_weather_full = zeros(2, N)
demo_weather_full[1, :] = data.Ta[start:(start + N - 1)]
demo_weather_full[2, :] = data.Gv[start:(start + N - 1)]

compare_formulations(
    Ad          = Ad,
    Bd_Φ        = Bd_Φ,
    Bd_d        = Bd_d,
    Cd          = Cd,
    price       = price[start:(start + N - 1)],
    disturbance = demo_weather_full,
    state       = [23.0, 23.0],
    Tmin        = Tmin,
    Tmax        = Tmax,
    MaxHeat     = MaxHeat,
    penalty     = 10.0,
    margin      = margin,
);


## 7. ONE MPC PROBLEM AT THE REAL HORIZON
#
# The same thing, now with N = 90.  This is one single solve — exactly what
# the simulation below does 450 times.  Only Φ[1] of this plan will ever be
# used.

first_plan = control_building(
    Ad          = Ad,
    Bd_Φ        = Bd_Φ,
    Bd_d        = Bd_d,
    Cd          = Cd,
    price       = price[start:(start + N - 1)],
    disturbance = demo_weather_full,
    state       = [23.5, 23.5],
    Tmin        = Tmin,
    Tmax        = Tmax,
    MaxHeat     = MaxHeat,
    penalty     = violation_penalty,
    margin      = margin,
);

@printf("Objective value of the plan : %.4f  (Σ λ[k]·Φ[k], the thing minimised)\n",
        first_plan.cost)
@printf("Energy in the plan          : %.4f kWh over %d steps\n",
        sum(first_plan.Φ) * Δt, N)
@printf("Applied to the building     : Φ[1] = %.4f kW  (the other %d are thrown away)\n",
        first_plan.Φ[1], N - 1)

display(plot_plan(first_plan; Tmin = Tmin, Tmax = Tmax, MaxHeat = MaxHeat))


## 8. THE RECEDING-HORIZON SIMULATION
#
# `run_mpc` (in functions/run_mpc.jl) does exactly what you just did by hand
# in block 7, but 450 times in a row: solve, apply only Φ[1], move the
# building one step forward, and solve again from the new state.
#
# This is the slow block — about half a minute.

println("Simulating $n_steps steps with a horizon of $N steps ...")

results = run_mpc(
    data          = data,
    price         = price,
    noise         = noise,
    Ad            = Ad,
    Bd_Φ          = Bd_Φ,
    Bd_d          = Bd_d,
    Cd            = Cd,
    N             = N,
    n_steps       = n_steps,
    Tmin          = Tmin,
    Tmax          = Tmax,
    MaxHeat       = MaxHeat,
    penalty       = violation_penalty,
    margin        = margin,
    initial_state = [23.5, 23.5],   # the building starts inside the comfort band
);


## 9. RESULTS

realised = 2:n_steps
energy   = sum(results.Φ[realised]) * Δt
cost     = sum(results.price[realised] .* results.Φ[realised]) * Δt
below    = count(results.Ti[realised] .< Tmin - 1e-6)
above    = count(results.Ti[realised] .> Tmax + 1e-6)

println()
@printf("Energy used              : %8.2f kWh\n", energy)
@printf("Cost                     : %8.2f (price × kWh)\n", cost)
@printf("Steps below %4.1f °C      : %5d  (%.1f %% of the simulation)\n",
        Tmin, below, 100 * below / length(realised))
@printf("Steps above %4.1f °C      : %5d  (%.1f %% of the simulation)\n",
        Tmax, above, 100 * above / length(realised))
println()


## Everything that happened, over the whole simulation

overview = plot_all(results; filename = "mpc_overview.png");   # goes to figures/
display(overview)


## One frame of the receding horizon: the plan next to what was realised

display(plot_sliding(results, 160))


## The whole thing as an animation
#
# make_animation = true  -> saves a gif
# make_animation = false -> steps through it in the terminal

if make_animation
    animate_sliding(results;
        stepsize = animation_stepsize,
        filename = "mpc_sliding.gif")   # goes to figures/
else
    step_sliding(results; stepsize = animation_stepsize)
end
