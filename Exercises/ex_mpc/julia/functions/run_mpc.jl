# ---------------------------------------------------------------------
# The receding-horizon simulation loop
# ---------------------------------------------------------------------

"""
    run_mpc(; data, price, noise, Ad, Bd_Φ, Bd_d, Cd, N, n_steps,
              Tmin, Tmax, MaxHeat, penalty, margin, initial_state)

Step through time.  At every step the controller solves a fresh optimisation
problem over the next N steps — the same problem built by
`build_control_problem` — but only the first heating value of the plan is
applied to the building.  The building then moves one step forward with the
true dynamics plus the realised noise, and everything starts over from the
new state.

That "plan far, act once, re-plan" pattern is the whole idea of MPC: the
long horizon lets the controller see cheap prices, sunshine and cold nights
coming, while the re-planning lets it correct for everything the model got
wrong.

Returns a named tuple with the realised trajectories and, for every step, the
full plan that was computed there:

    Ti, Tm        realised temperatures, one value per simulated step
    Φ             realised heating, i.e. the first element of each plan
    Ti_plan, Tm_plan, Φ_plan    n_steps × N, the plan made at each step
    price, Ta, Gv the price and weather over the simulated period
    price_full, Ta_full, Gv_full  the same, but running N steps further, so
                  that the plots can show the forecast over the horizon
    Tmin, Tmax, MaxHeat, N      the settings, kept for the plots

The forecast the controller is given at step i is simply `Ta_full[i:i+N-1]`
and likewise for Gv and the price: in this exercise the forecast is perfect,
so it is a slice of the true series rather than something stored separately.
"""
function run_mpc(; data, price, noise, Ad, Bd_Φ, Bd_d, Cd,
                 N, n_steps, Tmin, Tmax, MaxHeat, penalty, margin,
                 initial_state)

    # Realised trajectory of the building
    X = fill(NaN, 2, n_steps)
    X[:, 1] = initial_state

    # Realised heating, and the plans it came from
    Φ       = fill(NaN, n_steps)
    Φ_plan  = fill(NaN, n_steps, N)
    Ti_plan = fill(NaN, n_steps, N)
    Tm_plan = fill(NaN, n_steps, N)

    weather_forecast = zeros(2, N)

    for i in 2:n_steps
        horizon = i:(i + N - 1)

        # What the controller is told about the next N steps
        weather_forecast[1, :] = data.Ta[horizon]
        weather_forecast[2, :] = data.Gv[horizon]

        plan = control_building(
            Ad          = Ad,
            Bd_Φ        = Bd_Φ,
            Bd_d        = Bd_d,
            Cd          = Cd,
            price       = price[horizon],
            disturbance = weather_forecast,
            state       = X[:, i-1],        # where the building is right now
            Tmin        = Tmin,
            Tmax        = Tmax,
            MaxHeat     = MaxHeat,
            penalty     = penalty,
            margin      = margin,
        )

        Φ_plan[i, :]  = plan.Φ
        Ti_plan[i, :] = plan.Ti
        Tm_plan[i, :] = plan.Tm

        # Only the first step of the plan is actually used
        Φ[i] = plan.Φ[1]

        # The building moves one step forward.  This uses the same model, but
        # with the noise that the controller could not know about.
        X[:, i] = Ad * X[:, i-1] +
                  Bd_Φ * Φ[i] +
                  Bd_d * [data.Ta[i], data.Gv[i]] +
                  noise[:, i]

        if i % 50 == 0
            println("  step $i of $n_steps")
        end
    end

    return (
        Ti      = X[1, :],
        Tm      = X[2, :],
        Φ       = Φ,
        Ti_plan = Ti_plan,
        Tm_plan = Tm_plan,
        Φ_plan  = Φ_plan,
        price   = price[1:n_steps],
        Ta      = data.Ta[1:n_steps],
        Gv      = data.Gv[1:n_steps],

        # The same series, N steps longer, so that plot_sliding can draw the
        # forecast the controller was looking at.
        price_full = price[1:(n_steps + N)],
        Ta_full    = data.Ta[1:(n_steps + N)],
        Gv_full    = data.Gv[1:(n_steps + N)],
        Tmin    = Tmin,
        Tmax    = Tmax,
        MaxHeat = MaxHeat,
        N       = N,
    )
end
