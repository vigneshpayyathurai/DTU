# Model Predictive Control of a building — Julia version

Julia port of the R exercise in `../r/`, following the questions in
`../ex_mpc.pdf`.  The building model is the two-state RC model described in
`../building_description_see_part2.pdf`.

## Running it

`q5-9_mpc.jl` is meant to be run **interactively, block by block**: open it,
put the cursor in a block and press Shift+Enter (VS Code) or Alt+Enter.  The
`# %%` lines mark the blocks.  It walks through

1. the settings you change from question to question
2. the model of the building
3. which inputs we control and which we only forecast
4. the price signal and the noise
5. **one MPC problem, built with a 4-step horizon and printed out in full**,
   then solved by hand so you can see the plan it produces
6. the same problem in the condensed form the R code uses, side by side
7. one MPC problem at the real horizon, and the plan it gives
8. the receding-horizon simulation loop
9. the results and the plots

The first time, install the packages:

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Running the whole file at once also works and does everything top to bottom:

```
julia --project=. q5-9_mpc.jl
```

The first run takes a couple of minutes because the packages have to be
precompiled; after that a full simulation takes about half a minute.

It writes two files:

  * `mpc_overview.png` — everything that happened over the whole simulation
  * `mpc_sliding.gif` — the receding horizon in action, one frame per step

## The files

| file | what it is |
|---|---|
| `q3_model_setup.jl` | Question 3: the grey-box model, its parameters, and the discretisation. Counterpart of `r/q3_init_and_fit_without_estimation.R`. |
| `setup_control_building.jl` | The MPC optimisation problem, written with JuMP and solved with HiGHS. Counterpart of `r/setup_control_building.R`. |
| `q5-9_mpc.jl` | Questions 5 to 9: the interactive walkthrough, the receding-horizon simulation loop, and the plots. Counterpart of `r/q5-9_mpc.R`. |
| `setup_control_building_condensed.jl` | The same optimisation problem in the condensed form used by the R code, for comparing the two formulations. |

`build_control_problem` returns the JuMP model **unsolved**, so you can
`print(model)` to see the whole linear program and `summarise_problem(model)`
to count its variables and rows before handing it to the solver.
`control_building` is the same thing built, solved and read off in one call —
that is what the simulation loop uses.
| `functions/` | The helper functions the scripts call, kept out of the way so the scripts themselves stay readable: `read_rds.jl` (reading R's `.rds`), `show_model_matrices.jl` (`print_matrix`, `show_model_matrices`), `prbs.jl` (the price signal of Question 8), `run_mpc.jl` (the receding-horizon loop), `plotting.jl` (the plots). |
| `data.csv` | Measurements from the test building (same file as in `../r/`). |
| `EstimatedParamters.RDS` | The fitted model, saved from R (same file as in `../r/`). |

The model was estimated with CTSM in R and saved; `q3_model_setup.jl` reads
that `.rds` file back with RData.jl, exactly as the R script does.  Nothing
has to be re-estimated and no R installation is needed.

## Working through the questions

Everything you change lives in the settings block at the top of
`q5-9_mpc.jl`.

**Question 5** — run it as it is.  With no noise the controller can predict
the building perfectly, so it lets the temperature sit exactly on the lower
comfort limit and heats as little as possible.  Then try:

  * different control horizons `N` — how far ahead does the controller need
    to see before it starts pre-heating before a cold night?
  * `heating = :floor` instead of `:air`
  * different `MaxHeat`, and how it interacts with `N`

**Questions 6 and 7** — set `noise_level` to 0.5 or 1.  The controller now
plans with a model that is wrong, and the temperature drops below the lower
limit again and again.  Note *why*: aiming exactly at the limit leaves no
room for the noise to push the temperature the wrong way.  Change `seed` to
see other realisations.

**Question 8** — set `price_signal = :prbs`.  The objective is now cost and
not energy, so the controller charges the building up while the price is low
and coasts while it is high.  Look at how the total energy goes up but the
total cost goes down, and at how a longer horizon lets it exploit more of
the price pattern.

**Question 9** — set `stochastic = true` (with `noise_level = 1`).  The
controller now keeps a margin to the comfort limits, sized from the
prediction uncertainty, so that the temperature only leaves the band a small
fraction of the time.  Compare the number of violations printed at the end
against the same run with `stochastic = false`.

## Two things worth understanding about the formulation

**The comfort band is soft, the heater limits are hard.**  If the comfort
band were a hard constraint, the problem would simply become infeasible
whenever the heater is too small to keep up, and the controller would crash
rather than do its best.  So each step gets a non-negative slack variable
that lets the temperature leave the band, priced very high in the objective.
As long as staying inside the band is possible, the slack stays at zero and
the constraint behaves exactly like a hard one.  The bounds
`0 ≤ Φ ≤ MaxHeat` are hard, because the heater physically cannot do more.

**The model is a constraint too.**  In `setup_control_building.jl` the
predicted states are decision variables and the dynamics
`X[k] = Ad·X[k-1] + Bd·U[k]` are rows the solver has to satisfy — the sparse
formulation, matching Question 4 of the exercise line for line.  The R code
does it the other way round: it unrolls the recursion into prediction
matrices beforehand, so the dynamics hold identically for every candidate
heating plan and never reach the solver as rows.  That is the condensed
formulation, and it is in `setup_control_building_condensed.jl`.  Both give
the same answer — `compare_formulations` in that file checks it — but the
sparse one is much easier to read.

