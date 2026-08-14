## Installation 
- Install the lattest version of julia for your OS :
- https://julialang.org/downloads/
- If using vscode intall the julia extensions
- From a terminal (or vscode terminal), go to **this** folder (the one holding
  `Project.toml`) and install the dependencies:
```
  $ cd path/to/Exercises/ex_mpc/julia
  $ julia
  julia> using Pkg
  julia> Pkg.instantiate()
  julia> Pkg.precompile()
```
  (you might need to add julia to your PATH variables)
- this will take a long time — ten minutes or so is normal. It does two things:
  * `instantiate` looks at the `Project.toml` and `Manifest.toml` files and
    downloads the exact packages (exact version of every package and of all
    their dependencies).
  * `precompile` then builds the compilation caches for them, once, so the
    scripts do not have to do it later.
- Done! 

**Make sure you are in the right folder.** `--project=.` (and `Pkg.activate(".")`
inside the REPL) refers to the folder you started julia *from*. If you install
from the repository root instead of from here, you create an empty environment
there, nothing gets installed for the exercise, and the scripts will then spend
several minutes precompiling on their first `include`. The scripts activate this
folder themselves (`Pkg.activate(@__DIR__)`), so it is worth checking once that
it holds what it should:
```
  julia> using Pkg; Pkg.status()
```
It should list CSV, DataFrames, Distributions, HiGHS, JuMP, Plots, RData and a
few more, with nothing marked as missing.

Note that even after this, the **first block you run in a fresh julia session is
slow** (the first plot especially). That is julia compiling the exercise code
itself, which is never cached; it is not a sign that something went wrong with
the installation. Keep the same julia session alive while you work through the
questions and everything after the first run is fast.

## Running it

`q*_mpc.jl` is meant to be run **interactively, block by block**: 
- ctrl+shift+enter to run a single line in vscode 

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

