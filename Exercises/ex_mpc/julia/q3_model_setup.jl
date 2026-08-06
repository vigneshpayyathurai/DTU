# =====================================================================
# Question 3: the grey-box model of the building, and its discretisation
# =====================================================================
#
# This is the Julia counterpart of r/q3_init_and_fit_without_estimation.R.
#
# The model (see ex_mpc.pdf, Question 1) is a two-state RC-model of a single
# room:
#
#   dTi = 1/Ci * ( (Tm - Ti)/Rim + (Ta - Ti)/Ria + Φ + η·Aw·Gv ) dt + σi dwi
#   dTm = 1/Cm * ( (Ti - Tm)/Rim              + (1 - η)·Aw·Gv ) dt + σm dwm
#
#   Ti   indoor air temperature                  [°C]    (state)
#   Tm   thermal mass / floor temperature        [°C]    (state)
#   Ta   ambient (outdoor) air temperature       [°C]    (disturbance)
#   Gv   vertical solar radiation                [kW/m²] (disturbance)
#   Φ    heat delivered by the radiator          [kW]    (control variable)
#
# It was fitted with CTSM in R and the result was saved; we just read it back
# here, exactly as the R script does.  The estimation itself is only in the R
# version (r/q3_init_and_fit.R) — the point of this exercise is the control
# part.
#
# Time is in hours throughout.
# =====================================================================

# Start by activating julia locally
# This is similar to venv (python) or renv (R) it will
# 1. Import the package manager 
# 2. Activate the local environement (@__DIR__ being the folder from where this call is made)
using Pkg;
if Base.active_project() != abspath(joinpath(@__DIR__, "Project.toml"))
    Pkg.activate(@__DIR__); 
end

using CSV
using DataFrames
using Dates
using LinearAlgebra

# Helper functions, kept out of the way in the functions/ folder
include(joinpath(@__DIR__, "functions", "read_rds.jl"))
include(joinpath(@__DIR__, "functions", "show_model_matrices.jl"))


# ---------------------------------------------------------------------
# Read the fitted model — the counterpart of R's readRDS()
# ---------------------------------------------------------------------

L = read_rds(joinpath(@__DIR__, "EstimatedParamters.RDS"))

A = L["A"]
B = L["B"]      # air heating
C = L["C"]
D = L["D"]

# The estimated parameter values, by name: Ci, Cm, Ri, Rm, Aw, eta, p11, p22, ...
xm = L["fit1"]["xm"]

# System noise intensity of each state.  CTSM estimates these on a log scale,
# so the intensity of state x is exp(p)/C.
σi = exp(xm["p11"]) / xm["Ci"]
σm = exp(xm["p22"]) / xm["Cm"]


# ---------------------------------------------------------------------
# Change from air heating to floor heating
# ---------------------------------------------------------------------
#
# The input vector is U = [Ta, Φ, Gv], so column 2 is the heating.  Moving it
# from the first row to the second means the heat goes into the thermal mass
# instead of straight into the air.

B_air = B

B_floor = copy(B)
B_floor[1, 2] = 0.0
B_floor[2, 2] = 1 / xm["Cm"]


# ---------------------------------------------------------------------
# The data
# ---------------------------------------------------------------------
#
# The building actually had two rooms; as in the R version we keep only the
# east one ("E") and give the columns readable names.

raw = CSV.read(joinpath(@__DIR__, "data.csv"), DataFrame;
               dateformat = "yyyy-mm-dd HH:MM:SS")

data = DataFrame(
    timedate = raw.timedate,
    Ti       = raw.TiE,     # measured indoor air temperature  [°C]
    Ta       = raw.Ta,      # ambient air temperature          [°C]
    Gv       = raw.Gv,      # vertical solar radiation         [kW/m²]
    Φ        = raw.PhE,     # heating that was actually applied [kW]
)

# Time in hours since the beginning, to match the units of the model
data.t = (data.timedate .- data.timedate[1]) ./ Hour(1)

# The sampling time of the data, in hours (10 minutes)
Δt = data.t[2] - data.t[1]


# ---------------------------------------------------------------------
# Discretise the model to the sampling time of the data
# ---------------------------------------------------------------------
#
#   X[k+1] = Ad·X[k] + Bd·U[k]
#     Y[k] = Cd·X[k] + Dd·U[k]
#
# with Ad = exp(A·Δt) and Bd = A⁻¹·(Ad - I)·B (see the Appendix of
# ex_mpc.pdf).  The inputs are assumed constant over each sample interval.

Ad       = exp(A * Δt)                    # matrix exponential, not element-wise
Bd_air   = A \ ((Ad - I) * B_air)
Bd_floor = A \ ((Ad - I) * B_floor)
Cd       = C
Dd       = D

# Everything is now in place.  Call show_model_matrices() to have a look at
# the result (Question 3).
