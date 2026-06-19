# Python port of Q3ARXBox.R
# ----------------------------------------------------------------
# Init
# ----------------------------------------------------------------
# Set the working directory to the folder where this script is located, so
# functions.py and databox.csv are found.
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from functions import readdatabox, setpar, ccf, acfccfPlot, tsPlots, stepResponseARX, HLC_Ph_ARX

# Read the data and pre-process by resampling to 60-minute averages and making lagged series
X = readdatabox()

# See the names of the series (columns in the DataFrame)
print(list(X.columns))

# Plot the series of interest
fig, axes = setpar(4)
for ax, nm in zip(axes, ["Ph_l0", "Ti_l0", "Te_l0", "Gv_l0"]):
    ax.plot(X["t"], X[nm]); ax.set_ylabel(nm)
plt.show()


# ----------------------------------------------------------------
# 3.1 CCF
# ----------------------------------------------------------------
# The cross-correlation (CCF) between two series, e.g. the heat and the global vertical radiation
lags, r = ccf(X["Ph"], X["Gv"], 50)
plt.figure(); plt.vlines(lags, 0, r); plt.axhline(0, color="black"); plt.title("CCF(Ph,Gv)"); plt.show()
# Bars at lag zero, one and two
print(X["Ph_l0"].corr(X["Gv_l0"]))
print(X["Ph_l0"].corr(X["Gv_l1"]))
print(X["Ph_l0"].corr(X["Gv_l2"]))

# The CCF between the heat and the external temperature, and the vertical global radiation
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for ax, nm in zip(axes, ["Te_l0", "Gv_l0"]):
    L, R = ccf(X["Ph"], X[nm], 50)
    ax.vlines(L, 0, R); ax.axhline(0, color="black"); ax.set_title(f"CCF(Ph,{nm})")
plt.show()


# ----------------------------------------------------------------
# 3.2 LM and CCF
# ----------------------------------------------------------------
# Fit a linear regression model, i.e. no dynamics ("0 +" means no intercept)
fitReg = smf.ols("Ph_l0 ~ 0 + Ti_l0 + Te_l0 + Gv_l0", data=X).fit()
# Are the parameters significantly different from zero?
print(fitReg.summary())
# Analyse the residuals (ACF and CCF with Te and Gv), and the time series
acfccfPlot(fitReg, X); plt.show()
tsPlots(fitReg, X); plt.show()


# ----------------------------------------------------------------
# 3.3 Fit an ARX model
# ----------------------------------------------------------------
# Forward model selection: start from the static model and extend it.
# Step 1: include the dynamics by adding the lagged output Ph_l1 (this is what
# turns the static regression model into an ARX model).
fitARX1 = smf.ols("Ph_l0 ~ 0 + Ph_l1 + Ti_l0 + Te_l0 + Gv_l0", data=X).fit()
print(fitARX1.summary())
# The residual autocorrelation should drop markedly compared to the static model
acfccfPlot(fitARX1, X); plt.show()
tsPlots(fitARX1, X); plt.show()

# Step 2: extend the model one term at a time, keeping a term only if it is
# significant and improves the residuals. Here a second output lag Ph_l2 is added.
fitARX2 = smf.ols("Ph_l0 ~ 0 + Ph_l1 + Ph_l2 + Ti_l0 + Te_l0 + Gv_l0", data=X).fit()
print(fitARX2.summary())
acfccfPlot(fitARX2, X); plt.show()
tsPlots(fitARX2, X); plt.show()
# Continue: copy the chunk above, add one more lagged input, store the fit in a
# new variable and re-analyse, until no significant term can be added and the
# residual ACF/CCF are close to white noise.


# ----------------------------------------------------------------
# 3.4 HLC and step response
# ----------------------------------------------------------------
# The step response for each of the inputs (use your best fit)
stepResponseARX(fitARX2, X, "Te"); plt.show()
stepResponseARX(fitARX2, X, "Ti"); plt.show()  # makes little sense: Ti is held constant
stepResponseARX(fitARX2, X, "Gv"); plt.show()

# The estimated HLC-value (UA-value) and gA-value, see HLC_Ph_ARX in functions.py
print(HLC_Ph_ARX(fitARX2))
