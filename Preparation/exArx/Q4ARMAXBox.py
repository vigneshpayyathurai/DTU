# Python port of Q4ARMAXBox.R
# ----------------------------------------------------------------
# Init
# ----------------------------------------------------------------
# Set the working directory to the folder where this script is located, so
# functions.py and databox.csv are found.
import matplotlib.pyplot as plt
from functions import (readdatabox, setpar, estimateARMAX, acfccfPlot, tsPlots,
                       stepResponseARX, HLC_Ph_ARX)

# Read the data and pre-process by resampling to 60-minute averages and making lagged series
X = readdatabox()

# Plot the series of interest
fig, axes = setpar(4)
for ax, nm in zip(axes, ["Ph_l0", "Ti_l0", "Te_l0", "Gv_l0"]):
    ax.plot(X["t"], X[nm]); ax.set_ylabel(nm)
plt.show()


# ----------------------------------------------------------------
# 4.1 ARMAX
# ----------------------------------------------------------------
# In R the package marima is used. The Python analog here is statsmodels SARIMAX,
# wrapped in estimateARMAX so the HLC / step-response functions can be reused.
# Note: this is the SARIMAX equivalent of marima, not a line-by-line reproduction
# (the estimators and the input-lag conventions differ).
fit = estimateARMAX(X, outName="Ph", inNames=("Ti", "Te", "Gv"), pAR=1, pMA=1)

# Are the parameter estimates significantly different from zero?
print(fit.summary())
# Analyse the residuals
acfccfPlot(fit, X); plt.show()
plt.figure(); plt.plot(fit.resid); plt.show()
tsPlots(fit, X); plt.show()

# Try a higher order, i.e. set pAR to 2


# ----------------------------------------------------------------
# 4.2 HLC and step response
# ----------------------------------------------------------------
# The step response for each of the inputs (use your best fit)
stepResponseARX(fit, X, "Te"); plt.show()
stepResponseARX(fit, X, "Ti"); plt.show()  # makes little sense: Ti is held constant
stepResponseARX(fit, X, "Gv"); plt.show()

# The estimated HLC-value (UA-value) and gA-value, see HLC_Ph_ARX in functions.py
print(HLC_Ph_ARX(fit))
